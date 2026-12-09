import collections
import errno
import os
import weakref

import numpy as np
from yt_spatial_index import Index as YTSpatialIndex

from yt.data_objects.index_subobjects.particle_container import ParticleContainer
from yt.funcs import get_pbar, is_sequence, only_on_root
from yt.geometry.geometry_handler import Index, YTDataChunk
from yt.geometry.selection_routines import bbox_edge_capsule
from yt.utilities.lib.fnv_hash import fnv_hash
from yt.utilities.logger import ytLogger as mylog
from yt.utilities.parallel_tools.parallel_analysis_interface import (
    parallel_objects, parallel_root_only
)


def validate_index_order(index_order):
    if index_order is None:
        index_order = (6, 2)
    elif not is_sequence(index_order):
        index_order = (int(index_order), 1)
    else:
        if len(index_order) != 2:
            raise RuntimeError(
                f"Tried to load a dataset with index_order={index_order}, but "
                "index_order\nmust be an integer or a two-element tuple of "
                "integers."
            )
        index_order = tuple(int(o) for o in index_order)
    return index_order


class ParticleIndex(Index):
    """The Index subclass for particle datasets"""

    def __init__(self, ds, dataset_type):
        self.dataset_type = dataset_type
        self.dataset = weakref.proxy(ds)
        self.float_type = np.float64
        super().__init__(ds, dataset_type)
        self._initialize_index()

    def _setup_geometry(self):
        self.regions = None

    def get_smallest_dx(self):
        """
        Returns (in code units) the smallest cell size in the simulation.
        """
        return self.ds.arr(0, "code_length")

    def _get_particle_type_counts(self):
        result = collections.defaultdict(lambda: 0)
        for df in self.data_files:
            for k in df.total_particles.keys():
                result[k] += df.total_particles[k]
        return dict(result)

    def convert(self, unit):
        return self.dataset.conversion_factors[unit]

    @property
    def chunksize(self):
        # This can be overridden in subclasses
        return 64**3

    _data_files = None

    @property
    def data_files(self):
        if self._data_files is not None:
            return self._data_files

        self._setup_filenames()
        return self._data_files

    @data_files.setter
    def data_files(self, value):
        self._data_files = value

    _total_particles = None

    @property
    def total_particles(self):
        if self._total_particles is not None:
            return self._total_particles

        self._total_particles = sum(
            sum(d.total_particles.values()) for d in self.data_files
        )
        return self._total_particles

    def _setup_filenames(self):
        template = self.dataset.filename_template
        ndoms = self.dataset.file_count
        cls = self.dataset._file_class
        self.data_files = []
        fi = 0
        for i in range(int(ndoms)):
            start = 0
            if self.chunksize > 0:
                end = start + self.chunksize
            else:
                end = None
            while True:
                try:
                    _filename = template % {"num": i}
                    df = cls(self.dataset, self.io, _filename, fi, (start, end))
                except FileNotFoundError:
                    mylog.warning(
                        "Failed to load '%s' (missing file or directory)", _filename
                    )
                    break
                if max(df.total_particles.values()) == 0:
                    break
                fi += 1
                self.data_files.append(df)
                if end is None:
                    break
                start = end
                end += self.chunksize

    def _initialize_index(self):
        ds = self.dataset
        only_on_root(
            mylog.info,
            "Allocating for %0.4g particles",
            self.total_particles,
            global_rootonly=True,
        )

        # if we have not yet set domain_left_edge and domain_right_edge then do
        # an I/O pass over the particle coordinates to determine a bounding box
        if self.ds.domain_left_edge is None:
            min_ppos = np.empty(3, dtype="float64")
            min_ppos[:] = np.nan
            max_ppos = np.empty(3, dtype="float64")
            max_ppos[:] = np.nan
            only_on_root(
                mylog.info,
                "Bounding box cannot be inferred from metadata, reading "
                "particle positions to infer bounding box",
            )
            for df in self.data_files:
                for _, ppos in self.io._yield_coordinates(df):
                    min_ppos = np.nanmin(np.vstack([min_ppos, ppos]), axis=0)
                    max_ppos = np.nanmax(np.vstack([max_ppos, ppos]), axis=0)
            only_on_root(
                mylog.info,
                f"Load this dataset with bounding_box=[{min_ppos}, {max_ppos}] "
                "to avoid I/O overhead from inferring bounding_box.",
            )
            ds.domain_left_edge = ds.arr(1.05 * min_ppos, "code_length")
            ds.domain_right_edge = ds.arr(1.05 * max_ppos, "code_length")
            ds.domain_width = ds.domain_right_edge - ds.domain_left_edge

        if not hasattr(self.ds, "_file_hash"):
            self.ds._file_hash = self._generate_hash()

        # Load serialized index from file if provided.
        fname = getattr(ds, "index_filename", None) or f"{ds.parameter_filename}.ysi"

        @parallel_root_only
        def _store_bitmap_file(_fname):
            wdir = os.path.dirname(_fname)
            if os.access(wdir, os.W_OK):
                try:
                    contents = self.regions.to_bytes(str(self.ds._file_hash))
                    with open(_fname, "wb") as f:
                        f.write(contents)
                except OSError:
                    pass

        def _load_bitmap_file(_fname):
            contents = None
            if self.comm.rank == 0:
                try:
                    with open(_fname, "rb") as f:
                        contents = f.read()
                except OSError:
                    pass
            return self.comm.mpi_bcast(contents)

        contents = _load_bitmap_file(fname)
        reg = None
        if contents is not None:
            reg = YTSpatialIndex.from_bytes(
                contents, str(self.ds._file_hash), len(self.data_files)
            )
        if reg is not None:
            self.regions = reg
        else:
            self.regions = YTSpatialIndex(
                ds.domain_left_edge, ds.domain_right_edge, ds.periodicity
            )
            self._initialize_bitmap_index()
            _store_bitmap_file(fname)

        self._initialize_frontend_specific()

    def _initialize_bitmap_index(self):
        pb = get_pbar("Initializing coarse index ", len(self.data_files))
        for i, data_file in parallel_objects(enumerate(self.data_files)):
            pb.update(i + 1)
            for ptype, pos in self.io._yield_coordinates(data_file):
                ds = self.ds
                if hasattr(ds, "_sph_ptypes") and ptype == ds._sph_ptypes[0]:
                    hsml = self.io._get_smoothing_length(
                        data_file, pos.dtype, pos.shape
                    )
                else:
                    hsml = None
                self.regions.add(data_file.file_id, ptype, pos, hsml)
        self.regions = self.comm.par_combine(
            self.regions,
            combine=lambda a, b: (a.merge(b), a)[1],
            encode=lambda a: a.to_partial_bytes(),
            decode=YTSpatialIndex.from_partial_bytes,
        )
        self.regions.finalize()

    def _detect_output_fields(self):
        # TODO: Add additional fields
        dsl = []
        units = {}
        pcounts = self._get_particle_type_counts()
        field_cache = {}
        for dom in self.data_files:
            if dom.filename in field_cache:
                fl, _units = field_cache[dom.filename]
            else:
                fl, _units = self.io._identify_fields(dom)
                field_cache[dom.filename] = fl, _units
            units.update(_units)
            dom._calculate_offsets(fl, pcounts)
            for f in fl:
                if f not in dsl:
                    dsl.append(f)
        self.field_list = dsl
        ds = self.dataset
        ds.particle_types = tuple({pt for pt, ds in dsl})
        # This is an attribute that means these particle types *actually*
        # exist.  As in, they are real, in the dataset.
        ds.field_units.update(units)
        ds.particle_types_raw = ds.particle_types

    def _identify_base_chunk(self, dobj):
        # Must check that chunk_info contains the right number of ghost zones
        if getattr(dobj, "_chunk_info", None) is None:
            if isinstance(dobj, ParticleContainer):
                dobj._chunk_info = [dobj]
            else:
                if getattr(dobj.selector, "is_all_data", False):
                    nfiles = len(self.data_files)
                    dfi = np.arange(nfiles)
                    ptypes = [None] * nfiles
                elif hasattr(self.regions, "select_callback"):
                    # This works with the YTSpatialIndex setup.
                    selection = self.regions.select_callback(
                        bbox_edge_capsule,
                        dobj.selector,
                    ).chunk_types()
                    dfi = list(selection.keys())
                    ptypes = list(selection.values())
                    nfiles = len(dfi)
                else:
                    # Only the selected file indices are needed here; the
                    # per-file masks from identify_file_masks were discarded.
                    dfi = self.regions.identify_files(dobj.selector)
                    nfiles = len(dfi)
                    # We need to stub out the ptypes for this.  "None" is
                    # shorthand for everything.
                    ptypes = [None] * nfiles
                dobj._chunk_info = [None for _ in range(nfiles)]

                # The following was moved here from ParticleContainer in order
                # to make the ParticleContainer object pickleable. By having
                # the base_selector as its own argument, we avoid having to
                # rebuild the index on unpickling a ParticleContainer.
                if hasattr(dobj, "base_selector"):
                    base_selector = dobj.base_selector
                    base_region = dobj.base_region
                else:
                    base_region = dobj
                    base_selector = dobj.selector

                for i in range(nfiles):
                    domain_id = i + 1
                    dobj._chunk_info[i] = ParticleContainer(
                        base_region,
                        base_selector,
                        [self.data_files[dfi[i]]],
                        ptypes=ptypes[i],
                        domain_id=domain_id,
                    )
                # NOTE: One fun thing about the way IO works is that it
                # consolidates things quite nicely.  So we should feel free to
                # create as many objects as part of the chunk as we want, since
                # it'll take the set() of them.  So if we break stuff up like
                # this here, we end up in a situation where we have the ability
                # to break things down further later on for buffer zones and the
                # like.
        (dobj._current_chunk,) = self._chunk_all(dobj)

    def _chunk_all(self, dobj):
        oobjs = getattr(dobj._current_chunk, "objs", dobj._chunk_info)
        yield YTDataChunk(dobj, "all", oobjs, None)

    def _chunk_spatial(self, dobj, ngz, sort=None, preload_fields=None):
        sobjs = getattr(dobj._current_chunk, "objs", dobj._chunk_info)
        for og in sobjs:
            with og._expand_data_files():
                if ngz > 0:
                    g = og.retrieve_ghost_zones(ngz, [], smoothed=True)
                else:
                    g = og
                yield YTDataChunk(dobj, "spatial", [g])

    def _chunk_io(self, dobj, cache=True, local_only=False):
        oobjs = getattr(dobj._current_chunk, "objs", dobj._chunk_info)
        for container in oobjs:
            yield YTDataChunk(dobj, "io", [container], None, cache=cache)

    def _generate_hash(self):
        # Generate an FNV hash by creating a byte array containing the
        # modification time of as well as the first and last 1 MB of data in
        # every output file
        ret = bytearray()
        for pfile in self.data_files:
            # only look at "real" files, not "fake" files generated by the
            # chunking system
            if pfile.start not in (0, None):
                continue
            try:
                mtime = os.path.getmtime(pfile.filename)
            except OSError as e:
                if e.errno == errno.ENOENT:
                    # this is an in-memory file so we return with a dummy
                    # value
                    return -1
                else:
                    raise
            ret.extend(str(mtime).encode("utf-8"))
            size = os.path.getsize(pfile.filename)
            if size > 1e6:
                size = int(1e6)
            with open(pfile.filename, "rb") as fh:
                # read in first and last 1 MB of data
                data = fh.read(size)
                fh.seek(-size, os.SEEK_END)
                data = fh.read(size)
                ret.extend(data)
            return fnv_hash(ret)

    def _initialize_frontend_specific(self):
        """This is for frontend-specific initialization code

        If there are frontend-specific things that need to be set while
        creating the index, this function forces these operations to happen
        in cases where we are reloading the index from a sidecar file.
        """
        pass
