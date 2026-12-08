"""Per-particle-type file filtering in particle IO.

An index may implement ``identify_files_by_ptype(selector, dobj)``, returning
the selected file indices and, for each file, the set of particle types worth
reading there (or ``None`` for all of them). The IO then skips (file, ptype)
pairs that are not allowed. Indexes without the method (EWAH) are unaffected.
"""

import contextlib
import os
import pickle

import numpy as np
from numpy.testing import assert_array_equal, assert_equal

from yt.data_objects.index_subobjects.particle_container import ParticleContainer
from yt.loaders import load, load_particles
from yt.testing import requires_file, requires_module

snap_33 = "snapshot_033/snap_033.0.hdf5"


class PtypeRegions:
    """Wraps an index's regions object and adds identify_files_by_ptype.

    ``sets`` maps a file index to the allowed particle types for that file;
    files not in it get ``None`` (all types).
    """

    def __init__(self, regions, sets):
        self._regions = regions
        self._sets = sets

    def __getattr__(self, name):
        return getattr(self._regions, name)

    def identify_files_by_ptype(self, selector, dobj=None):
        dfi = np.asarray(self._regions.identify_files(selector))
        return dfi, [self._sets.get(int(i)) for i in dfi]


@contextlib.contextmanager
def ptype_regions(ds, sets):
    index = ds.index
    regions = index.regions
    index.regions = PtypeRegions(regions, sets)
    try:
        yield
    finally:
        index.regions = regions


@contextlib.contextmanager
def record_reads(ds):
    """Record the (file id, ptype) pairs passed to _read_particle_data_file."""
    cls = type(ds.index.io)
    orig = cls._read_particle_data_file
    reads = []

    def spy(self, data_file, ptf, selector=None):
        reads.extend((data_file.file_id, ptype) for ptype in ptf)
        return orig(self, data_file, ptf, selector)

    cls._read_particle_data_file = spy
    try:
        yield reads
    finally:
        cls._read_particle_data_file = orig


def two_type_ds():
    rng = np.random.default_rng(0x5EED)
    n = 1000
    data = {}
    for ptype in ("dm", "star"):
        for ax in "xyz":
            data[ptype, f"particle_position_{ax}"] = rng.random(n)
        data[ptype, "particle_mass"] = rng.random(n)
    return load_particles(data, bbox=np.array([[0.0, 1.0]] * 3))


FIELDS = [("dm", "particle_mass"), ("star", "particle_mass"), ("all", "particle_mass")]


def read_sphere(ds, fields=FIELDS):
    sp = ds.sphere([0.5, 0.5, 0.5], 0.25)
    return {f: np.sort(sp[f].d) for f in fields}


def test_all_none_matches_stock():
    ds = two_type_ds()
    stock = read_sphere(ds)
    assert stock["dm", "particle_mass"].size > 0
    assert stock["star", "particle_mass"].size > 0
    with ptype_regions(ds, {}):
        filtered = read_sphere(ds)
    for f in FIELDS:
        assert_array_equal(filtered[f], stock[f])


def test_disallowed_ptype_is_not_read():
    ds = two_type_ds()
    stock = read_sphere(ds)
    with ptype_regions(ds, {0: {"dm"}}), record_reads(ds) as reads:
        filtered = read_sphere(ds)
    assert reads
    assert all(ptype == "dm" for _, ptype in reads)
    assert_array_equal(filtered["dm", "particle_mass"], stock["dm", "particle_mass"])
    assert_equal(filtered["star", "particle_mass"].size, 0)
    # the "all" union only contains the allowed type
    assert_array_equal(filtered["all", "particle_mass"], stock["dm", "particle_mass"])


def test_empty_set_skips_file():
    ds = two_type_ds()
    with ptype_regions(ds, {0: set()}), record_reads(ds) as reads:
        filtered = read_sphere(ds)
    assert_equal(reads, [])
    for f in FIELDS:
        assert_equal(filtered[f].size, 0)


def test_unknown_ptype_in_set_is_harmless():
    # an index may name types the read doesn't ask for
    ds = two_type_ds()
    stock = read_sphere(ds)
    with ptype_regions(ds, {0: {"dm", "star", "gas"}}):
        filtered = read_sphere(ds)
    for f in FIELDS:
        assert_array_equal(filtered[f], stock[f])


def test_containers_get_ptypes():
    ds = two_type_ds()
    with ptype_regions(ds, {0: {"star"}}):
        sp = ds.sphere([0.5, 0.5, 0.5], 0.25)
        ds.index._identify_base_chunk(sp)
        assert_equal([c.ptypes for c in sp._chunk_info], [{"star"}])
    sp = ds.sphere([0.5, 0.5, 0.5], 0.25)
    ds.index._identify_base_chunk(sp)
    assert all(c.ptypes is None for c in sp._chunk_info)


def test_container_reduce_keeps_ptypes():
    # __reduce__ passes _con_args positionally, so their order must match
    # __init__. (A full pickle round trip needs an on-disk dataset; see
    # test_multi_file_filtering.)
    ds = two_type_ds()
    sp = ds.sphere([0.5, 0.5, 0.5], 0.25)
    data_file = ds.index.data_files[0]
    for ptypes in (None, {"dm"}, set()):
        pc = ParticleContainer(sp, sp.selector, [data_file], ptypes=ptypes)
        cls, args = pc.__reduce__()
        pc2 = cls(*args)
        assert_equal(pc2.ptypes, ptypes)
        assert_equal(len(pc2.data_files), 1)


@requires_module("h5py")
@requires_file(snap_33)
def test_multi_file_filtering(tmp_path):
    ds = load(snap_33, index_filename=os.fspath(tmp_path / "idx"))
    ds.index  # particle_type_counts is filled in when the index is built
    ptypes = [p for p in ds.particle_types_raw if ds.particle_type_counts.get(p, 0)]
    fields = [("all", "particle_mass")] + [(p, "particle_mass") for p in ptypes]
    c = ds.domain_center
    R = 0.15 * ds.domain_width[0]

    def read():
        sp = ds.sphere(c, R)
        return {f: np.sort(sp[f].d) for f in fields}

    stock = read()
    dfi = ds.index.regions.identify_files(ds.sphere(c, R).selector)
    assert len(dfi) > 1

    with ptype_regions(ds, {}):
        same = read()
    for f in fields:
        assert_array_equal(same[f], stock[f])

    # drop the stars from the first selected file that has some in the sphere
    victim = None
    for i in dfi:
        with ptype_regions(ds, {int(i): set(ptypes) - {"PartType4"}}):
            dropped = read()
        if (
            dropped["PartType4", "particle_mass"].size
            < stock["PartType4", "particle_mass"].size
        ):
            victim = int(i)
            break
    assert victim is not None
    for p in ptypes:
        if p != "PartType4":
            assert_array_equal(dropped[p, "particle_mass"], stock[p, "particle_mass"])
    assert_equal(
        dropped["all", "particle_mass"].size,
        stock["all", "particle_mass"].size
        - (
            stock["PartType4", "particle_mass"].size
            - dropped["PartType4", "particle_mass"].size
        ),
    )

    # pickle round trip of a container on an on-disk dataset
    sp = ds.sphere(c, R)
    pc = ParticleContainer(
        sp, sp.selector, [ds.index.data_files[0]], ptypes={"PartType0"}
    )
    pc2 = pickle.loads(pickle.dumps(pc))
    assert_equal(pc2.ptypes, {"PartType0"})
