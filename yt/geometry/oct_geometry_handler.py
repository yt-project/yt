import numpy as np

from yt._typing import FieldDescT
from yt.fields.field_detector import FieldDetector
from yt.geometry.geometry_handler import Index
from yt.utilities.logger import ytLogger as mylog


class OctreeIndex(Index):
    """The Index subclass for oct AMR datasets"""

    def _setup_geometry(self):
        mylog.debug("Initializing Octree Geometry Handler.")
        self._initialize_oct_handler()

    def get_smallest_dx(self):
        """
        Returns (in code units) the smallest cell size in the simulation.
        """
        return (
            self.dataset.domain_width
            / (self.dataset.domain_dimensions * 2 ** (self.max_level))
        ).min()

    def convert(self, unit):
        return self.dataset.conversion_factors[unit]

    def _sample_at_points(
        self, coords: np.ndarray, objs: list, fields: list[FieldDescT]
    ) -> tuple[list[np.ndarray], list]:
        """Sample `fields` at `coords` (code_length) using `objs`.

        `objs` are subsets exposing `oct_handler`, `domain_id`, `base_selector`
        and `get_data`. Points not found in any obj (or whose oct is not
        selected) are NaN. Only subsets that own at least one point are read.
        """
        Npoints = len(coords)
        out = [np.full(Npoints, np.nan) for _ in fields]
        units = [None] * len(fields)
        remaining = np.arange(Npoints)  # points not yet located

        # We iterate over chunks, starting with the largest number of octs
        # where the number of hits is the most likely and most costly
        objs = sorted(objs, key=lambda obj: obj.oct_handler.nocts, reverse=True)

        for subset in objs:
            if remaining.size == 0:
                break
            doms, octs, ijk, _ = subset.oct_handler.locate_cells(
                np.ascontiguousarray(coords[remaining])
            )
            hit = doms == subset.domain_id
            if not hit.any():
                continue
            idx = remaining[hit]
            remaining = remaining[~hit]

            ioct = subset.oct_handler.domain_ind(
                subset.base_selector, subset.domain_id
            )[octs[hit]]
            ci, cj, ck = ijk[hit].T
            ok = ioct >= 0
            idx, ioct, ci, cj, ck = idx[ok], ioct[ok], ci[ok], cj[ok], ck[ok]

            subset.get_data(fields)
            for j, fld in enumerate(fields):
                data = subset[fld]
                units[j] = data.units
                out[j][idx] = data.d[ck, cj, ci, ioct]
        return out, units

    def _add_mesh_sampling_particle_field(self, deposit_field, ftype, ptype):
        units = self.ds.field_info[ftype, deposit_field].units
        take_log = self.ds.field_info[ftype, deposit_field].take_log
        field_name = f"cell_{ftype}_{deposit_field}"

        def _mesh_sampling_particle_field(data):
            pos = data[ptype, "particle_position"]
            if isinstance(data, FieldDetector):
                return np.zeros(pos.shape[0])
            coords = np.ascontiguousarray(pos.to("code_length").d, dtype="float64")
            objs = data._current_chunk.objs
            for subset in objs:
                subset.field_parameters = data.field_parameters
            (ret,), (u,) = self._sample_at_points(
                coords, objs, [(ftype, deposit_field)]
            )
            return data.ds.arr(ret, units=u if u is not None else units)

        self.ds.add_field(
            (ptype, field_name),
            function=_mesh_sampling_particle_field,
            sampling_type="particle",
            units=units,
            take_log=take_log,
        )

    def _icoords_to_fcoords(
        self,
        icoords: np.ndarray,
        ires: np.ndarray,
        axes: tuple[int, ...] | None = None,
    ) -> tuple[np.ndarray, np.ndarray]:
        """
        Accepts icoords and ires and returns appropriate fcoords and fwidth.
        Mostly useful for cases where we have irregularly spaced or structured
        grids.
        """
        dds = self.ds.domain_width[axes,] / (
            self.ds.domain_dimensions[axes,] * self.ds.refine_by ** ires[:, None]
        )
        pos = (0.5 + icoords) * dds + self.ds.domain_left_edge[axes,]
        return pos, dds

    def _find_field_values_at_points(self, fields, coords):
        coords = np.ascontiguousarray(
            np.atleast_2d(np.asarray(coords, dtype="float64"))
        )  # code units

        dobj = self.ds.all_data()
        self._identify_base_chunk(dobj)
        out, units = self._sample_at_points(coords, dobj._chunk_info, fields)

        out = [
            self.ds.arr(o, u) if u is not None else self.ds.arr(o, "dimensionless")
            for o, u in zip(out, units, strict=True)
        ]
        return out[0] if len(fields) == 1 else out
