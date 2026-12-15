"""The particle index for Gadget binary snapshots must be built from each data
file's own particles.

Both files below hold more particles of some type than one data file does, so
each is split into several data files.  The coordinates used to build the
index must equal the coordinates a data read returns for the same data file.
"""

import os

import numpy as np
import pytest

import yt
from yt.config import ytcfg

BE_Gadget = "BigEndianGadgetBinary/BigEndianGadgetBinary"
LE_SnapFormat2 = "Gadget3-snap-format2/Gadget3-snap-format2"


class _Container:
    def __init__(self, data_file):
        self.data_files = [data_file]


class _Chunk:
    def __init__(self, data_file):
        self.objs = [_Container(data_file)]


@pytest.mark.parametrize("fn", [BE_Gadget, LE_SnapFormat2])
def test_index_coordinates_match_data(fn, tmp_path):
    test_dir = ytcfg.get("yt", "test_data_dir")
    if not (os.path.exists(fn) or os.path.exists(os.path.join(test_dir, fn))):
        pytest.skip(f"Missing required file {fn}")
    ds = yt.load(fn, index_filename=str(tmp_path / "index.ewah"))
    io = ds.index.io
    assert len(ds.index.data_files) > 1

    for data_file in ds.index.data_files:
        indexed = dict(io._yield_coordinates(data_file))
        ptf = {pt: [] for pt, n in data_file.total_particles.items() if n}
        read = {
            pt: np.stack(xyz, axis=1)
            for pt, xyz, _ in io._read_particle_coords([_Chunk(data_file)], ptf)
        }
        assert indexed.keys() == read.keys()
        for ptype in indexed:
            np.testing.assert_array_equal(
                indexed[ptype].astype("float64"),
                read[ptype].astype("float64"),
                err_msg=f"{fn} data file {data_file.file_id} {ptype}",
            )
