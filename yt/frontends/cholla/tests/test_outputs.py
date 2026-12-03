from numpy.testing import assert_equal

import yt
from yt.frontends.cholla.api import ChollaDataset
from yt.testing import requires_file, requires_module
from yt.utilities.answer_testing.framework import (
    data_dir_load,
    data_dir_load_v2,
    requires_ds,
    small_patch_amr,
)

_fields = (
    ("gas", "temperature"),
    ("gas", "density"),
)

ChollaSimple = "ChollaSimple/0.h5"


@requires_module("h5py")
@requires_file(ChollaSimple)
def test_ChollaDataset():
    assert isinstance(data_dir_load(ChollaSimple), ChollaDataset)


@requires_module("h5py")
@requires_file(ChollaSimple)
def test_ChollaSimple_fields():
    expected_fields = [
        "Energy",
        "GasEnergy",
        "density",
        "momentum_x",
        "momentum_y",
        "momentum_z",
        "scalar0",
    ]

    ds = yt.load(ChollaSimple)
    assert_equal(str(ds), "0.h5")
    ad = ds.all_data()

    # Check all the expected fields exist and can be accessed
    for field in expected_fields:
        assert ("cholla", field) in ds.field_list

        # test that field access works
        ad["cholla", field]


@requires_module("h5py")
@requires_file(ChollaSimple)
def test_ChollaSimple_derived_fields():
    expected_derived_fields = [
        "density",
        "momentum_x",
        "momentum_y",
        "momentum_z",
        "metallicity",
    ]

    ds = yt.load(ChollaSimple)
    ad = ds.all_data()

    # Check all the expected fields exist and can be accessed
    for field in expected_derived_fields:
        assert ("gas", field) in ds.derived_field_list

        # test that field access works
        ad["gas", field]


_fields_chollasimple = (
    ("cholla", "GasEnergy"),
    ("gas", "temperature"),
    ("gas", "density"),
    ("gas", "metallicity"),
)


@requires_module("h5py")
@requires_ds(ChollaSimple)
def test_cholla_data():
    ds = data_dir_load_v2(ChollaSimple)  # use _v2 to avoid building the index

    # https://github.com/yt-project/yt/pull/5155 stopped calculating temperature when
    # there is no mu attribute. previous behavior calculated temperature using mu=1.0 .
    # because field eval is lazy, we can just set ds.mu = 1.0 here and get back the old
    # behavior: when ready we can remove this and bump the answers (presumably just
    # removing the temperature field from the answer group)
    ds.mu = 1.0
    ds.index

    assert_equal(str(ds), "0.h5")
    for test in small_patch_amr(
        ds, _fields_chollasimple, input_center="c", input_weight="ones"
    ):
        test_cholla_data.__name__ = test.description
        yield test
