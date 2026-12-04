from importlib.util import find_spec

import pytest

import yt
from yt.geometry.coordinates.coordinate_handler import (
    _AXIS_NAMES,
    _validate_axis_order,
)
from yt.geometry.geometry_enum import Geometry
from yt.testing import fake_amr_ds


@pytest.mark.parametrize(
    "geometry",
    [
        "cartesian",
        "polar",
        "cylindrical",
        "spherical",
        "geographic",
        "internal_geographic",
        "spectral_cube",
    ],
)
def test_testable_geometries(geometry):
    # check that initializing a simple fake dataset works in any geometry
    ds = fake_amr_ds(fields=[("gas", "density")], units=["g/cm**3"], geometry=geometry)
    # make sure basic plotting works
    for axis in range(3):
        if "geographic" in geometry and axis == 2 and find_spec("cartopy") is None:
            pytest.skip(
                reason=(
                    "cannot test this case with vanilla yt (requires cartopy) "
                    "see https://github.com/yt-project/yt/issues/4182"
                )
            )
        yt.SlicePlot(ds, axis, ("gas", "density"), buff_size=(8, 8))


@pytest.mark.parametrize("geometry", list(Geometry))
def test_validate_axis_order(geometry):
    """Checks the axis name rules for each geometry without loading a dataset.

    A reordering of the geometry's axis must be accepted, while a repeated
    or invalid axis name raises a ValueError.
    """
    axes = _AXIS_NAMES[geometry]
    _validate_axis_order(geometry, axes[::-1])  # reversed order is valid

    unknown_axis = "test"
    for invalid in [(axes[0], axes[0], axes[1]), (unknown_axis, axes[1], axes[2])]:
        with pytest.raises(ValueError, match="Invalid axis_order"):
            _validate_axis_order(geometry, invalid)
