import numpy as np
import pytest
from numpy.testing import assert_allclose

from yt.testing import fake_random_ds
from yt.utilities.math_utils import (
    compute_parallel_velocity,
    compute_radial_velocity,
    compute_rotational_velocity,
)


@pytest.mark.parametrize(
    "length_unit, velocity_unit", [("kpc", "km/s"), ("code_length", "code_velocity")]
)
@pytest.mark.parametrize(
    "component, expected",
    [
        (compute_rotational_velocity, [2.0, 4.0]),
        (compute_radial_velocity, [3.0, 5.0]),
        (compute_parallel_velocity, [-4.0, 6.0]),
    ],
)
def test_velocity_components_preserve_velocity_units(
    component, expected, length_unit, velocity_unit
):
    ds = fake_random_ds(2)
    com = ds.arr([0.0, 0.0, 0.0], length_unit)
    angular_momentum = ds.arr([1.0, 0.0, 0.0], "g*cm**2/s")
    positions = ds.arr([[0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], length_unit)
    velocities = ds.arr([[-4.0, -3.0, 2.0], [6.0, -4.0, 5.0]], velocity_unit)

    plain = component(com.d, angular_momentum.d, positions.d, velocities.d)
    assert type(plain) is np.ndarray
    assert_allclose(plain, expected)

    result = component(com, angular_momentum, positions, velocities)
    assert result.units == velocities.units
    assert_allclose(result.to_value(velocity_unit), plain)
