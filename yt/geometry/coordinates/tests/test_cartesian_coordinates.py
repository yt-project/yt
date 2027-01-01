# Some tests for the Cartesian coordinates handler

from itertools import permutations

import numpy as np
from numpy.testing import assert_allclose, assert_equal

from yt.loaders import load_uniform_grid
from yt.testing import fake_amr_ds
from yt.visualization.plot_modifications import CuttingQuiverCallback

# Our canonical tests are that we can access all of our fields and we can
# compute our volume correctly.


def test_cartesian_coordinates():
    # We're going to load up a simple AMR grid and check its volume
    # calculations and path length calculations.
    ds = fake_amr_ds()
    axes = sorted(set(ds.coordinates.axis_name.values()))
    for i, axis in enumerate(axes):
        dd = ds.all_data()
        fi = ("index", axis)
        fd = ("index", f"d{axis}")
        fp = ("index", f"path_element_{axis}")
        ma = np.argmax(dd[fi])
        assert_equal(dd[fi][ma] + dd[fd][ma] / 2.0, ds.domain_right_edge[i])
        mi = np.argmin(dd[fi])
        assert_equal(dd[fi][mi] - dd[fd][mi] / 2.0, ds.domain_left_edge[i])
        assert_equal(dd[fd].min(), ds.index.get_smallest_dx())
        assert_equal(dd[fd].max(), (ds.domain_width / ds.domain_dimensions)[i])
        assert_equal(dd[fd], dd[fp])
    assert_equal(
        dd["index", "cell_volume"].sum(dtype="float64"), ds.domain_width.prod()
    )


def _pixelize_cutting_plane(axis_order):
    # the same data, plane and orientation for every axis order
    shape = np.array([12, 16, 20])
    bbox = np.array([[0.0, 1.0], [0.0, 1.5], [0.0, 2.0]])
    density = np.random.RandomState(0x4D3D3D3).random_sample(shape)
    order = ["xyz".index(ax) for ax in axis_order]
    ds = load_uniform_grid(
        {("gas", "density"): density.transpose(order)},
        shape[order],
        bbox=bbox[order],
        axis_order=axis_order,
    )
    normal = np.array([0.3, 0.5, 0.8])
    north = np.array([0.1, 1.0, -0.2])
    center = np.array([0.52, 0.73, 1.04])
    cut = ds.cutting(normal[order], center[order], north_vector=north[order])

    class plot:
        data = cut

    field = ("gas", "density")
    image = cut.to_frb((1.0, "code_length"), 64)[field]
    quiver = CuttingQuiverCallback(field, field, field_c=field)
    bounds = (-0.5, 0.5, -0.5, 0.5)
    return image, *quiver._get_quiver_data(plot, bounds, 64, 64)


def test_cutting_plane_axis_order():
    expected = _pixelize_cutting_plane(("x", "y", "z"))
    assert np.all(np.isfinite(expected[0]))
    for axis_order in permutations("xyz"):
        # odd permutations flip the handedness, which mirrors the image
        mirrored = "".join(axis_order) in ("xzy", "yxz", "zyx")
        for actual, desired in zip(
            _pixelize_cutting_plane(axis_order), expected, strict=True
        ):
            assert_allclose(actual, desired[:, ::-1] if mirrored else desired)
