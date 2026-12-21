import numpy as np
import pytest

from yt.funcs import just_one
from yt.units import YTArray, YTQuantity


@pytest.mark.parametrize("strict", [True, False])
@pytest.mark.parametrize(
    "obj, expected",
    [
        (3, 3),
        (np.float64(3.0), 3.0),
        (np.array(3), 3),
        (np.array([3]), 3),
        (np.array([[3]]), 3),
        ([3], 3),
        ("0.307", "0.307"),
        (b"0.307", b"0.307"),
        (np.bytes_(b"0.307"), b"0.307"),
        (YTArray([3.0], "cm"), YTQuantity(3.0, "cm")),
    ],
)
def test_just_one_single_value(obj, expected, strict):
    assert just_one(obj, strict=strict) == expected


@pytest.mark.parametrize(
    "obj", [[1, 2], np.array([1, 2]), np.array([[1], [2]]), YTArray([1, 2], "cm")]
)
def test_just_one_multiple_values(obj):
    assert just_one(obj) == np.ravel(obj)[0]
    with pytest.raises(ValueError, match="Expected exactly one item"):
        just_one(obj, strict=True)


@pytest.mark.parametrize("strict", [True, False])
@pytest.mark.parametrize("obj", [[], np.array([])])
def test_just_one_empty(obj, strict):
    with pytest.raises(ValueError):
        just_one(obj, strict=strict)
