import warnings

import numpy as np
import pytest

from yt.utilities.sdf import SDFRead, _get_type


def _write_header(path, lines):
    path.write_text("# SDF 1.0\n" + "".join(lines) + "#\x0c\n# SDF-EOH\n")
    return str(path)


def test_header_parameters(tmp_path):
    fn = _write_header(
        tmp_path / "params.sdf",
        [
            "parameter byteorder = LITTLE;\n",
            "double a = 0.5;\n",
            "float h = 0.6774;\n",
            "int64_t npart = 1073741824;\n",
            "uint64_t big = 18446744073709551615;\n",
            "int32_t neg = -7;\n",
            "float64 r = 2.5;\n",
        ],
    )
    p = SDFRead(fn).parameters
    assert p["byteorder"] == "LITTLE"
    assert p["a"] == 0.5 and type(p["a"]) is np.float64
    assert p["h"] == np.float32(0.6774) and type(p["h"]) is np.float32
    assert p["npart"] == 1073741824 and type(p["npart"]) is np.int64
    assert p["big"] == np.iinfo(np.uint64).max and type(p["big"]) is np.uint64
    assert p["neg"] == -7 and type(p["neg"]) is np.int32
    assert p["r"] == 2.5 and type(p["r"]) is np.float64


def test_header_values_are_not_evaluated(tmp_path):
    marker = tmp_path / "marker"
    fn = _write_header(
        tmp_path / "bad.sdf",
        [f"double x = __import__('pathlib').Path({str(marker)!r}).touch();\n"],
    )
    with pytest.raises(ValueError):
        SDFRead(fn)
    assert not marker.exists()


def test_header_type_is_not_evaluated(tmp_path):
    # "save" names a numpy function, not a scalar type
    fn = _write_header(tmp_path / "badtype.sdf", ["save x = 1;\n"])
    assert "x" not in SDFRead(fn).parameters


def test_char_parameter_does_not_warn(tmp_path):
    fn = _write_header(tmp_path / "char.sdf", ['char name[] = "ds14";\n'])
    with warnings.catch_warnings():
        warnings.simplefilter("error", FutureWarning)
        SDFRead(fn)


def test_get_type():
    assert _get_type("double") == np.dtype("float64")
    assert _get_type("float", 3) == np.dtype(("float32", 3))
    # names that are not C types fall back to numpy
    assert _get_type("float64") == np.dtype("float64")
    assert _get_type("int8") == np.dtype("int8")
