import numpy as np
import pytest

from yt.utilities.sdf import SDFRead

RECORDS = np.array([(1.5, 7), (2.5, 8), (3.5, 9)], dtype=[("x", "<f8"), ("id", "<i8")])


def _write_sdf(path, count):
    header = (
        "# SDF 1.0\n"
        "parameter byteorder = LITTLE;\n"
        "struct {\n"
        "\tdouble x;\n"
        "\tint64_t id;\n"
        f"}}[{count}];\n"
        "#\x0c\n"
        "# SDF-EOH\n"
    )
    with open(path, "wb") as f:
        f.write(header.encode())
        RECORDS.tofile(f)
    return str(path)


@pytest.mark.parametrize("count", ["3", ""])
def test_struct_records(tmp_path, count):
    # an empty count means "compute it from the file size"
    sdf = SDFRead(_write_sdf(tmp_path / "data.sdf", count))
    assert sdf.structs[0].size == 3
    np.testing.assert_array_equal(sdf["x"][:], RECORDS["x"])
    np.testing.assert_array_equal(sdf["id"][:], RECORDS["id"])
