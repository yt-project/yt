import pytest

from yt.testing import fake_random_ds
from yt.utilities.answer_testing.level_sets_tests import ExtractConnectedSetsTest


# unyt converts the integer disk radius to code_length in place by setting .dtype
@pytest.mark.filterwarnings(
    "ignore:Setting the dtype on a NumPy array has been deprecated:DeprecationWarning"
)
def test_connected_sets():
    ds = fake_random_ds(16, nprocs=8, particles=16**3)
    data_source = ds.disk([0.5, 0.5, 0.5], [0.0, 0.0, 1.0], (8, "kpc"), (1, "kpc"))
    field = ("gas", "density")
    min_val, max_val = data_source[field].min() / 2, data_source[field].max() / 2
    data_source.extract_connected_sets(
        field, 5, min_val, max_val, log_space=True, cumulative=True
    )
    ExtractConnectedSetsTest(ds, data_source, field, 5, min_val, max_val)()
