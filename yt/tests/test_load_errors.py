import re

import pytest

from yt.data_objects.static_output import Dataset
from yt.geometry.coordinates.coordinate_handler import (
    _AXIS_NAMES,
    _validate_axis_order,
)
from yt.geometry.grid_geometry_handler import GridIndex
from yt.loaders import (
    load,
    load_amr_grids,
    load_hexahedral_mesh,
    load_particles,
    load_simulation,
    load_uniform_grid,
    load_unstructured_mesh,
)
from yt.utilities.exceptions import (
    YTAmbiguousDataType,
    YTSimulationNotIdentified,
    YTUnidentifiedDataType,
)
from yt.utilities.object_registries import output_type_registry


@pytest.fixture
def tmp_data_dir(tmp_path):
    from yt.config import ytcfg

    pre_test_data_dir = ytcfg["yt", "test_data_dir"]
    ytcfg.set("yt", "test_data_dir", str(tmp_path))

    yield tmp_path

    ytcfg.set("yt", "test_data_dir", pre_test_data_dir)


@pytest.mark.usefixtures("tmp_data_dir")
def test_load_not_a_file(tmp_path):
    with pytest.raises(FileNotFoundError):
        load(tmp_path / "not_a_file")


@pytest.mark.parametrize("simtype", ["Enzo", "unregistered_simulation_type"])
@pytest.mark.usefixtures("tmp_data_dir")
def test_load_simulation_not_a_file(simtype, tmp_path):
    # it is preferable to report the most important problem in an error message
    # (missing data is worse than a typo insimulation_type)
    # so we make sure the error raised is not YTSimulationNotIdentified,
    # even with an absurd simulation type
    with pytest.raises(FileNotFoundError):
        load_simulation(tmp_path / "not_a_file", simtype)


@pytest.fixture()
def tmp_path_with_empty_file(tmp_path):
    empty_file_path = tmp_path / "empty_file"
    empty_file_path.touch()
    return tmp_path, empty_file_path


def test_load_unidentified_data_dir(tmp_path_with_empty_file):
    tmp_path, empty_file_path = tmp_path_with_empty_file
    with pytest.raises(YTUnidentifiedDataType):
        load(tmp_path)


def test_load_unidentified_data_file(tmp_path_with_empty_file):
    tmp_path, empty_file_path = tmp_path_with_empty_file
    with pytest.raises(YTUnidentifiedDataType):
        load(empty_file_path)


def test_load_simulation_unidentified_data_dir(tmp_path_with_empty_file):
    tmp_path, empty_file_path = tmp_path_with_empty_file
    with pytest.raises(YTSimulationNotIdentified):
        load_simulation(tmp_path, "unregistered_simulation_type")


def test_load_simulation_unidentified_data_file(tmp_path_with_empty_file):
    tmp_path, empty_file_path = tmp_path_with_empty_file
    with pytest.raises(YTSimulationNotIdentified):
        load_simulation(
            empty_file_path,
            "unregistered_simulation_type",
        )


@pytest.fixture()
def ambiguous_dataset_classes():
    # We deliberately setup a situation where two Dataset subclasses
    # that aren't parents are consisdered valid.
    # We implement the bare minimum for these classes to be actually
    # loadable in order to test hints.
    class MockHierarchy(GridIndex):
        pass

    class MockDataset(Dataset):
        _index_class = MockHierarchy

        def _parse_parameter_file(self, *args, **kwargs):
            self.current_time = -1.0
            self.cosmological_simulation = 0

        def _set_code_unit_attributes(self, *args, **kwargs):
            self.length_unit = self.quan(1, "m")
            self.mass_unit = self.quan(1, "kg")
            self.time_unit = self.quan(1, "s")

        @classmethod
        def _is_valid(cls, *args, **kwargs):
            return True

    class AlphaDataset(MockDataset):
        @classmethod
        def _is_valid(cls, *args, **kwargs):
            return True

    class BetaDataset(MockDataset):
        @classmethod
        def _is_valid(cls, *args, **kwargs):
            return True

    yield

    # teardown to avoid possible breakage in following tests
    output_type_registry.pop("MockDataset")
    output_type_registry.pop("AlphaDataset")
    output_type_registry.pop("BetaDataset")


@pytest.mark.usefixtures("ambiguous_dataset_classes")
def test_load_ambiguous_data(tmp_path):
    with pytest.raises(YTAmbiguousDataType):
        load(tmp_path)

    file = tmp_path / "fake_datafile0011.dump"
    file.touch()

    pattern = str(tmp_path / "fake_datafile00??.dump")

    # loading a DatasetSeries should not crash until an item is retrieved
    ts = load(pattern)
    with pytest.raises(YTAmbiguousDataType):
        ts[0]


@pytest.mark.parametrize(
    "hint, expected_type",
    [
        ("alpha", "AlphaDataset"),
        ("al", "AlphaDataset"),
        ("ph", "AlphaDataset"),
        ("beta", "BetaDataset"),
        ("BeTA", "BetaDataset"),
        ("b", "BetaDataset"),
        ("mock", "MockDataset"),
        ("MockDataset", "MockDataset"),
    ],
)
@pytest.mark.usefixtures("ambiguous_dataset_classes")
def test_load_ambiguous_data_with_hint(hint, expected_type, tmp_path):
    ds = load(tmp_path, hint=hint)
    assert type(ds).__name__ == expected_type

    file1 = tmp_path / "fake_datafile0011.dump"
    file2 = tmp_path / "fake_datafile0022.dump"
    file1.touch()
    file2.touch()

    pattern = str(tmp_path / "fake_datafile00??.dump")

    ts = load(pattern, hint=hint)
    ds = ts[0]
    assert type(ds).__name__ == expected_type

    ds = ts[1]
    assert type(ds).__name__ == expected_type


@pytest.fixture()
def catchall_dataset_class():
    # define a Dataset class matching any input,
    # just so that we don't have to require an actual
    # dataset for some tests
    class MockHierarchy(GridIndex):
        pass

    class MockDataset(Dataset):
        _index_class = MockHierarchy

        def _parse_parameter_file(self, *args, **kwargs):
            self.current_time = -1.0
            self.cosmological_simulation = 0

        def _set_code_unit_attributes(self, *args, **kwargs):
            self.length_unit = self.quan(1, "m")
            self.mass_unit = self.quan(1, "kg")
            self.time_unit = self.quan(1, "s")

        @classmethod
        def _is_valid(cls, *args, **kwargs):
            return True

    yield

    # teardown to avoid possible breakage in following tests
    output_type_registry.pop("MockDataset")


@pytest.mark.usefixtures("catchall_dataset_class")
def test_depr_load_keyword(tmp_path):
    with pytest.deprecated_call(
        match=r"Using the 'fn' argument as keyword \(on position 0\) is deprecated\.",
    ):
        load(fn=tmp_path)


@pytest.fixture()
def invalid_dataset_class_with_missing_requirements():
    # define a Dataset class matching any input,
    # just so that we don't have to require an actual
    # dataset for some tests
    class MockHierarchy(GridIndex):
        pass

    class MockDataset(Dataset):
        _load_requirements = ["mock_package_name"]
        _index_class = MockHierarchy

        def _parse_parameter_file(self, *args, **kwargs):
            self.current_time = -1.0
            self.cosmological_simulation = 0

        def _set_code_unit_attributes(self, *args, **kwargs):
            self.length_unit = self.quan(1, "m")
            self.mass_unit = self.quan(1, "kg")
            self.time_unit = self.quan(1, "s")

        @classmethod
        def _is_valid(cls, *args, **kwargs):
            return False

    yield

    # teardown to avoid possible breakage in following tests
    output_type_registry.pop("MockDataset")


@pytest.mark.usefixtures("invalid_dataset_class_with_missing_requirements")
def test_all_invalid_with_missing_requirements(tmp_path):
    with pytest.raises(
        YTUnidentifiedDataType,
        match=re.compile(
            re.escape(f"Could not determine input format from {tmp_path!r}\n")
            + "The following types could not be thorougly checked against your data because "
            "their requirements are missing. "
            "You may want to inspect this list and check your installation:\n"
            r".*"
            r"- MockDataset \(requires: mock_package_name\)"
            r".*"
            "\n\n"
            "Please make sure you are running a sufficiently recent version of yt.",
            re.DOTALL,
        ),
    ):
        load(tmp_path)


@pytest.fixture()
def valid_dataset_class_with_missing_requirements():
    # define a Dataset class matching any input,
    # just so that we don't have to require an actual
    # dataset for some tests
    class MockHierarchy(GridIndex):
        pass

    class MockDataset(Dataset):
        _load_requirements = ["mock_package_name"]
        _index_class = MockHierarchy

        def _parse_parameter_file(self, *args, **kwargs):
            self.current_time = -1.0
            self.cosmological_simulation = 0

        def _set_code_unit_attributes(self, *args, **kwargs):
            self.length_unit = self.quan(1, "m")
            self.mass_unit = self.quan(1, "kg")
            self.time_unit = self.quan(1, "s")

        @classmethod
        def _is_valid(cls, *args, **kwargs):
            return True

    yield

    # teardown to avoid possible breakage in following tests
    output_type_registry.pop("MockDataset")


@pytest.mark.usefixtures("valid_dataset_class_with_missing_requirements")
def test_single_valid_with_missing_requirements(tmp_path):
    with pytest.warns(
        UserWarning,
        match=(
            "This dataset appears to be of type MockDataset, "
            "but the following requirements are currently missing: mock_package_name\n"
            "Please verify your installation."
        ),
    ):
        load(tmp_path)


@pytest.mark.parametrize("geometry", _AXIS_NAMES)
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


@pytest.mark.parametrize(
    "loader, args",
    [
        (load_uniform_grid, (None, (8, 8, 8))),
        (load_amr_grids, (None, (8, 8, 8))),
        (load_particles, (None,)),
        (load_hexahedral_mesh, (None, None, None)),
        (load_unstructured_mesh, (None, None)),
    ],
)
def test_loaders_check_axis_order_first(loader, args):
    """Checks that loaders reject invalid axis names before processing any data."""
    with pytest.raises(ValueError, match="Invalid axis_order"):
        loader(*args, axis_order=("test", "z", "y"))


def test_load_unknown_geometry_with_axis_order():
    """Checks that an unknown geometry raises when validating axis names."""
    with pytest.raises(ValueError, match="Unknown geometry"):
        load_uniform_grid(None, (8, 8, 8), geometry="test", axis_order=("x", "y", "z"))
