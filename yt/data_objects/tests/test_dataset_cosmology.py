import numpy as np
from numpy.testing import assert_allclose, assert_equal

from yt.frontends.stream.data_structures import StreamDataset
from yt.loaders import load_uniform_grid
from yt.utilities.cosmology import Cosmology


def _make_cosmological_ds(
    *,
    current_redshift=0.5,
    hubble_constant=0.7,
    omega_matter=0.3,
    omega_lambda=0.7,
    unit_system="cgs",
    dataset_cls=StreamDataset,
):
    base = load_uniform_grid(
        {"density": np.ones((4, 4, 4))},
        (4, 4, 4),
        length_unit=(10.0, "Mpc"),
        mass_unit=(1e12, "Msun"),
        time_unit=(1.0, "Gyr"),
    )
    sh = base.stream_handler
    sh.cosmology_simulation = 1
    sh.current_redshift = current_redshift
    sh.hubble_constant = hubble_constant
    sh.omega_matter = omega_matter
    sh.omega_lambda = omega_lambda
    return dataset_cls(sh, unit_system=unit_system)


def test_critical_density_unit_conversions():
    for unit_system in ("cgs", "mks", "galactic", "code"):
        ds = _make_cosmological_ds(current_redshift=0.5, unit_system=unit_system)

        assert ds.critical_density.units.registry is ds.unit_registry

        proper = ds.critical_density.to("Msun/kpc**3")
        comoving = ds.critical_density.to("Msun/kpccm**3")
        assert_allclose(
            proper.value / comoving.value,
            (1.0 + ds.current_redshift) ** 3,
            rtol=1e-12,
        )
        assert_allclose(
            ds.critical_density.to("Msun/(kpc*a)**3").value,
            comoving.value,
            rtol=1e-12,
        )

        code_density = ds.critical_density.to("code_density")
        assert_allclose(
            code_density.to("g/cm**3").value,
            ds.critical_density.to("g/cm**3").value,
            rtol=1e-12,
        )

        co = Cosmology(
            hubble_constant=ds.hubble_constant,
            omega_matter=ds.omega_matter,
            omega_lambda=ds.omega_lambda,
        )
        assert_equal(
            ds.cosmology.comoving_radial_distance(1, 5).to("Mpccm").value,
            co.comoving_radial_distance(1, 5).to("Mpccm").value,
        )


class _NoTimeStreamDataset(StreamDataset):
    def _parse_parameter_file(self):
        super()._parse_parameter_file()
        del self.current_time


def test_cosmological_current_time_unit_registry():
    ds = _make_cosmological_ds(
        current_redshift=0.5,
        dataset_cls=_NoTimeStreamDataset,
    )

    assert ds.current_time.units.registry is ds.unit_registry
    code_time = ds.current_time.to("code_time")
    assert_allclose(
        code_time.to("s").value,
        ds.current_time.to("s").value,
        rtol=1e-12,
    )
