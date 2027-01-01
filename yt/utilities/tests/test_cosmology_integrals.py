import numpy as np
from numpy.testing import assert_almost_equal

from yt.testing import assert_rel_equal, requires_module
from yt.utilities.cosmology import Cosmology, trapezoid_int


def test_trapezoid_int_includes_last_interval():
    """
    trapezoid_int must integrate over the full interval from a to b.

    The trapezoid rule is exact for constant and linear integrands even
    with uneven spacing, so dropping the last sample would miss the last
    bin by about 1/N.
    """

    ones = trapezoid_int(lambda z: np.ones_like(z, dtype="float64"), 0.0, 1.0)
    assert_almost_equal(ones, 1.0, 12)

    linear = trapezoid_int(lambda z: np.asarray(z, dtype="float64"), 0.0, 1.0)
    assert_almost_equal(linear, 0.5, 12)


@requires_module("scipy")
def test_cosmology_integrals_match_quadrature():
    """
    Default-bin cosmology distances and lookback times should agree with
    an accurate quadrature to well below 1e-6 relative error.
    """

    from scipy.integrate import quad

    co = Cosmology()
    exact_dc = (
        float(co.hubble_distance().to("Mpc").d)
        * quad(
            lambda z: float(np.asarray(co.inverse_expansion_factor(z))),
            0,
            1,
            epsrel=1e-13,
        )[0]
    )
    got_dc = float(co.comoving_radial_distance(0, 1).to("Mpc").d)
    assert_almost_equal(got_dc / exact_dc, 1.0, 6)

    lam = Cosmology(omega_matter=0.001, omega_lambda=0.999)
    exact_lt = quad(
        lambda z: float(np.asarray(lam.age_integrand(z))),
        0,
        7,
        epsrel=1e-13,
    )[0] / float(lam.hubble_constant.to("1/Gyr").d)
    got_lt = float(lam.lookback_time(0, 7).to("Gyr").d)
    assert_almost_equal(got_lt / exact_lt, 1.0, 6)


def test_lookback_time_matches_t_from_z():
    """
    lookback_time and the difference of t_from_z must give the same interval.
    """

    lam = Cosmology(omega_matter=0.001, omega_lambda=0.999)
    lt = lam.lookback_time(0, 7).to("Gyr")
    dt = (lam.t_from_z(0) - lam.t_from_z(7)).to("Gyr")
    assert_rel_equal(lt, dt, 6)
