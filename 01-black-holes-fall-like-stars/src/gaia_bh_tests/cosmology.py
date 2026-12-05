"""Look-back time in flat ΛCDM (Planck 2018) and its inverse."""

import numpy as np
from scipy.integrate import cumulative_trapezoid

H0, OM, OR = 67.66, 0.3097, 9.1e-5               # km/s/Mpc; matter; radiation
GYR = 977.792 / H0                               # 1/H0 in Gyr

_lz = np.linspace(0, np.log1p(1e5), 400_001)
_z = np.expm1(_lz)
_E = np.sqrt(OM * (1 + _z) ** 3 + OR * (1 + _z) ** 4 + (1 - OM - OR))
_tl = GYR * cumulative_trapezoid(1 / _E, _lz, initial=0.0)    # dt = dln(1+z) / H
T0 = float(_tl[-1])                                            # age of the Universe [Gyr]


def lookback(z):
    """Look-back time [Gyr] to redshift z."""
    return np.interp(z, _z, _tl, right=T0)


def z_of_age(age):
    """Redshift at look-back time ``age`` [Gyr]."""
    return np.interp(np.clip(age, 0, _tl[-1] - 1e-9), _tl, _z)


FIRST_STARS = float(lookback(20.0))              # no star (or stellar black hole) is older than z ~ 20


def z_at_lookback(t_gyr, H0=H0, Om=OM, w0=-1.0, wa=0.0, Or=OR):
    """Redshift at look-back time t_gyr for flat w0-wa dark energy (used to compare Planck ΛCDM with DESI DR2)."""
    lz = np.linspace(0, np.log1p(1e4), 200_001)
    z = np.expm1(lz)
    a = 1 / (1 + z)
    de = (1 - Om - Or) * a ** (-3 * (1 + w0 + wa)) * np.exp(-3 * wa * (1 - a))
    E = np.sqrt(Om * (1 + z) ** 3 + Or * (1 + z) ** 4 + de)
    tl = 977.792 / H0 * cumulative_trapezoid(1 / E, lz, initial=0.0)
    return float(np.interp(t_gyr, tl, z))
