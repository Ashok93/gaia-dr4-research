"""Milky Way geometry: ICRS -> Galactic rotation, space velocities, and the Galactic gravitational acceleration.

Potential: MWPotential2014-like (Bovy 2015): Hernquist bulge + Miyamoto-Nagai disc + NFW halo (r_s = 16 kpc) with the
halo normalised to V_c(R0) = 229 km/s (Eilers et al. 2019) at R0 = 8.178 kpc (GRAVITY Collaboration 2019);
Sun 20.8 pc above the plane (Bennett & Bovy 2019); solar motion (11.1, 12.24, 7.25) km/s (Schoenrich et al. 2010).
"""

import numpy as np

K = 4.740470446                                        # km/s per (mas/yr / mas)
T = np.array([[-0.0548755604, -0.8734370902, -0.4838350155],     # ICRS -> Galactic
              [0.4941094279, -0.4448296300, 0.7469822445],
              [-0.8676661490, -0.1980763734, 0.4559837762]])
SUN = np.array([11.1, 12.24, 7.25])                    # (U, V, W)_sun w.r.t. the LSR [km/s]
R0, ZSUN, VC0 = 8.178, 0.0208, 229.0                   # kpc, kpc, km/s
G_KPC = 4.30091e-6                                     # kpc (km/s)^2 / Msun
KPC = 3.0857e19                                        # m
ACC_SI = 1e6 / KPC                                     # (km/s)^2/kpc -> m/s^2


def sky_basis(ra, dec):
    """ICRS unit vectors (north, east, line of sight away from the observer) at (ra, dec) [deg]."""
    a, d = np.radians(ra), np.radians(dec)
    rhat = np.array([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)])
    east = np.array([-np.sin(a), np.cos(a), 0.0])
    north = np.array([-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)])
    return north, east, rhat


def uvw(ra, dec, plx, pmra, pmdec, rv):
    """Galactic (U, V, W) velocity w.r.t. the LSR [km/s] from astrometry [deg, mas, mas/yr] and radial velocity [km/s]."""
    north, east, rhat = sky_basis(ra, dec)
    v = rv * rhat + K * pmra / plx * east + K * pmdec / plx * north
    return T @ v + SUN


def _bulge(s, M=0.5e10, a=0.6):
    r = np.linalg.norm(s)
    return -G_KPC * M * s / (r * (r + a) ** 2)


def _disc(s, M=6.8e10, a=3.0, b=0.28):
    R2, z = s[0] ** 2 + s[1] ** 2, s[2]
    zb = np.sqrt(z**2 + b**2)
    D3 = (R2 + (a + zb) ** 2) ** 1.5
    return -G_KPC * M * np.array([s[0] / D3, s[1] / D3, z * (a + zb) / (zb * D3)])


def _nfw_norm(rs=16.0):
    s0 = np.array([R0, 0.0, 0.0])
    vb2 = -(_bulge(s0)[0] + _disc(s0)[0]) * R0
    x = R0 / rs
    m_needed = (VC0**2 - vb2) * R0 / G_KPC
    return m_needed / (4 * np.pi * rs**3 * (np.log1p(x) - x / (1 + x))), rs


RHOS, RS = _nfw_norm()


def g_gal(s):
    """Galactic acceleration [(km/s)^2/kpc] at Galactocentric position s [kpc] (axes parallel to Galactic l=0, l=90, NGP)."""
    r = np.linalg.norm(s)
    x = r / RS
    m_halo = 4 * np.pi * RHOS * RS**3 * (np.log1p(x) - x / (1 + x))
    return _bulge(s) + _disc(s) - G_KPC * m_halo * s / r**3


def galactocentric(ra, dec, d_kpc):
    """Galactocentric position [kpc] of a source at distance d_kpc."""
    return d_kpc * (T @ sky_basis(ra, dec)[2]) - np.array([R0, 0.0, -ZSUN])
