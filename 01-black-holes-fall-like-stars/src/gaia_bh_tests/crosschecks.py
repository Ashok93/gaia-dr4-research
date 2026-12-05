"""Independent cross-checks of the coupling test.

1. Kinematic ages (no stellar models): thin-disc age-velocity relation of Aumer & Binney (2009),
   sigma_i(t) = sigma_i,10 ((t + 0.11)/10.11)^beta_i, sigma_10 = (41.90, 28.82, 23.83) km/s, beta = (0.307, 0.430, 0.445),
   asymmetric drift <V> = -sigma_R^2/80 km/s; halo stars (|v_LSR| >= 180 km/s) get a broad halo age 11.5 [10.0, 13.0] Gyr.
2. Assumption-free birth-mass test: undoing growth (1+z)^k must not make old black holes lighter at birth than young
   ones; one-sided Mann-Whitney test, Monte Carlo over the age and mass distributions.
"""

import numpy as np
from scipy.stats import mannwhitneyu

from .ages import Split
from .cosmology import FIRST_STARS, z_of_age
from .coupling import P_above, masses
from .data import bh_rows
from .galaxy import uvw

S10, BETA, T1 = np.array([41.90, 28.82, 23.83]), np.array([0.307, 0.430, 0.445]), 0.11
HALO_V, HALO_AGE = 180.0, (11.5, 10.0, 13.0)


class AVRAge:
    """Age distribution from the age-velocity-relation likelihood of a (U, V, W) velocity, flat age prior."""

    def __init__(self, v, ages=np.linspace(0.1, FIRST_STARS, 4001)):
        sg = S10 * ((ages[:, None] + T1) / (10 + T1)) ** BETA
        mean = np.zeros_like(sg)
        mean[:, 1] = -sg[:, 0] ** 2 / 80.0
        logp = np.sum(-0.5 * ((v - mean) / sg) ** 2 - np.log(sg), axis=1)
        p = np.exp(logp - logp.max())
        self.t, self.c = ages, np.cumsum(p) / p.sum()

    def cdf(self, t):
        return np.interp(t, self.t, self.c, left=0.0, right=1.0)

    def q(self, p):
        return np.interp(p, self.c, self.t)


def kinematic_systems():
    out = {}
    for r in bh_rows():
        if not r["center_of_mass_velocity"]:
            continue
        f = {k: float(r[k]) for k in ("ra", "dec", "parallax", "pmra", "pmdec", "center_of_mass_velocity",
                                      "m2", "m2_lower", "m2_upper")}
        v = uvw(f["ra"], f["dec"], f["parallax"], f["pmra"], f["pmdec"], f["center_of_mass_velocity"])
        halo = np.linalg.norm(v) >= HALO_V
        out[r["gaia_black_hole_name"]] = dict(m=masses(f["m2"], f["m2_lower"], f["m2_upper"]),
                                              age=Split(*HALO_AGE) if halo else AVRAge(v),
                                              speed=float(np.linalg.norm(v)), halo=bool(halo))
    return out


def kinematic_test():
    """P(all kinematic systems born above M_min | k=3) for the three formation floors."""
    K = kinematic_systems()
    return K, {m: float(np.prod([P_above(s, 3.0, m)[0] for s in K.values()])) for m in (1.4, 2.2, 3.0)}


def birth_mass_test(best, seed=11, ndraw=4000, young_max=3.5, old_min=5.0):
    """Median birth masses (young, old) and Mann-Whitney p (old lighter) for k = 0, 1, 3."""
    rng = np.random.default_rng(seed)
    med = {k: float(v["age"].q(0.5)) for k, v in best.items()}
    young = [k for k in best if med[k] < young_max]
    old = [k for k in best if med[k] > old_min]
    g = np.linspace(0.02, 13.6, 4001)

    def draws(s):
        c = s["age"].cdf(g)
        return rng.choice(s["m"], ndraw), z_of_age(np.interp(rng.uniform(c[0], c[-1], ndraw), c, g))

    D = {k: draws(best[k]) for k in young + old}
    My, Zy = np.array([D[k][0] for k in young]), np.array([D[k][1] for k in young])
    Mo, Zo = np.array([D[k][0] for k in old]), np.array([D[k][1] for k in old])
    res = {}
    for kk in (0.0, 1.0, 3.0):
        fy, fo = My * (1 + Zy) ** -kk, Mo * (1 + Zo) ** -kk
        p = float(np.median(mannwhitneyu(fo, fy, alternative="less", axis=0).pvalue))
        res[kk] = (float(np.median(fy)), float(np.median(fo)), p)
    return res, (len(young), len(old))
