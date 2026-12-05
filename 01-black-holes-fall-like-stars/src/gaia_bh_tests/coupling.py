"""Do black holes grow with the Universe?  Test of cosmological coupling, M_BH ∝ a^k, with companion ages.

A black hole is as old as its companion (its progenitor lived only a few Myr). Growth implies a birth mass
M_form = M_now (1 + z_form)^-k. Stellar collapse cannot form a black hole below M_min (1.4 Msun Chandrasekhar,
2.2 Msun TOV, 3.0 Msun). Per system P_i(k) = Prob[M_form >= M_min] = E_M[F_age(t_lb(z_crit))],
z_crit = (M_now / M_min)^(1/k) - 1;  population likelihood L(k) = prod_i P_i(k).
Following Andrae & El-Badry (2023, A&A 673, L10; "AE23"), whose results we reproduce as a validation gate.
"""

import numpy as np
from scipy.stats import norm

from .ages import Quant, Split
from .cosmology import T0, lookback
from .data import ap_xp, bh_rows

NM = 2_000                                       # stratified mass quantiles per system (deterministic quadrature)
_XQ = norm.ppf((np.arange(NM) + 0.5) / NM)
SIG = norm.cdf([-3, -2, -1, 0, 1, 2, 3])         # quantile levels quoted by AE23
AE = {"Gaia-BH1": ((9.62, 0.18), [2.3, 3.8, 5.4, 7.1, 9.1, 11.4, 12.8]),      # AE23 PARSEC companion ages
      "Gaia-BH2": ((8.9, 0.30), [2.5, 3.5, 5.2, 7.9, 11.1, 12.8, 13.5])}
BH3_MASS = (32.70, 0.82)                          # Gaia Collaboration, Panuzzo et al. (2024)
BH3_AGE = (13.80, 0.75)                           # ED-2 cluster ~ M92 (Balbinot et al. 2024; Ying et al. 2023)
NO_AGE = {"Gaia-BH6", "Gaia-BH10", "Gaia-BH21"}   # hot-subdwarf / white-dwarf companions (no isochrone age)
KS = np.round(np.arange(0, 5.0001, 0.01), 3)      # coupling grid, flat prior on [0, 5]


def masses(med, lo, hi):
    """Stratified quantiles of the median-preserving split normal (16/50/84th percentiles)."""
    return np.clip(med + _XQ * np.where(_XQ < 0, med - lo, hi - med), 0.5, None)


def P_above(sys, ks, mmin):
    """Prob(M_form >= M_min | k) for an array of k."""
    ks = np.atleast_1d(np.asarray(ks, float))
    M = sys["m"][None, :]
    with np.errstate(divide="ignore", over="ignore", invalid="ignore"):
        zc = np.where(ks[:, None] > 0, (M / mmin) ** (1 / np.maximum(ks[:, None], 1e-12)) - 1, np.inf)
    zc = np.where(M < mmin, 0.0, zc)
    tc = np.where(np.isinf(zc), T0, lookback(np.where(np.isinf(zc), 0, zc)))
    return sys["age"].cdf(tc).mean(axis=1)


def systems(mode="best", bh3_age=BH3_AGE, include_bh15=None):
    """Black holes with masses and companion-age distributions.

    mode="best": AE23 ages for BH1/BH2, ED-2 age for BH3, DR4 FLAME otherwise; mode="dr4": DR4 FLAME for all.
    include_bh15: optional (median, 16th, 84th) age for Gaia BH15 (excluded by default: assumed companion mass,
    failed FLAME solution).
    """
    ap = ap_xp()
    out = {}
    for o in bh_rows():
        name, x = o["gaia_black_hole_name"], ap.get(o["source_id"], {})
        if name in NO_AGE:
            continue
        m = masses(float(o["m2"]), float(o["m2_lower"]), float(o["m2_upper"]))
        if name == "Gaia-BH15":
            if include_bh15 is None:
                continue
            age, src = Split(*include_bh15), f"halo prior {include_bh15[0]}"
        elif mode == "best" and name in AE:
            (mu, sd), qs = AE[name]
            m, age, src = masses(mu, mu - sd, mu + sd), Quant(SIG, qs), "AE23 PARSEC"
        elif mode == "best" and name == "Gaia-BH3":
            (mm, ms), (mu, sd) = BH3_MASS, bh3_age
            m, age, src = masses(mm, mm - ms, mm + ms), Split(mu, mu - sd, mu + sd), f"ED-2/M92 {mu}±{sd}"
        else:
            if not x.get("age_flame"):
                continue
            med, lo, hi = (float(x[k]) for k in ("age_flame", "age_flame_lower", "age_flame_upper"))
            if med < 0.05 or hi - lo < 0.01:
                continue
            age, src = Split(med, lo, hi), "DR4 FLAME"
        out[name] = dict(m=m, age=age, src=src)
    return out


def sigma(p):
    """One-sided Gaussian significance of a tail probability."""
    return float(norm.isf(max(p, 1e-300)))


def k_limits(S, mmin):
    """(P(all above M_min | k=3), significance, 95% upper limit on k, log L(k) on KS)."""
    logL = sum(np.log(np.maximum(P_above(s, KS, mmin), 1e-300)) for s in S.values())
    P3 = float(np.exp(logL[np.argmin(np.abs(KS - 3))]))
    post = np.exp(logL - logL.max())
    cdf = np.cumsum(post) / post.sum()
    return P3, sigma(P3), float(KS[np.searchsorted(cdf, 0.95)]), logL


def gate():
    """Reproduce AE23: P(M_form < 2.2 Msun | k=3) for BH1 and BH2 (published: 69.96 % and 76.92 %)."""
    out = {}
    for name, ref in (("Gaia-BH1", 69.96), ("Gaia-BH2", 76.92)):
        (mu, sd), qs = AE[name]
        s = dict(m=masses(mu, mu - sd, mu + sd), age=Quant(SIG, qs))
        out[name] = (100 * (1 - P_above(s, 3.0, 2.2)[0]), ref)
    return out


def variants():
    """All input variants reported in the paper (Table 2)."""
    best = systems("best")
    return {
        "Baseline (AE23 ages for BH1, BH2; ED-2/M92 for BH3; DR4 FLAME otherwise)": best,
        "Baseline without Gaia BH3": {k: v for k, v in best.items() if k != "Gaia-BH3"},
        "DR4 FLAME ages for every system": systems("dr4"),
        "New DR4 systems only (no BH1, BH2, BH3)": {k: v for k, v in best.items()
                                                    if k not in ("Gaia-BH1", "Gaia-BH2", "Gaia-BH3")},
        "BH3 age 12.5 ± 1.0 Gyr (conservative)": systems("best", bh3_age=(12.5, 1.0)),
        "BH3 age 11.0 ± 1.5 Gyr (very conservative)": systems("best", bh3_age=(11.0, 1.5)),
    }


def age_threshold(m_now, mmin, k=3.0):
    """Companion age [Gyr] above which a black hole of present mass m_now would have formed below mmin if M ∝ a^k."""
    return float(lookback((m_now / mmin) ** (1 / k) - 1))
