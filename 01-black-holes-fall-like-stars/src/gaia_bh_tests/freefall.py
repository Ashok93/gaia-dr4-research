"""Do black holes fall like stars?  Universality-of-free-fall test with the Gaia DR4 black-hole binaries.

If the black hole and its companion accelerate as (1+eta_BH) g and (1+eta_*) g in the Galactic field g, the binary
feels a uniform relative force f = Delta g, Delta = eta_BH - eta_* (zero in general relativity).
Orbit-averaged Gauss equations for the Laplace-Runge-Lenz vector give  <de/dt> = (3 sqrt(1-e^2) / (2 n a)) f_perp x z_hat.
As f_perp turns relative to the orbital plane at omega_eff = max(Omega_gal, omega_GR), a forced eccentricity
e_F = kappa |Delta| builds up along +-f_perp, with  kappa = (3/2) sqrt(1-e^2) (g_perp a^2 / G M) (n / omega_eff).
Likelihood: e_obs = e_natal + s kappa Delta g_perp_hat (s = +-1), natal vector isotropic in the orbital plane with
magnitude pdf f(e); line-of-sight reflection averaged where no radial velocity entered the orbit solution.
"""

import numpy as np

from .data import bh_rows
from .galaxy import ACC_SI, KPC, T, VC0, g_gal, galactocentric, sky_basis

G_SI, C_SI, MSUN, AU, DAY = 6.674e-11, 2.998e8, 1.989e30, 1.496e11, 86400.0
DELTAS = np.linspace(0, 1, 2001)


def orbit_vectors(i, Om, om, north, east, rhat, flip=False):
    """Periastron (P) and in-plane quadrature (Q) unit vectors in ICRS from Campbell elements [deg]
    via the Thiele-Innes constants (A, B, C) and (F, G, H); flip mirrors the line-of-sight component."""
    i, Om, om = np.radians([i, Om, om])
    A = np.cos(om) * np.cos(Om) - np.sin(om) * np.sin(Om) * np.cos(i)
    B = np.cos(om) * np.sin(Om) + np.sin(om) * np.cos(Om) * np.cos(i)
    C = np.sin(om) * np.sin(i)
    F = -np.sin(om) * np.cos(Om) - np.cos(om) * np.sin(Om) * np.cos(i)
    G = -np.sin(om) * np.sin(Om) + np.cos(om) * np.cos(Om) * np.cos(i)
    H = np.cos(om) * np.sin(i)
    sgn = -1.0 if flip else 1.0
    P = A * north + B * east + sgn * C * rhat
    Q = F * north + G * east + sgn * H * rhat
    return P / np.linalg.norm(P), Q / np.linalg.norm(Q)


def system(r, turn_scale=1.0):
    """Geometry and amplification for one DR4 binary. turn_scale rescales the Galactic turning rate (robustness)."""
    f = {k: float(r[k]) for k in ("ra", "dec", "parallax", "eccentricity", "inclination", "pos_ascending_node",
                                  "arg_periastron", "period", "m1", "m2")}
    north, east, rhat = sky_basis(f["ra"], f["dec"])
    s = galactocentric(f["ra"], f["dec"], 1.0 / f["parallax"])
    g_icrs = T.T @ g_gal(s) * ACC_SI
    Mtot = (f["m1"] + f["m2"]) * MSUN
    n = 2 * np.pi / (f["period"] * DAY)
    a = (G_SI * Mtot / n**2) ** (1 / 3)
    e = f["eccentricity"]
    om_gr = 3 * (G_SI * Mtot) ** 1.5 / (C_SI**2 * a**2.5 * (1 - e**2))
    om_gal = turn_scale * VC0 * 1e3 / (np.hypot(s[0], s[1]) * KPC)
    resolved = r["rv_used"] not in ("", "0")
    cos_psi, kappa = [], []
    for flip in ((False,) if resolved else (False, True)):
        Pv, Qv = orbit_vectors(f["inclination"], f["pos_ascending_node"], f["arg_periastron"], north, east, rhat, flip)
        g_perp = (g_icrs @ Pv) * Pv + (g_icrs @ Qv) * Qv
        gp = np.linalg.norm(g_perp)
        cos_psi.append(float(g_perp @ Pv / gp))
        kappa.append(1.5 * np.sqrt(1 - e**2) * gp * a**2 / (G_SI * Mtot) * n / max(om_gal, om_gr))
    return dict(name=r["gaia_black_hole_name"], e=e, cos_psi=np.array(cos_psi), kappa=np.array(kappa),
                a_au=a / AU, P=f["period"], resolved=resolved, om_ratio=om_gr / om_gal)


def all_systems(marginalise_all=False, turn_scale=1.0):
    return [system({**r, "rv_used": "0"} if marginalise_all else r, turn_scale) for r in bh_rows()]


def make_pdf(kind, e_obs=None):
    """Natal eccentricity-magnitude pdf: 'uniform', 'thermal' (2e) or 'empirical' (KDE of the sample)."""
    if kind == "uniform":
        return lambda x: np.where(x < 1, 1.0, 0.0)
    if kind == "thermal":
        return lambda x: np.where(x < 1, 2 * x, 0.0)
    grid = np.linspace(0, 1, 1001)
    k = np.exp(-0.5 * ((grid[:, None] - e_obs[None, :]) / 0.1) ** 2).sum(1)
    k /= np.trapezoid(k, grid)
    return lambda x: np.interp(x, grid, k, right=0.0)


def loglike(systems, pdf, deltas=DELTAS):
    """log L(|Delta|): mixture over the sign s = +-1 and over unresolved line-of-sight reflections."""
    out = np.zeros_like(deltas)
    for S in systems:
        Li = np.zeros_like(deltas)
        for cp, k in zip(S["cos_psi"], S["kappa"]):
            c = k * deltas
            for s in (1.0, -1.0):
                x = np.sqrt(np.maximum(S["e"] ** 2 + c**2 - 2 * s * c * S["e"] * cp, 1e-12))
                Li += pdf(x) / (2 * np.pi * x)
        out += np.log(np.maximum(Li / (2 * len(S["cos_psi"])), 1e-300))
    return out


def summarize(ll, deltas=DELTAS):
    """(best |Delta|, 95% upper limit, likelihood-ratio statistic vs Delta = 0); flat prior on [0, 1]."""
    post = np.exp(ll - ll.max())
    cdf = np.cumsum(post) / post.sum()
    return float(deltas[np.argmax(ll)]), float(deltas[np.searchsorted(cdf, 0.95)]), float(2 * (ll.max() - ll[0]))


def mock(systems, delta, rng):
    """Mock catalogue with the real kappa: uniform natal eccentricity plus the forced term along g_perp."""
    out = []
    for S in systems:
        k = S["kappa"][0]
        while True:
            eN, ph = rng.uniform(), rng.uniform(0, 2 * np.pi)
            v = eN * np.array([np.cos(ph), np.sin(ph)]) + rng.choice([-1, 1]) * k * delta * np.array([1.0, 0.0])
            if np.linalg.norm(v) < 1:
                break
        e = np.linalg.norm(v)
        out.append(dict(e=e, cos_psi=np.array([v[0] / e]), kappa=np.array([k])))
    return out


def run(n_null=400, n_inj=200, seed=5):
    """Full analysis: limits for three natal pdfs, reflection-marginalised limit, scrambled null, injections."""
    S = all_systems()
    e_obs = np.array([s["e"] for s in S])
    res = {kind: (ll := loglike(S, make_pdf(kind, e_obs)), *summarize(ll)) for kind in ("uniform", "empirical", "thermal")}
    res["marg_uniform"] = summarize(loglike(all_systems(marginalise_all=True), make_pdf("uniform")))
    rng = np.random.default_rng(seed)
    pdf = make_pdf("uniform")
    ts = [summarize(loglike([dict(e=s["e"], cos_psi=np.cos(rng.uniform(0, 2 * np.pi, len(s["cos_psi"]))),
                                  kappa=s["kappa"]) for s in S], pdf))[2] for _ in range(n_null)]
    res["null_p"] = float(np.mean(np.array(ts) >= res["uniform"][3]))
    res["inj"] = {}
    for dtrue in (0.0, 0.05, 0.1, 0.2):
        r = np.array([summarize(loglike(mock(S, dtrue, rng), pdf)) for _ in range(n_inj)])
        res["inj"][dtrue] = (float(np.median(r[:, 0])), float(np.median(r[:, 1])), float(np.mean(r[:, 1] >= dtrue)))
    res["turn_rate"] = {sc: summarize(loglike(all_systems(turn_scale=sc), pdf))[1] for sc in (0.5, 2.0)}
    return S, res
