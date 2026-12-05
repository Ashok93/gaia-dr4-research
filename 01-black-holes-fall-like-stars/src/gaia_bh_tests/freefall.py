"""Do black holes fall like stars?  Universality-of-free-fall test with the Gaia DR4 black-hole binaries.

If the black hole and its companion accelerate as (1+eta_BH) g and (1+eta_*) g in the Galactic field g, the binary
feels a uniform relative force f = Delta g, Delta = eta_BH - eta_* (zero in general relativity).
Orbit-averaged Gauss equations for the Laplace-Runge-Lenz vector give  <de/dt> = (3 sqrt(1-e^2) / (2 n a)) f_perp x z_hat.
As f_perp turns relative to the orbital plane at omega_eff = max(Omega_gal, omega_GR), a forced eccentricity
e_F = kappa |Delta| builds up along +-f_perp, with  kappa = (3/2) sqrt(1-e^2) (g_perp a^2 / G M) (n / omega_eff).
Likelihood: e_obs = e_natal + s kappa Delta g_perp_hat (s = +-1), natal vector isotropic in the orbital plane with
magnitude pdf f(e); line-of-sight reflection averaged where no radial velocity entered the orbit solution;
likelihood averaged over draws from the DR4 orbit, mass and parallax uncertainties.
"""

import numpy as np

from .data import bh_rows
from .galaxy import ACC_SI, KPC, T, VC0, g_gal, galactocentric, sky_basis

G_SI, C_SI, MSUN, AU, DAY = 6.674e-11, 2.998e8, 1.989e30, 1.496e11, 86400.0
DELTAS = np.linspace(0, 1, 1001)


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


DR4_BASELINE_D = 2010.0                                      # DR4 covers ~66 months of observations
WEAK_COMPANIONS = {"Gaia-BH6", "Gaia-BH10", "Gaia-BH21"}     # hot-subdwarf / white-dwarf companions, assumed masses
N_DRAW = 256                                                 # orbit-posterior draws per system


def _split(rng, med, lo, hi, n):
    x = rng.standard_normal(n)
    return med + x * np.where(x < 0, med - lo, hi - med)


def draw_elements(r, n, rng):
    """n draws of the orbit and system parameters from the DR4 uncertainties (draw 0 = catalogue values)."""
    f = lambda k: float(r[k])
    el = {"e": np.minimum(np.abs(rng.normal(f("eccentricity"), f("eccentricity_error"), n)), 0.999),   # folded normal
          "i": rng.normal(f("inclination"), f("inclination_error"), n),
          "Om": rng.normal(f("pos_ascending_node"), f("pos_ascending_node_error"), n),
          "om": rng.normal(f("arg_periastron"), f("arg_periastron_error"), n),
          "P": np.maximum(rng.normal(f("period"), f("period_error"), n), 0.5 * f("period")),
          "plx": np.maximum(rng.normal(f("parallax"), f("parallax_error"), n), 0.2 * f("parallax")),
          "m1": np.maximum(_split(rng, f("m1"), f("m1_lower"), f("m1_upper"), n), 0.1),
          "m2": np.maximum(_split(rng, f("m2"), f("m2_lower"), f("m2_upper"), n), 1.0)}
    for k, c in (("e", "eccentricity"), ("i", "inclination"), ("Om", "pos_ascending_node"), ("om", "arg_periastron"),
                 ("P", "period"), ("plx", "parallax"), ("m1", "m1"), ("m2", "m2")):
        el[k][0] = f(c)
    return el


def _geometry(ra, dec, plx, e, i, Om, om, P, m1, m2, resolved, turn_scale):
    north, east, rhat = sky_basis(ra, dec)
    s = galactocentric(ra, dec, 1.0 / plx)
    g_icrs = T.T @ g_gal(s) * ACC_SI
    Mtot = (m1 + m2) * MSUN
    n = 2 * np.pi / (P * DAY)
    a = (G_SI * Mtot / n**2) ** (1 / 3)
    om_gr = 3 * (G_SI * Mtot) ** 1.5 / (C_SI**2 * a**2.5 * (1 - e**2))
    om_gal = turn_scale * VC0 * 1e3 / (np.hypot(s[0], s[1]) * KPC)
    psi, kappa = [], []
    for flip in ((False,) if resolved else (False, True)):
        Pv, Qv = orbit_vectors(i, Om, om, north, east, rhat, flip)
        gP, gQ = g_icrs @ Pv, g_icrs @ Qv
        psi.append(float(np.arctan2(gQ, gP)))                 # angle from periastron to the projected pull
        kappa.append(1.5 * np.sqrt(1 - e**2) * np.hypot(gP, gQ) * a**2 / (G_SI * Mtot) * n / max(om_gal, om_gr))
    return np.array(psi), np.array(kappa), a, om_gr / om_gal


def system(r, n_draw=N_DRAW, seed=0, turn_scale=1.0):
    """Geometry and amplification for one DR4 binary, for n_draw orbit-posterior draws (n_draw=1: catalogue values)."""
    rng = np.random.default_rng([seed, int(r["source_id"]) % (2**32)])
    el = draw_elements(r, n_draw, rng)
    resolved = r["rv_used"] not in ("", "0")
    psi, kappa = [], []
    for d in range(n_draw):
        ps, ka, a, ratio = _geometry(float(r["ra"]), float(r["dec"]), el["plx"][d], el["e"][d], el["i"][d],
                                     el["Om"][d], el["om"][d], el["P"][d], el["m1"][d], el["m2"][d], resolved, turn_scale)
        psi.append(ps); kappa.append(ka)
        if d == 0:
            a0, ratio0 = a, ratio
    psi, kappa = np.array(psi), np.array(kappa)
    return dict(name=r["gaia_black_hole_name"], e=el["e"], psi=psi, cos_psi=np.cos(psi), kappa=kappa,
                a_au=a0 / AU, P=float(r["period"]), resolved=resolved, om_ratio=ratio0,
                weak=r["gaia_black_hole_name"] in WEAK_COMPANIONS, long=float(r["period"]) > DR4_BASELINE_D)


def all_systems(marginalise_all=False, turn_scale=1.0, n_draw=N_DRAW, exclude=()):
    rows = [r for r in bh_rows() if r["gaia_black_hole_name"] not in exclude]
    return [system({**r, "rv_used": "0"} if marginalise_all else r, n_draw=n_draw, turn_scale=turn_scale) for r in rows]


E_FLOOR = 0.01      # regularises the 1/e singularity of the 2D density f(e)/(2 pi e) for the uniform pdf


def make_pdf(kind, e_obs=None, floor=None):
    """Natal eccentricity-magnitude pdf divided by 2 pi e (the 2D density of the natal eccentricity vector) is
    evaluated in loglike; 'uniform', 'thermal' (2e) or 'empirical' (KDE of the sample). For the uniform and empirical
    pdfs the 2D density is singular as 1/e at the origin; it is evaluated with e >= E_FLOOR (``floor``)."""
    fl = E_FLOOR if floor is None else floor
    if kind == "uniform":
        f = lambda x: np.where(x < 1, 1.0, 0.0)
        f.floor = fl
        return f
    if kind == "thermal":
        f = lambda x: np.where(x < 1, 2 * x, 0.0)
        f.floor = 0.0
        return f
    grid = np.linspace(0, 1, 1001)
    k = np.exp(-0.5 * ((grid[:, None] - e_obs[None, :]) / 0.1) ** 2).sum(1)
    k /= np.trapezoid(k, grid)
    f = lambda x: np.interp(x, grid, k, right=0.0)
    f.floor = fl
    return f


def loglike(systems, pdf, deltas=DELTAS):
    """log L(|Delta|): average over orbit draws and unresolved reflections, mixture over the sign s = +-1."""
    out = np.zeros_like(deltas)
    c = deltas[None, None, :]
    for S in systems:
        e = S["e"][:, None, None]                                   # (draw, 1, 1)
        cp = S["cos_psi"][:, :, None]                               # (draw, reflection, 1)
        kc = S["kappa"][:, :, None] * c                             # (draw, reflection, delta)
        Li = 0.0
        for sgn in (1.0, -1.0):
            x = np.sqrt(np.maximum(e**2 + kc**2 - 2 * sgn * kc * e * cp, 1e-12))
            Li = Li + pdf(x) / (2 * np.pi * np.maximum(x, getattr(pdf, "floor", 0.0)))
        out += np.log(np.maximum(Li.mean(axis=(0, 1)) / 2, 1e-300))
    return out


def summarize(ll, deltas=DELTAS):
    """(best |Delta|, 95% upper limit, likelihood-ratio statistic vs Delta = 0); flat prior on [0, 1]."""
    post = np.exp(ll - ll.max())
    cdf = np.cumsum(post) / post.sum()
    return float(deltas[np.argmax(ll)]), float(deltas[np.searchsorted(cdf, 0.95)]), float(2 * (ll.max() - ll[0]))


def mock(systems, delta, rng):
    """Mock catalogue with the real (catalogue-value) kappa: uniform natal eccentricity plus the forced term."""
    out = []
    for S in systems:
        k = S["kappa"][0, 0]
        while True:
            eN, ph = rng.uniform(), rng.uniform(0, 2 * np.pi)
            v = eN * np.array([np.cos(ph), np.sin(ph)]) + rng.choice([-1, 1]) * k * delta * np.array([1.0, 0.0])
            if np.linalg.norm(v) < 1:
                break
        e = np.linalg.norm(v)
        out.append(dict(e=np.array([e]), cos_psi=np.array([[v[0] / e]]), kappa=np.array([[k]])))
    return out


def scrambled(systems, rng):
    """Same systems with each orbit rotated by a random angle in its plane (null hypothesis)."""
    out = []
    for S in systems:
        phi = rng.uniform(0, 2 * np.pi, S["psi"].shape[1])[None, :]
        out.append({**S, "cos_psi": np.cos(S["psi"] + phi)})
    return out


def run(n_null=400, n_inj=200, seed=5):
    """Full analysis (orbit uncertainties marginalised): limits for three natal pdfs, robustness variants,
    scrambled-orientation null, injection-recovery."""
    S = all_systems()
    e_obs = np.array([s["e"][0] for s in S])
    res = {kind: (ll := loglike(S, make_pdf(kind, e_obs)), *summarize(ll)) for kind in ("uniform", "empirical", "thermal")}
    pdf = make_pdf("uniform")
    res["point_estimates"] = summarize(loglike(all_systems(n_draw=1), pdf))
    res["marg_uniform"] = summarize(loglike(all_systems(marginalise_all=True), pdf))
    weak = {s["name"] for s in S if s["weak"]}
    long = {s["name"] for s in S if s["long"]}
    res["variants"] = {
        "without sdB/WD companions": summarize(loglike([s for s in S if not s["weak"]], pdf))[1],
        f"only P < DR4 baseline ({DR4_BASELINE_D:.0f} d)": summarize(loglike([s for s in S if not s["long"]], pdf))[1],
        "both cuts": summarize(loglike([s for s in S if not (s["weak"] or s["long"])], pdf))[1],
    }
    res["excluded"] = (sorted(weak), sorted(long))
    res["turn_rate"] = {sc: summarize(loglike(all_systems(turn_scale=sc), pdf))[1] for sc in (0.5, 2.0)}
    rng = np.random.default_rng(seed)
    ts = [summarize(loglike(scrambled(S, rng), pdf))[2] for _ in range(n_null)]
    res["null_p"] = float(np.mean(np.array(ts) >= res["uniform"][3]))
    res["inj"] = {}
    for dtrue in (0.0, 0.05, 0.1, 0.2):
        r = np.array([summarize(loglike(mock(S, dtrue, rng), pdf)) for _ in range(n_inj)])
        res["inj"][dtrue] = (float(np.median(r[:, 0])), float(np.median(r[:, 1])), float(np.mean(r[:, 1] >= dtrue)))
    return S, res
