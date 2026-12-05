"""Build the paper in LaTeX (MNRAS class) and compile it with tectonic.

Every number in the text and tables is computed here from the analysis modules and substituted into the
template (placeholders @@name@@), so the paper cannot drift from the code.
Output: paper/gaia_dr4_bh_tests.tex, paper/gaia_dr4_bh_tests.pdf, paper/figs/*.pdf (+ .svg for the README).
"""

import shutil
import subprocess
from pathlib import Path

import numpy as np
from scipy.stats import norm

from . import coupling, crosschecks, freefall
from .cosmology import z_at_lookback, z_of_age
from .coupling import P_above, k_limits, sigma
from .figures import fig_birth_mass, fig_coupling, fig_freefall

PAPER = Path(__file__).resolve().parents[2] / "paper"
TEX = PAPER / "gaia_dr4_bh_tests.tex"
REPO = "https://github.com/Ashok93/gaia-dr4-research"
ASVATHAMAN_BOUND = 0.68                       # eta_N < 0.68, Asvathaman, Heyl & Hui (2017)
DAG, DDAG = r"$^\dagger$", r"$^\ddagger$"


def compute():
    S, epr = freefall.run()
    table = {name: {m: k_limits(Sv, m) for m in (1.4, 2.2, 3.0)} for name, Sv in coupling.variants().items()}
    best = coupling.systems("best")
    dr4 = coupling.systems("dr4")
    K, kinP = crosschecks.kinematic_test()
    selfcal, nyo = crosschecks.birth_mass_test(best)
    return S, epr, table, best, dr4, coupling.gate(), K, kinP, selfcal, nyo


def sci(x, digits=1):
    """LaTeX scientific notation for small numbers, plain otherwise."""
    if x == 0 or x >= 1e-3:
        return f"{x:.3g}"
    ex = int(np.floor(np.log10(x)))
    return f"${x / 10**ex:.{digits}f}\\times10^{{{ex}}}$"


def tex_text(s):
    return s.replace("±", r"$\pm$").replace("Gaia-", "")


def values():
    S, epr, table, best, dr4, gate, K, kinP, selfcal, nyo = compute()
    (PAPER / "figs").mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "svg"):
        fig_freefall(epr, PAPER / "figs" / f"fig1_ep.{ext}")
        fig_coupling(table, PAPER / "figs" / f"fig2_coupling.{ext}")
        fig_birth_mass(best, PAPER / "figs" / f"fig3_birthmass.{ext}")
    names = list(table)
    base = table[names[0]]
    bh3 = best["Gaia-BH3"]
    bh3_mf = float(np.median(bh3["m"]) * (1 + z_of_age(bh3["age"].q(0.5))) ** -3)
    u, em, th = (epr[k][2] for k in ("uniform", "empirical", "thermal"))
    v = epr["variants"]
    v1, v2, cons = v["without sdB/WD companions"], next(x for k, x in v.items() if k.startswith("only P")), v["both cuts"]
    t14, t22, t30 = (coupling.age_threshold(coupling.BH3_MASS[0], m) for m in (1.4, 2.2, 3.0))
    fl0, fl2 = (freefall.summarize(freefall.loglike(S, freefall.make_pdf("uniform", floor=fl)))[1] for fl in (0.0, 0.02))
    kmax = max(s["kappa"][0].max() for s in S)
    smin = min(S, key=lambda s: s["kappa"][0].max())
    ex = int(np.floor(np.log10(smin["kappa"][0].max())))
    turn = [u, *epr["turn_rate"].values()]

    ep_rows = "\n".join(
        f"{s['name'].replace('Gaia-', '')}{DAG if s['weak'] else ''}{DDAG if s['long'] else ''} & "
        f"{s['P']:.0f} & {s['a_au']:.2f} & {s['e'][0]:.2f} & {'/'.join(f'{k:.2f}' for k in s['kappa'][0])} & "
        f"{'/'.join(f'{c:+.2f}' for c in s['cos_psi'][0])} & {'yes' if s['resolved'] else 'no'} \\\\"
        for s in sorted(S, key=lambda s: -s["kappa"][0].max()))
    var_rows = "\n".join(
        tex_text(n) + "".join(f" & {table[n][m][1]:.1f}" for m in (1.4, 2.2, 3.0)) + f" & {table[n][2.2][2]:.2f} \\\\"
        for n in names)
    sys_rows = "\n".join(
        f"{n.replace('Gaia-', '')} & {np.median(s['m']):.1f} & {s['age'].q(0.5):.1f} [{s['age'].q(0.16):.1f}, {s['age'].q(0.84):.1f}] & "
        f"{tex_text(s['src'])} & " + " & ".join(sci(P_above(s, 3.0, m)[0]) for m in (1.4, 2.2, 3.0))
        + f" & {coupling.age_threshold(np.median(s['m']), 2.2):.1f} \\\\"
        for n, s in sorted(best.items(), key=lambda kv: -kv[1]["age"].q(0.5)))
    inj_txt = "; ".join(f"$\\Delta_{{\\rm true}}={d:.2f}$: median best fit {r[0]:.3f}, upper-limit coverage {r[2]:.2f}"
                        for d, r in epr["inj"].items())

    f2 = lambda x: f"{x:.2f}"
    f3 = lambda x: f"{x:.3f}"
    return {
        "REPO": REPO, "REPO_SHORT": REPO.replace("https://", ""),
        "kmax": f"{kmax:.0f}", "kmax1": f"{kmax:.1f}", "kmin": f"{smin['kappa'][0].max() / 10**ex:.0f}\\times10^{{{ex}}}",
        "pmin": f"{smin['P']:.1f}",
        "u2": f2(u), "u3": f3(u), "em3": f3(em), "th3": f3(th), "cons2": f2(cons), "cons3": f3(cons),
        "v1": f3(v1), "v2": f3(v2), "marg": f3(epr["marg_uniform"][1]), "point": f3(epr["point_estimates"][1]),
        "best": f2(epr["uniform"][1]), "ts": f"{epr['uniform'][3]:.1f}", "nullp": f2(epr["null_p"]),
        "turnlo": f3(min(turn)), "turnhi": f3(max(turn)), "fl0": f3(fl0), "fl2": f3(fl2),
        "rlo": f"{ASVATHAMAN_BOUND / cons:.0f}", "rhi": f"{ASVATHAMAN_BOUND / u:.0f}",
        "weak": ", ".join(n.replace("Gaia-", "") for n in epr["excluded"][0]),
        "long": ", ".join(n.replace("Gaia-", "") for n in epr["excluded"][1]),
        "inj": inj_txt,
        "t14": f"{t14:.1f}", "t22": f"{t22:.1f}", "t30": f"{t30:.1f}", "t22r": f"{t22:.0f}",
        "bh3mf": f2(bh3_mf), "bh3mj": f"{bh3_mf / 9.55e-4:.0f}",
        "sig14": f"{base[1.4][1]:.1f}", "sig22": f"{base[2.2][1]:.1f}", "k95": f2(base[2.2][2]),
        "signobh3": f"{table[names[1]][2.2][1]:.1f}", "sigmin": f"{min(table[n][2.2][1] for n in names):.1f}",
        "kin14": f"{sigma(kinP[1.4]):.1f}", "kin22": f"{sigma(kinP[2.2]):.1f}", "kin30": f"{sigma(kinP[3.0]):.1f}",
        "nkin": f"{len(K)}", "v_bh3": f"{K['Gaia-BH3']['speed']:.0f}", "v_bh15": f"{K['Gaia-BH15']['speed']:.0f}",
        "ny": f"{nyo[0]}", "no": f"{nyo[1]}",
        "sc0y": f"{selfcal[0.0][0]:.1f}", "sc0o": f"{selfcal[0.0][1]:.1f}", "sc0p": f"{selfcal[0.0][2]:.2f}",
        "sc1y": f"{selfcal[1.0][0]:.1f}", "sc1o": f"{selfcal[1.0][1]:.1f}", "sc1p": f"{selfcal[1.0][2]:.3f}",
        "sc3y": f"{selfcal[3.0][0]:.1f}", "sc3o": f"{selfcal[3.0][1]:.1f}", "sc3p": sci(selfcal[3.0][2]).strip("$"),
        "sigself": f"{norm.isf(selfcal[3.0][2]):.1f}",
        "gate1": f"{gate['Gaia-BH1'][0]:.2f}", "gate2": f"{gate['Gaia-BH2'][0]:.2f}",
        "zd": f2(z_at_lookback(13.0, H0=66.74, Om=0.3191, w0=-0.752, wa=-0.86)), "zp": f2(z_at_lookback(13.0)),
        "f1": f"{float(dr4['Gaia-BH1']['age'].q(0.5)):.1f}", "f2": f"{float(dr4['Gaia-BH2']['age'].q(0.5)):.1f}",
        "EP_ROWS": ep_rows, "VAR_ROWS": var_rows, "SYS_ROWS": sys_rows,
    }


TEMPLATE = (Path(__file__).with_name("paper_template.tex")).read_text


def build():
    V = values()
    tex = TEMPLATE()
    for k, val in V.items():
        tex = tex.replace(f"@@{k}@@", val)
    assert "@@" not in tex, tex[tex.index("@@") - 40: tex.index("@@") + 40]
    TEX.write_text(tex)
    if shutil.which("tectonic") is None:
        print(f"wrote {TEX}\ninstall tectonic (https://tectonic-typesetting.github.io) to compile the PDF")
        return
    subprocess.run(["tectonic", "--chatter", "minimal", TEX.name], cwd=PAPER, check=True)
    print(f"wrote {TEX}\nwrote {TEX.with_suffix('.pdf')}")
