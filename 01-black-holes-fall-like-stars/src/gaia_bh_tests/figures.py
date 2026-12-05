"""Paper figures (vector PDF at MNRAS column width). Colours: validated categorical slots 1-3 (light mode)."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import norm

from .cosmology import z_of_age
from .coupling import KS
from .freefall import DELTAS

BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, INK2, GRID = "#191919", "#666666", "#e3e3e3"
COL = 3.35                                        # MNRAS column width [in]
plt.rcParams.update({"font.family": "serif", "font.serif": ["Times New Roman", "Times", "STIXGeneral"],
                     "mathtext.fontset": "stix", "font.size": 8, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
                     "lines.linewidth": 1.6, "pdf.fonttype": 42, "svg.fonttype": "path"})


def fig_freefall(res, out: Path):
    fig, ax = plt.subplots(figsize=(COL, 2.3))
    for kind, col, lab in (("uniform", BLUE, "uniform"), ("empirical", ORANGE, "empirical"), ("thermal", AQUA, "thermal 2e")):
        ll, best, up, ts = res[kind]
        post = np.exp(ll - ll.max())
        post /= np.trapezoid(post, DELTAS)
        ax.plot(DELTAS, post, color=col, label=f"{lab}: < {up:.2f}")
        ax.axvline(up, color=col, lw=1, ls=(0, (2, 2)))
    ax.set_xlim(0, 0.35)
    ax.set_xlabel(r"$|\Delta|$ (free-fall difference, BH vs star)")
    ax.set_ylabel("posterior density")
    ax.grid(axis="y", color=GRID, lw=0.6)
    ax.legend(frameon=False, fontsize=6.5, loc="center right", title="natal $e$ pdf (95% limit)", title_fontsize=6.5)
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)


def fig_coupling(table, out: Path):
    fig, ax = plt.subplots(figsize=(COL, 2.3))
    names = list(table)
    for name, col, lab in ((names[0], BLUE, "baseline (22 BHs)"), (names[2], ORANGE, "DR4 FLAME ages only"),
                           (names[3], AQUA, "new DR4 systems only")):
        ax.plot(KS, table[name][2.2][3] / np.log(10), color=col, label=lab)
    ax.axvspan(3.11 - 1.33, 3.11 + 1.19, color="#d9d9d9", alpha=0.6, lw=0)
    ax.text(4.35, -14.9, "Farrah et al. (2023)\n$k = 3.11^{+1.19}_{-1.33}$", ha="center", va="center", fontsize=6.5, color=INK2)
    for nsig in (3, 5):
        y = np.log10(norm.sf(nsig))
        ax.axhline(y, color=INK2, lw=0.8, ls=(0, (1, 2)))
        ax.text(0.05, y + 0.25, f"{nsig}σ", fontsize=7, color=INK2)
    ax.set_xlim(0, 5)
    ax.set_ylim(-16, 0.5)
    ax.set_xlabel(r"coupling strength $k$   ($M_{\rm BH}\propto a^{k}$)")
    ax.set_ylabel(r"$\log_{10} L(k)/L(0)$")
    ax.grid(axis="y", color=GRID, lw=0.6)
    ax.legend(frameon=False, fontsize=6.5, loc="lower left")
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)


def fig_birth_mass(best, out: Path):
    """Birth mass each black hole would have needed if k = 3 (median and 16-84 % from the companion age)."""
    rows = []
    for n, s in best.items():
        q = s["age"].q(np.array([0.16, 0.5, 0.84]))
        mnow = np.median(s["m"])
        rows.append((n.replace("Gaia-", ""), mnow, mnow * (1 + z_of_age(q)) ** -3))
    rows.sort(key=lambda r: r[2][1])
    fig, ax = plt.subplots(figsize=(COL, 3.5))
    for i, (n, mnow, mf) in enumerate(rows):
        ax.plot([mf[2], mf[0]], [i, i], color=BLUE, lw=1.2)
        ax.plot(mf[1], i, "o", color=BLUE, ms=4)
        ax.plot(mnow, i, "|", color=INK2, ms=6)
    for m, lab, yl in ((1.4, "1.4", 1.01), (2.2, "2.2", 1.05), (3.0, "3.0", 1.01)):
        ax.axvline(m, color=ORANGE, lw=0.8, ls=(0, (2, 2)))
        ax.text(m, yl, lab, transform=ax.get_xaxis_transform(), fontsize=7, color=INK2, ha="center", va="bottom")
    ax.text(0.9, 1.01, r"$M_{\rm min}$:", transform=ax.get_xaxis_transform(), fontsize=7, color=INK2, ha="right", va="bottom")
    ax.set_yticks(np.arange(len(rows)))
    ax.set_yticklabels([r[0] for r in rows], fontsize=6)
    ax.set_xscale("log")
    ax.set_xlabel(r"birth mass needed if $k=3$  [M$_\odot$]")
    ax.grid(axis="x", color=GRID, lw=0.6)
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)
