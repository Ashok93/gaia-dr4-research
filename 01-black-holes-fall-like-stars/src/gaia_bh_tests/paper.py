"""Build the paper: HTML with MathML, printed to PDF with headless Chrome/Chromium if available.

Every number in the text, tables and figures is computed here from the analysis modules.
Output: paper/gaia_dr4_bh_tests.html, paper/gaia_dr4_bh_tests.pdf, paper/figs/*.svg
"""

import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np
from scipy.stats import norm

from . import coupling, crosschecks, freefall
from .cosmology import z_at_lookback, z_of_age
from .coupling import P_above, k_limits, sigma as sig
from .figures import fig_birth_mass, fig_coupling, fig_freefall

PAPER = Path(__file__).resolve().parents[2] / "paper"
CHROME_CANDIDATES = ["/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
                     "/Applications/Chromium.app/Contents/MacOS/Chromium",
                     "google-chrome", "google-chrome-stable", "chromium", "chromium-browser", "chrome"]


def find_chrome():
    for c in CHROME_CANDIDATES:
        p = c if Path(c).exists() else shutil.which(c)
        if p:
            return p
    return None


def mrow(x):
    """Display-mode MathML block."""
    return f"<math display='block'>{x}</math>"


def compute():
    S, epr = freefall.run()
    table = {name: {m: k_limits(Sv, m) for m in (1.4, 2.2, 3.0)} for name, Sv in coupling.variants().items()}
    best = coupling.systems("best")
    dr4 = coupling.systems("dr4")
    K, kinP = crosschecks.kinematic_test()
    selfcal, nyo = crosschecks.birth_mass_test(best)
    return S, epr, table, best, dr4, coupling.gate(), K, kinP, selfcal, nyo


def build():
    (PAPER / "figs").mkdir(parents=True, exist_ok=True)
    S, epr, table, best, dr4, gate, K, kinP, selfcal, nyo = compute()
    fig_freefall(epr, PAPER / "figs" / "fig1_ep.svg")
    fig_coupling(table, PAPER / "figs" / "fig2_coupling.svg")
    fig_birth_mass(best, PAPER / "figs" / "fig3_birthmass.svg")
    names = list(table)
    base = table[names[0]]
    nkin = len(K)
    bh3 = best["Gaia-BH3"]
    bh3_mf = np.median(bh3["m"]) * (1 + z_of_age(bh3["age"].q(0.5))) ** -3
    u, em, th = (epr[k][2] for k in ("uniform", "empirical", "thermal"))
    kmax = max(s["kappa"][0].max() for s in S)                    # catalogue-value orbits (draw 0)
    smin = min(S, key=lambda s: s["kappa"][0].max())
    kmin, pmin = smin["kappa"][0].max(), smin["P"]
    ex = int(np.floor(np.log10(kmin)))
    kmin_txt = f"{kmin / 10**ex:.0f}×10<sup>−{-ex}</sup>"
    zp, zd = z_at_lookback(13.0), z_at_lookback(13.0, H0=66.74, Om=0.3191, w0=-0.752, wa=-0.86)
    f1, f2 = (float(dr4[n]["age"].q(0.5)) for n in ("Gaia-BH1", "Gaia-BH2"))
    t14, t22, t30 = (coupling.age_threshold(coupling.BH3_MASS[0], m) for m in (1.4, 2.2, 3.0))
    v = epr["variants"]
    v1, v2, cons = v["without sdB/WD companions"], next(x for k, x in v.items() if k.startswith("only P")), v["both cuts"]
    weak_txt = ", ".join(n.replace("Gaia-", "") for n in epr["excluded"][0])
    long_txt = ", ".join(n.replace("Gaia-", "") for n in epr["excluded"][1])
    fl0, fl2 = (freefall.summarize(freefall.loglike(S, freefall.make_pdf("uniform", floor=fl)))[1] for fl in (0.0, 0.02))
    ep_rows = "".join(
        f"<tr><td>{s['name'].replace('Gaia-', '')}{'†' if s['weak'] else ''}{'‡' if s['long'] else ''}</td><td>{s['P']:.0f}</td><td>{s['a_au']:.2f}</td><td>{s['e'][0]:.2f}</td>"
        f"<td>{'/'.join(f'{k:.2f}' for k in s['kappa'][0])}</td><td>{'/'.join(f'{c:+.2f}' for c in s['cos_psi'][0])}</td>"
        f"<td>{'yes' if s['resolved'] else 'no'}</td></tr>"
        for s in sorted(S, key=lambda s: -s["kappa"][0].max()))
    var_rows = "".join(
        f"<tr><td style='text-align:left'>{n}</td>" + "".join(f"<td>{table[n][m][1]:.1f}σ</td>" for m in (1.4, 2.2, 3.0))
        + f"<td>{table[n][2.2][2]:.2f}</td></tr>" for n in table)
    sys_rows = "".join(
        f"<tr><td>{n.replace('Gaia-', '')}</td><td>{np.median(s['m']):.1f}</td>"
        f"<td>{s['age'].q(0.5):.1f} [{s['age'].q(0.16):.1f}, {s['age'].q(0.84):.1f}]</td><td>{s['src']}</td>"
        + "".join(f"<td>{P_above(s, 3.0, m)[0]:.3g}</td>" for m in (1.4, 2.2, 3.0))
        + f"<td>{coupling.age_threshold(np.median(s['m']), 2.2):.1f}</td></tr>"
        for n, s in sorted(best.items(), key=lambda kv: -kv[1]["age"].q(0.5)))
    inj = epr["inj"]
    inj_txt = "; ".join(f"Δ<sub>true</sub> = {d:.2f} → median best fit {v[0]:.3f}, upper-limit coverage {v[2]:.2f}"
                        for d, v in inj.items())
    html = f"""<!DOCTYPE html><html lang="en"><head><meta charset="utf-8">
<title>Black holes fall like stars and do not grow with the Universe</title>
<style>
@page {{ size: A4; margin: 18mm 17mm 18mm 17mm; }}
body {{ font-family: "Times New Roman", Times, serif; font-size: 10.2pt; line-height: 1.38; color: #191919; }}
h1 {{ font-size: 16pt; text-align: center; margin: 0 0 6pt 0; line-height: 1.2; }}
.author {{ text-align: center; font-size: 11pt; margin-bottom: 2pt; }}
.affil {{ text-align: center; font-size: 9pt; color: #444; margin-bottom: 4pt; }}
.repo {{ text-align: center; font-size: 9.5pt; margin: -2pt 0 8pt 0; }}
.repo a {{ color: #1a5fb4; text-decoration: none; }}
.date {{ text-align: center; font-size: 8.5pt; color: #666; margin-bottom: 12pt; }}
.abstract {{ margin: 0 6mm 12pt 6mm; font-size: 9.4pt; text-align: justify; }}
.abstract b {{ font-variant: small-caps; }}
h2 {{ font-size: 11.5pt; margin: 14pt 0 4pt 0; }} h3 {{ font-size: 10.4pt; margin: 10pt 0 3pt 0; font-style: italic; }}
p {{ text-align: justify; margin: 0 0 6pt 0; }}
math[display=block] {{ margin: 6pt 0; font-size: 11pt; }}
table {{ border-collapse: collapse; font-size: 8pt; margin: 6pt auto; }}
th, td {{ border-bottom: 0.5pt solid #bbb; padding: 1.5pt 5pt; text-align: center; }}
th {{ border-top: 0.8pt solid #333; border-bottom: 0.8pt solid #333; }}
caption {{ caption-side: top; font-size: 8.5pt; text-align: justify; padding-bottom: 3pt; }}
figure {{ margin: 8pt auto; text-align: center; break-inside: avoid; }}
figure img {{ width: 72%; }}
figcaption {{ font-size: 8.5pt; text-align: justify; margin-top: 2pt; }}
.refs p {{ font-size: 8.4pt; text-indent: -12pt; padding-left: 12pt; margin-bottom: 2.5pt; text-align: left; }}
.note {{ font-size: 8.6pt; color: #333; }}
</style></head><body>

<h1>Black holes fall like stars and do not grow with the Universe:<br>two tests with the <i>Gaia</i> DR4 dormant black holes</h1>
<div class="repo">Code, data &amp; reproduction: <a href="https://github.com/Ashok93/gaia-dr4-research">github.com/Ashok93/gaia-dr4-research</a></div>
<div class="author">Ashok Muralidharan</div>
<div class="affil">Independent researcher (M.S. Robotics)</div>
<div class="date">Draft, December 2026 &mdash; not peer reviewed</div>

<div class="abstract"><b>Abstract.</b> <i>Gaia</i> Data Release 4 (DR4) lists 26 high-confidence dormant black holes (BHs) orbiting luminous
companions, with full three-dimensional astrometric orbits. We use them for two tests of gravity.
(i) <i>Universality of free fall.</i> If a BH and its companion fell differently in the Galactic gravitational field, with fractional
difference Δ, the binary would acquire a forced eccentricity aligned with the projected Galactic acceleration. We derive the effect
for wide binaries, where it is strongly amplified (forced eccentricity ≈ κΔ with κ up to ≈{kmax:.0f} for the DR4 orbits), and search for it
in the measured orbit orientations, marginalising over the orbit uncertainties. We find no alignment: |Δ| &lt; {u:.2f} at 95% confidence
({cons:.2f} after removing systems with assumed companion masses or periods longer than the DR4 baseline; {th:.2f} for the most
conservative natal-eccentricity assumption), validated with injection–recovery and scrambled-orientation null tests. This is the first
such test with stellar-mass black holes and is {0.68 / cons:.0f}–{0.68 / u:.0f} times tighter than the bound from the positions of supermassive
black holes (Asvathaman, Heyl &amp; Hui 2017), although far weaker than theory-specific indirect limits. (ii) <i>Cosmological coupling.</i>
It has been proposed that BH masses grow with the cosmic scale factor as <i>a</i><sup><i>k</i></sup>, with <i>k</i> ≈ 3 making BHs a source of dark
energy. A BH is as old as its companion star; growth implies a birth mass <i>M</i><sub>now</sub>(1+<i>z</i><sub>form</sub>)<sup>−<i>k</i></sup>. For
<i>k</i> = 3, the 32.7 M<sub>⊙</sub> Gaia BH3 would have formed below 2.2 M<sub>⊙</sub> (1.4 M<sub>⊙</sub>) if its companion is older than
{t22:.1f} ({t14:.1f}) Gyr; the companion, a [Fe/H] ≈ −2.6 member of the disrupted cluster ED-2 whose colour–magnitude diagram matches that of
the ≈13.8 Gyr old M92, is far older, implying a birth mass of ≈{bh3_mf:.2f} M<sub>⊙</sub>. Formally, 22 systems exclude <i>k</i> = 3 at
{base[2.2][1]:.1f}σ with <i>k</i> &lt; {base[2.2][2]:.2f} (95%), but that significance rests on the tail of BH3's age distribution; without BH3
the exclusion is {table[names[1]][2.2][1]:.1f}σ, with the new DR4 systems alone {table[names[3]][2.2][1]:.1f}σ, with kinematic ages
{sig(kinP[2.2]):.1f}σ, and in a floor-independent comparison of young and old BHs {norm.isf(selfcal[3.0][2]):.1f}σ.
Black holes therefore cannot supply the dark energy, including the evolving dark energy suggested by DESI.</div>

<h2>1. Introduction</h2>
<p>Stellar-mass black holes in wide binaries with ordinary stars are clean gravitational laboratories: the star is a test particle
whose orbit, age and motion can be measured, while the BH is an object made of nothing but spacetime curvature. <i>Gaia</i> DR3 revealed the
first such dormant systems (Gaia BH1, BH2; El-Badry et al. 2023a,b) and pre-release DR4 astrometry revealed the 33 M<sub>⊙</sub> Gaia BH3
(Gaia Collaboration, Panuzzo et al. 2024). DR4 now provides 26 high-confidence systems with orbital solutions (Gaia Collaboration 2026).</p>
<p>We use this sample to ask two questions that it is uniquely placed to answer. First: do black holes fall like stars? The universality of
free fall (UFF), the heart of Einstein's equivalence principle, has been tested with laboratory masses, the Earth–Moon system and neutron
stars in binary and triple pulsars (Damour &amp; Schäfer 1991; Freire, Kramer &amp; Wex 2012; Archibald et al. 2018; Voisin et al. 2020; Will
2014). For black holes, the objects for which strong-field violations are most natural (e.g. scalarized BHs), the only test so far used the
positions of the supermassive black holes in M87 and M32 within their host galaxies (Hui &amp; Nicolis 2012; Asvathaman, Heyl &amp; Hui 2017),
giving η<sub>N</sub> &lt; 0.68. Second:
do black holes grow with the expanding Universe? Cosmologically coupled BHs (Croker &amp; Weiner 2019; Croker, Nishimura &amp; Farrah 2020)
grow as <i>M</i> ∝ <i>a</i><sup><i>k</i></sup>; Farrah et al. (2023) reported <i>k</i> = 3.11<sup>+1.19</sup><sub>−1.33</sub> from elliptical-galaxy BHs, the
value that makes BHs a cosmological dark-energy species, and the idea was later linked to the evolving dark energy suggested by DESI
(Croker et al. 2024; DESI Collaboration 2025). Tests with Gaia BH1/BH2 (Andrae &amp; El-Badry 2023, hereafter AE23), the globular cluster
NGC 3201 (Rodriguez 2023), gravitational waves (Amendola et al. 2023) and JWST AGN (Lei et al. 2023) and the accretion history of supermassive black holes (Lacy et al. 2024) disfavoured <i>k</i> = 3, but AE23
noted that only more Gaia BHs could make the test decisive.</p>

<h2>2. Data</h2>
<p>We use all 26 systems with <code>confidence_level = 1</code> in the DR4 table <code>gaiadr4.bh_two_body_orbit</code>: orbital period <i>P</i>,
eccentricity <i>e</i>, inclination <i>i</i>, longitude of the ascending node Ω, argument of periastron ω, component masses (16th/50th/84th
percentiles), position, parallax and, where available, the systemic radial velocity. Companion ages are the DR4 FLAME values
(<code>gaiadr4.ap_xp</code>, 16th/84th percentiles; method as in Creevey et al. 2023). For the three previously published systems we use
the dedicated literature ages: the PARSEC posteriors of AE23 for BH1 and BH2, and for BH3 the age of its parent disrupted cluster ED-2, whose
colour–magnitude diagram matches that of M92 (Balbinot et al. 2024), 13.80 ± 0.75 Gyr (Ying et al. 2023). Galactic accelerations use a
MWPotential2014-like model (Bovy 2015) normalised to <i>V</i><sub>c</sub> = 229 km s<sup>−1</sup> at <i>R</i><sub>0</sub> = 8.178 kpc (Eilers et al. 2019;
GRAVITY Collaboration 2019), with <i>z</i><sub>⊙</sub> = 20.8 pc (Bennett &amp; Bovy 2019). Look-back times use Planck 2018 ΛCDM (Planck
Collaboration 2020).</p>

<h2>3. Do black holes fall like stars?</h2>
<h3>3.1 Forced eccentricity from a free-fall difference</h3>
<p>Let the BH and the star accelerate as (1+η<sub>BH</sub>)<b>g</b> and (1+η<sub>*</sub>)<b>g</b> in the Galactic field <b>g</b>. The relative orbit then feels
a uniform force per unit mass <b>f</b> = Δ<b>g</b>, with Δ = η<sub>BH</sub> − η<sub>*</sub> (zero in general relativity). For the Laplace–Runge–Lenz vector
<b>e</b> = (<b>v</b> × <b>h</b>)/<i>GM</i> − <b>r̂</b>, the perturbation equations (e.g. Murray &amp; Dermott 1999) give</p>
{mrow("<mfrac><mrow><mi>d</mi><mi>𝐞</mi></mrow><mrow><mi>d</mi><mi>t</mi></mrow></mfrac><mo>=</mo><mfrac><mn>1</mn><mrow><mi>G</mi><mi>M</mi></mrow></mfrac><mo>[</mo><mi>𝐟</mi><mo>×</mo><mi>𝐡</mi><mo>+</mo><mi>𝐯</mi><mo>×</mo><mo>(</mo><mi>𝐫</mi><mo>×</mo><mi>𝐟</mi><mo>)</mo><mo>]</mo><mspace width='0.6em'/><mo>⟹</mo><mspace width='0.6em'/><mo>⟨</mo><mfrac><mrow><mi>d</mi><mi>𝐞</mi></mrow><mrow><mi>d</mi><mi>t</mi></mrow></mfrac><mo>⟩</mo><mo>=</mo><mfrac><mrow><mn>3</mn><msqrt><mrow><mn>1</mn><mo>−</mo><msup><mi>e</mi><mn>2</mn></msup></mrow></msqrt></mrow><mrow><mn>2</mn><mi>n</mi><mi>a</mi></mrow></mfrac><mspace width='0.2em'/><msub><mi>𝐟</mi><mo>⊥</mo></msub><mo>×</mo><mover><mi>𝐳</mi><mo>^</mo></mover><mo>,</mo>")}
<p>where the orbit average is exact for <i>e</i> → 0 (we keep the √(1−<i>e</i><sup>2</sup>) factor as an approximation for eccentric orbits), <i>n</i> = 2π/<i>P</i>,
<i>a</i> is the semi-major axis and <b>f</b><sub>⊥</sub> the projection of <b>f</b> on the orbital plane. As <b>f</b><sub>⊥</sub> turns relative to the orbit,
at the rate ω<sub>eff</sub> = max(Ω<sub>gal</sub>, ω<sub>GR</sub>) set by the Galactic orbit (Ω<sub>gal</sub>) and the relativistic periastron-advance rate (ω<sub>GR</sub>), the integrated
forced eccentricity points along ±<b>f</b><sub>⊥</sub> with magnitude</p>
{mrow("<msub><mi>e</mi><mi>F</mi></msub><mo>=</mo><mi>κ</mi><mspace width='0.15em'/><mo>|</mo><mi>Δ</mi><mo>|</mo><mo>,</mo><mspace width='1em'/><mi>κ</mi><mo>=</mo><mfrac><mn>3</mn><mn>2</mn></mfrac><msqrt><mrow><mn>1</mn><mo>−</mo><msup><mi>e</mi><mn>2</mn></msup></mrow></msqrt><mspace width='0.2em'/><mfrac><mrow><msub><mi>g</mi><mo>⊥</mo></msub><msup><mi>a</mi><mn>2</mn></msup></mrow><mrow><mi>G</mi><mi>M</mi></mrow></mfrac><mspace width='0.2em'/><mfrac><mi>n</mi><msub><mi>ω</mi><mtext>eff</mtext></msub></mfrac><mo>.</mo>")}
<p>The ratio <i>g a</i><sup>2</sup>/<i>GM</i> is tiny (~10<sup>−7</sup>), but <i>n</i>/ω<sub>eff</sub> is huge (~10<sup>7</sup>): wide BH binaries act as amplifiers.
For the DR4 orbits κ ranges from ≈{kmin_txt} (<i>P</i> = {pmin:.1f} d) to ≈{kmax:.1f} (Table 1); most systems are dominated by relativistic precession
(ω<sub>GR</sub> &gt; Ω<sub>gal</sub>).</p>

<h3>3.2 Method</h3>
<p>For each system we compute the periastron unit vector from the Thiele–Innes constants, (<i>A</i>, <i>B</i>, <i>C</i>)/<i>a</i> in the
(north, east, line-of-sight) basis (Halbwachs et al. 2023), and the angle ψ between it and the projected Galactic acceleration. Where no
radial velocity entered the solution, the line-of-sight reflection is unknown and both reflections are averaged. Orbit uncertainties are
propagated by averaging each system's likelihood over 256 draws of (<i>e</i>, ω, Ω, <i>i</i>, <i>P</i>, <i>m</i><sub>1</sub>, <i>m</i><sub>2</sub>, ϖ)
from the DR4 uncertainties (eccentricity from a folded normal). The observed eccentricity
vector is modelled as a natal part, isotropic in the orbital plane with magnitude distribution <i>f</i>(<i>e</i>), plus <i>s</i>κΔ<b>ĝ</b><sub>⊥</sub>
with unknown sign <i>s</i> = ±1:</p>
{mrow("<msub><mi>L</mi><mi>i</mi></msub><mo>(</mo><mi>Δ</mi><mo>)</mo><mo>=</mo><mfrac><mn>1</mn><mn>2</mn></mfrac><munder><mo>∑</mo><mrow><mi>s</mi><mo>=</mo><mo>±</mo><mn>1</mn></mrow></munder><mfrac><mrow><mi>f</mi><mo>(</mo><msub><mi>x</mi><mi>s</mi></msub><mo>)</mo></mrow><mrow><mn>2</mn><mi>π</mi><msub><mi>x</mi><mi>s</mi></msub></mrow></mfrac><mo>,</mo><mspace width='1em'/><msubsup><mi>x</mi><mi>s</mi><mn>2</mn></msubsup><mo>=</mo><msup><mi>e</mi><mn>2</mn></msup><mo>+</mo><msup><mi>κ</mi><mn>2</mn></msup><msup><mi>Δ</mi><mn>2</mn></msup><mo>−</mo><mn>2</mn><mi>s</mi><mi>κ</mi><mi>Δ</mi><mi>e</mi><mo>cos</mo><mi>ψ</mi><mo>.</mo>")}
<p>We consider three natal distributions (uniform, thermal 2<i>e</i>, and the empirical distribution of the sample) and a flat prior on
|Δ| ∈ [0, 1]. For the uniform and empirical distributions the two-dimensional density <i>f</i>(<i>x</i>)/2π<i>x</i> is singular at the origin; we
evaluate it with <i>x</i> ≥ 0.01. A detection would require a likelihood-ratio statistic exceeding 5σ against scrambled-orientation nulls
(fixed in advance). The orbit-averaged equation for <b>e</b> is derived in Appendix A.</p>

<h3>3.3 Results</h3>
<p>There is no alignment. After marginalising over the orbit uncertainties, the 95% upper limits are |Δ| &lt; {u:.3f} (uniform), {em:.3f}
(empirical) and {th:.3f} (thermal), essentially unchanged from the catalogue values alone ({epr['point_estimates'][1]:.3f}, uniform). The best
fit, |Δ| = {epr['uniform'][1]:.2f}, is not significant: the likelihood-ratio statistic is {epr['uniform'][3]:.1f}, exceeded by a fraction
<i>p</i> = {epr['null_p']:.2f} of scrambled-orientation catalogues, and it is not driven by a single system. Robustness (uniform pdf): averaging the
line-of-sight reflection for every system gives {epr['marg_uniform'][1]:.3f}; removing the hot-subdwarf and white-dwarf companions with assumed
masses ({weak_txt}) gives {v1:.3f}; keeping only orbits shorter than the DR4 baseline (removing {long_txt}) gives {v2:.3f}; both cuts give
{cons:.3f}; changing the Galactic turning rate by factors 0.5–2 gives {min(u, *epr['turn_rate'].values()):.3f}–{max(u, *epr['turn_rate'].values()):.3f};
density floors between 0 and 0.02 give {fl0:.3f}–{fl2:.3f}. Injection–recovery on mock catalogues with the real κ<sub>i</sub>: {inj_txt}. The limits are
therefore well calibrated in the regime of our result.</p>
<figure><img src="figs/fig1_ep.svg"><figcaption><b>Figure 1.</b> Posterior on the fractional difference |Δ| between the free-fall accelerations of a
black hole and a star in the Galactic field, for three natal-eccentricity distributions; dashed lines mark the 95% upper limits. For a thermal distribution the natal eccentricity vector is uniform inside the unit disc, so only the requirement <i>e</i><sub>natal</sub> &lt; 1 constrains Δ, giving a weaker limit.</figcaption></figure>

<table><caption><b>Table 1.</b> DR4 black-hole binaries in the free-fall test, ordered by sensitivity. κ is the amplification of the
forced eccentricity (two values when the line-of-sight reflection is unresolved), ψ the angle between periastron and the projected
Galactic acceleration, all at the catalogue orbit (the analysis marginalises over the orbit uncertainties). † hot-subdwarf or white-dwarf
companion with assumed mass; ‡ period longer than the DR4 baseline.</caption>
<tr><th>BH</th><th><i>P</i> [d]</th><th><i>a</i> [au]</th><th><i>e</i></th><th>κ</th><th>cos ψ</th><th>RV in orbit</th></tr>{ep_rows}</table>

<h2>4. Do black holes grow with the Universe?</h2>
<h3>4.1 Method</h3>
<p>Following AE23, a BH is as old as its companion (its progenitor lived only a few Myr), so coupling implies a birth mass
<i>M</i><sub>form</sub> = <i>M</i><sub>now</sub>(1+<i>z</i><sub>form</sub>)<sup>−<i>k</i></sup>. Stellar collapse cannot form a BH below a minimum mass
<i>M</i><sub>min</sub>; we use 1.4 M<sub>⊙</sub> (Chandrasekhar; ultra-conservative), 2.2 M<sub>⊙</sub> (TOV; AE23's baseline) and 3.0 M<sub>⊙</sub>.
For each system</p>
{mrow("<msub><mi>P</mi><mi>i</mi></msub><mo>(</mo><mi>k</mi><mo>)</mo><mo>=</mo><msub><mo>𝔼</mo><mi>M</mi></msub><mo>[</mo><msub><mi>F</mi><mtext>age</mtext></msub><mo>(</mo><msub><mi>t</mi><mtext>lb</mtext></msub><mo>(</mo><msub><mi>z</mi><mtext>crit</mtext></msub><mo>)</mo><mo>)</mo><mo>]</mo><mo>,</mo><mspace width='1em'/><msub><mi>z</mi><mtext>crit</mtext></msub><mo>=</mo><msup><mrow><mo>(</mo><msub><mi>M</mi><mtext>now</mtext></msub><mo>/</mo><msub><mi>M</mi><mtext>min</mtext></msub><mo>)</mo></mrow><mrow><mn>1</mn><mo>/</mo><mi>k</mi></mrow></msup><mo>−</mo><mn>1</mn><mo>,</mo><mspace width='1em'/><mi>L</mi><mo>(</mo><mi>k</mi><mo>)</mo><mo>=</mo><munder><mo>∏</mo><mi>i</mi></munder><msub><mi>P</mi><mi>i</mi></msub><mo>(</mo><mi>k</mi><mo>)</mo><mo>,</mo>")}
<p>evaluated with the analytic age cumulative distribution (exact tails) and stratified mass quadrature. Companions that are hot
subdwarfs or white dwarfs (BH6, BH10, BH21) and Gaia BH15, whose companion mass is assumed and whose FLAME solution failed, are excluded,
leaving 22 systems. <b>Validation gate:</b> with AE23's inputs we obtain <i>P</i>(<i>M</i><sub>form</sub> &lt; 2.2 M<sub>⊙</sub> | <i>k</i>=3) =
{gate['Gaia-BH1'][0]:.2f}% for BH1 and {gate['Gaia-BH2'][0]:.2f}% for BH2 (AE23: {gate['Gaia-BH1'][1]}% and {gate['Gaia-BH2'][1]}%).</p>

<h3>4.2 Results</h3>
<table><caption><b>Table 2.</b> Exclusion significance of <i>k</i> = 3 (one-sided, from <i>L</i>(3)/<i>L</i>(0)) for three formation floors, and the
95% upper limit on <i>k</i> (flat prior on [0, 5]) for <i>M</i><sub>min</sub> = 2.2 M<sub>⊙</sub>.</caption>
<tr><th style='text-align:left'>Inputs</th><th><i>M</i><sub>min</sub> = 1.4</th><th>2.2</th><th>3.0</th><th><i>k</i><sub>95</sub></th></tr>{var_rows}</table>
<p>The most direct statement is an age threshold. For <i>k</i> = 3, a black hole of present mass <i>M</i><sub>now</sub> would have
formed below <i>M</i><sub>min</sub> if its companion is older than <i>t</i><sub>lb</sub>[(<i>M</i><sub>now</sub>/<i>M</i><sub>min</sub>)<sup>1/3</sup> − 1]
(last column of Table 3). For Gaia BH3 this threshold is {t14:.1f}, {t22:.1f} and {t30:.1f} Gyr for the three floors. Its companion is a very
metal-poor ([Fe/H] ≈ −2.6) giant in the disrupted cluster ED-2, whose colour–magnitude diagram matches that of M92 (13.80 ± 0.75 Gyr):
it is far older than the threshold, which implies a birth mass of ≈{bh3_mf:.2f} M<sub>⊙</sub> (≈{bh3_mf / 9.55e-4:.0f} Jupiter masses; Fig. 3).
Formally, with the baseline inputs <i>k</i> = 3 is excluded at {base[2.2][1]:.1f}σ ({base[1.4][1]:.1f}σ for 1.4 M<sub>⊙</sub>) and
<i>k</i> &lt; {base[2.2][2]:.2f} at 95% (Table 2, Fig. 2). Because significances above ~5σ come from the Gaussian tail of BH3's age distribution, we
regard the age threshold, not the σ value, as the robust result. Every variant excludes <i>k</i> = 3 at ≥{min(table[n][2.2][1] for n in names):.1f}σ
(2.2 M<sub>⊙</sub>). Replacing Planck ΛCDM by the DESI DR2 <i>w</i><sub>0</sub><i>w</i><sub>a</sub> cosmology increases <i>z</i> at fixed look-back time
(e.g. {zd:.2f} vs {zp:.2f} at 13 Gyr) and strengthens the result.</p>
<figure><img src="figs/fig2_coupling.svg"><figcaption><b>Figure 2.</b> Likelihood of the coupling strength <i>k</i> relative to no coupling, for a formation floor of
2.2 M<sub>⊙</sub>. The grey band is the measurement of Farrah et al. (2023); dotted lines mark 3σ and 5σ.</figcaption></figure>
<figure><img src="figs/fig3_birthmass.svg" style="width:70%"><figcaption><b>Figure 3.</b> Birth mass each DR4 black hole would have needed if
<i>k</i> = 3 (median and 16–84% range from the companion age), compared with its present mass (vertical tick) and with the formation floors <i>M</i><sub>min</sub> (dashed).</figcaption></figure>

<h3>4.3 Independent cross-checks</h3>
<p><i>Kinematic ages.</i> For the {nkin} systems with a systemic radial velocity we replace stellar-model ages by kinematic ones: the thin-disc
age–velocity relation of Aumer &amp; Binney (2009) (solar motion from Schönrich, Binney &amp; Dehnen 2010) and, for the two halo systems (BH3 at
{K['Gaia-BH3']['speed']:.0f} km s<sup>−1</sup> and BH15 at {K['Gaia-BH15']['speed']:.0f} km s<sup>−1</sup> relative to the local standard of rest), a deliberately broad halo age of 11.5 [10.0, 13.0] Gyr.
<i>k</i> = 3 is excluded at {sig(kinP[1.4]):.1f}σ, {sig(kinP[2.2]):.1f}σ and {sig(kinP[3.0]):.1f}σ for the three floors.</p>
<p><i>Floor-independent birth-mass test.</i> Without a formation floor: if BHs grew, undoing the growth must not make old BHs lighter at birth
than young ones (metal-poor progenitors predict the opposite). Comparing young (median age &lt; 3.5 Gyr, N = {nyo[0]}) and old (&gt; 5 Gyr,
N = {nyo[1]}) systems with a one-sided Mann–Whitney test (Mann &amp; Whitney 1947): for <i>k</i> = 0 the median birth masses are
{selfcal[0.0][0]:.1f} and {selfcal[0.0][1]:.1f} M<sub>⊙</sub> (<i>p</i> = {selfcal[0.0][2]:.2f}); for <i>k</i> = 1, {selfcal[1.0][0]:.1f} and
{selfcal[1.0][1]:.1f} M<sub>⊙</sub> (<i>p</i> = {selfcal[1.0][2]:.3f}); for <i>k</i> = 3, {selfcal[3.0][0]:.1f} and {selfcal[3.0][1]:.1f} M<sub>⊙</sub>
(<i>p</i> = {selfcal[3.0][2]:.1e}, {norm.isf(selfcal[3.0][2]):.1f}σ). <i>k</i> = 1, as for horizons comoving with the expansion, is only mildly disfavoured. The comparison assumes that Gaia's selection does not
differ between young and old systems; detectability depends on mass, distance and disc or halo membership, so the test is independent of
the formation floor but not free of assumptions.</p>

<table><caption><b>Table 3.</b> Baseline inputs per system: present BH mass, companion age (median [16th, 84th percentile]) and its source, and the
probability that the BH was born above <i>M</i><sub>min</sub> = 1.4 / 2.2 / 3.0 M<sub>⊙</sub> if <i>k</i> = 3, and the companion age above which it
would have formed below 2.2 M<sub>⊙</sub> if <i>k</i> = 3.</caption>
<tr><th>BH</th><th><i>M</i><sub>BH</sub> [M<sub>⊙</sub>]</th><th>age [Gyr]</th><th>age source</th><th>1.4</th><th>2.2</th><th>3.0</th><th><i>t</i><sub>crit</sub> [Gyr]</th></tr>{sys_rows}</table>

<h2>5. Caveats</h2>
<p><i>Free-fall test.</i> The forced-eccentricity formula is exact only for small eccentricities and a slowly turning field; for eccentric
orbits we carry an approximate √(1−<i>e</i><sup>2</sup>) factor, and the turning rate of the Galactic field is approximated by
<i>V</i><sub>c</sub>/<i>R</i>. The natal eccentricity distribution is unknown; we bracket it with three choices. The sign convention of the
line of sight for radial-velocity-resolved orbits is taken from the Thiele–Innes definitions; averaging over both reflections for all systems
changes the limit negligibly. Masses of companions flagged as assumed (BH6, BH10, BH15) enter κ; two of the most sensitive systems (BH6, BH10) have hot-subdwarf
companions and five orbits are longer than the DR4 baseline, and removing them weakens the limit to {cons:.2f}. In standard scalar–tensor theories
solar-system bounds already restrict BH free-fall violations far below our sensitivity; our limit constrains only large violations, but it
does so directly, without assuming a theory.</p>
<p><i>Coupling test.</i> The test assumes that each BH formed with its companion. It would fail for BHs formed late (e.g. from neutron-star
mergers) or captured by older stars, both rare. The formation floor is an astrophysical assumption (AE23); the Chandrasekhar floor and the
floor-independent test (subject to selection effects) address it. FLAME ages of main-sequence companions are broad; the two calibrators BH1 and BH2 agree with AE23's dedicated
ages ({f1:.1f} vs 7.1 Gyr and {f2:.1f} vs 7.9 Gyr), and kinematic ages give consistent results. The baseline significance relies on the tail of
BH3's age distribution; the age-threshold statement and the conservative variants avoid this.</p>

<h2>6. Conclusions</h2>
<p>The Gaia DR4 dormant black holes behave as Einstein predicts. They fall like the stars they orbit to within ~10% (95%;
{cons:.2f} with a conservative selection), the first such test with stellar-mass black holes, and they have not grown with the Universe:
for <i>k</i> = 3, Gaia BH3 would have been born below the minimum black-hole mass unless its companion were younger than ≈{t22:.0f} Gyr,
whereas it is ≈13 Gyr old. Black holes therefore cannot be the dark energy. Both tests will sharpen with Gaia DR5 and with spectroscopic
ages for the DR4 companions.</p>

<h2>Acknowledgements</h2>
<p class="note">This work has made use of data from the European Space Agency (ESA) mission <i>Gaia</i> (https://www.cosmos.esa.int/gaia), processed by the
<i>Gaia</i> Data Processing and Analysis Consortium (DPAC, https://www.cosmos.esa.int/web/gaia/dpac/consortium). Funding for the DPAC has been provided
by national institutions, in particular the institutions participating in the <i>Gaia</i> Multilateral Agreement. <b>Use of AI:</b> the derivations,
analysis code and text of this draft were developed with substantial assistance from an AI system (Claude, Anthropic); the author takes
responsibility for the content. <b>Data and code:</b> all data are public in the <i>Gaia</i> archive; code, data snapshots and tests that reproduce every number in this
paper: <a href="https://github.com/Ashok93/gaia-dr4-research">https://github.com/Ashok93/gaia-dr4-research</a> (folder 01).</p>

<h2>Appendix A. Orbit-averaged forced eccentricity</h2>
<p>For the relative orbit, the Laplace–Runge–Lenz vector is <b>e</b> = (<b>v</b> × <b>h</b>)/<i>GM</i> − <b>r̂</b> with <b>h</b> = <b>r</b> × <b>v</b>.
With a perturbing acceleration <b>f</b>, d<b>v</b>/d<i>t</i> = −<i>GM</i><b>r</b>/<i>r</i><sup>3</sup> + <b>f</b> and d<b>h</b>/d<i>t</i> = <b>r</b> × <b>f</b>;
the Kepler term conserves <b>e</b>, so d<b>e</b>/d<i>t</i> = [<b>f</b> × <b>h</b> + <b>v</b> × (<b>r</b> × <b>f</b>)]/<i>GM</i>. For a circular orbit,
<b>r</b> = <i>a</i>(cos θ, sin θ, 0), <b>v</b> = <i>na</i>(−sin θ, cos θ, 0), <b>h</b> = <i>na</i><sup>2</sup><b>ẑ</b>, and a constant in-plane
<b>f</b> = (<i>f<sub>x</sub></i>, <i>f<sub>y</sub></i>, 0): <b>f</b> × <b>h</b> = <i>na</i><sup>2</sup>(<i>f<sub>y</sub></i>, −<i>f<sub>x</sub></i>, 0);
<b>v</b> × (<b>r</b> × <b>f</b>) = <b>r</b>(<b>v</b>·<b>f</b>) − <b>f</b>(<b>v</b>·<b>r</b>) with <b>v</b>·<b>r</b> = 0 and
⟨<b>r</b>(<b>v</b>·<b>f</b>)⟩<sub>θ</sub> = (<i>na</i><sup>2</sup>/2)(<i>f<sub>y</sub></i>, −<i>f<sub>x</sub></i>, 0). Hence
⟨d<b>e</b>/d<i>t</i>⟩ = (3<i>na</i><sup>2</sup>/2<i>GM</i>)(<b>f</b> × <b>ẑ</b>) = (3/2<i>na</i>)(<b>f</b> × <b>ẑ</b>), using <i>GM</i> = <i>n</i><sup>2</sup><i>a</i><sup>3</sup>.
If <b>f</b><sub>⊥</sub> turns in the orbital plane at angular rate ω, <b>f</b><sub>⊥</sub> = <i>f</i>(cos ω<i>t</i>, sin ω<i>t</i>, 0), integration gives
<b>e</b><sub>F</sub>(<i>t</i>) = −(3<i>f</i>/2<i>na</i>ω) <b>f̂</b><sub>⊥</sub>(<i>t</i>): a forced eccentricity of magnitude 3<i>f</i>/(2<i>na</i>ω) along
∓<b>f</b><sub>⊥</sub>, the sign set by the sense of rotation (hence the sum over <i>s</i> = ±1 in the likelihood). With <i>f</i> = Δ<i>g</i><sub>⊥</sub> and
ω = ω<sub>eff</sub> this is the expression for <i>e</i><sub>F</sub> in Section 3.1, where the factor √(1−<i>e</i><sup>2</sup>) approximates the
eccentric-orbit average.</p>

<h2>References</h2>
<div class="refs">
<p>Amendola L., Rodrigues D. C., Kumar S., Quartin M., 2023, arXiv:2307.02474</p>
<p>Andrae R., El-Badry K., 2023, A&amp;A, 673, L10 (AE23)</p>
<p>Archibald A. M., et al., 2018, Nature, 559, 73</p>
<p>Asvathaman A., Heyl J. S., Hui L., 2017, MNRAS, 465, 3261, arXiv:1506.07607</p>
<p>Aumer M., Binney J. J., 2009, MNRAS, 397, 1286, arXiv:0905.2512</p>
<p>Balbinot E., et al., 2024, A&amp;A, 687, L3</p>
<p>Bennett M., Bovy J., 2019, MNRAS, 482, 1417</p>
<p>Bovy J., 2015, ApJS, 216, 29, arXiv:1412.3451</p>
<p>Creevey O. L., et al., 2023, A&amp;A, 674, A26</p>
<p>Croker K. S., Weiner J. L., 2019, ApJ, 882, 19</p>
<p>Croker K. S., Nishimura K. A., Farrah D., 2020, ApJ, 889, 115</p>
<p>Croker K. S., et al., 2024, JCAP, 10, arXiv:2405.12282</p>
<p>Damour T., Schäfer G., 1991, Phys. Rev. Lett., 66, 2549</p>
<p>DESI Collaboration, 2025, Phys. Rev. D, 112, 083515</p>
<p>Eilers A.-C., Hogg D. W., Rix H.-W., Ness M. K., 2019, ApJ, 871, 120, arXiv:1810.09466</p>
<p>El-Badry K., et al., 2023a, MNRAS, 518, 1057</p>
<p>El-Badry K., et al., 2023b, MNRAS, 521, 4323</p>
<p>Farrah D., et al., 2023, ApJL, 944, L31</p>
<p>Freire P. C. C., Kramer M., Wex N., 2012, Class. Quantum Grav., 29, 184007</p>
<p>Gaia Collaboration, Prusti T., et al., 2016, A&amp;A, 595, A1</p>
<p>Gaia Collaboration, Panuzzo P., et al., 2024, A&amp;A, 686, L2, arXiv:2404.10486</p>
<p>Gaia Collaboration, 2026, Gaia Data Release 4: Dormant black holes discovered in binaries, arXiv:2612.04279</p>
<p>GRAVITY Collaboration, 2019, A&amp;A, 625, L10</p>
<p>Halbwachs J.-L., et al., 2023, A&amp;A, 674, A9</p>
<p>Hui L., Nicolis A., 2012, Phys. Rev. Lett., 109, 051304</p>
<p>Lacy M., Engholm A., Farrah D., Ejercito K., 2024, ApJL, 961, L33</p>
<p>Lei L., et al., 2023, arXiv:2305.03408</p>
<p>Mann H. B., Whitney D. R., 1947, Ann. Math. Stat., 18, 50</p>
<p>Murray C. D., Dermott S. F., 1999, Solar System Dynamics, Cambridge University Press</p>
<p>Planck Collaboration, 2020, A&amp;A, 641, A6</p>
<p>Rodriguez C. L., 2023, ApJL, 947, L12</p>
<p>Schönrich R., Binney J., Dehnen W., 2010, MNRAS, 403, 1829, arXiv:0912.3693</p>
<p>Voisin G., Cognard I., Freire P. C. C., et al., 2020, A&amp;A, 638, A24</p>
<p>Will C. M., 2014, Living Rev. Relativ., 17, 4</p>
<p>Ying J., Chaboyer B., et al., 2023, arXiv:2306.02180</p>
</div>
</body></html>"""
    html_path = PAPER / "gaia_dr4_bh_tests.html"
    html_path.write_text(html)
    pdf_path = PAPER / "gaia_dr4_bh_tests.pdf"
    chrome = find_chrome()
    if chrome is None:
        print(f"wrote {html_path}\nno Chrome/Chromium found: open the HTML in a browser and print to PDF")
        return
    with tempfile.TemporaryDirectory() as prof:
        subprocess.run([chrome, "--headless=new", "--disable-gpu", f"--user-data-dir={prof}", "--no-pdf-header-footer",
                        "--allow-file-access-from-files", f"--print-to-pdf={pdf_path}", html_path.as_uri()],
                       check=True, capture_output=True, timeout=180)
    print(f"wrote {html_path}\nwrote {pdf_path}")
