# 01 · Black holes fall like stars and do not grow with the Universe

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24875362.svg)](https://doi.org/10.5281/zenodo.24875362)

**Two tests of gravity with the *Gaia* DR4 dormant black holes.**
Paper (MNRAS format; draft, not peer reviewed): [`paper/gaia_dr4_bh_tests.pdf`](paper/gaia_dr4_bh_tests.pdf) · LaTeX source: [`paper/gaia_dr4_bh_tests.tex`](paper/gaia_dr4_bh_tests.tex)

*Gaia* Data Release 4 lists **26 high-confidence dormant black holes** orbiting ordinary stars, each with a full
three-dimensional astrometric orbit. We use them to ask two questions:

| Question | Test | Result |
|---|---|---|
| **Do black holes fall like stars?** (Einstein's equivalence principle) | A free-fall difference Δ between a black hole and its companion in the Galaxy's gravity would stretch wide orbits along the Galactic pull (forced eccentricity, amplified ×1–6 for the DR4 orbits). We look for that alignment in the measured 3D orbit orientations. | **No violation: \|Δ\| < 0.10 (95%)**, marginalised over orbit uncertainties; 0.14 after removing systems with assumed companion masses or periods longer than the DR4 baseline. First such test with *stellar-mass* black holes, 5–7× tighter than the supermassive-black-hole bound (Asvathaman, Heyl & Hui 2017), though far weaker than theory-specific indirect limits. |
| **Do black holes grow with the expanding Universe?** (cosmological coupling, *M* ∝ *a*<sup>*k*</sup>; *k* = 3 would make black holes the dark energy) | A black hole is as old as its companion star; growth means it was born lighter, *M*<sub>now</sub>(1+*z*)<sup>−*k*</sup>. Stellar collapse cannot make black holes below ~1.4–3 M<sub>☉</sub>. | **For *k* = 3, Gaia BH3 (32.7 M<sub>☉</sub>) would have formed below 2.2 M<sub>☉</sub> if its companion is older than 9.4 Gyr** (10.3 Gyr for 1.4 M<sub>☉</sub>); the companion, in the ≈13.8 Gyr-old, M92-like cluster ED-2, is far older (birth mass ≈0.04 M<sub>☉</sub>). Formally *k* = 3 is excluded at 7.5σ, *k* < 1.03 (95%), but that σ rests on the tail of BH3's age distribution; ≥3.8σ without BH3, with DR4-only ages, or with only the new DR4 systems; kinematic ages 4.0σ; floor-independent birth-mass test 3.0σ. |

<p align="center">
  <img src="paper/figs/fig1_ep.svg" width="48%" alt="Posterior on the free-fall difference between black holes and stars">
  <img src="paper/figs/fig2_coupling.svg" width="48%" alt="Likelihood of the cosmological coupling strength k">
</p>

## Reproduce everything

Requires [uv](https://docs.astral.sh/uv/) (it installs the pinned Python 3.12 and packages into a local `.venv`).

```bash
uv sync                  # pinned environment (uv.lock)
uv run gaia-bh all       # verify data → free-fall test → coupling test → cross-checks → rebuild the paper
uv run pytest            # regression tests: the published gate and every headline number
```

Individual steps: `uv run gaia-bh {verify,freefall,coupling,crosschecks,paper}`; re-download the inputs from the
ESA archive with `uv run gaia-bh fetch --force`. The full pipeline runs in under a minute on a laptop.
The paper is generated as LaTeX (MNRAS class) with every number filled in by the code, and compiled with
[tectonic](https://tectonic-typesetting.github.io) if installed (`brew install tectonic`); otherwise compile the `.tex` with any LaTeX distribution.

## Validation built in

- **Published-result gate:** the coupling code reproduces Andrae & El-Badry (2023) for Gaia BH1/BH2 (69.93% vs 69.96%, 76.04% vs 76.92%).
- **Orbit uncertainties propagated:** each system's likelihood is averaged over 256 draws of (e, ω, Ω, i, P, masses, parallax) from the DR4 errors.
- **Injection–recovery:** mock catalogues with a known free-fall violation are recovered without bias (0.05 → 0.043, 0.10 → 0.087, 0.20 → 0.184).
- **Null tests:** the weak best-fit preference (Δ ≈ 0.03) is not significant: scrambled orientations give a larger statistic in 9% of cases.
- **Robustness:** natal-eccentricity assumptions, line-of-sight reflections, removing hot-subdwarf companions and orbits longer than
  the DR4 baseline, Galactic turning rate, density floor, conservative ages for BH3, kinematic instead of stellar-model ages,
  and Planck vs DESI DR2 cosmology.
- Exact (analytic) age-distribution tails and deterministic mass quadrature: no Monte-Carlo noise in the significances.

## Layout

```
src/gaia_bh_tests/
  archive.py      asynchronous ESA Gaia archive (TAP) queries
  data.py         DR4 inputs + checksummed snapshots
  cosmology.py    look-back time (Planck 2018; DESI w0wa comparison)
  ages.py         age distributions with exact tails
  galaxy.py       ICRS→Galactic, space velocities, Milky Way gravitational acceleration
  freefall.py     test 1 — forced-eccentricity likelihood, injections, nulls
  coupling.py     test 2 — formation-floor likelihood, published-result gate, variants
  crosschecks.py  kinematic ages, floor-independent birth-mass test
  figures.py      paper figures
  paper.py        fills every number into paper_template.tex (MNRAS) and compiles it
  paper_template.tex  the paper's LaTeX source with @@placeholders@@
  cli.py          `gaia-bh` command
tests/            regression tests
data/             DR4 query snapshots, SHA256SUMS, provenance (below)
paper/            PDF, generated LaTeX, refs.bib (verified references), figures (PDF + SVG)
```

## Data provenance

- `data/bh_two_body_orbit.csv` — `SELECT * FROM gaiadr4.bh_two_body_orbit` (all 126 rows; the analysis uses the 26 with `confidence_level = 1`).
- `data/ap_xp_bh_companions.csv` — FLAME ages and related parameters from `gaiadr4.ap_xp` for those 26 sources (query in `data.py`).
- Literature inputs (in `coupling.py`): Andrae & El-Badry (2023) ages for BH1/BH2; Gaia BH3 mass (Gaia Collaboration, Panuzzo et al. 2024)
  and the age of its parent cluster ED-2 ≈ M92, 13.80 ± 0.75 Gyr (Balbinot et al. 2024; Ying et al. 2023).

## Caveats

Not peer reviewed. The free-fall formula is exact for small eccentricities and approximate for eccentric orbits (derivation in Appendix A);
natal eccentricities are unknown (three bracketing choices); the bound is weak compared with theory-specific indirect limits. The coupling
test assumes each black hole formed together with its companion and a minimum birth mass (addressed by the Chandrasekhar floor and the
floor-independent test, which is itself subject to selection effects); FLAME ages of main-sequence stars are broad. Details in §5 of the paper.

## Credits

This work has made use of data from the European Space Agency (ESA) mission *Gaia* (https://www.cosmos.esa.int/gaia), processed by the
*Gaia* Data Processing and Analysis Consortium (DPAC, https://www.cosmos.esa.int/web/gaia/dpac/consortium). Funding for the DPAC has
been provided by national institutions, in particular the institutions participating in the *Gaia* Multilateral Agreement.

**Use of AI:** the derivations, analysis code and text were developed with substantial assistance from an AI system (Claude, Anthropic);
the author takes responsibility for the content.

**Cite as:** Muralidharan, A. (2026). *Black holes fall like stars and do not grow with the Universe: two tests with the Gaia DR4 dormant black holes.* Zenodo. https://doi.org/10.5281/zenodo.24875362 (all versions; v1.0: [10.5281/zenodo.24875363](https://doi.org/10.5281/zenodo.24875363), v1.1: [10.5281/zenodo.24876016](https://doi.org/10.5281/zenodo.24876016); see also [`CITATION.cff`](CITATION.cff)). Code: MIT licence.
