# 01 · Black holes fall like stars and do not grow with the Universe

**Two tests of fundamental physics with the *Gaia* DR4 dormant black holes.**
Paper (draft, not peer reviewed): [`paper/gaia_dr4_bh_tests.pdf`](paper/gaia_dr4_bh_tests.pdf)

*Gaia* Data Release 4 lists **26 high-confidence dormant black holes** orbiting ordinary stars, each with a full
three-dimensional astrometric orbit. We use them to ask two questions:

| Question | Test | Result |
|---|---|---|
| **Do black holes fall like stars?** (Einstein's equivalence principle) | A free-fall difference Δ between a black hole and its companion in the Galaxy's gravity would stretch wide orbits along the Galactic pull (forced eccentricity, amplified ×1–6 for the DR4 orbits). We look for that alignment in the measured 3D orbit orientations. | **No violation: \|Δ\| < 0.10 (95%)**; 0.18 for the most conservative assumption. To our knowledge the first direct test of the universality of free fall for black holes. |
| **Do black holes grow with the expanding Universe?** (cosmological coupling, *M* ∝ *a*<sup>*k*</sup>; *k* = 3 would make black holes the dark energy) | A black hole is as old as its companion star; growth means it was born lighter, *M*<sub>now</sub>(1+*z*)<sup>−*k*</sup>. Stellar collapse cannot make black holes below ~1.4–3 M<sub>☉</sub>. | ***k* = 3 excluded at 7.5σ**, *k* < 1.03 (95%). Gaia BH3 would have been born at ≈0.04 M<sub>☉</sub> (~45 Jupiter masses). Still ≥3.8σ without BH3, with DR4-only ages, or with only the new DR4 systems; confirmed by kinematic ages (4.0σ) and an assumption-free birth-mass test (3.0σ). |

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
The PDF is printed with headless Chrome/Chromium if installed; otherwise open `paper/gaia_dr4_bh_tests.html` in a browser.

## Validation built in

- **Published-result gate:** the coupling code reproduces Andrae & El-Badry (2023) for Gaia BH1/BH2 (69.93% vs 69.96%, 76.04% vs 76.92%).
- **Injection–recovery:** mock catalogues with a known free-fall violation are recovered without bias (0.05 → 0.045, 0.10 → 0.092, 0.20 → 0.188).
- **Null tests:** scrambled orbit orientations give the same statistic as the data (p = 0.49).
- **Robustness:** natal-eccentricity assumptions, line-of-sight reflections, Galactic turning rate, conservative ages for BH3,
  kinematic instead of stellar-model ages, and Planck vs DESI DR2 cosmology.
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
  crosschecks.py  kinematic ages, assumption-free birth-mass test
  figures.py      paper figures
  paper.py        builds the paper; every number is computed, none typed
  cli.py          `gaia-bh` command
tests/            regression tests
data/             DR4 query snapshots, SHA256SUMS, provenance (below)
paper/            PDF, HTML source, figures
```

## Data provenance

- `data/bh_two_body_orbit.csv` — `SELECT * FROM gaiadr4.bh_two_body_orbit` (all 126 rows; the analysis uses the 26 with `confidence_level = 1`).
- `data/ap_xp_bh_companions.csv` — FLAME ages and related parameters from `gaiadr4.ap_xp` for those 26 sources (query in `data.py`).
- Literature inputs (in `coupling.py`): Andrae & El-Badry (2023) ages for BH1/BH2; Gaia BH3 mass (Gaia Collaboration, Panuzzo et al. 2024)
  and the age of its parent cluster ED-2 ≈ M92, 13.80 ± 0.75 Gyr (Balbinot et al. 2024; Ying et al. 2023).

## Caveats

Not peer reviewed. The free-fall formula is exact for small eccentricities and approximate for eccentric orbits; natal eccentricities
are unknown (three bracketing choices). The coupling test assumes each black hole formed together with its companion and a minimum
birth mass (addressed by the Chandrasekhar floor and the assumption-free test); FLAME ages of main-sequence stars are broad. Details in §5 of the paper.

## Credits

This work has made use of data from the European Space Agency (ESA) mission *Gaia* (https://www.cosmos.esa.int/gaia), processed by the
*Gaia* Data Processing and Analysis Consortium (DPAC, https://www.cosmos.esa.int/web/gaia/dpac/consortium). Funding for the DPAC has
been provided by national institutions, in particular the institutions participating in the *Gaia* Multilateral Agreement.

**Use of AI:** the derivations, analysis code and text were developed with substantial assistance from an AI system (Claude, Anthropic);
the author takes responsibility for the content.

Cite via [`CITATION.cff`](CITATION.cff). Code: MIT licence.
