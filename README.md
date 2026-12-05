# Gaia DR4 research

Findings from *Gaia* Data Release 4 — **one folder per finding**, each a self-contained, reproducible project
(pinned [uv](https://docs.astral.sh/uv/) environment, tests, data provenance) with its own research paper.

| # | Finding | Headline result | Paper | DOI |
|---|---|---|---|---|
| 01 | [Black holes fall like stars and do not grow with the Universe](01-black-holes-fall-like-stars/) | Black holes fall like stars: \|Δ\| < 0.10 (95%), first such test with stellar-mass black holes. Black holes do not grow with the Universe: for *k* = 3 ("black holes are the dark energy"), Gaia BH3 would have been born below the minimum black-hole mass. | [PDF](01-black-holes-fall-like-stars/paper/gaia_dr4_bh_tests.pdf) | [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24875362.svg)](https://doi.org/10.5281/zenodo.24875362) |

Each folder runs on its own:

```bash
cd 01-black-holes-fall-like-stars
uv sync && uv run gaia-bh all && uv run pytest
```

Papers are drafts and not peer reviewed. This work has made use of data from the European Space Agency (ESA) mission *Gaia*
(https://www.cosmos.esa.int/gaia), processed by the *Gaia* Data Processing and Analysis Consortium (DPAC,
https://www.cosmos.esa.int/web/gaia/dpac/consortium). Analyses were developed with AI assistance (Claude, Anthropic); see each folder.

Code: MIT licence (see [LICENSE](LICENSE)).
