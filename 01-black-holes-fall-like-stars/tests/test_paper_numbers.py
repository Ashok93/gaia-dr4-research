"""Regression tests: the analysis reproduces the published validation gate and the paper's headline numbers."""

import numpy as np
import pytest

from gaia_bh_tests import coupling, crosschecks, freefall
from gaia_bh_tests.cosmology import T0, z_at_lookback, z_of_age
from gaia_bh_tests.data import bh_rows, verify


def test_data_snapshots_match_checksums():
    assert verify()
    assert len(bh_rows()) == 26


def test_cosmology():
    assert T0 == pytest.approx(13.80, abs=0.02)
    assert float(z_of_age(10.0)) == pytest.approx(1.71, abs=0.01)
    assert z_at_lookback(13.0) == pytest.approx(float(z_of_age(13.0)), abs=0.02)


def test_gate_reproduces_andrae_el_badry_2023():
    for name, (got, ref) in coupling.gate().items():
        assert abs(got - ref) < 2.0, name


@pytest.fixture(scope="module")
def variants():
    return coupling.variants()


def test_coupling_baseline(variants):
    S = variants["Baseline (AE23 ages for BH1, BH2; ED-2/M92 for BH3; DR4 FLAME otherwise)"]
    assert len(S) == 22
    _, sig22, k95, _ = coupling.k_limits(S, 2.2)
    assert sig22 == pytest.approx(7.5, abs=0.15)
    assert k95 == pytest.approx(1.03, abs=0.02)
    assert coupling.k_limits(S, 1.4)[1] == pytest.approx(5.8, abs=0.15)


def test_coupling_conservative_variants_all_exceed_3_sigma(variants):
    for name, S in variants.items():
        assert coupling.k_limits(S, 2.2)[1] > 3.0, name


def test_crosschecks():
    _, kinP = crosschecks.kinematic_test()
    assert coupling.sigma(kinP[2.2]) == pytest.approx(4.0, abs=0.15)
    res, (ny, no) = crosschecks.birth_mass_test(coupling.systems("best"))
    assert (ny, no) == (5, 13)
    assert res[0.0][2] > 0.3                      # no growth: consistent
    assert res[3.0][2] < 3e-3                     # k = 3: rejected


def test_orbit_vectors_orthonormal():
    from gaia_bh_tests.galaxy import sky_basis
    n, e, r = sky_basis(123.4, -45.6)
    P, Q = freefall.orbit_vectors(37.0, 211.0, 77.0, n, e, r)
    assert abs(P @ Q) < 1e-12 and abs(np.linalg.norm(P) - 1) < 1e-12 and abs(np.linalg.norm(Q) - 1) < 1e-12


def test_freefall_limits_marginalised_over_orbit_uncertainties():
    S = freefall.all_systems()
    e = np.array([s["e"][0] for s in S])
    ups = {k: freefall.summarize(freefall.loglike(S, freefall.make_pdf(k, e)))[1] for k in ("uniform", "empirical", "thermal")}
    assert ups["uniform"] == pytest.approx(0.102, abs=0.004)
    assert ups["empirical"] == pytest.approx(0.092, abs=0.004)
    assert ups["thermal"] == pytest.approx(0.192, abs=0.006)
    conservative = [s for s in S if not (s["weak"] or s["long"])]
    assert freefall.summarize(freefall.loglike(conservative, freefall.make_pdf("uniform")))[1] == pytest.approx(0.144, abs=0.006)


def test_bh3_age_threshold():
    assert coupling.age_threshold(32.70, 2.2) == pytest.approx(9.4, abs=0.1)
    assert coupling.age_threshold(32.70, 1.4) == pytest.approx(10.3, abs=0.1)


def test_freefall_injection_recovery():
    S = freefall.all_systems()
    rng = np.random.default_rng(1)
    pdf = freefall.make_pdf("uniform")
    best = [freefall.summarize(freefall.loglike(freefall.mock(S, 0.1, rng), pdf))[0] for _ in range(60)]
    assert 0.06 < np.median(best) < 0.13
