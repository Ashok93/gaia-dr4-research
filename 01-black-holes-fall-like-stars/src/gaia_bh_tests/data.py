"""Gaia DR4 inputs: the dormant black-hole table and the companions' astrophysical parameters.

Snapshots of both query results ship in ``data/`` (with SHA-256 checksums) so the analysis is reproducible
offline; ``fetch(force=True)`` re-downloads them from the ESA Gaia archive with the exact ADQL below.
"""

from __future__ import annotations

import csv
import hashlib
from pathlib import Path

from .archive import query

DATA = Path(__file__).resolve().parents[2] / "data"
BH_FILE = DATA / "bh_two_body_orbit.csv"
AP_FILE = DATA / "ap_xp_bh_companions.csv"
ADQL_BH = "SELECT * FROM gaiadr4.bh_two_body_orbit"
AP_COLS = ["source_id", "age_flame", "age_flame_lower", "age_flame_upper", "mass_flame", "mass_flame_lower",
           "mass_flame_upper", "evolstage_flame", "mh_gspphot", "mh_gspphot_lower", "mh_gspphot_upper",
           "logg_gspphot", "teff_gspphot", "age_gspphot", "age_gspphot_lower", "age_gspphot_upper", "mass_gspphot"]


def adql_ap(source_ids: list[str]) -> str:
    cols = ", ".join(f"x.{c}" for c in AP_COLS)
    return f"SELECT {cols} FROM gaiadr4.ap_xp AS x WHERE x.source_id IN ({','.join(source_ids)})"


def fetch(force: bool = False) -> None:
    """Download (or reuse) the two input tables."""
    query(ADQL_BH, BH_FILE, force=force)
    ids = [r["source_id"] for r in bh_rows()]
    query(adql_ap(ids), AP_FILE, force=force)


def bh_rows(confidence: str = "1") -> list[dict]:
    """Rows of gaiadr4.bh_two_body_orbit with the given confidence level (1 = high confidence, 26 systems)."""
    return [r for r in csv.DictReader(open(BH_FILE)) if r["confidence_level"] == confidence]


def ap_xp() -> dict[str, dict]:
    return {r["source_id"]: r for r in csv.DictReader(open(AP_FILE))}


def verify() -> bool:
    """Check the shipped snapshots against data/SHA256SUMS."""
    ok = True
    for line in open(DATA / "SHA256SUMS"):
        digest, name = line.split()
        ok &= hashlib.sha256((DATA / name).read_bytes()).hexdigest() == digest
    return ok
