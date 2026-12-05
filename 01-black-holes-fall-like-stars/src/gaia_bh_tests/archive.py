"""Asynchronous TAP queries to the ESA Gaia archive, written to a fixed output file (re-runs reuse the file)."""

from __future__ import annotations

import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

TAP = "https://gea.esac.esa.int/tap-server/tap"
UWS = "{http://www.ivoa.net/xml/UWS/v1.0}"
MAXREC = 2_000_000          # the archive truncates at 50,000 rows unless MAXREC is raised


def query(adql: str, out: Path, poll: float = 5.0, force: bool = False) -> Path:
    """Run ``adql`` as an asynchronous TAP job and save the CSV result to ``out``."""
    if out.exists() and not force:
        return out
    body = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "PHASE": "RUN",
                                   "MAXREC": str(MAXREC), "QUERY": adql}).encode()
    job = urllib.request.urlopen(urllib.request.Request(f"{TAP}/async", data=body), timeout=120).geturl()
    while True:
        phase = urllib.request.urlopen(f"{job}/phase", timeout=60).read().decode().strip()
        if phase == "COMPLETED":
            break
        if phase in ("ERROR", "ABORTED"):
            err = urllib.request.urlopen(job, timeout=60).read().decode()
            raise RuntimeError(f"Gaia job {phase}: {ET.fromstring(err).findtext(f'.//{UWS}message') or err[:500]}")
        time.sleep(poll)
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_suffix(".part")
    with urllib.request.urlopen(f"{job}/results/result", timeout=600) as r, open(tmp, "wb") as f:
        while chunk := r.read(1 << 20):
            f.write(chunk)
    tmp.rename(out)
    return out
