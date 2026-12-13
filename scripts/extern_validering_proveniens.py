#!/usr/bin/env python3
"""Store the mean and sd over seeds that docs/extern_validering_resultat.md reports.

The document's results table gives mean and standard deviation across the three seeds in
`external_validation_20261122-223949.json`, which stores the per-seed values but not their
summary. The figures `+0.459`, `0.010`, `-0.004`, `-0.008` and `0.028` therefore had no
stored source and could not be checked.

    .venv/bin/python -u scripts/extern_validering_proveniens.py
"""

from __future__ import annotations

import datetime as dt
import json
import subprocess
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from otoswitch import jsonio  # noqa: E402

KALLA = ROOT / "results" / "external_validation_20261122-223949.json"
ARMAR = ("huvudsignal", "kontroll_naiv", "kontroll_fel_kontrast", "kontroll_gc")


def main() -> int:
    d = json.loads(KALLA.read_text())
    per_seed = d["per_seed"]
    if len(per_seed) != 3:
        raise SystemExit(f"vantade 3 fron, fick {len(per_seed)}")

    ut: dict[str, dict[str, float | list[float]]] = {}
    for arm in ARMAR:
        v = [float(s[arm]) for s in per_seed]
        ut[arm] = {"per_seed": v, "mean": float(np.mean(v)),
                   "sd": float(np.std(v, ddof=1))}
        print(f"  {arm:24} medel {np.mean(v):+.4f}  sd {np.std(v, ddof=1):.4f}")

    # The document's headline is +0.459 with sd 0.010; refuse to write if that moved.
    h = ut["huvudsignal"]
    if round(float(h["mean"]), 3) != 0.459 or round(float(h["sd"]), 3) != 0.010:
        raise SystemExit(f"huvudsignalen stammer inte mot dokumentet: {h}")

    stamp = dt.datetime.now(dt.UTC).strftime("%Y%m%d-%H%M%S")
    out = ROOT / "results" / f"extern_validering_proveniens_{stamp}.json"
    out.write_text(jsonio.dumps({
        "analysis": "extern_validering_proveniens",
        "purpose": ("store the across-seed mean and sd that the result document reports; "
                    "the source file stores only the per-seed values"),
        "source": KALLA.name,
        "geo_series": "GSE157398",
        "contains_alphagenome_output": False,
        "git_commit": subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                                     capture_output=True, text=True).stdout.strip(),
        "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
        "n_seeds": len(per_seed),
        "across_seeds": ut,
    }))
    print(f"\nresultat: {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
