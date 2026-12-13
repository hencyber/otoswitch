#!/usr/bin/env python3
"""Reproduce the per-stratum figures in docs/urval_resultat.md from the tracked source.

`scripts/urval.py` printed the per-stratum medians of the selected candidates to stdout
without storing them, so the document's table could not be reconciled from the record. This
replays the pre-registered ordering on the tracked CSV and stores what it finds, giving those
figures a provenance without re-running the original selection.

The script change to urval.py applies only to future runs; this covers the 2026-11-30 run.

    .venv/bin/python -u scripts/verifiera_urval_proveniens.py
"""

from __future__ import annotations

import datetime as dt
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from otoswitch import jsonio  # noqa: E402

KALLA = ROOT / "results" / "ap3" / "godkanda_20261130-180317.csv"
FACIT = ROOT / "results" / "urval_20261130-180404.json"
STRATA = (1, 2, 3)
PER_STRATUM = 10
TARGET = 30
ORDNING = ["margin", "dsox", "a5", "seq_sha"]
STIGANDE = [False, False, True, True]


def main() -> int:
    df = pd.read_csv(KALLA)
    df["margin"] = df.a3 - df.a3_need
    df["seq_sha"] = [hashlib.sha256(s.encode()).hexdigest() for s in df.seq]
    sizes = {k: int((df.n_sox == k).sum()) for k in STRATA}

    valda = []
    for k in STRATA:
        s = df[df.n_sox == k].sort_values(ORDNING, ascending=STIGANDE)
        t = s.head(min(PER_STRATUM, len(s))).copy()
        t["stratum"] = k
        valda.append(t)
    sel = pd.concat(valda, ignore_index=True)
    brist = TARGET - len(sel)
    if brist > 0:
        storst = max(sizes, key=lambda k: sizes[k])
        rest = df[(df.n_sox == storst) & ~df.seq_sha.isin(sel.seq_sha)]
        f = rest.sort_values(ORDNING, ascending=STIGANDE).head(brist).copy()
        f["stratum"] = storst
        sel = pd.concat([sel, f], ignore_index=True)

    per = {str(k): {
        "n_selected": int((sel.stratum == k).sum()),
        "median_margin": float(sel.loc[sel.stratum == k, "margin"].median()),
        "median_a1": float(sel.loc[sel.stratum == k, "a1"].median()),
    } for k in STRATA}

    facit = json.loads(FACIT.read_text())
    total = float(sel.margin.median())
    stammer = {
        "strata_sizes": sizes == {int(k): v for k, v in facit["strata_sizes"].items()},
        "selected_per_stratum": {str(k): per[str(k)]["n_selected"] for k in STRATA}
        == facit["selected_per_stratum"],
        "median_margin_selection": abs(total - facit["median_margin_selection"]) < 1e-9,
        "n_qualified": len(df) == facit["n_qualified"],
    }
    for k in STRATA:
        print(f"  stratum {k}: n={per[str(k)]['n_selected']:3}  "
              f"marginal {per[str(k)]['median_margin']:+.4f}  "
              f"A1 {per[str(k)]['median_a1']:+.4f}")
    print(f"\n  total medianmarginal: {total:.6f}  "
          f"lagrad: {facit['median_margin_selection']:.6f}")
    for k, v in stammer.items():
        print(f"  {'OK  ' if v else 'FEL '} {k}")
    if not all(stammer.values()):
        raise SystemExit("reproduktionen stammer inte mot den lagrade korningen")

    stamp = dt.datetime.now(dt.UTC).strftime("%Y%m%d-%H%M%S")
    ut = ROOT / "results" / f"urval_proveniens_{stamp}.json"
    ut.write_text(jsonio.dumps({
        "analysis": "urval_proveniens",
        "purpose": ("give the per-stratum figures in docs/urval_resultat.md a stored "
                    "provenance; urval.py printed them without storing them"),
        "source_csv": str(KALLA.relative_to(ROOT)),
        "source_sha256": hashlib.sha256(KALLA.read_bytes()).hexdigest(),
        "reproduces_run": FACIT.name,
        "contains_alphagenome_output": False,
        "git_commit": subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                                     capture_output=True, text=True).stdout.strip(),
        "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
        "n_qualified": int(len(df)),
        "strata_sizes": {str(k): v for k, v in sizes.items()},
        "per_stratum_figures": per,
        "median_margin_selection": total,
        "agrees_with_stored_run": stammer,
    }))
    print(f"\nresultat: {ut}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
