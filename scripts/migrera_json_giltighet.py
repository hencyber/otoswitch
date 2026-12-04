#!/usr/bin/env python3
"""One-off migration: make every tracked result JSON readable by a strict parser.

Python writes `NaN` / `Infinity` / `-Infinity` as bare literals. Python and jq accept
them; `JSON.parse` does not, and neither does any other standards-conforming reader. Five
tracked provenance files in this public repository could therefore not be loaded by a
reviewer using a browser tool or a JS notebook (measured 2026-12-04).

This script rewrites only those non-finite literals as `null`, which is JSON's own way of
expressing "no value" and is exactly what they mean here: an odds ratio computed with zero
background hits, or a correlation that is undefined because one input is constant.

**No finite number is altered.** The script verifies that itself: it reloads the file and
asserts that every finite value is bit-identical to the original, and that the only
differences are non-finite -> null. The sha256 before and after each file is printed and
recorded in `docs/decisions.md`, so the change is auditable rather than silent.

    .venv/bin/python -u scripts/migrera_json_giltighet.py --dry-run
    .venv/bin/python -u scripts/migrera_json_giltighet.py
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import subprocess
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from otoswitch.jsonio import ar_strikt_giltig, dumps  # noqa: E402


def sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def samma_utom_icke_finita(gammal: Any, ny: Any, sti: str = "") -> list[str]:
    """Every difference between the two trees, as paths. Empty list means faithful."""
    fel: list[str] = []
    if isinstance(gammal, dict):
        if not isinstance(ny, dict) or gammal.keys() != ny.keys():
            return [sti or "<rot>"]
        for k in gammal:
            fel += samma_utom_icke_finita(gammal[k], ny[k], f"{sti}.{k}")
        return fel
    if isinstance(gammal, list):
        if not isinstance(ny, list) or len(gammal) != len(ny):
            return [sti or "<rot>"]
        for i, (a, b) in enumerate(zip(gammal, ny, strict=True)):
            fel += samma_utom_icke_finita(a, b, f"{sti}[{i}]")
        return fel
    if isinstance(gammal, float) and not math.isfinite(gammal):
        return [] if ny is None else [sti]
    # Allt ovrigt maste vara bitidentiskt, inte "ungefar lika".
    if type(gammal) is not type(ny) or gammal != ny:
        return [sti]
    return []


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    spar = subprocess.run(["git", "ls-files", "results/"], cwd=ROOT,
                          capture_output=True, text=True, check=True).stdout.split()
    filer = [ROOT / f for f in spar if f.endswith(".json")]
    trasiga = [p for p in filer if not ar_strikt_giltig(p)]
    print(f"tracked result JSON: {len(filer)}   not strictly valid: {len(trasiga)}")
    for p in trasiga:
        print(f"  {p.relative_to(ROOT)}")
    if args.dry_run:
        print("\n--dry-run: nothing written.")
        return 0
    if not trasiga:
        print("\nNothing to do.")
        return 0

    print()
    for p in trasiga:
        fore = sha256(p)
        gammal = json.loads(p.read_text(encoding="utf-8"))   # Python accepterar literalerna
        ny_text = dumps(gammal)
        ny = json.loads(ny_text)
        avvik = samma_utom_icke_finita(gammal, ny)
        if avvik:
            raise SystemExit(f"{p.name}: migration would change {len(avvik)} finite "
                             f"value(s), e.g. {avvik[:3]} - aborting, nothing written")
        n_icke_finita = sum(1 for _ in _rakna(gammal))
        p.write_text(ny_text, encoding="utf-8")
        if not ar_strikt_giltig(p):
            raise SystemExit(f"{p.name}: still not strictly valid after rewrite")
        print(f"{p.relative_to(ROOT)}")
        print(f"   non-finite -> null: {n_icke_finita}")
        print(f"   sha256 before: {fore}")
        print(f"   sha256 after:  {sha256(p)}")
    return 0


def _rakna(obj: Any):
    if isinstance(obj, float):
        if not math.isfinite(obj):
            yield obj
    elif isinstance(obj, dict):
        for v in obj.values():
            yield from _rakna(v)
    elif isinstance(obj, (list, tuple)):
        for v in obj:
            yield from _rakna(v)


if __name__ == "__main__":
    sys.exit(main())
