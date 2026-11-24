#!/usr/bin/env python3
"""Kör de förregistrerade kriterierna K0-K4 ur docs/experiment_som_saknas.md.

Experimentet finns inte än. Skriptet gör tre saker:

1. Rapporterar vilka kriterier som ar **utvarderingsbara** med den data som finns.
2. Kör dem som är det. **K0 går att köra i dag** - den behöver bara H3K27ac vid P1 SC
   och P1 HC, som finns i GSE150010. Det är en genomgående validering av hela kedjan
   på verklig data.
3. Står klar att köra K1-K4 utan en rad ny kod när H3K27ac vid P6 och P21 finns.

Det är poängen med att förregistrera: analysen är byggd och testad innan datan finns,
så ingen tröskel kan påverkas av att man sett siffrorna.

    python scripts/run_experiment_criteria.py
    python scripts/run_experiment_criteria.py --data mitt_experiment.json
"""

from __future__ import annotations

import argparse
import datetime as dt
import gzip
import json
import subprocess
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from otoswitch import config as C  # noqa: E402
from otoswitch.criteria import (  # noqa: E402
    k0_celltype_control,
    k1_loses_h3k27ac,
    k2_specific_vs_background,
    k3_p6_carries_effect,
    k4_canonical_elements,
    verdict,
)
from otoswitch.maturity import log_change  # noqa: E402

PREREG_DOC = "docs/experiment_som_saknas.md"
BIN = 100
N_BOOT = 1_000

# Det som finns i dag: H3K27ac vid P1, ur GSE150010. Filnamnen ar GEO:s egna.
AVAILABLE = {
    "P1SC": ["GSM4519372_P1SC_H3K27ac_1.narrowPeak.gz",
             "GSM4519373_P1SC_H3K27ac_2.narrowPeak.gz"],
    "P1HC": ["GSM4519355_P1HC_H3K27ac_1.narrowPeak.gz",
             "GSM4519356_P1HC_H3K27ac_2.narrowPeak.gz"],
    # "P6SC": [...],   <- experimentet; nar dessa finns kors K1-K4 automatiskt
    # "P21SC": [...],
}
HISTONE_DIR = ROOT / "data" / "raw" / "GSE150010_histones"

CANONICAL = {"Eh5": ("chr6", 64_910_151, 64_911_247),
             "Eh7": ("chr6", 64_917_064, 64_917_690),
             "Eh1": ("chr6", 64_733_919, 64_735_537),
             "Eh3": ("chr6", 64_822_805, 64_823_797)}


def load(fn: str) -> tuple[dict[str, np.ndarray], float]:
    by: dict[str, list] = {}
    tot = cnt = 0
    with gzip.open(HISTONE_DIR / fn, "rt") as fh:
        for line in fh:
            f = line.split("\t")
            s = float(f[6])
            tot += s
            cnt += 1
            by.setdefault(f[0], []).append((int(f[1]), int(f[2]), s))
    return {c: np.array(v) for c, v in by.items()}, tot / max(cnt, 1)


def score(stage: str, c: str, a: int, b: int, cache: dict) -> float:
    vals = []
    for fn in AVAILABLE[stage]:
        if fn not in cache:
            cache[fn] = load(fn)
        arrays, gscale = cache[fn]
        arr = arrays.get(c)
        if arr is None:
            vals.append(0.0)
            continue
        n = max(1, (b - a) // BIN)
        prof = np.zeros(n)
        m = (arr[:, 1] > a) & (arr[:, 0] < b)
        for s, e, v in arr[m]:
            lo = max(0, int((s - a) // BIN))
            hi = min(n, int(-(-(e - a) // BIN)))
            if hi > lo:
                np.maximum(prof[lo:hi], v, out=prof[lo:hi])
        vals.append(float(prof.mean() / gscale))
    return float(np.mean(vals))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", type=Path,
                    help="JSON med stadium -> filista for nytt experiment")
    args = ap.parse_args()
    rng = np.random.default_rng(C.RANDOM_SEED)

    if args.data:
        AVAILABLE.update(json.loads(args.data.read_text()))

    print(f"Kriterier ur {PREREG_DOC}\n")
    have = set(AVAILABLE)
    print(f"tillgangliga stadier: {sorted(have)}")

    needs = {"K0": {"P1SC", "P1HC"}, "K1": {"P1SC", "P6SC"},
             "K2": {"P1SC", "P6SC"}, "K3": {"P1SC", "P6SC", "P21SC"},
             "K4": {"P1SC", "P6SC"}}
    evaluable = {k: v <= have for k, v in needs.items()}
    print(f"\n{'kriterium':6} {'kraver':28} utvarderingsbart")
    for k, v in needs.items():
        print(f"  {k:4} {','.join(sorted(v)):28} "
              f"{'JA' if evaluable[k] else 'nej - saknar ' + ','.join(sorted(v - have))}")

    peaks = [tuple(x.split("\t")) for x in
             (ROOT / "data" / "processed" / "klass2_lika_toppar.bed")
             .read_text().strip().split("\n")]
    peaks = [(c, int(a), int(b)) for c, a, b in peaks]
    print(f"\nklass 2-lika toppar: {len(peaks)}")

    cache: dict = {}
    outcomes = []

    if evaluable["K0"]:
        print("\n" + "=" * 68 + "\nK0 pa verklig data (GSE150010 H3K27ac, P1)\n"
              + "=" * 68)
        ratios = np.array([
            log_change(score("P1SC", c, a, b, cache), score("P1HC", c, a, b, cache))
            for c, a, b in peaks])
        per_el = {nm: log_change(score("P1SC", *r, cache), score("P1HC", *r, cache))
                  for nm, r in CANONICAL.items()}
        o = k0_celltype_control(ratios, per_el)
        outcomes.append(o)
        print(f"  {len(peaks)} toppar, median log2(P1SC/P1HC) = {o.value:+.4f}")
        print(f"  {'element':8} {'klass':6} {'log2(SC/HC)':>12}")
        for nm, v in per_el.items():
            kl = 2 if nm in ("Eh5", "Eh7") else 1
            print(f"  {nm:8} {kl:6} {v:12.3f}")
        print(f"\n  {o}")
        print("  Forvantat (var tidigare matning): Eh5 +3,55 · Eh7 +4,14 · "
              "Eh1 -4,09 · Eh3 -8,84")

    pending = [k for k, v in evaluable.items() if not v]
    if pending:
        print(f"\n{'=' * 68}")
        print(f"K1-K4 vantar pa experimentet: {', '.join(pending)}")
        print("Koden ar byggd och testad (tests/test_criteria.py, 29 tester).")
        print("Nar H3K27ac vid P6 och P21 finns kors de utan en rad ny kod:")
        print("  python scripts/run_experiment_criteria.py --data nytt.json")
    else:
        print("\n" + "=" * 68 + "\nK1-K4\n" + "=" * 68)
        l2_p6 = np.array([log_change(score("P1SC", c, a, b, cache),
                                     score("P6SC", c, a, b, cache))
                          for c, a, b in peaks])
        outcomes.append(k1_loses_h3k27ac(l2_p6, rng, N_BOOT))
        bg_path = ROOT / "data" / "processed" / "klass2_bakgrund.bed"
        if bg_path.exists():
            bg = [(c, int(a), int(b)) for c, a, b in
                  (x.split("\t") for x in bg_path.read_text().strip().split("\n"))]
            l2_bg = np.array([log_change(score("P1SC", c, a, b, cache),
                                         score("P6SC", c, a, b, cache))
                              for c, a, b in bg])
            outcomes.append(k2_specific_vs_background(l2_p6, l2_bg, rng, N_BOOT))
        if "P21SC" in have:
            outcomes.append(k3_p6_carries_effect(
                np.array([score("P1SC", c, a, b, cache) for c, a, b in peaks]),
                np.array([score("P6SC", c, a, b, cache) for c, a, b in peaks]),
                np.array([score("P21SC", c, a, b, cache) for c, a, b in peaks])))
        per_el = {nm: log_change(score("P1SC", *r, cache), score("P6SC", *r, cache))
                  for nm, r in CANONICAL.items() if nm in ("Eh5", "Eh7")}
        outcomes.append(k4_canonical_elements(float(np.median(l2_p6)), per_el))
        for o in outcomes[1:]:
            print(f"  {o}")

    print(f"\n{'-' * 68}\nUtfall: {verdict(outcomes)}")
    print("\nMisslyckandescenarier (regel 13):")
    for o in outcomes:
        print(f"  {o.name}: {o.failure_scenario}")

    out = {"test": "Forregistrerade kriterier K0-K4", "prereg_doc": PREREG_DOC,
           "git_commit": subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                                        capture_output=True, text=True).stdout.strip(),
           "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
           "genome_build": C.GENOME_BUILD, "mark": "H3K27ac",
           "contains_alphagenome_output": False,
           "stages_available": sorted(have), "evaluable": evaluable,
           "n_peaks": len(peaks), "n_bootstrap": N_BOOT,
           "random_seed": C.RANDOM_SEED,
           "outcomes": [o.as_dict() for o in outcomes],
           "verdict": verdict(outcomes)}
    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    path = C.RESULTS / f"experiment_criteria_{stamp}.json"
    path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nSparat: {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
