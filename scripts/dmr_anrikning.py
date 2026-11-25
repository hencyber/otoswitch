#!/usr/bin/env python3
"""Ar klass 2-lika toppar anrikade i forfattarnas egna DMR-anrop?

Forregistrering: docs/dmr_anrikning_prereg.md, commit f53153c.

Mangdoverlappningstest mot EXTERNA regionanrop (Nguyen et al., PNAS 2023, deponerade i
GSE224563). Icke-cirkulart: deras metod, deras data, oberoende av vara kriterier och av
Flotoswitch - vilket ar skalet att detta test ar vart att kora trots att ett
kontinuerligt signaltest pa samma data redan fallit.

    python scripts/dmr_anrikning.py [--quick]
"""

from __future__ import annotations

import argparse
import datetime as dt
import gzip
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from replikering_h3k4me1 import (  # noqa: E402
    P1HC_ATAC,
    P1SC_ATAC,
    RATIO_MIN,
    load_atac,
    peak_sig,
)

from otoswitch import config as C  # noqa: E402
from otoswitch.maturity import consensus_reproducible, log_change  # noqa: E402

PREREG = "f53153c"
DMR_DIR = ROOT / "data" / "raw" / "GSE224563_dmr"
BED = ROOT / "data" / "processed" / "klass2_lika_toppar.bed"

# Forregistrerade trosklar
E1_MIN_FOLD = 2.0
P_MAX = 0.01
N_PERM = 1_000
CALIPER = 0.25

PRIMARY = "DMR_de_novo_SC-specific"
SETS = [PRIMARY, "DMR_de_novo_HC-specific", "DMR_de_novo_common",
        "DMR_pre-established"]


def load_dmr(name: str) -> dict[str, np.ndarray]:
    p = DMR_DIR / f"GSE224563_{name}.bed.gz"
    by: dict[str, list] = {}
    with gzip.open(p, "rt") as fh:
        for ln in fh:
            f = ln.split("\t")
            if len(f) >= 3:
                by.setdefault(f[0], []).append((int(f[1]), int(f[2])))
    return {c: np.array(sorted(v)) for c, v in by.items()}


def overlaps_any(dmr: dict[str, np.ndarray], c: str, a: int, b: int) -> bool:
    arr = dmr.get(c)
    if arr is None or len(arr) == 0:
        return False
    return bool(((arr[:, 1] > a) & (arr[:, 0] < b)).any())


def prop_test(hits_a: int, n_a: int, hits_b: int, n_b: int,
              rng: np.random.Generator, n_perm: int) -> tuple[float, float, float]:
    """Andelar och permutations-p for skillnaden (a - b)."""
    pa, pb = hits_a / n_a, hits_b / n_b
    obs = pa - pb
    pooled = np.array([1] * (hits_a + hits_b)
                      + [0] * (n_a - hits_a + n_b - hits_b))
    ge = 0
    for _ in range(n_perm):
        p = rng.permutation(pooled)
        if (p[:n_a].mean() - p[n_a:].mean()) >= obs:
            ge += 1
    return pa, pb, (1 + ge) / (1 + n_perm)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    n_perm = 100 if args.quick else N_PERM
    rng = np.random.default_rng(C.RANDOM_SEED)

    bed_bytes = BED.read_bytes()
    peaks = [(c, int(a), int(b)) for c, a, b in
             (ln.split("\t") for ln in bed_bytes.decode().strip().split("\n"))]
    if args.quick:
        peaks = peaks[::6]
    print(f"Forregistrering {PREREG}")
    print(f"klass 2-lika toppar: {len(peaks)}  "
          f"(sha256 {hashlib.sha256(bed_bytes).hexdigest()[:16]}...)\n")

    # ---- matchad bakgrund, samma konstruktion som ef05308 / a982bb0 ----
    print("bygger kalibermatchad bakgrund (ATAC-niva) ...")
    sc = [load_atac(f) for f in P1SC_ATAC]
    hc = [load_atac(f) for f in P1HC_ATAC]
    allv = np.concatenate([arr[:, 2] / sc[0][1] for arr in sc[0][0].values()])
    floor = float(np.median(allv))
    k2set = {(c, a, b) for c, a, b in peaks}

    def atac_level(c: str, a: int, b: int) -> float:
        return float(np.mean([peak_sig(sc[k][0], sc[k][1], c, a, b) for k in (0, 1)]))

    lvl = {(c, a, b): atac_level(c, a, b) for c, a, b in peaks}
    pool: dict[str, list[tuple[int, int, float]]] = {}
    for c, a, b in consensus_reproducible([sc[0][0], sc[1][0]]):
        if (c, a, b) in k2set:
            continue
        s = atac_level(c, a, b)
        if s < floor:
            continue
        h = float(np.mean([peak_sig(hc[k][0], hc[k][1], c, a, b) for k in (0, 1)]))
        if log_change(s, h, floor) >= RATIO_MIN:
            continue
        pool.setdefault(c, []).append((a, b, s))
    print(f"  pool (icke-klass-2 konsensus): {sum(len(v) for v in pool.values())}")

    bg = []
    for c, a, b in peaks:
        target = lvl[(c, a, b)]
        cand = [(s, e) for s, e, v in pool.get(c, [])
                if (1 - CALIPER) * target < v < (1 + CALIPER) * target]
        if cand:
            bg.append((c, *cand[int(rng.integers(len(cand)))]))
    print(f"  matchade: {len(bg)}")
    print(f"  matchningskvalitet: klass 2 ATAC-median "
          f"{np.median([lvl[p] for p in peaks]):.4f}, bakgrund "
          f"{np.median([atac_level(*r) for r in bg]):.4f}\n")

    # ---- anrikning per DMR-mangd ----
    print(f"{'DMR-mangd':26} {'klass 2':>9} {'bakgrund':>9} {'anrikning':>10} {'p':>8}")
    res = {}
    for name in SETS:
        dmr = load_dmr(name)
        h_k2 = sum(overlaps_any(dmr, c, a, b) for c, a, b in peaks)
        h_bg = sum(overlaps_any(dmr, c, a, b) for c, a, b in bg)
        pa, pb, pv = prop_test(h_k2, len(peaks), h_bg, len(bg), rng, n_perm)
        fold = pa / pb if pb > 0 else float("inf") if pa > 0 else float("nan")
        res[name] = {"klass2_hits": h_k2, "klass2_n": len(peaks),
                     "klass2_fraction": pa, "background_hits": h_bg,
                     "background_n": len(bg), "background_fraction": pb,
                     "fold": fold, "p": pv}
        print(f"  {name.replace('DMR_', ''):24} {pa * 100:8.2f}% {pb * 100:8.2f}% "
              f"{fold:10.2f} {pv:8.4f}")

    p_ = res[PRIMARY]
    e1 = bool(p_["fold"] >= E1_MIN_FOLD and p_["p"] < P_MAX)
    e2 = bool(p_["fold"] > res["DMR_de_novo_HC-specific"]["fold"])
    e3 = bool(p_["fold"] > res["DMR_pre-established"]["fold"])
    print(f"\nE1 anrikning >= {E1_MIN_FOLD} och p < {P_MAX}: "
          f"{p_['fold']:.2f}x, p = {p_['p']:.4f}  -> {'PASS' if e1 else 'FAIL'}")
    print(f"E2 SC-specifikt > HC-specifikt: {p_['fold']:.2f} mot "
          f"{res['DMR_de_novo_HC-specific']['fold']:.2f}  -> {'PASS' if e2 else 'FAIL'}")
    print(f"E3 de novo > forbefintligt: {p_['fold']:.2f} mot "
          f"{res['DMR_pre-established']['fold']:.2f}  -> {'PASS' if e3 else 'FAIL'}")

    crit = {"E1_anrikning_i_de_novo_SC": e1, "E2_polaritet_SC_over_HC": e2,
            "E3_de_novo_over_forbefintligt": e3}
    print(f"\n{'-' * 68}\nForregistrerade kriterier (commit {PREREG}):")
    for k, v in crit.items():
        print(f"  {'PASS' if v else 'FAIL'}  {k}")
    verdict = ("GO" if all(crit.values())
               else "DELVIS" if e1 else "NO-GO (E1 faller)")
    print(f"\n  Utfall: {verdict}")

    dmr_sha = json.loads((DMR_DIR / "MANIFEST.json").read_text())
    out = {"test": "DMR-anrikning mot forfattarnas egna anrop",
           "prereg_commit": PREREG, "external_source": "Nguyen et al., PNAS 2023, GSE224563",
           "is_independent_of_our_methods": True,
           "git_commit": subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                                        capture_output=True, text=True).stdout.strip(),
           "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
           "genome_build": C.GENOME_BUILD, "contains_alphagenome_output": False,
           "quick_mode": bool(args.quick),
           "peakset_sha256": hashlib.sha256(bed_bytes).hexdigest(),
           "n_peaks": len(peaks), "n_background": len(bg),
           "dmr_files": {k: v["sha256"] for k, v in dmr_sha.items()},
           "primary_set": PRIMARY, "e1_min_fold": E1_MIN_FOLD,
           "results": res, "n_permutations": n_perm, "random_seed": C.RANDOM_SEED,
           "prereg_criteria": crit, "verdict": verdict}
    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    path = C.RESULTS / f"dmr_anrikning_{stamp}.json"
    path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nSparat: {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
