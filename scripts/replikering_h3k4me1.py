#!/usr/bin/env python3
"""Replikering av H3K4me1-resultatet i GSE224563. Kriterium P1, R1, R2, R3.

Forregistrering: docs/replikering_h3k4me1_prereg.md, commit a982bb0.

Riktningen ar forutsagd: skillnaden (klass 2-lika minus matchad bakgrund) i
log2(P1SC/P8SC) ska vara NEGATIV. Bada utfallen ar definierade i forvag.

    python scripts/replikering_h3k4me1.py [--quick]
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
import openpyxl
import pyBigWig

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from maturity_axis_part1 import load_tss  # noqa: E402

from otoswitch import config as C  # noqa: E402
from otoswitch.maturity import log_change  # noqa: E402

PREREG = "a982bb0"
RAW = ROOT / "data" / "raw"
ATAC = RAW / "GSE150010"
EXT = RAW / "GSE224563"

# Lasta villkor ur ef05308 - andras inte
GENE_PAD, FAR_PAD, RATIO_MIN = 200_000, 500_000, 0.585
# Lasta trosklar ur a982bb0
ORIGINAL_DIFF = -0.262
R2_LO, R2_HI = abs(ORIGINAL_DIFF) / 2, abs(ORIGINAL_DIFF) * 2
N_PERM = 1_000
CALIPER = 0.25

P1SC_ATAC = ["GSM4519366_P1SC_ATACseq_1.narrowPeak.gz",
             "GSM4519367_P1SC_ATACseq_2.narrowPeak.gz"]
P1HC_ATAC = ["GSM4519349_P1HC_ATACseq_1.narrowPeak.gz",
             "GSM4519350_P1HC_ATACseq_2.narrowPeak.gz"]


def load_atac(fn: str) -> tuple[dict[str, np.ndarray], float]:
    by: dict[str, list] = {}
    tot = cnt = 0
    with gzip.open(ATAC / fn, "rt") as fh:
        for line in fh:
            f = line.split("\t")
            if "_" in f[0]:
                continue
            s = float(f[6])
            tot += s
            cnt += 1
            by.setdefault(f[0], []).append((int(f[1]), int(f[2]), s))
    return {c: np.array(sorted(v)) for c, v in by.items()}, tot / max(cnt, 1)


def peak_sig(d: dict, gs: float, c: str, a: int, b: int) -> float:
    arr = d.get(c)
    if arr is None:
        return 0.0
    m = (arr[:, 1] > a) & (arr[:, 0] < b)
    return float(arr[m, 2].max() / gs) if m.any() else 0.0


def overlaps(d: dict, c: str, a: int, b: int) -> bool:
    arr = d.get(c)
    return False if arr is None else bool(((arr[:, 1] > a) & (arr[:, 0] < b)).any())


class Ext:
    """GSE224563 bigWig, varje replikat skalat med sitt genomtackande medelvarde."""

    def __init__(self) -> None:
        man = json.loads((EXT / "MANIFEST.json").read_text())
        self.groups: dict[str, list[tuple[str, float]]] = {}
        for key, rec in man.items():
            if rec["mark"] != "H3K4me1":
                continue
            with pyBigWig.open(str(EXT / key)) as bw:
                h = bw.header()
            scale = h["sumData"] / max(h["nBasesCovered"], 1)
            self.groups.setdefault(rec["stage"], []).append((key, scale))
        self.handles = {k: pyBigWig.open(str(EXT / k))
                        for v in self.groups.values() for k, _ in v}

    def score(self, stage: str, c: str, a: int, b: int) -> float:
        vals = []
        for key, scale in self.groups[stage]:
            bw = self.handles[key]
            if c not in bw.chroms():
                continue
            v = bw.stats(c, max(0, a), min(b, bw.chroms()[c]), type="mean")[0]
            vals.append((0.0 if v is None else float(v)) / scale)
        return float(np.mean(vals)) if vals else 0.0


def perm_test(a: np.ndarray, b: np.ndarray, rng: np.random.Generator,
              n: int, direction: str) -> tuple[float, float]:
    """Permutationstest pa medianskillnad i angiven riktning."""
    obs = float(np.median(a) - np.median(b))
    pooled = np.concatenate([a, b])
    k = len(a)
    ge = 0
    for _ in range(n):
        p = rng.permutation(pooled)
        d = np.median(p[:k]) - np.median(p[k:])
        if (d <= obs) if direction == "negative" else (d >= obs):
            ge += 1
    return obs, (1 + ge) / (1 + n)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    n_perm = 100 if args.quick else N_PERM
    rng = np.random.default_rng(C.RANDOM_SEED)

    print(f"Forregistrering {PREREG}")
    print(f"Forutsagd riktning: NEGATIV skillnad. Original {ORIGINAL_DIFF:+.3f}, "
          f"R2-fonster [{R2_LO:.3f}, {R2_HI:.3f}]\n")

    # ---- klass 2-mangden, oforandrade villkor ur ef05308 ----
    sc = [load_atac(f) for f in P1SC_ATAC]
    hc = [load_atac(f) for f in P1HC_ATAC]
    allv = np.concatenate([arr[:, 2] / sc[0][1] for arr in sc[0][0].values()])
    floor = float(np.median(allv))

    wb = openpyxl.load_workbook(RAW / "pnas2024" / "pnas.2418098121.sd04.xlsx",
                                read_only=True)
    s4d = {str(r[0]).strip() for r in
           wb["Dataset S4D"].iter_rows(min_row=2, max_col=1, values_only=True) if r[0]}
    tss_all = load_tss()
    gt = {}
    for c, v in tss_all.items():
        t = sorted(x for n, x in v if n in s4d)
        if t:
            gt[c] = np.array(t)

    def dist(c: str, a: int, b: int) -> float:
        t = gt.get(c)
        if t is None or len(t) == 0:
            return float("inf")
        mid = (a + b) // 2
        i = int(np.clip(np.searchsorted(t, mid), 1, len(t) - 1))
        return float(min(abs(mid - t[i - 1]), abs(mid - t[i])))

    print("aterskapar klass 2-mangden ur de lasta villkoren ...")
    klass2, far, notk2 = [], [], []
    for c, arr in sc[0][0].items():
        for a_, b_, _ in arr:
            a, b = int(a_), int(b_)
            if not overlaps(sc[1][0], c, a, b):
                continue
            s = float(np.mean([peak_sig(sc[k][0], sc[k][1], c, a, b) for k in (0, 1)]))
            if s < floor:
                continue
            h = float(np.mean([peak_sig(hc[k][0], hc[k][1], c, a, b) for k in (0, 1)]))
            if log_change(s, h, floor) < RATIO_MIN:
                notk2.append((c, a, b))
                continue
            d = dist(c, a, b)
            if d <= GENE_PAD:
                klass2.append((c, a, b))
            elif d > FAR_PAD:
                far.append((c, a, b))

    bed = "\n".join(f"{c}\t{a}\t{b}" for c, a, b in sorted(klass2)) + "\n"
    bed_path = ROOT / "data" / "processed" / "klass2_lika_toppar.bed"
    bed_path.parent.mkdir(parents=True, exist_ok=True)
    bed_path.write_text(bed)
    bed_sha = hashlib.sha256(bed.encode()).hexdigest()
    print(f"  klass 2-lika: {len(klass2)}  (ef05308 gav 4 567)")
    print(f"  bed sha256: {bed_sha[:16]}...  -> {bed_path.name}")
    print(f"  avlagsna SC-selektiva: {len(far)}   ej klass 2: {len(notk2)}")

    # ---- GSE224563-signal ----
    ext = Ext()
    print(f"\nGSE224563 H3K4me1-stadier: {sorted(ext.groups)}")
    print("mater toppar ...")

    def measure(rows, stages):
        return [{"chrom": c, "start": a, "end": b,
                 **{s: ext.score(s, c, a, b) for s in stages}} for c, a, b in rows]

    stages = ["P1SC", "P8SC", "P21SC", "P1HC"]
    k2 = measure(klass2, stages)
    fr = measure(far, ["P1SC", "P8SC"])

    # ---- kalibermatchad bakgrund pa GSE224563:s EGEN P1SC-niva ----
    print("bygger kalibermatchad bakgrund (GSE224563:s egna nivaer) ...")
    by_chrom: dict[str, list] = {}
    for c, a, b in notk2:
        by_chrom.setdefault(c, []).append((a, b))
    cache: dict[str, np.ndarray] = {}
    bg = []
    for r in k2:
        pool = by_chrom.get(r["chrom"], [])
        if not pool:
            continue
        if r["chrom"] not in cache:
            cache[r["chrom"]] = np.array([ext.score("P1SC", r["chrom"], x, y)
                                          for x, y in pool])
        lv = cache[r["chrom"]]
        ok = np.flatnonzero((lv > (1 - CALIPER) * r["P1SC"])
                            & (lv < (1 + CALIPER) * r["P1SC"]))
        if len(ok) == 0:
            continue
        i = int(rng.choice(ok))
        x, y = pool[i]
        bg.append({"chrom": r["chrom"], "start": x, "end": y,
                   "P1SC": float(lv[i]),
                   "P8SC": ext.score("P8SC", r["chrom"], x, y),
                   "P21SC": ext.score("P21SC", r["chrom"], x, y)})
    print(f"  matchade: {len(bg)}")
    print(f"  matchningskvalitet: klass 2 P1SC-median "
          f"{np.median([r['P1SC'] for r in k2]):.4f}, bakgrund "
          f"{np.median([r['P1SC'] for r in bg]):.4f}")

    def l2(rows, late):
        return np.array([log_change(r["P1SC"], r[late]) for r in rows])

    # ---- P1: positiv kontroll ----
    hc_ratio = np.array([log_change(r["P1SC"], r["P1HC"]) for r in k2])
    med_hc = float(np.median(hc_ratio))
    p1 = bool(med_hc > 0)
    print(f"\nP1 positiv kontroll: klass 2-lika median log2(P1SC/P1HC) = {med_hc:+.4f}"
          f"  -> {'PASS' if p1 else 'FAIL'}")
    if not p1:
        print("  Datasetens celltypning stammer inte overens. Analysen stannar.")

    # ---- R1, R2 ----
    k2_8, bg_8 = l2(k2, "P8SC"), l2(bg, "P8SC")
    d1, pv1 = perm_test(k2_8, bg_8, rng, n_perm, "negative")
    r1 = bool(p1 and d1 < 0 and pv1 < 0.01)
    print(f"\nR1 log2(P1SC/P8SC): klass 2 median {np.median(k2_8):+.4f}, bakgrund "
          f"{np.median(bg_8):+.4f}")
    print(f"   skillnad {d1:+.4f} (original {ORIGINAL_DIFF:+.3f}), p = {pv1:.4f}"
          f"  -> {'PASS' if r1 else 'FAIL'}")
    r2 = bool(R2_LO <= abs(d1) <= R2_HI and d1 < 0)
    print(f"R2 |skillnad| i [{R2_LO:.3f}, {R2_HI:.3f}]: {abs(d1):.4f}"
          f"  -> {'PASS' if r2 else 'FAIL'}")

    # ---- R3 ----
    far_8 = l2(fr, "P8SC")
    d3, pv3 = perm_test(k2_8, far_8, rng, n_perm, "positive")
    r3 = bool(d3 > 0 and pv3 < 0.01)
    print(f"R3 mot avlagsna SC-selektiva (n={len(far_8)}): median {np.median(far_8):+.4f}, "
          f"skillnad {d3:+.4f}, p = {pv3:.4f}  -> {'PASS' if r3 else 'FAIL'}")

    k2_21, bg_21 = l2(k2, "P21SC"), l2(bg, "P21SC")
    d21, pv21 = perm_test(k2_21, bg_21, rng, n_perm, "negative")
    print(f"\n(sekundart) log2(P1SC/P21SC): skillnad {d21:+.4f}, p = {pv21:.4f}")

    crit = {"P1_celltypning_overensstammer": p1, "R1_riktningen_replikerar": r1,
            "R2_storleksordningen": r2, "R3_genassociationen": r3}
    print(f"\n{'-' * 72}\nForregistrerade kriterier (commit {PREREG}):")
    for k, v in crit.items():
        print(f"  {'PASS' if v else 'FAIL'}  {k}")
    if not p1:
        verdict = "EJ TOLKBART (P1 faller)"
    elif not r1:
        verdict = "EJ REPLIKERAT (R1 faller)"
    elif all(crit.values()):
        verdict = "REPLIKERAT"
    else:
        verdict = "DELVIS REPLIKERAT"
    print(f"\n  Utfall: {verdict}")

    out = {"test": "Replikering av H3K4me1-resultatet i GSE224563",
           "prereg_commit": PREREG, "original_prereg": "ef05308",
           "predicted_direction": "negative", "original_difference": ORIGINAL_DIFF,
           "git_commit": subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                                        capture_output=True, text=True).stdout.strip(),
           "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
           "genome_build": C.GENOME_BUILD, "quick_mode": bool(args.quick),
           "contains_alphagenome_output": False,
           "peakset": {"n": len(klass2), "sha256": bed_sha, "file": str(bed_path.name),
                       "n_far": len(far), "n_background": len(bg), "floor": floor},
           "match_quality": {"klass2_P1SC_median": float(np.median([r["P1SC"] for r in k2])),
                             "background_P1SC_median":
                             float(np.median([r["P1SC"] for r in bg]))},
           "P1": {"median_log2_P1SC_P1HC": med_hc},
           "R1": {"klass2_median": float(np.median(k2_8)),
                  "background_median": float(np.median(bg_8)),
                  "difference": d1, "p": pv1},
           "R2": {"window": [R2_LO, R2_HI], "abs_difference": abs(d1)},
           "R3": {"far_median": float(np.median(far_8)), "difference": d3, "p": pv3},
           "secondary_P21": {"difference": d21, "p": pv21},
           "n_permutations": n_perm, "random_seed": C.RANDOM_SEED,
           "prereg_criteria": crit, "verdict": verdict}
    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    path = C.RESULTS / f"replikering_h3k4me1_{stamp}.json"
    path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nSparat: {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
