#!/usr/bin/env python3
"""Forklarar signalrepresentationen replikeringens magnitudfall?

Forregistrering: docs/representationstest_prereg.md, commit 5ef6bdf.

Kors helt inom GSE224563, sa labb, protokoll, sortering och aldrar ar konstanta.
Det enda som varierar ar hur signalen representeras:

  arm A  kontinuerlig  - bigWig-medelvarde over regionen
  arm B  topplik       - bigWig troskladd (allt under -> 0), darefter max per bin,
                         vilket ar exakt vad _profile gor pa narrowPeak

Troskeln valjs sa att genomandelen over den matchar GSE150010:s toppteckning
(4,79 % vid P1SC, 4,06 % vid P6/P8SC) - last i forregistreringen, inte justerad.

    python scripts/representationstest.py [--quick]
"""

from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pyBigWig

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from otoswitch import config as C  # noqa: E402
from otoswitch import jsonio  # noqa: E402
from otoswitch.criteria import bootstrap_diff_ci  # noqa: E402
from otoswitch.maturity import consensus_reproducible, log_change  # noqa: E402

sys.path.insert(0, str(ROOT / "scripts"))
from replikering_h3k4me1 import (  # noqa: E402
    P1HC_ATAC,
    P1SC_ATAC,
    RATIO_MIN,
    load_atac,
    peak_sig,
)

PREREG = "5ef6bdf"
EXT = ROOT / "data" / "raw" / "GSE224563"
BED = ROOT / "data" / "processed" / "klass2_lika_toppar.bed"

# Forregistrerade maalfraktioner (GSE150010:s H3K4me1-toppteckning pa chr6+chr18)
TARGET_FRACTION = {"P1SC": 0.0479, "P8SC": 0.0406}
FRACTION_TOLERANCE = 0.20          # P1: +/- 20 %
R2_WINDOW = (0.131, 0.524)         # samma fonster som replikeringens R2
BIN = 100
# Kvar enbart som referens: malfraktionerna i TARGET_FRACTION mattes pa dessa tva
# kromosomer. Trosklarna kalibreras numera genomtackande (se pick_threshold).
FRACTION_MEASURED_ON = ("chr6", "chr18")
CALIPER = 0.25
N_BOOT = 1_000


def handles() -> dict[str, list[tuple[str, float]]]:
    """{stadium: [(fil, genomskala)]} for H3K4me1."""
    man = json.loads((EXT / "MANIFEST.json").read_text())
    out: dict[str, list[tuple[str, float]]] = {}
    for key, rec in man.items():
        if rec["mark"] != "H3K4me1" or rec["stage"] not in TARGET_FRACTION:
            continue
        with pyBigWig.open(str(EXT / key)) as bw:
            h = bw.header()
        out.setdefault(rec["stage"], []).append(
            (key, h["sumData"] / max(h["nBasesCovered"], 1)))
    return out


def pick_threshold(key: str, target: float) -> tuple[float, float]:
    """Trosklen dar genomandelen over den ar `target`, plus den uppnadda andelen.

    Kalibreras over SAMTLIGA kanoniska kromosomer, inte bara chr6+chr18. Malfraktionen
    (4,79 % / 4,06 %) ar den forregistrerade och andras inte; det ar bara domanen som
    matchar regionmangden, vilken ar genomtackande.
    """
    vals = []
    with pyBigWig.open(str(EXT / key)) as bw:
        for c, size in bw.chroms().items():
            if "_" in c or c in ("chrM", "chrY") or size < 1_000_000:
                continue
            n = size // 1000
            v = bw.stats(c, 0, n * 1000, nBins=n, type="mean")
            vals.append(np.array([0.0 if x is None else float(x) for x in v]))
    v = np.concatenate(vals)
    thr = float(np.quantile(v, 1.0 - target))
    return thr, float((v > thr).mean())


def region_signal(key: str, scale: float, c: str, a: int, b: int,
                  threshold: float | None) -> float:
    """Arm A (threshold=None): medelvarde. Arm B: troskla, sedan max per bin."""
    with pyBigWig.open(str(EXT / key)) as bw:
        if c not in bw.chroms():
            return 0.0
        hi = min(b, bw.chroms()[c])
        lo = max(0, min(a, hi - 1))
        if threshold is None:
            v = bw.stats(c, lo, hi, type="mean")[0]
            return (0.0 if v is None else float(v)) / scale
        n = max(1, -(-(hi - lo) // BIN))
        raw = bw.stats(c, lo, hi, nBins=n, type="max")
        arr = np.array([0.0 if x is None else float(x) for x in raw])
        arr[arr <= threshold] = 0.0          # under troskeln finns ingen "topp"
        return float(arr.mean() / scale)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    n_boot = 100 if args.quick else N_BOOT
    rng = np.random.default_rng(C.RANDOM_SEED)

    bed_bytes = BED.read_bytes()
    # Genomtackande, som i a982bb0. En forsta korning begransades till chr6+chr18 for
    # att matcha troskelkalibreringen, men det kapade n fran 4 378 till 463 och gjorde
    # skattningen instabil (en fjardedelsdelmangd gav -0,27 mot helhetens -0,05, bada
    # inom varandras CI). Kromosombegransningen stod inte i forregistreringen; nu
    # kalibreras trosklarna genomtackande i stallet.
    peaks = [(c, int(a), int(b)) for c, a, b in
             (ln.split("\t") for ln in bed_bytes.decode().strip().split("\n"))]
    if args.quick:
        peaks = peaks[::10]
    print(f"Forregistrering {PREREG}")
    print(f"klass 2-lika toppar: {len(peaks)}  "
          f"(bed sha256 {hashlib.sha256(bed_bytes).hexdigest()[:16]}...)\n")

    H = handles()
    print(f"stadier: {sorted(H)}")

    # ---- P1: trosklar som matchar GSE150010:s toppteckning ----
    print("\nP1: valjer trosklar mot forregistrerad maalfraktion")
    thresholds: dict[str, list[tuple[str, float, float]]] = {}
    p1_ok = True
    for stage, target in TARGET_FRACTION.items():
        rows = []
        for key, scale in H[stage]:
            thr, got = pick_threshold(key, target)
            ok = abs(got - target) <= FRACTION_TOLERANCE * target
            p1_ok &= ok
            rows.append((key, thr, got))
            print(f"  {stage:6} {key[:34]:36} troskel {thr:8.2f} -> "
                  f"{got * 100:5.2f} % (mal {target * 100:.2f} %) "
                  f"{'OK' if ok else 'UTANFOR'}")
            del scale
        thresholds[stage] = rows
    print(f"  P1 -> {'PASS' if p1_ok else 'FAIL'}")
    if not p1_ok:
        print("  Representationerna jamfors inte pa lika villkor. R1/R2 ej tolkbara.")

    # ---- matchad bakgrund: samma konstruktion som i replikeringen ----
    print("\nbygger kalibermatchad bakgrund pa arm A:s P1SC-nivaer ...")

    def sig(stage: str, c: str, a: int, b: int, thr_map=None) -> float:
        vals = []
        for i, (key, scale) in enumerate(H[stage]):
            t = None if thr_map is None else thr_map[stage][i][1]
            vals.append(region_signal(key, scale, c, a, b, t))
        return float(np.mean(vals))

    k2_a = [(c, a, b, sig("P1SC", c, a, b)) for c, a, b in peaks]
    # Bakgrunden maste byggas PRECIS som i a982bb0, annars ar arm A inte jamforbar
    # med replikeringens -0,048 och hela testet tappar sin referenspunkt. Ett forsta
    # forsok med slumpmassiga 1 kb-fonster gav noll matchningar: slumpgenom har langt
    # lagre H3K4me1 an klass 2-lika toppar, sa ingen hamnade inom +/-25 %.
    sc_atac = [load_atac(f) for f in P1SC_ATAC]
    hc_atac = [load_atac(f) for f in P1HC_ATAC]
    allv = np.concatenate([arr[:, 2] / sc_atac[0][1]
                           for arr in sc_atac[0][0].values()])
    floor = float(np.median(allv))
    k2set = {(c, a, b) for c, a, b in peaks}
    pool: dict[str, list[tuple[int, int, float]]] = {}
    for c, a, b in consensus_reproducible([sc_atac[0][0], sc_atac[1][0]]):
        if (c, a, b) in k2set:
            continue
        s = float(np.mean([peak_sig(sc_atac[k][0], sc_atac[k][1], c, a, b)
                           for k in (0, 1)]))
        if s < floor:
            continue
        h = float(np.mean([peak_sig(hc_atac[k][0], hc_atac[k][1], c, a, b)
                           for k in (0, 1)]))
        if log_change(s, h, floor) >= RATIO_MIN:      # klass 2-lika utesluts
            continue
        pool.setdefault(c, []).append((a, b, sig("P1SC", c, a, b)))
    print(f"  bakgrundspool: {sum(len(v) for v in pool.values())} toppar "
          f"(icke-klass-2 konsensus-ATAC, som i a982bb0)")
    bg = []
    for c, _a, _b, lvl in k2_a:
        cand = [(s, e) for s, e, v in pool.get(c, [])
                if (1 - CALIPER) * lvl < v < (1 + CALIPER) * lvl]
        if cand:
            bg.append((c, *cand[int(rng.integers(len(cand)))]))
    print(f"  matchade: {len(bg)}")

    # ---- arm A och arm B ----
    def diff(thr_map) -> tuple[float, float, float, float]:
        k2 = np.array([log_change(sig("P1SC", c, a, b, thr_map),
                                  sig("P8SC", c, a, b, thr_map))
                       for c, a, b in peaks])
        gb = np.array([log_change(sig("P1SC", c, a, b, thr_map),
                                  sig("P8SC", c, a, b, thr_map))
                       for c, a, b in bg])
        d, lo = bootstrap_diff_ci(k2, gb, rng, n_boot)
        return float(np.median(k2)), float(np.median(gb)), d, lo

    print("\narm A (kontinuerlig) ...")
    a_k2, a_bg, a_d, a_lo = diff(None)
    print(f"  klass 2 median {a_k2:+.4f}, bakgrund {a_bg:+.4f}, "
          f"skillnad {a_d:+.4f}")
    print("arm B (topplik) ...")
    b_k2, b_bg, b_d, b_lo = diff(thresholds)
    print(f"  klass 2 median {b_k2:+.4f}, bakgrund {b_bg:+.4f}, "
          f"skillnad {b_d:+.4f}")

    # ---- R1, R2 ----
    finite = bool(a_d == a_d and b_d == b_d)
    if not finite:
        print("\n  VARNING: skillnaden ar inte beraknelig (tom bakgrund?).")
    r1 = bool(p1_ok and finite and abs(b_d) > abs(a_d))
    print(f"\nR1 |B| > |A|: {abs(b_d):.4f} mot {abs(a_d):.4f}"
          f"  -> {'PASS' if r1 else 'FAIL'}")
    r2 = bool(r1 and R2_WINDOW[0] <= abs(b_d) <= R2_WINDOW[1])
    print(f"R2 |B| i [{R2_WINDOW[0]}, {R2_WINDOW[1]}]: {abs(b_d):.4f}"
          f"  -> {'PASS' if r2 else 'FAIL'}")

    gap = abs(-0.248) - abs(a_d)
    covered = (abs(b_d) - abs(a_d)) / gap if gap > 0 else float("nan")
    print(f"\nandel av gapet mot GSE150010:s -0,248 som representationen tacker: "
          f"{covered * 100:.0f} %" if covered == covered else "")

    crit = {"P1_troskeln_traffar_malet": p1_ok,
            "R1_representationen_forstorar": r1,
            "R2_forstoringen_racker": r2}
    print(f"\n{'-' * 70}\nForregistrerade kriterier (commit {PREREG}):")
    for k, v in crit.items():
        print(f"  {'PASS' if v else 'FAIL'}  {k}")
    if not p1_ok:
        verdict = "EJ TOLKBART (P1 faller)"
    elif not finite:
        verdict = "EJ TOLKBART (skillnaden ej beraknelig)"
    elif not r1:
        verdict = "REPRESENTATIONEN FORKLARAR INTE FALLET"
    elif r2:
        verdict = "REPRESENTATIONEN FORKLARAR FALLET"
    else:
        verdict = "DELFORKLARING"
    print(f"\n  Utfall: {verdict}")

    out = {"test": "Representationstest av magnitudfallet", "prereg_commit": PREREG,
           "git_commit": subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                                        capture_output=True, text=True).stdout.strip(),
           "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
           "genome_build": C.GENOME_BUILD, "mark": "H3K4me1", "series": "GSE224563",
           "contains_alphagenome_output": False, "quick_mode": bool(args.quick),
           "peakset_sha256": hashlib.sha256(bed_bytes).hexdigest(),
           "n_peaks": len(peaks), "n_background": len(bg),
           "target_fraction": TARGET_FRACTION,
           "thresholds": {s: [{"file": k, "threshold": t, "achieved_fraction": g}
                              for k, t, g in v] for s, v in thresholds.items()},
           "arm_A_continuous": {"klass2_median": a_k2, "background_median": a_bg,
                                "difference": a_d, "ci_lower_99": a_lo},
           "arm_B_peaklike": {"klass2_median": b_k2, "background_median": b_bg,
                              "difference": b_d, "ci_lower_99": b_lo},
           "gse150010_reference": -0.248,
           "fraction_of_gap_explained": covered if covered == covered else None,
           "r2_window": list(R2_WINDOW), "n_bootstrap": n_boot,
           "random_seed": C.RANDOM_SEED,
           "prereg_criteria": crit, "verdict": verdict}
    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    path = C.RESULTS / f"representationstest_{stamp}.json"
    path.write_text(jsonio.dumps(out))
    print(f"\nSparat: {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
