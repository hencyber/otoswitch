#!/usr/bin/env python3
"""Kan Plan B skilja oppet kromatin fran stangt?

Forregistrering: docs/bakgrundstest_prereg.md, commit 330b4d6.

Modellen tranades enbart pa toppar och har aldrig sett en stangd region. Testet avgor
om den duger som orakel for KONSTRUERADE sekvenser - vilket AP3:s design vilar pa.

    python scripts/bakgrundstest.py [--quick]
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
import pandas as pd
import torch
from pyfaidx import Fasta
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from eval_planb import gc_content, predict  # noqa: E402
from replikering_h3k4me1 import P1SC_ATAC, load_atac, peak_sig  # noqa: E402
from train_planb import POPS, SmallCNN  # noqa: E402

from otoswitch import config as C  # noqa: E402
from otoswitch.maturity import consensus_reproducible  # noqa: E402
from otoswitch.metrics import log_ratio, spearman  # noqa: E402

PREREG = "330b4d6"
RAW = ROOT / "data" / "raw"
GENOME = RAW / "genome" / "mm10.fa"
WIDTH = 1000
TEST_CHROMS = {"chr6": 149_736_546, "chr18": 90_702_639}
B2_MIN_AUROC = 0.70
N_BOOT = 1_000
MAX_N_FRACTION = 0.10


def all_peak_intervals() -> dict[str, list[tuple[int, int]]]:
    """Varje topp i SAMTLIGA tolv GSE150010-matningar, pa testkromosomerna.

    Strangare an "ingen P1SC-topp": ett fonster som ar oppet i harceller men stangt i
    stodjeceller ar celltypsspecifikt kromatin, inte stangt, och far inte rakna som
    negativt - det skulle gora testet lattare an det ska vara.
    """
    out: dict[str, list[tuple[int, int]]] = {c: [] for c in TEST_CHROMS}
    files = sorted((RAW / "GSE150010").glob("*.narrowPeak.gz")) \
        + sorted((RAW / "GSE150010_histones").glob("*.narrowPeak.gz"))
    for p in files:
        with gzip.open(p, "rt") as fh:
            for ln in fh:
                f = ln.split("\t")
                if f[0] in out:
                    out[f[0]].append((int(f[1]), int(f[2])))
    merged = {}
    for c, iv in out.items():
        iv.sort()
        m: list[list[int]] = []
        for s, e in iv:
            if m and s <= m[-1][1]:
                m[-1][1] = max(m[-1][1], e)
            else:
                m.append([s, e])
        merged[c] = [(a, b) for a, b in m]
    print(f"  {len(files)} matningsfiler, "
          f"{sum(len(v) for v in merged.values())} sammanslagna intervall")
    return merged


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    n_boot = 100 if args.quick else N_BOOT
    rng = np.random.default_rng(C.RANDOM_SEED)

    print(f"Forregistrering {PREREG}\n")

    # ---- oppna: reproducerbara P1SC-konsensustoppar pa chr6/chr18 ----
    sc = [load_atac(f) for f in P1SC_ATAC]
    allv = np.concatenate([arr[:, 2] / sc[0][1] for arr in sc[0][0].values()])
    floor = float(np.median(allv))
    opens = []
    for c, a, b in consensus_reproducible([sc[0][0], sc[1][0]]):
        if c not in TEST_CHROMS:
            continue
        s = float(np.mean([peak_sig(sc[k][0], sc[k][1], c, a, b) for k in (0, 1)]))
        if s >= floor:
            mid = (a + b) // 2
            opens.append((c, mid - WIDTH // 2, mid + WIDTH // 2))
    if args.quick:
        opens = opens[::8]
    print(f"oppna fonster: {len(opens)}")

    # ---- stangda: ingen overlapp med nagon matning ----
    print("bygger stangd bakgrund ...")
    peaks = all_peak_intervals()
    starts = {c: np.array([a for a, _ in v]) for c, v in peaks.items()}
    ends = {c: np.array([b for _, b in v]) for c, v in peaks.items()}
    fa = Fasta(str(GENOME), sequence_always_upper=True)

    def is_closed(c: str, a: int, b: int) -> bool:
        i = int(np.searchsorted(starts[c], b))
        lo = max(0, i - 2)
        return not bool(((ends[c][lo:i] > a) & (starts[c][lo:i] < b)).any())

    closed = []
    tries = 0
    want = len(opens)
    while len(closed) < want and tries < want * 200:
        tries += 1
        c = "chr6" if rng.random() < 0.62 else "chr18"
        a = int(rng.integers(3_000_000, TEST_CHROMS[c] - 3_000_000))
        b = a + WIDTH
        if not is_closed(c, a, b):
            continue
        seq = str(fa[c][a:b])
        if seq.count("N") / WIDTH > MAX_N_FRACTION:
            continue
        closed.append((c, a, b))
    print(f"stangda fonster: {len(closed)}  ({tries} forsok)")

    df_o = pd.DataFrame(opens, columns=["chrom", "start", "end"])
    df_c = pd.DataFrame(closed, columns=["chrom", "start", "end"])
    both = pd.concat([df_o, df_c], ignore_index=True)
    y = np.r_[np.ones(len(df_o)), np.zeros(len(df_c))]

    # ---- modell ----
    device = "cuda" if torch.cuda.is_available() else "cpu"
    ck_path = ROOT / "results" / "planb" / "model_best.pt"
    ck = torch.load(ck_path, map_location=device, weights_only=False)
    model = SmallCNN().to(device)
    model.load_state_dict(ck["state_dict"])
    print(f"\nmodell pa {device}, predikterar {len(both)} fonster ...")
    p = predict(model, both, device)
    score_model = p[:, POPS.index("P1SC")]
    score_gc = gc_content(both)

    def auroc_ci(score: np.ndarray) -> tuple[float, float, float]:
        a = float(roc_auc_score(y, score))
        vals = []
        n = len(y)
        for _ in range(n_boot):
            idx = rng.integers(0, n, n)
            if len(np.unique(y[idx])) < 2:
                continue
            vals.append(roc_auc_score(y[idx], score[idx]))
        return a, float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))

    m_a, m_lo, m_hi = auroc_ci(score_model)
    g_a, g_lo, g_hi = auroc_ci(score_gc)
    perm = score_model.copy()
    rng.shuffle(perm)
    p_a = float(roc_auc_score(y, perm))

    print(f"\n{'arm':22} {'AUROC':>8}   95 %-CI")
    print(f"  {'modellen (P1SC)':20} {m_a:8.4f}   [{m_lo:.4f}, {m_hi:.4f}]")
    print(f"  {'GC-halt':20} {g_a:8.4f}   [{g_lo:.4f}, {g_hi:.4f}]")
    print(f"  {'permuterad':20} {p_a:8.4f}")

    b1 = bool(m_lo > g_hi)
    b2 = bool(m_a >= B2_MIN_AUROC)
    print(f"\nB1 modellen slar GC med icke-overlappande CI: "
          f"{m_lo:.4f} > {g_hi:.4f}  -> {'PASS' if b1 else 'FAIL'}")
    print(f"B2 AUROC >= {B2_MIN_AUROC}: {m_a:.4f}  -> {'PASS' if b2 else 'FAIL'}")

    # ---- B3: star det befintliga resultatet kvar pa den oppna mangden? ----
    i_sc, i_hc = POPS.index("P1SC"), POPS.index("P1HC")
    po = p[:len(df_o)]
    # Samma normalisering som referenskorningarna: metrics.log_ratio skalar varje
    # profil till medelvarde 1 fore kvoten. log_change ar skalar och galler enskilda
    # regioner, inte vektorer - att anvanda den har skulle ge ett ojamforbart tal.
    pred_diff = log_ratio(po[:, i_sc], po[:, i_hc])
    hc = [load_atac(f) for f in
          ["GSM4519349_P1HC_ATACseq_1.narrowPeak.gz",
           "GSM4519350_P1HC_ATACseq_2.narrowPeak.gz"]]
    m_sc = np.array([np.mean([peak_sig(sc[k][0], sc[k][1], r.chrom, r.start, r.end)
                              for k in (0, 1)]) for r in df_o.itertuples()])
    m_hc = np.array([np.mean([peak_sig(hc[k][0], hc[k][1], r.chrom, r.start, r.end)
                              for k in (0, 1)]) for r in df_o.itertuples()])
    meas = log_ratio(m_sc, m_hc)
    rho = spearman(pred_diff, meas)
    b3 = bool(0.25 <= rho <= 0.65)
    print(f"B3 differentiellt rho pa oppna mangden: {rho:+.4f} "
          f"(tidigare rapporterat 0,4255; krav 0,25-0,65)  -> {'PASS' if b3 else 'FAIL'}")

    crit = {"B1_slar_GC": b1, "B2_auroc_minst_0.70": b2, "B3_befintligt_rho_star": b3}
    print(f"\n{'-' * 68}\nForregistrerade kriterier (commit {PREREG}):")
    for k, v in crit.items():
        print(f"  {'PASS' if v else 'FAIL'}  {k}")
    verdict = ("VERKTYGET HALLER" if all(crit.values())
               else "SMALARE AN VI TROTT" if b1
               else "NO-GO FOR DESIGN (B1 faller)")
    print(f"\n  Utfall: {verdict}")

    out = {"test": "Oppet mot stangt kromatin", "prereg_commit": PREREG,
           "git_commit": subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                                        capture_output=True, text=True).stdout.strip(),
           "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
           "genome_build": C.GENOME_BUILD, "contains_alphagenome_output": False,
           "quick_mode": bool(args.quick),
           "model_sha256": hashlib.sha256(ck_path.read_bytes()).hexdigest(),
           "test_chroms": sorted(TEST_CHROMS), "window_width": WIDTH,
           "closed_definition": ("ingen overlapp med nagon topp i nagon av "
                                 "GSE150010:s ATAC-, histon- eller CUT&RUN-filer"),
           "n_open": len(df_o), "n_closed": len(df_c),
           "auroc": {"model": {"auroc": m_a, "ci95": [m_lo, m_hi]},
                     "gc": {"auroc": g_a, "ci95": [g_lo, g_hi]},
                     "permuted": p_a},
           "b3_differential_rho": rho, "b3_reference_rho": 0.4255,
           "n_bootstrap": n_boot, "random_seed": C.RANDOM_SEED,
           "prereg_criteria": crit, "verdict": verdict}
    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    path = C.RESULTS / f"bakgrundstest_{stamp}.json"
    path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nSparat: {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
