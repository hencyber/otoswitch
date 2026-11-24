#!/usr/bin/env python3
"""Genomtackande klass 2-definition: V1-V3 och M1-M3.

Forregistrering: docs/klass2_genomtackande_prereg.md, commit ef05308.

    python scripts/klass2_genomtackande.py [--quick]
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
import openpyxl
import pyfaidx

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from maturity_axis_part1 import load_tss  # noqa: E402

from otoswitch import config as C  # noqa: E402
from otoswitch.maturity import consensus_reproducible, log_change, region_score  # noqa: E402

PREREG = "ef05308"
RAW = ROOT / "data" / "raw"
ATAC = RAW / "GSE150010"
P1SC_ATAC = ["GSM4519366_P1SC_ATACseq_1.narrowPeak.gz",
             "GSM4519367_P1SC_ATACseq_2.narrowPeak.gz"]
P1HC_ATAC = ["GSM4519349_P1HC_ATACseq_1.narrowPeak.gz",
             "GSM4519350_P1HC_ATACseq_2.narrowPeak.gz"]

# Forregistrerade tal (avsnitt 3)
GENE_PAD = 200_000
FAR_PAD = 500_000
RATIO_MIN = 0.585
N_PERM = 1_000
MOTIF_FRAC_OF_MAX = 0.80
M2_MARGIN = 0.5
CALIPER = 0.25

EH = {"Eh5": ("chr6", 64_910_151, 64_911_247), "Eh7": ("chr6", 64_917_064, 64_917_690),
      "Eh1": ("chr6", 64_733_919, 64_735_537), "Eh3": ("chr6", 64_822_805, 64_823_797)}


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


def pwm_logodds(pfm: dict) -> np.ndarray:
    m = np.array([pfm[b] for b in "ACGT"], dtype=float)
    p = (m + 1.0) / (m.sum(axis=0) + 4.0)
    return np.log2(p / 0.25)


def scan(seq: str, lo: np.ndarray, thr: float) -> bool:
    idx = {b: i for i, b in enumerate("ACGT")}
    w = lo.shape[1]
    s = seq.upper()
    for strand in (s, s.translate(str.maketrans("ACGT", "TGCA"))[::-1]):
        for i in range(len(strand) - w + 1):
            sub = strand[i:i + w]
            if "N" in sub:
                continue
            if sum(lo[idx[ch], j] for j, ch in enumerate(sub)) >= thr:
                return True
    return False


def perm_test(a: np.ndarray, b: np.ndarray, rng: np.random.Generator,
              n: int) -> tuple[float, float]:
    """Permutationstest pa medianskillnad. Returnerar (observerad skillnad, p)."""
    obs = float(np.median(a) - np.median(b))
    pooled = np.concatenate([a, b])
    k = len(a)
    ge = 0
    for _ in range(n):
        p = rng.permutation(pooled)
        if (np.median(p[:k]) - np.median(p[k:])) >= obs:
            ge += 1
    return obs, (1 + ge) / (1 + n)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    n_perm = 100 if args.quick else N_PERM
    rng = np.random.default_rng(C.RANDOM_SEED)

    sc = [load_atac(f) for f in P1SC_ATAC]
    hc = [load_atac(f) for f in P1HC_ATAC]
    allv = np.concatenate([arr[:, 2] / sc[0][1] for arr in sc[0][0].values()])
    floor = float(np.median(allv))
    print(f"Forregistrering {PREREG}")
    print(f"golv = median P1SC-toppsignal = {floor:.4f}  (n = {len(allv)} toppar)\n")

    # ---- S4D-gener och TSS ----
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

    def dist_to_s4d(c: str, a: int, b: int) -> float:
        t = gt.get(c)
        if t is None or len(t) == 0:
            return float("inf")
        mid = (a + b) // 2
        i = int(np.clip(np.searchsorted(t, mid), 1, len(t) - 1))
        return float(min(abs(mid - t[i - 1]), abs(mid - t[i])))

    # ---- definitionens fyra villkor ----
    # Villkor 1 (reproducerbar i BADA P1SC-replikaten) byggs nu symmetriskt med
    # consensus_reproducible. Tidigare itererades bara replikat 1:s toppar, vilket
    # gjorde mangden beroende av filordningen (81 980 mot 92 441 reproducerbara
    # toppar). Trosklarna ar oforandrade; bara implementationen ar rattad sa att den
    # motsvarar det forregistrerade villkoret.
    print("bygger toppmangder (symmetrisk konsensus) ...")
    consensus = consensus_reproducible([sc[0][0], sc[1][0]])
    print(f"  reproducerbara konsensusintervall: {len(consensus)}")
    klass2, far = [], []
    for c, a, b in consensus:
        s = float(np.mean([peak_sig(sc[k][0], sc[k][1], c, a, b) for k in (0, 1)]))
        if s < floor:                                       # 3 verklig topp
            continue
        h = float(np.mean([peak_sig(hc[k][0], hc[k][1], c, a, b) for k in (0, 1)]))
        if log_change(s, h, floor) < RATIO_MIN:             # 4 SC-selektiv
            continue
        d = dist_to_s4d(c, a, b)
        if d <= GENE_PAD:                                   # 2 genassocierad
            klass2.append((c, a, b, s, h))
        elif d > FAR_PAD:
            far.append((c, a, b, s, h))
    print(f"  klass 2-lika: {len(klass2)}   (artikeln: 6 208, kvot "
          f"{len(klass2) / 6208:.2f})")
    print(f"  kontrollmangd > {FAR_PAD // 1000} kb fran S4D-TSS: {len(far)}")

    # ---- V1, V2 ----
    inset = {n: any(r[0] == c and r[2] > a and r[1] < b for r in klass2)
             for n, (c, a, b) in EH.items()}
    v1 = bool(inset["Eh5"] and inset["Eh7"])
    v2 = bool(not inset["Eh1"] and not inset["Eh3"])
    print(f"\nV1 Eh5={'in' if inset['Eh5'] else 'UTE'} Eh7="
          f"{'in' if inset['Eh7'] else 'UTE'}  -> {'PASS' if v1 else 'FAIL'}")
    print(f"V2 Eh1={'UTE' if not inset['Eh1'] else 'in'} Eh3="
          f"{'UTE' if not inset['Eh3'] else 'in'}  -> {'PASS' if v2 else 'FAIL'}")

    # ---- H3K4me1 per topp, och kalibermatchad bakgrund ----
    print("\nmater H3K4me1 ...")

    def h3k(rows):
        out = []
        for c, a, b, _s, _h in rows:
            p1 = region_score(RAW, "P1SC", c, a, b)
            out.append((c, a, b, p1,
                        region_score(RAW, "P6SC", c, a, b),
                        region_score(RAW, "P21cSC", c, a, b)))
        return out

    k2h = h3k(klass2)
    farh = h3k(far)

    # bakgrund: reproducerbara P1SC-toppar som INTE ar klass 2-lika, kalibermatchade
    print("bygger kalibermatchad bakgrund ...")
    notk2 = []
    for c, a, b in consensus:                   # samma symmetriska konsensus
        s = float(np.mean([peak_sig(sc[k][0], sc[k][1], c, a, b) for k in (0, 1)]))
        if s < floor:
            continue
        h = float(np.mean([peak_sig(hc[k][0], hc[k][1], c, a, b) for k in (0, 1)]))
        if log_change(s, h, floor) >= RATIO_MIN:
            continue
        notk2.append((c, a, b))
    print(f"  kandidater (ej klass 2-lika): {len(notk2)}")
    bgh = []
    by_chrom: dict[str, list] = {}
    for c, a, b in notk2:
        by_chrom.setdefault(c, []).append((a, b))
    cache: dict[str, np.ndarray] = {}
    for c, _a, _b, p1, _p6, _p21 in k2h:
        pool = by_chrom.get(c, [])
        if not pool:
            continue
        if c not in cache:
            cache[c] = np.array([region_score(RAW, "P1SC", c, x, y) for x, y in pool])
        ok = np.flatnonzero((cache[c] > (1 - CALIPER) * p1)
                            & (cache[c] < (1 + CALIPER) * p1))
        if len(ok) == 0:
            continue
        i = int(rng.choice(ok))
        x, y = pool[i]
        bgh.append((c, x, y, float(cache[c][i]),
                    region_score(RAW, "P6SC", c, x, y),
                    region_score(RAW, "P21cSC", c, x, y)))
    print(f"  matchade bakgrundstoppar: {len(bgh)}")

    def l2(rows, late=4):
        return np.array([log_change(r[3], r[late]) for r in rows])

    k2_6, bg_6, far_6 = l2(k2h), l2(bgh), l2(farh)
    k2_21, bg_21 = l2(k2h, 5), l2(bgh, 5)
    print(f"\n  matchningskvalitet: klass 2 P1SC-H3K4me1-median "
          f"{np.median([r[3] for r in k2h]):.4f}, bakgrund "
          f"{np.median([r[3] for r in bgh]):.4f}")

    # ---- V3: SOX2-anrikning ----
    print("\nV3: SOX2-motiv (MA0143.5) ...")
    pfm = json.loads((ROOT / "data" / "motifs" / "SOX2_MA0143.5.json").read_text())["pfm"]
    lo = pwm_logodds(pfm)
    thr = MOTIF_FRAC_OF_MAX * float(lo.max(axis=0).sum())
    fa = pyfaidx.Fasta(str(RAW / "genome" / "mm10.fa"), as_raw=True, sequence_always_upper=True)
    nscan = 600 if args.quick else len(k2h)

    def frac(rows, n):
        pick = rows if len(rows) <= n else [rows[i] for i in
                                            rng.choice(len(rows), n, replace=False)]
        hits = sum(scan(fa[r[0]][r[1]:r[2]], lo, thr) for r in pick)
        return hits / len(pick), len(pick)

    f_k2, n_k2 = frac(k2h, nscan)
    f_bg, n_bg = frac(bgh, nscan)
    hits_k2 = int(round(f_k2 * n_k2))
    hits_bg = int(round(f_bg * n_bg))
    # permutationstest pa andelsskillnad
    pooled = np.array([1] * hits_k2 + [0] * (n_k2 - hits_k2)
                      + [1] * hits_bg + [0] * (n_bg - hits_bg))
    obs_d = f_k2 - f_bg
    ge = 0
    for _ in range(n_perm):
        p = rng.permutation(pooled)
        if (p[:n_k2].mean() - p[n_k2:].mean()) >= obs_d:
            ge += 1
    p_v3 = (1 + ge) / (1 + n_perm)
    v3 = bool(obs_d > 0 and p_v3 < 0.01)
    print(f"  klass 2-lika: {f_k2 * 100:.1f} % ({hits_k2}/{n_k2})   "
          f"bakgrund: {f_bg * 100:.1f} % ({hits_bg}/{n_bg})")
    print(f"  skillnad {obs_d * 100:+.1f} procentenheter, p = {p_v3:.4f}  "
          f"-> {'PASS' if v3 else 'FAIL'}")
    print("  artikeln (Dataset S5B): Sox2-konsensus 42,98 %, Sox3-konsensus 65,08 %")

    # ---- M1, M2, M3 ----
    print("\nmognadsmatt, H3K4me1:")
    d1, p1v = perm_test(k2_6, bg_6, rng, n_perm)
    m1 = bool(d1 > 0 and p1v < 0.01)
    print(f"  M1 log2(P1SC/P6SC): klass 2 median {np.median(k2_6):+.4f}, "
          f"bakgrund {np.median(bg_6):+.4f}, skillnad {d1:+.4f}, p = {p1v:.4f}"
          f"  -> {'PASS' if m1 else 'FAIL'}")
    m2 = bool(d1 >= M2_MARGIN)
    print(f"  M2 skillnad >= {M2_MARGIN}: {d1:+.4f}  -> {'PASS' if m2 else 'FAIL'}")
    d3, p3v = perm_test(k2_6, far_6, rng, n_perm)
    m3 = bool(d3 > 0 and p3v < 0.01)
    print(f"  M3 mot avlagsna SC-selektiva (n={len(far_6)}): median "
          f"{np.median(far_6):+.4f}, skillnad {d3:+.4f}, p = {p3v:.4f}"
          f"  -> {'PASS' if m3 else 'FAIL'}")
    d21, p21v = perm_test(k2_21, bg_21, rng, n_perm)
    print(f"  (sekundart) log2(P1SC/P21cSC): skillnad {d21:+.4f}, p = {p21v:.4f}")

    crit = {"V1_Eh5_Eh7_ingar": v1, "V2_Eh1_Eh3_uteslutna": v2,
            "V3_SOX2_anrikad": v3, "M1_over_matchad_bakgrund": m1,
            "M2_skillnad_minst_0.5": m2, "M3_genassociation_bar_effekten": m3}
    print(f"\n{'-' * 72}\nForregistrerade kriterier (commit {PREREG}):")
    for k, v in crit.items():
        print(f"  {'PASS' if v else 'FAIL'}  {k}")
    if not v3:
        verdict = "NO-GO (valideringsgrind V3 faller)"
    elif not m1:
        verdict = "NO-GO (M1 faller)"
    elif all(crit.values()):
        verdict = "GO"
    else:
        verdict = "DELVIS"
    print(f"\n  Utfall: {verdict}")

    out = {"test": "Genomtackande klass 2-definition", "prereg_commit": PREREG,
           "git_commit": subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                                        capture_output=True, text=True).stdout.strip(),
           "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
           "genome_build": C.GENOME_BUILD, "quick_mode": bool(args.quick),
           "contains_alphagenome_output": False,
           "definition": {"floor": floor, "ratio_min": RATIO_MIN, "gene_pad": GENE_PAD,
                          "far_pad": FAR_PAD, "s4d_genes": len(s4d)},
           "n_klass2": len(klass2), "n_far": len(far), "n_background": len(bgh),
           "paper_n": 6208, "ratio_to_paper": len(klass2) / 6208,
           "match_quality": {"klass2_p1sc_h3k4me1_median":
                             float(np.median([r[3] for r in k2h])),
                             "background_p1sc_h3k4me1_median":
                             float(np.median([r[3] for r in bgh]))},
           "V3": {"klass2_fraction": f_k2, "background_fraction": f_bg,
                  "n_scanned_klass2": n_k2, "n_scanned_background": n_bg,
                  "difference": obs_d, "p": p_v3,
                  "paper_sox2_consensus": 0.4298, "paper_sox3_consensus": 0.6508},
           "M1": {"klass2_median": float(np.median(k2_6)),
                  "background_median": float(np.median(bg_6)),
                  "difference": d1, "p": p1v},
           "M3": {"far_median": float(np.median(far_6)), "difference": d3, "p": p3v},
           "secondary_P21c": {"difference": d21, "p": p21v},
           "n_permutations": n_perm, "random_seed": C.RANDOM_SEED,
           "prereg_criteria": crit, "verdict": verdict}
    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    path = C.RESULTS / f"klass2_genomtackande_{stamp}.json"
    path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nSparat: {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
