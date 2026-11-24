#!/usr/bin/env python3
"""Mognadsaxeln, del 1: haller facit? Kriterium K1-K3.

Forregistrering: docs/mognadsaxel_prereg.md, commit 0b99a31.

Del 1 provar FACIT, inte modellen. Faller K1 eller K2 kors del 2 (modellen) inte alls -
da stoder uppmatt data inte premissen vid dessa regioner, och det ar ett giltigt fynd.

    python scripts/maturity_axis_part1.py [--quick]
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
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from otoswitch import config as C  # noqa: E402
from otoswitch.maturity import STAGES, log_change, region_score  # noqa: E402

PREREG = "0b99a31"
RAW = ROOT / "data" / "raw"
REFSEQ = RAW / "ucsc_mm10" / "ncbiRefSeqCurated.txt.gz"
S4D = RAW / "pnas2024" / "pnas.2418098121.sd04.xlsx"

CONTRAST_GENES = ["Sox2", "Hes5", "Lfng", "Prox1", "Fgfr3"]   # ska INTE stanga
TSS_PAD = 5_000
S4D_PAD = 200_000
BROAD_CHROMS = ("chr6", "chr18")
N_BACKGROUND = 100
POOL = 20_000
SEED = C.RANDOM_SEED


# ---------------------------------------------------------------- hjalpfunktioner

def git_commit() -> str:
    return subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                          capture_output=True, text=True).stdout.strip()


def load_tss() -> dict[str, list[tuple[str, int]]]:
    """{chrom: [(gennamn, tss), ...]} ur ncbiRefSeqCurated. Exakt name2, strandmedveten."""
    out: dict[str, list[tuple[str, int]]] = {}
    with gzip.open(REFSEQ, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            chrom, strand, tx_start, tx_end, name2 = f[2], f[3], int(f[4]), int(f[5]), f[12]
            if "_" in chrom:
                continue
            out.setdefault(chrom, []).append((name2, tx_start if strand == "+" else tx_end))
    return out


def s4d_genes() -> list[str]:
    wb = openpyxl.load_workbook(S4D, read_only=True)
    ws = wb["Dataset S4D"]
    rows = [r[0] for r in ws.iter_rows(min_row=2, max_col=1, values_only=True)]
    return [str(g).strip() for g in rows if g]


def nearest_tss_distance(tss: np.ndarray, pos: np.ndarray) -> np.ndarray:
    idx = np.searchsorted(tss, pos)
    idx = np.clip(idx, 1, len(tss) - 1)
    return np.minimum(np.abs(pos - tss[idx - 1]), np.abs(pos - tss[idx]))


def deciles(values: np.ndarray) -> np.ndarray:
    """Decilgrans-index 0..9 for varje varde, mot sin egen fordelning."""
    edges = np.quantile(values, np.linspace(0, 1, 11)[1:-1])
    return np.searchsorted(edges, values)


# ---------------------------------------------------------------- matchad bakgrund

def background_pool(chrom: str, length: int, chrom_size: int, tss_sorted: np.ndarray,
                    rng: np.random.Generator, n: int) -> dict[str, np.ndarray]:
    """Slumpfonster pa samma kromosom, samma langdklass (+/-20 %)."""
    lo = rng.integers(0, chrom_size - length, size=n)
    lens = rng.integers(int(length * 0.8), int(length * 1.2) + 1, size=n)
    hi = lo + lens
    p1 = np.array([region_score(RAW, "P1SC", chrom, int(a), int(b))
                   for a, b in zip(lo, hi, strict=True)])
    dist = nearest_tss_distance(tss_sorted, (lo + hi) // 2)
    return {"start": lo, "end": hi, "p1sc": p1, "tss_dist": dist}


def matched_background(target: dict, pool: dict, chrom: str, rng: np.random.Generator,
                       n: int) -> list[dict]:
    """Valj n bakgrundsfonster som delar BADE TSS-avstands- och P1SC-nivadecil med malet.

    Matchningen pa P1SC-niva ar nodvandig: utan den jamfors starka element mot svaga,
    och ett starkt element har mer att tappa.
    """
    d_dec = deciles(pool["tss_dist"])
    p_dec = deciles(pool["p1sc"])
    t_d = int(np.searchsorted(np.quantile(pool["tss_dist"], np.linspace(0, 1, 11)[1:-1]),
                              target["tss_dist"]))
    t_p = int(np.searchsorted(np.quantile(pool["p1sc"], np.linspace(0, 1, 11)[1:-1]),
                              target["p1sc"]))
    cand = np.flatnonzero((d_dec == t_d) & (p_dec == t_p))
    relaxed = False
    if len(cand) < n:                       # faller tillbaka pa enbart P1SC-niva
        cand = np.flatnonzero(p_dec == t_p)
        relaxed = True
    pick = rng.choice(cand, size=min(n, len(cand)), replace=False)
    out = []
    for i in pick:
        a, b = int(pool["start"][i]), int(pool["end"][i])
        out.append({"start": a, "end": b, "relaxed": relaxed,
                    "P6SC": region_score(RAW, "P6SC", chrom, a, b),
                    "P21cSC": region_score(RAW, "P21cSC", chrom, a, b),
                    "p1sc": float(pool["p1sc"][i])})
    return out


# ---------------------------------------------------------------- huvudprogram

def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true",
                    help="mindre bakgrundspool, for att prova koden - inte for resultat")
    args = ap.parse_args()
    pool_n = 2_000 if args.quick else POOL
    rng = np.random.default_rng(SEED)

    enh = [r for r in json.loads((ROOT / "data" / "enhancers.json").read_text())["enhancers"]
           if r["genome_build"] == "mm10"]
    targets = [r for r in enh if r.get("enhancer_class") == 2]
    regions = json.loads((ROOT / "data" / "regions.json").read_text())["genes"]["mm10"]
    tss_by_chrom = load_tss()
    tss_sorted = {c: np.sort(np.array([t for _, t in v])) for c, v in tss_by_chrom.items()}
    chrom_sizes = {c: int(max(t for _, t in v)) for c, v in tss_by_chrom.items()}

    print(f"Mognadsaxeln del 1 - facit. Forregistrering {PREREG}.")
    print(f"Genomnormaliserad H3K4me1, {len(targets)} malregioner, "
          f"{len(CONTRAST_GENES)} kontrastgener.\n")

    # ---- malgrupp: klass 2 ----
    print(f"{'region':10} {'P1SC':>8} {'P6SC':>8} {'P21cSC':>8} {'P21uSC':>8}"
          f" {'log2 P1/P6':>11} {'log2 P1/P21c':>13}")
    target_rows = []
    for r in targets:
        sc = {s: region_score(RAW, s, r["chrom"], r["start"], r["end"]) for s in STAGES}
        l6, l21 = log_change(sc["P1SC"], sc["P6SC"]), log_change(sc["P1SC"], sc["P21cSC"])
        target_rows.append({"id": r["id"], "chrom": r["chrom"], "start": r["start"],
                            "end": r["end"], "scores": sc,
                            "log2_P1_P6": l6, "log2_P1_P21c": l21,
                            "log2_P1_P21u": log_change(sc["P1SC"], sc["P21uSC"])})
        print(f"{r['id']:10} {sc['P1SC']:8.4f} {sc['P6SC']:8.4f} {sc['P21cSC']:8.4f} "
              f"{sc['P21uSC']:8.4f} {l6:11.3f} {l21:13.3f}")

    # ---- kontrastgrupp: ska INTE stanga ----
    print(f"\n{'kontrast':10} {'P1SC':>8} {'P6SC':>8} {'P21cSC':>8}"
          f" {'log2 P1/P6':>11} {'log2 P1/P21c':>13}")
    contrast_rows = []
    for g in CONTRAST_GENES:
        rg = regions[g]
        a, b = rg["tss"] - TSS_PAD, rg["tss"] + TSS_PAD
        sc = {s: region_score(RAW, s, rg["chrom"], a, b) for s in STAGES}
        l6, l21 = log_change(sc["P1SC"], sc["P6SC"]), log_change(sc["P1SC"], sc["P21cSC"])
        contrast_rows.append({"gene": g, "chrom": rg["chrom"], "start": a, "end": b,
                              "scores": sc, "log2_P1_P6": l6, "log2_P1_P21c": l21})
        print(f"{g:10} {sc['P1SC']:8.4f} {sc['P6SC']:8.4f} {sc['P21cSC']:8.4f} "
              f"{l6:11.3f} {l21:13.3f}")

    # ---- K1 ----
    t_mean21 = float(np.mean([r["log2_P1_P21c"] for r in target_rows]))
    c_med21 = float(np.median([r["log2_P1_P21c"] for r in contrast_rows]))
    k1 = bool(all(r["log2_P1_P21c"] > 0 for r in target_rows) and (t_mean21 - c_med21) >= 1.0)
    print(f"\nK1: klass 2-medel log2(P1/P21c) = {t_mean21:+.3f}, "
          f"kontrastmedian = {c_med21:+.3f}, skillnad = {t_mean21 - c_med21:+.3f} (krav >= 1,0)"
          f"  -> {'PASS' if k1 else 'FAIL'}")

    # ---- K2: matchad bakgrund ----
    print(f"\nmatchad bakgrund, {N_BACKGROUND} per malregion ur pool pa {pool_n} ...")
    for row in target_rows:
        chrom, length = row["chrom"], row["end"] - row["start"]
        pool = background_pool(chrom, length, chrom_sizes[chrom], tss_sorted[chrom],
                               rng, pool_n)
        tgt = {"p1sc": row["scores"]["P1SC"],
               "tss_dist": float(nearest_tss_distance(
                   tss_sorted[chrom], np.array([(row["start"] + row["end"]) // 2]))[0])}
        bg = matched_background(tgt, pool, chrom, rng, N_BACKGROUND)
        bl21 = np.array([log_change(b["p1sc"], b["P21cSC"]) for b in bg])
        bl6 = np.array([log_change(b["p1sc"], b["P6SC"]) for b in bg])
        pct21 = float((bl21 < row["log2_P1_P21c"]).mean() * 100)
        pct6 = float((bl6 < row["log2_P1_P6"]).mean() * 100)
        row["bg"] = {"n": len(bg), "relaxed": bool(bg[0]["relaxed"]) if bg else None,
                     "median_log2_P1_P21c": float(np.median(bl21)),
                     "p95_log2_P1_P21c": float(np.percentile(bl21, 95)),
                     "percentile_P1_P21c": pct21, "percentile_P1_P6": pct6,
                     "tss_dist": tgt["tss_dist"]}
        print(f"  {row['id']:6} P1/P21c {row['log2_P1_P21c']:+.3f} vs bakgrundsmedian "
              f"{np.median(bl21):+.3f} (p95 {np.percentile(bl21, 95):+.3f}) "
              f"-> percentil {pct21:.1f}" + ("  [relaxad matchning]" if bg[0]["relaxed"] else ""))

    k2_targets = bool(all(r["bg"]["percentile_P1_P21c"] > 95 for r in target_rows))

    # ---- K2 bred: Dataset S4D-toppar pa chr6/chr18 ----
    print("\nDataset S4D (bred malgrupp) ...")
    s4d = set(s4d_genes())
    s4d_windows = []
    for chrom in BROAD_CHROMS:
        for name, tss in tss_by_chrom[chrom]:
            if name in s4d:
                s4d_windows.append((chrom, max(0, tss - S4D_PAD), tss + S4D_PAD, name))
    # Enheten ar P1SC-toppar INOM fonstren, inte fonstret som helhet: artikelns egen
    # enhet ar toppar (6 208 klass 2-lika toppar), och ett 400 kb-fonster domineras
    # annars av bakgrund. Detta ar en tolkning gjord efter forregistreringen - se
    # resultatdokumentet.
    from otoswitch.maturity import _load  # noqa: PLC0415
    peak_rows = []
    seen: set[tuple[str, int, int]] = set()
    for chrom, lo, hi, _ in s4d_windows:
        arrays, _ = _load(RAW, STAGES["P1SC"][0])
        pk = arrays.get(chrom, np.empty((0, 3)))
        hit = (pk[:, 1] > lo) & (pk[:, 0] < hi)
        for a, b, _v in pk[hit]:
            key = (chrom, int(a), int(b))
            if key in seen:
                continue
            seen.add(key)
            peak_rows.append((chrom, int(a), int(b)))
    print(f"  {len(s4d_windows)} S4D-gener pa chr6/chr18, {len(peak_rows)} unika P1SC-toppar")

    bl = []
    for chrom, a, b in peak_rows:
        p1 = region_score(RAW, "P1SC", chrom, a, b)
        p6 = region_score(RAW, "P6SC", chrom, a, b)
        p21 = region_score(RAW, "P21cSC", chrom, a, b)
        bl.append((log_change(p1, p6), log_change(p1, p21)))
    bl = np.array(bl)
    s4d_med6, s4d_med21 = float(np.median(bl[:, 0])), float(np.median(bl[:, 1]))
    print(f"  median log2(P1SC/P6SC) = {s4d_med6:+.4f}   "
          f"median log2(P1SC/P21cSC) = {s4d_med21:+.4f}")
    frac_down = float((bl[:, 0] > 0.5).mean())
    print(f"  andel toppar med log2(P1/P6) > 0,5 = {frac_down * 100:.1f} %  "
          f"(artikeln: 82,5 % pa ATAC, log2FC < -0,5)")

    # ---- K3: bar P6-ledet effekten? ----
    k3_each = {}
    for row in target_rows:
        total = row["scores"]["P1SC"] - row["scores"]["P21cSC"]
        at_p6 = row["scores"]["P1SC"] - row["scores"]["P6SC"]
        frac = float(at_p6 / total) if total > 0 else float("nan")
        k3_each[row["id"]] = frac
        print(f"\nK3 {row['id']}: {frac * 100:.1f} % av total P1->P21c-nedgang redan vid P6")
    k3 = bool(any(v >= 0.5 for v in k3_each.values() if v == v))

    # ---- kontrollarmar ----
    print("\nkontrollarmar:")
    all_files = [f for s in ("P1SC", "P6SC", "P21cSC") for f in STAGES[s]]
    perm_rng = np.random.default_rng(SEED + 99)
    perm = []
    for _ in range(20):
        sh = list(perm_rng.permutation(all_files))
        groups = {"P1SC": sh[:2], "P6SC": sh[2:4], "P21cSC": sh[4:6]}
        vals = []
        for r in targets:
            a = region_score(RAW, "P1SC", r["chrom"], r["start"], r["end"],
                             files=groups["P1SC"])
            b = region_score(RAW, "P21cSC", r["chrom"], r["start"], r["end"],
                             files=groups["P21cSC"])
            vals.append(log_change(a, b))
        perm.append(float(np.mean(vals)))
    perm = np.array(perm)
    print(f"  permuterade stadieetiketter (n=20): medel {perm.mean():+.3f}, "
          f"spann [{perm.min():+.3f}, {perm.max():+.3f}]; observerat {t_mean21:+.3f}")

    orth = [log_change(r["scores"]["P21cSC"], r["scores"]["P21uSC"]) for r in target_rows]
    print(f"  ortogonal kontrast P21cSC vs P21uSC: {[round(v, 3) for v in orth]} "
          f"(tva mogna stadier - ska vara nara 0)")

    naive = float(np.median(bl[:, 1]))
    print(f"  naiv baslinje: S4D-medianens nedgang {naive:+.3f} - malregionerna maste "
          f"sla detta, inte bara vara positiva")

    rho_depth = float(spearmanr([r["scores"]["P1SC"] for r in target_rows + contrast_rows],
                                [r["log2_P1_P21c"] for r in target_rows + contrast_rows]
                                ).statistic)
    print(f"  nivaberoende: Spearman(P1SC-niva, log2-nedgang) = {rho_depth:+.3f} "
          f"over {len(target_rows) + len(contrast_rows)} regioner")

    # ---- utfall ----
    crit = {"K1_klass2_stanger_kontrast_inte": k1,
            "K2_over_matchad_bakgrund": k2_targets,
            "K3_P6_bar_effekten": k3}
    print(f"\n{'-' * 72}\nForregistrerade kriterier (commit {PREREG}):")
    for k, v in crit.items():
        print(f"  {'PASS' if v else 'FAIL'}  {k}")
    verdict = "FACIT HALLER" if all(crit.values()) else "FACIT HALLER INTE"
    print(f"\n  Del 1: {verdict}")
    print("  Del 2 (modellen) kors "
          + ("" if k1 and k2_targets else "INTE - ") + "enligt forregistreringen.")

    out = {"test": "Mognadsaxeln del 1 (facit)", "prereg_commit": PREREG,
           "git_commit": git_commit(),
           "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
           "genome_build": C.GENOME_BUILD, "mark": "H3K4me1",
           "normalization": "genome-wide mean signalValue per replicate file",
           "contains_alphagenome_output": False,
           "quick_mode": bool(args.quick), "background_pool": pool_n,
           "random_seed": SEED,
           "targets": target_rows, "contrast": contrast_rows,
           "s4d": {"n_genes_chr6_chr18": len(s4d_windows), "n_peaks": len(peak_rows),
                   "median_log2_P1_P6": s4d_med6, "median_log2_P1_P21c": s4d_med21,
                   "fraction_log2_P1_P6_over_0.5": frac_down},
           "controls": {"permuted_stage_labels": {"n": 20, "mean": float(perm.mean()),
                                                  "min": float(perm.min()),
                                                  "max": float(perm.max())},
                        "orthogonal_P21c_vs_P21u": [float(v) for v in orth],
                        "level_dependence_spearman": rho_depth},
           "k3_fraction_at_P6": k3_each,
           "prereg_criteria": crit, "verdict": verdict}
    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    path = C.RESULTS / f"maturity_part1_{stamp}.json"
    path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nSparat: {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
