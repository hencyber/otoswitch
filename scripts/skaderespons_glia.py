#!/usr/bin/env python3
"""Damage-responsive element selection in retinal Muller glia (GSE135406).

Pre-registration: docs/skaderespons_glia_prereg.md (including the 2026-12-12 amendment
to DR1 and DR2, which moved significance onto the permutation null).
Genome build: mm10 (GRCm38). AlphaGenome output: NONE.

    .venv/bin/python -u scripts/skaderespons_glia.py --dry-run
    .venv/bin/python -u scripts/skaderespons_glia.py --steg dr1
    .venv/bin/python -u scripts/skaderespons_glia.py --steg alla
"""

from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import binomtest, fisher_exact, spearmanr

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from otoswitch import jsonio  # noqa: E402

# --- locked by the pre-registration -----------------------------------------
SEED = 42
N_PERM = 1_000
MM10_CHROMS = frozenset([f"chr{i}" for i in range(1, 20)] + ["chrX", "chrY"])
DR1_LOG2FC = 1.0
DR1_MIN_N = 200
DR1_MAX_EFDR = 0.05
DR2_LOG2FC = 0.5
DR2_MIN_N = 50
DR2_MAX_EFDR = 0.10
DR3_MAX_DEPTH_RHO = 0.15
DR3_MAX_PERM_FRAC = 0.05

CTRL = ["mmATACdevP60R1", "mmATACdevP60R2"]
NMDA_TP = {
    "3hr": ["mmATACnmdaP03R1", "mmATACnmdaP03R2"],
    "6hr": ["mmATACnmdaP06R1", "mmATACnmdaP06R2"],
    "12hr": ["mmATACnmdaP12R1", "mmATACnmdaP12R2"],
    "48hr": ["mmATACnmdaP48R2", "mmATACnmdaP48R3"],
}
LD_TP = {
    "10hr": ["mmATACldP10R1", "mmATACldP10R2"],
    "16hr": ["mmATACldP16R1", "mmATACldP16R2"],
    "24hr": ["mmATACldP24R2", "mmATACldP24R3"],
    "36hr": ["mmATACldP36R1", "mmATACldP36R2"],
}
LDP00 = ["mmATACldP00R1", "mmATACldP00R2"]


def git_commit() -> str:
    return subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                          capture_output=True, text=True).stdout.strip()


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        while chunk := f.read(8 << 20):
            h.update(chunk)
    return h.hexdigest()


def normalisera(M: np.ndarray) -> np.ndarray:
    """log2(CPM + 1) per library, using each library's total counts in peaks."""
    djup = M.sum(axis=0)
    return np.log2(M / djup[None, :] * 1e6 + 1.0)


def induktion(L: np.ndarray, kol: dict[str, int], arm_tp: dict[str, list[str]],
              min_log2fc: float) -> tuple[np.ndarray, np.ndarray, dict[str, np.ndarray]]:
    """Pooled log2FC, the per-replicate reproducibility mask, and per-timepoint log2FC.

    The reproducibility mask requires min_log2fc in BOTH replicates of at least one
    timepoint, so a single outlying library cannot carry a region (prereg §8).
    """
    c = L[:, [kol[p] for p in CTRL]].mean(axis=1)
    alla = [kol[p] for tp in arm_tp.values() for p in tp]
    poolad = L[:, alla].mean(axis=1) - c
    per_tp: dict[str, np.ndarray] = {}
    repro = np.zeros(L.shape[0], dtype=bool)
    for namn, prov in arm_tp.items():
        idx = [kol[p] for p in prov]
        per_tp[namn] = L[:, idx].mean(axis=1) - c
        baas = np.ones(L.shape[0], dtype=bool)
        for i in idx:
            baas &= (L[:, i] - c) >= min_log2fc
        repro |= baas
    return poolad, repro, per_tp


def dr_mask(L: np.ndarray, kol: dict[str, int], arm_tp: dict[str, list[str]],
            min_log2fc: float, under_median: np.ndarray) -> np.ndarray:
    poolad, repro, _ = induktion(L, kol, arm_tp, min_log2fc)
    return (poolad >= min_log2fc) & repro & under_median


def permutera(L: np.ndarray, prov: list[str], arm_tp: dict[str, list[str]],
              min_log2fc: float, under_median: np.ndarray, n_perm: int,
              seed: int) -> np.ndarray:
    """Count qualifying regions under n_perm random relabellings.

    Group sizes and the replicate pairing structure are preserved; only which library
    sits in which slot is shuffled.
    """
    rng = np.random.default_rng(seed)
    slots = CTRL + [p for tp in arm_tp.values() for p in tp]
    n = len(slots)
    ut = np.empty(n_perm, dtype=np.int64)
    for k in range(n_perm):
        blandad = rng.permutation(prov)[:n]
        kol_p = {slot: prov.index(blandad[i]) for i, slot in enumerate(slots)}
        ut[k] = int(dr_mask(L, kol_p, arm_tp, min_log2fc, under_median).sum())
    return ut


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--steg", default="dr1", choices=["dr1", "alla"])
    ap.add_argument("--n-perm", type=int, default=N_PERM)
    args = ap.parse_args()

    pq = ROOT / "data" / "processed" / "gse135406_mouse.parquet"
    print(f"indata: {pq}")
    if args.dry_run:
        print("--dry-run: inget korrs.")
        return 0

    df = pd.read_parquet(pq)
    prov = [c for c in df.columns if c.startswith("mmATAC")]
    kanon = df.chrom.isin(MM10_CHROMS)
    print(f"toppar: {len(df)}  kanoniska: {int(kanon.sum())}")

    d = df[kanon].reset_index(drop=True)
    kand = (d.peak_type != "promoter").to_numpy()
    print(f"  DR_CAND (icke-promotor): {int(kand.sum())}   DR_PROM: {int((~kand).sum())}")

    M = d[prov].to_numpy(np.float64)
    L = normalisera(M)
    kol = {p: i for i, p in enumerate(prov)}

    # baseline below the DR_CAND median, computed on candidates only (prereg §5)
    ctrl_cpm = (M[:, [kol[p] for p in CTRL]] / M[:, [kol[p] for p in CTRL]].sum(0)
                [None, :] * 1e6).mean(axis=1)
    med = float(np.median(ctrl_cpm[kand]))
    under_median = ctrl_cpm < med
    print(f"  baslinjemedian (DR_CAND devP60 CPM): {med:.3f}")

    res: dict[str, Any] = {}

    # ---------------- DR1 ----------------
    t0 = time.time()
    pool_n, repro_n, tp_n = induktion(L, kol, NMDA_TP, DR1_LOG2FC)
    dr1 = (pool_n >= DR1_LOG2FC) & repro_n & under_median & kand
    n_dr1 = int(dr1.sum())
    perm_n = permutera(L, prov, NMDA_TP, DR1_LOG2FC, under_median & kand,
                       args.n_perm, SEED)
    efdr = float(np.median(perm_n) / n_dr1) if n_dr1 else float("nan")
    dr1_pass = n_dr1 >= DR1_MIN_N and efdr <= DR1_MAX_EFDR
    print(f"\nDR1: {n_dr1} regioner   permutationsnull median={np.median(perm_n):.0f} "
          f"p99={np.percentile(perm_n,99):.0f}   empirisk FDR={efdr:.4f}  "
          f"-> {'PASS' if dr1_pass else 'FAIL'}   ({time.time()-t0:.0f}s)")
    res["DR1_INDUCTION"] = {
        "n_regions": n_dr1, "min_required": DR1_MIN_N,
        "empirical_fdr": efdr, "max_allowed_fdr": DR1_MAX_EFDR,
        "perm_median": float(np.median(perm_n)), "perm_p99": float(np.percentile(perm_n, 99)),
        "perm_max": int(perm_n.max()), "n_permutations": args.n_perm,
        "per_timepoint_median_log2fc": {k: float(np.median(v[dr1])) for k, v in tp_n.items()}
        if n_dr1 else {},
        "pass": bool(dr1_pass),
    }

    # ---------------- DR2 ----------------
    pool_l, repro_l, tp_l = induktion(L, kol, LD_TP, DR2_LOG2FC)
    dr2 = dr1 & (pool_l >= DR2_LOG2FC) & repro_l
    n_dr2 = int(dr2.sum())
    perm_l = permutera(L, prov, LD_TP, DR2_LOG2FC, dr1, args.n_perm, SEED + 1)
    efdr2 = float(np.median(perm_l) / n_dr2) if n_dr2 else float("nan")
    dr2_pass = n_dr2 >= DR2_MIN_N and efdr2 <= DR2_MAX_EFDR
    print(f"DR2: {n_dr2} av DR1 bekraftas i ljusskada   empirisk FDR={efdr2:.4f}  "
          f"-> {'PASS' if dr2_pass else 'FAIL'}")
    res["DR2_BOTH_INSULTS"] = {
        "n_regions": n_dr2, "min_required": DR2_MIN_N,
        "empirical_fdr": efdr2, "max_allowed_fdr": DR2_MAX_EFDR,
        "perm_median": float(np.median(perm_l)), "n_permutations": args.n_perm,
        "pass": bool(dr2_pass),
    }

    # ---------------- DR3 ----------------
    # 3.1 permutation already computed; 3.2 depth; 3.3 promoter depletion
    djup = M.sum(axis=0)
    d_nmda = djup[[kol[p] for tp in NMDA_TP.values() for p in tp]].mean()
    d_ctrl = djup[[kol[p] for p in CTRL]].mean()
    # Abundance trend, replacing the depth proxy pre-registered in 5/DR3.2.
    # That proxy was ill-specified (library depth is per-library, so a "per-region
    # difference in depth" is a constant) and the first implementation of it, the
    # fraction of a region's signal sitting in the injured arm, is circular with
    # log2FC by construction. See the 2026-12-12 amendment in the pre-registration.
    abundans = np.log2(M.sum(axis=1) + 1.0)
    rho_depth, p_depth = spearmanr(pool_n[kand], abundans[kand])

    # Unambiguous null (prereg §9): split the injured arm's replicates into two
    # groups that share timepoint, protocol and biology, differing only by
    # replicate. Any region recovered is purely technical.
    #
    # This replaces an ldP00-versus-devP60 "baseline versus baseline" control,
    # which was never a null: §1 of the pre-registration states that ldP00 is GEO
    # condition "Light damage", so that contrast contains a real injury difference.
    # Its figure is still reported below, but it does not gate.
    a_idx = [kol[tp[0]] for tp in NMDA_TP.values()]
    b_idx = [kol[tp[1]] for tp in NMDA_TP.values()]
    split_n = []
    for bas, ins in ((a_idx, b_idx), (b_idx, a_idx)):
        c_s = L[:, bas].mean(axis=1)
        pool_s = L[:, ins].mean(axis=1) - c_s
        rep_s = np.zeros(L.shape[0], dtype=bool)
        for i in ins:
            rep_s |= (L[:, i] - c_s) >= DR1_LOG2FC
        cpm_s = (M[:, bas] / M[:, bas].sum(axis=0)[None, :] * 1e6).mean(axis=1)
        m_s = (pool_s >= DR1_LOG2FC) & rep_s & (cpm_s < np.median(cpm_s[kand])) & kand
        split_n.append(int(m_s.sum()))
    repl_split = max(split_n)
    split_kvot = float(repl_split / n_dr1) if n_dr1 else float("nan")

    # Promoter rate: apply the identical machinery to the promoter arm and compare.
    # The pre-registered form asked whether DR1 is promoter-depleted, but DR_CAND
    # excludes promoters by construction, so that test was degenerate (prereg §9).
    pool_p, repro_p, _ = induktion(L, kol, NMDA_TP, DR1_LOG2FC)
    prom_mask = ~kand
    und_p = ctrl_cpm < float(np.median(ctrl_cpm[prom_mask]))
    n_prom_hit = int(((pool_p >= DR1_LOG2FC) & repro_p & und_p & prom_mask).sum())
    orr_pd, pp_pd = fisher_exact([[n_dr1, int(kand.sum()) - n_dr1],
                                  [n_prom_hit, int(prom_mask.sum()) - n_prom_hit]])

    # The unadjusted comparison above is confounded: hit rate falls monotonically with
    # baseline accessibility, and promoters sit far higher (median 11.1 vs 3.1 CPM), so
    # a ceiling effect inflates it. Mantel-Haenszel across baseline strata is the
    # adjusted estimate, and it is the one the result document must quote.
    traff_alla = (pool_p >= DR1_LOG2FC) & repro_p
    kant = np.percentile(ctrl_cpm, np.arange(0, 101, 5))
    mh_num = mh_den = 0.0
    n_strata = n_riktning = 0
    for i in range(len(kant) - 1):
        inom = (ctrl_cpm >= kant[i]) & ((ctrl_cpm < kant[i + 1]) if i < len(kant) - 2
                                        else (ctrl_cpm <= kant[i + 1]))
        aa = int((inom & kand & traff_alla).sum())
        bb = int((inom & kand & ~traff_alla).sum())
        cc = int((inom & prom_mask & traff_alla).sum())
        ddd = int((inom & prom_mask & ~traff_alla).sum())
        n_s = aa + bb + cc + ddd
        if min(aa + bb, cc + ddd) < 50 or n_s == 0:
            continue
        n_strata += 1
        if aa / (aa + bb) > cc / (cc + ddd):
            n_riktning += 1
        mh_num += aa * ddd / n_s
        mh_den += bb * cc / n_s
    mh_or = float(mh_num / mh_den) if mh_den else float("nan")
    tecken_p = float(binomtest(n_riktning, n_strata, 0.5).pvalue) if n_strata else float("nan")

    # Absolute coverage of the DR1 set. The pre-registered baseline filter selects for
    # low-baseline regions by construction, so this records how low: it bears on whether
    # individual regions can carry a wet-lab panel, not on the set-level verdict.
    ra_ctrl = M[:, [kol[p] for p in CTRL]].mean(axis=1)
    tackning = {
        "median_raw_reads_ctrl": float(np.median(ra_ctrl[dr1])) if n_dr1 else float("nan"),
        "median_baseline_cpm": float(np.median(ctrl_cpm[dr1])) if n_dr1 else float("nan"),
        "median_baseline_cpm_all_candidates": float(np.median(ctrl_cpm[kand])),
        "fraction_below_1_cpm": float((ctrl_cpm[dr1] < 1.0).mean()) if n_dr1 else float("nan"),
    }
    perm_frac = float(np.median(perm_n) / n_dr1) if n_dr1 else float("nan")
    dr3_pass = (perm_frac < DR3_MAX_PERM_FRAC
                and abs(rho_depth) < DR3_MAX_DEPTH_RHO
                and split_kvot < DR3_MAX_PERM_FRAC
                and mh_or > 1.0 and tecken_p < 0.05)
    print(f"DR3: permutationsandel={perm_frac:.4f}  abundans rho={rho_depth:+.4f}")
    print(f"     replikatdelning (entydig null): {split_n} -> {split_kvot:.4f} av DR1")
    print(f"     promotorrat: {100*n_prom_hit/int(prom_mask.sum()):.2f} % mot distalt "
          f"{100*n_dr1/int(kand.sum()):.2f} %  ojusterad OR={orr_pd:.3f}")
    print(f"     baslinjejusterad (Mantel-Haenszel, {n_strata} strata): OR={mh_or:.3f}  "
          f"riktning {n_riktning}/{n_strata}  teckentest p={tecken_p:.2e}")
    print(f"     DR1-tackning: median {tackning['median_raw_reads_ctrl']:.1f} ra las i "
          f"devP60, {100*tackning['fraction_below_1_cpm']:.1f} % under 1.0 CPM")
    print(f"     -> {'PASS' if dr3_pass else 'FAIL'}")
    res["DR3_SPECIFICITY"] = {
        "perm_fraction": perm_frac, "max_allowed": DR3_MAX_PERM_FRAC,
        "abundance_rho": float(rho_depth), "abundance_p": float(p_depth),
        "max_allowed_abs_rho": DR3_MAX_DEPTH_RHO,
        "replicate_split_regions": split_n,
        "replicate_split_fraction_of_dr1": split_kvot,
        "mean_depth_nmda": float(d_nmda), "mean_depth_ctrl": float(d_ctrl),
        "promoter_hits": n_prom_hit, "n_promoters": int(prom_mask.sum()),
        "promoter_rate": float(n_prom_hit / int(prom_mask.sum())),
        "distal_rate": float(n_dr1 / int(kand.sum())),
        "promoter_fisher_or_unadjusted": float(orr_pd),
        "promoter_fisher_p_unadjusted": float(pp_pd),
        "promoter_mantel_haenszel_or": mh_or,
        "promoter_mh_strata": n_strata,
        "promoter_mh_direction_consistent": n_riktning,
        "promoter_mh_sign_test_p": tecken_p,
        "dr1_coverage": tackning,
        "note": ("The ldP00 baseline-versus-baseline gate was removed: prereg §1 states "
                 "ldP00 is GEO condition 'Light damage', so that contrast is not a null. "
                 "See prereg §9."),
        "pass": bool(dr3_pass),
    }

    # 4.3.4 baseline-concordance control
    l0 = L[:, [kol[p] for p in LDP00]].mean(axis=1) - L[:, [kol[p] for p in CTRL]].mean(axis=1)
    flagged = int((dr1 & (l0 >= DR1_LOG2FC)).sum())
    print(f"     ldP00-baslinjekontroll: {flagged} av {n_dr1} DR1-regioner lika hoga i ldP00 "
          f"({100*flagged/max(n_dr1,1):.1f} %)")
    res["baseline_concordance_ldP00"] = {
        "n_flagged": flagged, "n_dr1": n_dr1,
        "fraction": float(flagged / n_dr1) if n_dr1 else float("nan"),
        "note": ("ldP00 is GEO condition 'Light damage', time 'Adult', so it is not an "
                 "uninjured control; a high fraction here would mean DR1 partly reflects "
                 "protocol or batch rather than injury."),
    }

    # Library correlation structure, recorded because the result document cites it
    # as the mechanism behind the DR3 failure.
    C = np.corrcoef(L[kand].T)
    armar = {
        "control": [kol[p] for p in CTRL],
        "nmda": [kol[p] for tp in NMDA_TP.values() for p in tp],
        "ldP00": [kol[p] for p in LDP00],
        "ld": [kol[p] for tp in LD_TP.values() for p in tp],
    }
    struktur: dict[str, float] = {}
    namn = list(armar)
    for i, a in enumerate(namn):
        for b in namn[i:]:
            v = [C[x, y] for x in armar[a] for y in armar[b] if x != y]
            struktur[f"{a}_vs_{b}"] = float(np.mean(v))
    res["library_correlation_structure"] = struktur
    print("     biblioteksstruktur: " + "  ".join(
        f"{k}={v:.3f}" for k, v in struktur.items() if k.split("_vs_")[0] ==
        k.split("_vs_")[1] or k.startswith("control")))

    # ---------------- output ----------------
    ut_bed = ROOT / "data" / "processed" / "dr1_glia_damage.bed"
    if n_dr1:
        sel = d.loc[dr1, ["chrom", "start", "end", "peak_id", "peak_type", "gene"]].copy()
        sel["log2fc_nmda"] = pool_n[dr1]
        sel["log2fc_ld"] = pool_l[dr1]
        sel["dr2"] = dr2[dr1]
        sel.sort_values("log2fc_nmda", ascending=False).to_csv(
            ut_bed, sep="\t", index=False, header=False)
        print(f"\nDR1-regioner skrivna: {ut_bed}")

    stamp = dt.datetime.now(dt.UTC).strftime("%Y%m%d-%H%M%S")
    out = ROOT / "results" / f"skaderespons_glia_{stamp}.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(jsonio.dumps({
        "analysis": "skaderespons_glia",
        "prereg": "docs/skaderespons_glia_prereg.md",
        "series": "GSE135406",
        "genome_builds": {"mouse": "mm10/GRCm38"},
        "contains_alphagenome_output": False,
        "git_commit": git_commit(),
        "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
        "seed": SEED,
        "input_sha256": {"parquet": sha256(pq)},
        "n_peaks_total": int(len(df)),
        "n_peaks_canonical": int(kanon.sum()),
        "n_dr_cand": int(kand.sum()),
        "baseline_median_cpm": med,
        "criteria": res,
    }))
    print(f"resultat: {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
