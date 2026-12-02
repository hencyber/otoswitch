#!/usr/bin/env python3
"""Triangulering av mogna kokleära stödjecells-transkriptionsfaktorer (train enbart).

Förregistrering: docs/tf_mogen_prereg.md.
Genombygge: mm10 (GRCm38).
Dataläckageregel: Skikt 1 använder ENBART split == "train" i peak_matrix_v2.parquet
med hård assert att noll fönster förekommer på chr6, chr18, chr9 eller chr13.

    .venv/bin/python scripts/kartlagg_tf_mogen.py --dry-run
    .venv/bin/python -u scripts/kartlagg_tf_mogen.py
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
import pandas as pd
import pyBigWig
from pyfaidx import Fasta
from scipy.stats import false_discovery_control, fisher_exact, mannwhitneyu, spearmanr

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

from audit_ap3_och_mogen_grammatik import (  # noqa: E402
    CORE,
    FORBIDDEN_CHROMS_PART2,
    FULL,
    GC_CALIPER,
    PSEUDOCOUNT_LOG2,
    SCAN_DEVICE,
    TSS_DIST_MIN,
    gc_content,
    intervals_overlap_mask,
    load_atac_peaks_min_sig,
    load_tss_by_chrom,
    match_by_gc,
    nearest_tss_info,
    sample_random_distal_controls,
    summary_stats,
)
from fetch_motifs_mogen import CANDIDATE_TFS  # noqa: E402
from motivberoende import pwm_logodds  # noqa: E402

from otoswitch import config as C  # noqa: E402
from otoswitch import motifscan  # noqa: E402
from otoswitch.maturity import _load as load_histone_narrowpeak  # noqa: E402
from otoswitch.maturity import _profile as histone_profile  # noqa: E402
from otoswitch.maturity import region_score  # noqa: E402

RAW = ROOT / "data" / "raw"
PROCESSED = ROOT / "data" / "processed"
MOTIF_DIR = ROOT / "data" / "motifs_mogen"
GENOME = RAW / "genome" / "mm10.fa"
CHROMSIZES = RAW / "genome" / "mm10.chrom.sizes"
REFSEQ = RAW / "ucsc_mm10" / "ncbiRefSeqCurated.txt.gz"
PEAK_MATRIX_V2 = PROCESSED / "peak_matrix_v2.parquet"
HISTONE_DIR = RAW / "GSE150010_histones"
EXT_DIR = RAW / "GSE224563"
SCRNA_DIR = RAW / "GSE137299"

PROMOTER_FLANK_BP = 2_000
PWM_FRACS = (0.80, 0.70)
PWM_OR_MIN = 1.30
PWM_FDR_MAX = 0.05
PSEUDOCOUNT_SCRNA = 0.01

PROMOTER_HISTONE_FILES: dict[str, list[str]] = {
    "P21cSC_H3K4me1": [
        "GSM4519386_P21cSC_H3K4me1_1.narrowPeak.gz",
        "GSM4519387_P21cSC_H3K4me1_2.narrowPeak.gz",
    ],
    "P6SC_H3K4me3": [
        "GSM4519382_P6SC_H3k4me3_1_peaks.narrowPeak.gz",
        "GSM4519383_P6SC_H3k4me3_2_peaks.narrowPeak.gz",
    ],
    "P21uSC_H3K4me1": [
        "GSM4519390_P21uSC_H3K4me1_1.narrowPeak.gz",
        "GSM4519391_P21uSC_H3K4me1_2.narrowPeak.gz",
    ],
    "P1SC_H3K4me1": [
        "GSM4519368_P1SC_H3K4me1_1.narrowPeak.gz",
        "GSM4519369_P1SC_H3K4me1_2.narrowPeak.gz",
    ],
}

SC_MARKERS = ("SOX2", "FGFR3", "PROX1", "LFNG")
HC_MARKERS = ("MYO7A", "POU4F3", "OTOF")
QC_REF_PROMOTERS = ("ACTB", "SOX2", "LFNG", "FGFR3")


# ------------------------------------------------------------ rena hjälpfunktioner


def parse_dimer_genes(tf_name: str) -> list[str]:
    """Dela TF-namn till enskilda versala delgenssymboler (t.ex. FOS::JUN -> [FOS, JUN])."""
    parts = [p.strip().upper() for p in tf_name.split("::") if p.strip()]
    if not parts:
        raise ValueError(f"Tomt TF-namn: {tf_name!r}")
    return parts


def assert_train_only_no_leakage(df: pd.DataFrame) -> None:
    """Hård dataläckagespärr: enbart split == 'train' och inga förbjudna kromosomer."""
    if len(df) == 0:
        raise AssertionError("Tom DataFrame i läckagekontroll.")
    if "split" in df.columns:
        bad_splits = set(df["split"].unique()) - {"train"}
        assert not bad_splits, f"LÄCKAGE: otillåten split i analysen: {bad_splits}"
    bad_chroms = set(df["chrom"].unique()) & FORBIDDEN_CHROMS_PART2
    assert not bad_chroms, f"LÄCKAGE: förbjudna kromosomer påträffade: {sorted(bad_chroms)}"


def load_chrom_sizes(path: Path = CHROMSIZES) -> dict[str, int]:
    """Ladda mm10-kromosomstorlekar."""
    sizes: dict[str, int] = {}
    for ln in path.read_text().strip().splitlines():
        c_nm, sz = ln.split("\t")[:2]
        sizes[c_nm] = int(sz)
    return sizes


def build_gene_promoter_windows(
    refseq_path: Path,
    chrom_sizes: dict[str, int],
    flank_bp: int = PROMOTER_FLANK_BP,
) -> dict[str, list[tuple[str, int, int]]]:
    """Bygg unika mm10 TSS ± flank_bp-fönster per gen (skiftlägesokänslig nyckel)."""
    seen_tss: dict[str, set[tuple[str, int]]] = {}
    with gzip.open(refseq_path, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            chrom, strand, tx_s, tx_e, gene = f[2], f[3], int(f[4]), int(f[5]), f[12]
            if "_" in chrom or chrom not in chrom_sizes:
                continue
            tss = tx_s if strand == "+" else tx_e
            seen_tss.setdefault(gene.upper(), set()).add((chrom, tss))

    out: dict[str, list[tuple[str, int, int]]] = {}
    for g, tss_set in seen_tss.items():
        wins = []
        for chrom, tss in sorted(tss_set):
            sz = chrom_sizes[chrom]
            lo = max(0, tss - flank_bp)
            hi = min(sz, tss + flank_bp)
            if hi > lo:
                wins.append((chrom, lo, hi))
        if wins:
            out[g] = wins
    return out


def aggregate_gene_scores_max(
    gene_windows: dict[str, list[tuple[str, int, int]]],
    window_scores: dict[tuple[str, int, int], float],
) -> dict[str, float]:
    """Aggregera TSS-fönsterpoäng per gen med max över alternativa promotorer."""
    out: dict[str, float] = {}
    for g, wins in gene_windows.items():
        vals = [window_scores.get(w, 0.0) for w in wins]
        out[g] = float(max(vals)) if vals else 0.0
    return out


def score_narrowpeak_profiles(
    filename: str, windows: list[tuple[str, int, int]]
) -> dict[tuple[str, int, int], np.ndarray]:
    """Beräkna skalade 100 bp-binprofiler per intervall (bitidentiskt med stage_profile)."""
    arrays, gscale = load_histone_narrowpeak(RAW, filename)
    sorted_by_c: dict[str, np.ndarray] = {}
    for c, arr in arrays.items():
        if len(arr):
            sorted_by_c[c] = arr[np.argsort(arr[:, 0])]
        else:
            sorted_by_c[c] = arr

    out: dict[tuple[str, int, int], np.ndarray] = {}
    for chrom, start, end in windows:
        arr = sorted_by_c.get(chrom)
        if arr is not None and len(arr):
            hi = int(np.searchsorted(arr[:, 0], end, side="left"))
            sub = arr[:hi]
            if len(sub):
                sub = sub[sub[:, 1] > start]
        else:
            sub = np.empty((0, 3))
        out[(chrom, start, end)] = histone_profile(sub, start, end, 100) / gscale
    return out


def score_narrowpeak_pair(
    files: list[str], windows: list[tuple[str, int, int]]
) -> tuple[list[dict[tuple[str, int, int], float]], dict[tuple[str, int, int], float]]:
    """Poängsätt replikat och replikatmedelvärde bitidentiskt med maturity.region_score."""
    profs = [score_narrowpeak_profiles(fn, windows) for fn in files]
    rep_scores = [{w: float(p[w].mean()) for w in windows} for p in profs]
    mean_scores = {
        w: float(np.mean([p[w] for p in profs], axis=0).mean()) for w in windows
    }
    return rep_scores, mean_scores


def score_bigwig_replicate(
    bw_path: Path, windows: list[tuple[str, int, int]]
) -> dict[tuple[str, int, int], float]:
    """Poängsätt intervall i ett GSE224563 bigWig-replikat, normaliserat med sumData/nBases."""
    out: dict[tuple[str, int, int], float] = {}
    with pyBigWig.open(str(bw_path)) as bw:
        h = bw.header()
        scale = h["sumData"] / max(h["nBasesCovered"], 1)
        chroms = bw.chroms()
        for chrom, start, end in windows:
            if chrom not in chroms:
                out[(chrom, start, end)] = 0.0
                continue
            lo = max(0, start)
            hi = min(end, chroms[chrom])
            if hi <= lo:
                out[(chrom, start, end)] = 0.0
                continue
            v = bw.stats(chrom, lo, hi, type="mean")[0]
            out[(chrom, start, end)] = float((0.0 if v is None else float(v)) / scale)
    return out


def classify_scrna_cells(
    marker_rows: dict[str, np.ndarray],
    n_cells: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Klassificera celler som SC eller HC utifrån SC_MARKERS vs HC_MARKERS."""
    sc_mat = np.vstack(
        [marker_rows.get(m, np.zeros(n_cells, dtype=np.float32)) for m in SC_MARKERS]
    )
    hc_mat = np.vstack(
        [marker_rows.get(m, np.zeros(n_cells, dtype=np.float32)) for m in HC_MARKERS]
    )
    n_sc_pos = (sc_mat > 0).sum(axis=0)
    n_hc_pos = (hc_mat > 0).sum(axis=0)
    sc_score = np.log1p(sc_mat).mean(axis=0)
    hc_score = np.log1p(hc_mat).mean(axis=0)

    is_sc = (n_sc_pos >= 2) & (sc_score >= 0.5) & (sc_score >= 2.0 * hc_score)
    is_hc = (n_hc_pos >= 2) & (hc_score >= 0.5) & (hc_score >= 2.0 * sc_score) & (~is_sc)
    return is_sc, is_hc


def parse_scrna_stage(
    gz_path: Path,
    target_genes: set[str],
    compute_gene_median: bool = False,
) -> dict:
    """Läs GSE137299 normaliserade counts, klassificera SC/HC och extrahera målgener."""
    markers_upper = set(SC_MARKERS) | set(HC_MARKERS)
    needed_pass1 = markers_upper | target_genes
    extracted: dict[str, np.ndarray] = {}

    with gzip.open(gz_path, "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        n_cells = len(hdr)
        for line in fh:
            gene_raw, rest = line.rstrip("\n").split("\t", 1)
            g_up = gene_raw.upper()
            if g_up in needed_pass1:
                vec = np.fromstring(rest, sep="\t", dtype=np.float32)
                if len(vec) != n_cells:
                    raise ValueError(
                        f"Kolumnantal mismatch i {gz_path.name} för {gene_raw}: "
                        f"{len(vec)} != {n_cells}"
                    )
                extracted[g_up] = vec

    is_sc, is_hc = classify_scrna_cells(extracted, n_cells)
    sc_idx = np.flatnonzero(is_sc)
    hc_idx = np.flatnonzero(is_hc)

    # Markör-QC: medeluttryck över SC_MARKERS resp. HC_MARKERS i SC vs HC
    sc_in_sc = float(np.mean([extracted[m][sc_idx].mean() for m in SC_MARKERS]))
    sc_in_hc = float(np.mean([extracted[m][hc_idx].mean() for m in SC_MARKERS]))
    hc_in_hc = float(np.mean([extracted[m][hc_idx].mean() for m in HC_MARKERS]))
    hc_in_sc = float(np.mean([extracted[m][sc_idx].mean() for m in HC_MARKERS]))

    marker_qc = {
        "n_cells_total": int(n_cells),
        "n_sc": int(len(sc_idx)),
        "n_hc": int(len(hc_idx)),
        "sc_markers_mean_in_sc": sc_in_sc,
        "sc_markers_mean_in_hc": sc_in_hc,
        "sc_marker_ratio_sc_vs_hc": float(sc_in_sc / max(sc_in_hc, 1e-9)),
        "hc_markers_mean_in_hc": hc_in_hc,
        "hc_markers_mean_in_sc": hc_in_sc,
        "hc_marker_ratio_hc_vs_sc": float(hc_in_hc / max(hc_in_sc, 1e-9)),
    }

    gene_stats: dict[str, dict] = {}
    for g in sorted(target_genes):
        if g not in extracted:
            gene_stats[g] = {
                "present_in_matrix": False,
                "sc_pct_pos": 0.0,
                "sc_mean": 0.0,
                "sc_mean_log1p": 0.0,
                "hc_pct_pos": 0.0,
                "hc_mean": 0.0,
                "sc_vs_hc_ratio": 1.0,
            }
            continue
        v = extracted[g]
        v_sc = v[sc_idx]
        v_hc = v[hc_idx]
        m_sc = float(v_sc.mean())
        m_hc = float(v_hc.mean())
        gene_stats[g] = {
            "present_in_matrix": True,
            "sc_pct_pos": float((v_sc > 0).mean()),
            "sc_mean": m_sc,
            "sc_mean_log1p": float(np.log1p(v_sc).mean()),
            "hc_pct_pos": float((v_hc > 0).mean()),
            "hc_mean": m_hc,
            "sc_vs_hc_ratio": float((m_sc + PSEUDOCOUNT_SCRNA) / (m_hc + PSEUDOCOUNT_SCRNA)),
        }

    median_info = None
    if compute_gene_median:
        all_means: list[float] = []
        det1_means: list[float] = []
        with gzip.open(gz_path, "rt") as fh:
            fh.readline()
            for line in fh:
                _, rest = line.rstrip("\n").split("\t", 1)
                vec = np.fromstring(rest, sep="\t", dtype=np.float32)
                v_sc = vec[sc_idx]
                m = float(v_sc.mean())
                all_means.append(m)
                if float((v_sc > 0).mean()) >= 0.01:
                    det1_means.append(m)
        median_info = {
            "n_genes_matrix": int(len(all_means)),
            "n_genes_detected_ge_1pct_sc": int(len(det1_means)),
            "sc_gene_median_detected_ge_1pct": float(np.median(det1_means)) if det1_means else 0.0,
            "sc_gene_median_all_matrix": float(np.median(all_means)) if all_means else 0.0,
        }

    return {"marker_qc": marker_qc, "genes": gene_stats, "gene_median": median_info}


# ------------------------------------------------------------ Torrkörning & verifiering


def required_files() -> list[Path]:
    files = [
        GENOME,
        CHROMSIZES,
        REFSEQ,
        PEAK_MATRIX_V2,
        MOTIF_DIR / "index.json",
        SCRNA_DIR / "MANIFEST.json",
        SCRNA_DIR / "GSE137299_P1_Normalized_Counts.txt.gz",
        SCRNA_DIR / "GSE137299_P7_Normalized_Counts.txt.gz",
        EXT_DIR / "MANIFEST.json",
    ]
    for fn in C.MEASURED["P21cSC"] + C.MEASURED["P1SC"]:
        files.append(RAW / C.SERIES / fn)
    for flist in PROMOTER_HISTONE_FILES.values():
        for fn in flist:
            files.append(HISTONE_DIR / fn)
    ext_man = json.loads((EXT_DIR / "MANIFEST.json").read_text())
    for k in ext_man:
        files.append(EXT_DIR / k)
    if (MOTIF_DIR / "index.json").exists():
        idx = json.loads((MOTIF_DIR / "index.json").read_text())
        for info in idx.get("factors", {}).values():
            if info.get("file"):
                files.append(MOTIF_DIR / info["file"])
    return sorted(set(files))


def run_dry_run() -> int:
    print("TORRKÖRNING: verifierar filer, motiv, GSE137299 och läckagespärr ...")
    missing = [p for p in required_files() if not p.exists()]
    if missing:
        for p in missing:
            print(f"  SAKNAS: {p}")
        return 1
    print(f"  Alla {len(required_files())} krävda filer finns på disk.")

    idx = json.loads((MOTIF_DIR / "index.json").read_text())
    n_chosen = sum(1 for v in idx["factors"].values() if v.get("chosen") is not None)
    print(
        f"  data/motifs_mogen/: {n_chosen}/{len(CANDIDATE_TFS)} motiv hämtade "
        f"(saknade: {idx.get('missing', [])})"
    )

    pm = pd.read_parquet(PEAK_MATRIX_V2)
    train_df = pm[pm["split"] == "train"].copy()
    assert_train_only_no_leakage(train_df)
    print(
        f"  LÄCKAGESPÄRR OK: train har {len(train_df)} fönster över "
        f"{train_df['chrom'].nunique()} kromosomer (0 på chr6/chr18/chr9/chr13)."
    )

    chrom_sizes = load_chrom_sizes()
    gene_wins = build_gene_promoter_windows(REFSEQ, chrom_sizes)
    all_tfs_genes = sorted({g for tf in CANDIDATE_TFS for g in parse_dimer_genes(tf)})
    missing_refseq = [g for g in all_tfs_genes if g not in gene_wins]
    assert not missing_refseq, f"Kandidatgener saknas i RefSeq mm10: {missing_refseq}"
    print(f"  RefSeq mm10 TSS: {len(gene_wins)} gener laddade, 0 saknade kandidatgener.")

    # Verifiera histonparitet mot otoswitch.maturity.region_score på promotorfönster
    sample_wins = gene_wins["SOX2"][:1] + gene_wins["THRB"][:2] + gene_wins["JUNB"][:1]
    fn_test = PROMOTER_HISTONE_FILES["P21cSC_H3K4me1"]
    _, mean_scores = score_narrowpeak_pair(fn_test, sample_wins)
    fast_mean = np.array([mean_scores[w] for w in sample_wins])
    ref_mean = np.array([
        region_score(RAW, "P21cSC", c, a, b, files=fn_test) for c, a, b in sample_wins
    ])
    assert np.allclose(fast_mean, ref_mean, atol=0.0, rtol=0.0), (
        f"Promotorhiston avviker från region_score: {fast_mean} vs {ref_mean}"
    )
    print("  Promotorhiston bitidentisk med otoswitch.maturity.region_score.")

    # Snabbkontroll av GSE137299-header
    for fn in ("GSE137299_P1_Normalized_Counts.txt.gz", "GSE137299_P7_Normalized_Counts.txt.gz"):
        with gzip.open(SCRNA_DIR / fn, "rt") as fh:
            hdr = fh.readline().rstrip("\n").split("\t")
            r1_parts = fh.readline().rstrip("\n").split("\t")
        assert len(r1_parts) == len(hdr) + 1, f"Oväntat format i {fn}"
        print(f"  {fn}: {len(hdr)} celler, format verifierat.")

    print("TORRKÖRNING PASSERAD.")
    return 0


# ------------------------------------------------------------ Huvudflöde


def build_train_cohorts(
    fa: Fasta, chrom_sizes: dict[str, int], rng: np.random.Generator
) -> tuple[dict[str, pd.DataFrame], dict]:
    """Bygg M_PERSIST, M_TRANSIENT_GC, M_TRANSIENT_ALL och RANDOM_GC på split == 'train'."""
    pm = pd.read_parquet(PEAK_MATRIX_V2)
    train_df = pm[pm["split"] == "train"].copy().reset_index(drop=True)
    assert_train_only_no_leakage(train_df)

    tss_by_chrom = load_tss_by_chrom()
    edge_dist, _, _ = nearest_tss_info(train_df, tss_by_chrom)
    train_df["tss_edge_dist"] = edge_dist
    distal_df = train_df[train_df["tss_edge_dist"] > TSS_DIST_MIN].copy().reset_index(drop=True)

    p21_r1 = load_atac_peaks_min_sig(C.MEASURED["P21cSC"][0])
    p21_r2 = load_atac_peaks_min_sig(C.MEASURED["P21cSC"][1])
    p1_r1 = load_atac_peaks_min_sig(C.MEASURED["P1SC"][0])
    p1_r2 = load_atac_peaks_min_sig(C.MEASURED["P1SC"][1])

    rep_p21 = intervals_overlap_mask(distal_df, p21_r1) & intervals_overlap_mask(distal_df, p21_r2)
    rep_p1 = intervals_overlap_mask(distal_df, p1_r1) & intervals_overlap_mask(distal_df, p1_r2)

    l2_p21_cu = np.log2(
        (distal_df["P21cSC"].to_numpy() + PSEUDOCOUNT_LOG2)
        / (distal_df["P21uSC"].to_numpy() + PSEUDOCOUNT_LOG2)
    )
    m_persist_mask = (
        rep_p21
        & (distal_df["P21cSC"] > 2.0)
        & (distal_df["P1HC"] == 0.0)
        & (distal_df["P21uSC"] < 0.5)
        & (l2_p21_cu > 1.0)
        & (distal_df["BRAIN_P0_ATAC"] == 0.0)
        & (distal_df["BRAIN_P0_H3K27ac"] == 0.0)
    )
    m_transient_mask = (
        rep_p1
        & (distal_df["P1SC"] > 2.0)
        & (distal_df["P1HC"] == 0.0)
        & (distal_df["P21cSC"] < 0.2)
    )

    def attach_seqs(sub_df: pd.DataFrame) -> pd.DataFrame:
        sub = sub_df.copy().reset_index(drop=True)
        fulls, cores, gcs_f, gcs_c, keep = [], [], [], [], []
        off = (FULL - CORE) // 2
        for i, r in enumerate(sub.itertuples(index=False)):
            s = str(fa[r.chrom][int(r.start) : int(r.end)])
            if len(s) != FULL or s.count("N") > FULL // 10:
                continue
            c_seq = s[off : off + CORE]
            fulls.append(s)
            cores.append(c_seq)
            gcs_f.append(gc_content(s))
            gcs_c.append(gc_content(c_seq))
            keep.append(i)
        sub = sub.iloc[keep].copy().reset_index(drop=True)
        sub["full"] = fulls
        sub["core"] = cores
        sub["gc_full"] = np.asarray(gcs_f, dtype=float)
        sub["gc_core"] = np.asarray(gcs_c, dtype=float)
        return sub

    persist_df = attach_seqs(distal_df[m_persist_mask])
    transient_df = attach_seqs(distal_df[m_transient_mask])
    transient_matched_df, _ = match_by_gc(
        persist_df["gc_full"].to_numpy(),
        transient_df,
        transient_df["gc_full"].to_numpy(),
        GC_CALIPER,
        rng,
    )
    transient_matched_df = transient_matched_df.reset_index(drop=True)

    excl_by_chrom: dict[str, np.ndarray] = {}
    comb = pd.concat(
        [persist_df[["chrom", "start", "end"]], transient_df[["chrom", "start", "end"]]],
        ignore_index=True,
    )
    for c, grp in comb.groupby("chrom"):
        iv = sorted((int(a), int(b)) for a, b in zip(grp["start"], grp["end"], strict=True))
        merged: list[list[int]] = []
        for a, b in iv:
            if merged and a <= merged[-1][1]:
                if b > merged[-1][1]:
                    merged[-1][1] = b
            else:
                merged.append([a, b])
        excl_by_chrom[c] = np.asarray(merged, dtype=np.int64)

    train_chroms = sorted(set(train_df["chrom"]))
    rand_ctrl_df = sample_random_distal_controls(
        persist_df["gc_full"].to_numpy(),
        train_chroms,
        chrom_sizes,
        tss_by_chrom,
        excl_by_chrom,
        fa,
        rng,
    )

    cohorts = {
        "M_PERSIST": persist_df,
        "M_TRANSIENT_GC": transient_matched_df,
        "M_TRANSIENT_ALL": transient_df,
        "RANDOM_GC": rand_ctrl_df,
    }
    for df_c in cohorts.values():
        assert_train_only_no_leakage(df_c)

    meta = {
        "n_train_total": int(len(train_df)),
        "n_distal_gt_2kb": int(len(distal_df)),
        "cohorts": {
            nm: {
                "n": int(len(df_c)),
                "gc_full": summary_stats(df_c["gc_full"].to_numpy()),
                "gc_core": summary_stats(df_c["gc_core"].to_numpy()),
            }
            for nm, df_c in cohorts.items()
        },
    }
    return cohorts, meta


def run_layer1_pwm(cohorts: dict[str, pd.DataFrame]) -> dict:
    """Skikt 1 (TF1_PWM): Skanna samtliga motiv i data/motifs_mogen/ vid 0.80 & 0.70 x max."""
    idx = json.loads((MOTIF_DIR / "index.json").read_text())
    motif_los: dict[str, np.ndarray] = {}
    motif_meta: dict[str, dict] = {}
    for tf, info in idx["factors"].items():
        if not info.get("file"):
            continue
        d = json.loads((MOTIF_DIR / info["file"]).read_text())
        motif_los[tf] = pwm_logodds(d["pfm"])
        motif_meta[tf] = {"matrix_id": info["chosen"], "width": info["width"], "file": info["file"]}

    results_by_scale: dict[str, dict[str, list[dict]]] = {}
    tf_names = sorted(motif_los)
    for scale_label, col_name in (("300bp_core", "core"), ("1000bp", "full")):
        results_by_scale[scale_label] = {}
        for frac in PWM_FRACS:
            f_key = f"thr_{frac:.2f}"
            counts_by_arm: dict[str, dict[str, np.ndarray]] = {}
            for arm_nm, arm_df in cohorts.items():
                seqs = arm_df[col_name].tolist()
                counts_by_arm[arm_nm] = {
                    tf: np.array(
                        [
                            len(h)
                            for h in motifscan.scan(
                                seqs,
                                lo,
                                frac * float(lo.max(axis=0).sum()),
                                SCAN_DEVICE,
                            )
                        ],
                        dtype=int,
                    )
                    for tf, lo in motif_los.items()
                }
            rows = []
            p_vals = []
            for tf in tf_names:
                cp = counts_by_arm["M_PERSIST"][tf]
                ctg = counts_by_arm["M_TRANSIENT_GC"][tf]
                cta = counts_by_arm["M_TRANSIENT_ALL"][tf]
                cr = counts_by_arm["RANDOM_GC"][tf]
                or_tg, pf_tg = fisher_exact([
                    [int((cp > 0).sum()), int((cp == 0).sum())],
                    [int((ctg > 0).sum()), int((ctg == 0).sum())],
                ])
                or_rnd, pf_rnd = fisher_exact([
                    [int((cp > 0).sum()), int((cp == 0).sum())],
                    [int((cr > 0).sum()), int((cr == 0).sum())],
                ])
                mw_tg = mannwhitneyu(cp, ctg, alternative="two-sided")
                p_vals.append(float(pf_tg))
                rows.append({
                    "tf": tf,
                    "matrix_id": motif_meta[tf]["matrix_id"],
                    "width": motif_meta[tf]["width"],
                    "persist_frac_ge1": float((cp > 0).mean()),
                    "persist_mean": float(cp.mean()),
                    "transient_gc_frac_ge1": float((ctg > 0).mean()),
                    "transient_gc_mean": float(ctg.mean()),
                    "transient_all_frac_ge1": float((cta > 0).mean()),
                    "random_gc_frac_ge1": float((cr > 0).mean()),
                    "random_gc_mean": float(cr.mean()),
                    "or_vs_transient_gc": float(or_tg),
                    "fisher_p_vs_transient_gc": float(pf_tg),
                    "mw_p_vs_transient_gc": float(mw_tg.pvalue),
                    "or_vs_random_gc": float(or_rnd),
                    "fisher_p_vs_random_gc": float(pf_rnd),
                    "consistent_vs_random": bool((cp > 0).mean() > (cr > 0).mean()),
                })
            fdrs = false_discovery_control(p_vals, method="bh")
            for r, q in zip(rows, fdrs, strict=True):
                r["fdr_vs_transient_gc"] = float(q)
            results_by_scale[scale_label][f_key] = rows

    # Utvärdera TF1_PWM per kandidat-TF (primärskala 300 bp vid både 0.80 och 0.70)
    by_tf_eval: dict[str, dict] = {}
    map80 = {r["tf"]: r for r in results_by_scale["300bp_core"]["thr_0.80"]}
    map70 = {r["tf"]: r for r in results_by_scale["300bp_core"]["thr_0.70"]}
    for tf in CANDIDATE_TFS:
        if tf not in map80:
            by_tf_eval[tf] = {"pass": False, "reason": "saknar_jaspar_core_matris"}
            continue
        r80, r70 = map80[tf], map70[tf]
        passed = bool(
            r80["fdr_vs_transient_gc"] < PWM_FDR_MAX
            and r70["fdr_vs_transient_gc"] < PWM_FDR_MAX
            and r80["or_vs_transient_gc"] > PWM_OR_MIN
            and r70["or_vs_transient_gc"] > PWM_OR_MIN
            and r80["consistent_vs_random"]
            and r70["consistent_vs_random"]
        )
        by_tf_eval[tf] = {
            "pass": passed,
            "matrix_id": r80["matrix_id"],
            "thr_0.80": r80,
            "thr_0.70": r70,
        }

    return {"scales": results_by_scale, "tf1_eval": by_tf_eval}


def run_layer2_promoters(chrom_sizes: dict[str, int], target_genes: set[str]) -> dict:
    """Skikt 2 (TF2_PROMOTOR) och T0_TSS_QC över samtliga kanoniska RefSeq-promotorer."""
    gene_wins = build_gene_promoter_windows(REFSEQ, chrom_sizes, PROMOTER_FLANK_BP)
    all_genes = sorted(gene_wins)
    unique_wins = sorted({w for wins in gene_wins.values() for w in wins})
    print(
        f"  RefSeq-promotorer: {len(all_genes)} gener, {len(unique_wins)} unika TSS ±2kb-fönster."
    )

    # 1. GSE150010_histones per replikat -> genpoäng (max över genens TSS)
    hist_rep_genes: dict[str, list[dict[str, float]]] = {}
    hist_mean_genes: dict[str, dict[str, float]] = {}
    for mk, files in PROMOTER_HISTONE_FILES.items():
        rep_wins, mean_wins = score_narrowpeak_pair(files, unique_wins)
        hist_rep_genes[mk] = [aggregate_gene_scores_max(gene_wins, rw) for rw in rep_wins]
        hist_mean_genes[mk] = aggregate_gene_scores_max(gene_wins, mean_wins)

    # 2. GSE224563 bigWig per replikat -> genpoäng
    ext_man = json.loads((EXT_DIR / "MANIFEST.json").read_text())
    bw_by_group: dict[tuple[str, str], dict[int, str]] = {}
    for fn, rec in ext_man.items():
        bw_by_group.setdefault((rec["stage"], rec["mark"]), {})[int(rec["replicate"])] = fn

    bw_rep_genes: dict[str, list[dict[str, float]]] = {}
    bw_mean_genes: dict[str, dict[str, float]] = {}
    for (stage, mark), rep_map in sorted(bw_by_group.items()):
        key = f"{stage}_{mark}"
        reps = [
            aggregate_gene_scores_max(
                gene_wins, score_bigwig_replicate(EXT_DIR / rep_map[rep_i], unique_wins)
            )
            for rep_i in sorted(rep_map)
        ]
        bw_rep_genes[key] = reps
        bw_mean_genes[key] = {
            g: float(np.mean([r[g] for r in reps])) for g in all_genes
        }

    # 3. T0_TSS_QC: replikatkonkordans (Spearman r) över samtliga RefSeq-gener
    primary_assays = [
        ("P21SC_H3K4me1", bw_rep_genes["P21SC_H3K4me1"]),
        ("P21SC_CUTAC", bw_rep_genes["P21SC_CUTAC"]),
        ("P1HC_H3K4me1", bw_rep_genes["P1HC_H3K4me1"]),
        ("P1HC_CUTAC", bw_rep_genes["P1HC_CUTAC"]),
        ("P21cSC_H3K4me1", hist_rep_genes["P21cSC_H3K4me1"]),
        ("P6SC_H3K4me3", hist_rep_genes["P6SC_H3K4me3"]),
    ]
    rep_corrs: dict[str, float] = {}
    for nm, reps in primary_assays:
        v1 = np.array([reps[0][g] for g in all_genes], dtype=float)
        v2 = np.array([reps[1][g] for g in all_genes], dtype=float)
        r_sp = float(spearmanr(v1, v2).statistic)
        rep_corrs[nm] = r_sp

    # Referensmedianer: (a) aktiva SC-promotorer (P6SC_H3K4me3 > 0), (b) samtliga RefSeq-gener
    p6_arr = np.array([hist_mean_genes["P6SC_H3K4me3"][g] for g in all_genes], dtype=float)
    active_idx = p6_arr > 0.0
    p21_h3k4me1_arr = np.array([bw_mean_genes["P21SC_H3K4me1"][g] for g in all_genes], dtype=float)
    p21_cutac_arr = np.array([bw_mean_genes["P21SC_CUTAC"][g] for g in all_genes], dtype=float)

    med_act_h3k4me1 = float(np.median(p21_h3k4me1_arr[active_idx]))
    med_act_cutac = float(np.median(p21_cutac_arr[active_idx]))
    med_all_h3k4me1 = float(np.median(p21_h3k4me1_arr))
    med_all_cutac = float(np.median(p21_cutac_arr))

    qc_ref_check = {}
    for rg in QC_REF_PROMOTERS:
        qc_ref_check[rg] = {
            "P21SC_H3K4me1": bw_mean_genes["P21SC_H3K4me1"][rg],
            "P21SC_CUTAC": bw_mean_genes["P21SC_CUTAC"][rg],
            "P6SC_H3K4me3": hist_mean_genes["P6SC_H3K4me3"][rg],
            "P21cSC_H3K4me1": hist_mean_genes["P21cSC_H3K4me1"][rg],
            "above_genome_median": bool(
                bw_mean_genes["P21SC_H3K4me1"][rg] > med_all_h3k4me1
                and bw_mean_genes["P21SC_CUTAC"][rg] > med_all_cutac
            ),
        }

    t0_tss_qc_pass = bool(
        all(r >= 0.50 for r in rep_corrs.values())
        and all(v["above_genome_median"] for v in qc_ref_check.values())
    )

    # 4. Spara fullständiga värden för alla komponentgener & utvärdera TF2_PROMOTOR
    gene_profiles: dict[str, dict] = {}
    for g in sorted(target_genes):
        v_p21_k4 = bw_mean_genes["P21SC_H3K4me1"][g]
        v_p21_cut = bw_mean_genes["P21SC_CUTAC"][g]
        v_p1hc_k4 = bw_mean_genes["P1HC_H3K4me1"][g]
        v_p1hc_cut = bw_mean_genes["P1HC_CUTAC"][g]
        v_p21c_hist = hist_mean_genes["P21cSC_H3K4me1"][g]
        v_p6_k4me3 = hist_mean_genes["P6SC_H3K4me3"][g]

        pass_hist = bool(v_p6_k4me3 > 0.0 and v_p21c_hist > 0.0)
        pass_above_med = bool(v_p21_k4 > med_act_h3k4me1 and v_p21_cut > med_act_cutac)
        pass_ge_hc = bool(v_p21_k4 >= v_p1hc_k4 and v_p21_cut >= v_p1hc_cut)
        gene_profiles[g] = {
            "n_tss": int(len(gene_wins[g])),
            "P6SC_H3K4me3": v_p6_k4me3,
            "P21cSC_H3K4me1": v_p21c_hist,
            "P21uSC_H3K4me1": hist_mean_genes["P21uSC_H3K4me1"][g],
            "P1SC_H3K4me1_hist": hist_mean_genes["P1SC_H3K4me1"][g],
            "P1SC_H3K4me1": bw_mean_genes["P1SC_H3K4me1"][g],
            "P8SC_H3K4me1": bw_mean_genes["P8SC_H3K4me1"][g],
            "P21SC_H3K4me1": v_p21_k4,
            "P1HC_H3K4me1": v_p1hc_k4,
            "P1SC_CUTAC": bw_mean_genes["P1SC_CUTAC"][g],
            "P8SC_CUTAC": bw_mean_genes["P8SC_CUTAC"][g],
            "P21SC_CUTAC": v_p21_cut,
            "P1HC_CUTAC": v_p1hc_cut,
            "pct_rank_P21SC_H3K4me1": float((p21_h3k4me1_arr <= v_p21_k4).mean()),
            "pct_rank_P21SC_CUTAC": float((p21_cutac_arr <= v_p21_cut).mean()),
            "pass_hist_gse150010": pass_hist,
            "pass_above_active_median": pass_above_med,
            "pass_ge_p1hc": pass_ge_hc,
            "pass": bool(pass_hist and pass_above_med and pass_ge_hc),
        }

    tf2_eval: dict[str, dict] = {}
    for tf in CANDIDATE_TFS:
        parts = parse_dimer_genes(tf)
        part_res = {g: gene_profiles[g] for g in parts}
        tf2_eval[tf] = {
            "genes": parts,
            "pass": all(part_res[g]["pass"] for g in parts),
            "per_gene": part_res,
        }

    return {
        "t0_tss_qc": {
            "n_refseq_genes": int(len(all_genes)),
            "n_active_p6sc_h3k4me3_gt0": int(active_idx.sum()),
            "replicate_spearman": rep_corrs,
            "median_active_P21SC_H3K4me1": med_act_h3k4me1,
            "median_active_P21SC_CUTAC": med_act_cutac,
            "median_all_P21SC_H3K4me1": med_all_h3k4me1,
            "median_all_P21SC_CUTAC": med_all_cutac,
            "ref_promoters": qc_ref_check,
            "pass": t0_tss_qc_pass,
        },
        "gene_profiles": gene_profiles,
        "tf2_eval": tf2_eval,
    }


def run_layer3_scrna(target_genes: set[str]) -> dict:
    """Skikt 3 (TF3_UTTRYCK) och T0_SCRNA_QC på GSE137299 (P1 och P7)."""
    p1_res = parse_scrna_stage(
        SCRNA_DIR / "GSE137299_P1_Normalized_Counts.txt.gz",
        target_genes,
        compute_gene_median=False,
    )
    p7_res = parse_scrna_stage(
        SCRNA_DIR / "GSE137299_P7_Normalized_Counts.txt.gz",
        target_genes,
        compute_gene_median=True,
    )

    q1, q7 = p1_res["marker_qc"], p7_res["marker_qc"]
    t0_scrna_qc_pass = bool(
        q7["n_sc"] >= 50
        and q1["sc_marker_ratio_sc_vs_hc"] >= 3.0
        and q1["hc_marker_ratio_hc_vs_sc"] >= 3.0
        and q7["sc_marker_ratio_sc_vs_hc"] >= 3.0
        and q7["hc_marker_ratio_hc_vs_sc"] >= 3.0
    )

    sc_gene_med = float(p7_res["gene_median"]["sc_gene_median_detected_ge_1pct"])

    gene_expr: dict[str, dict] = {}
    for g in sorted(target_genes):
        g1 = p1_res["genes"][g]
        g7 = p7_res["genes"][g]
        trend = float(
            np.log2((g7["sc_mean"] + PSEUDOCOUNT_SCRNA) / (g1["sc_mean"] + PSEUDOCOUNT_SCRNA))
        )
        passed = bool(g7["sc_pct_pos"] >= 0.05 or g7["sc_mean"] > sc_gene_med)
        gene_expr[g] = {
            "P1_SC_pct_pos": g1["sc_pct_pos"],
            "P1_SC_mean": g1["sc_mean"],
            "P1_HC_mean": g1["hc_mean"],
            "P7_present_in_matrix": g7["present_in_matrix"],
            "P7_SC_pct_pos": g7["sc_pct_pos"],
            "P7_SC_mean": g7["sc_mean"],
            "P7_SC_mean_log1p": g7["sc_mean_log1p"],
            "P7_HC_pct_pos": g7["hc_pct_pos"],
            "P7_HC_mean": g7["hc_mean"],
            "P7_SC_vs_HC_ratio": g7["sc_vs_hc_ratio"],
            "log2FC_P7_vs_P1_SC": trend,
            "pass": passed,
        }

    tf3_eval: dict[str, dict] = {}
    for tf in CANDIDATE_TFS:
        parts = parse_dimer_genes(tf)
        part_res = {g: gene_expr[g] for g in parts}
        tf3_eval[tf] = {
            "genes": parts,
            "pass": all(part_res[g]["pass"] for g in parts),
            "per_gene": part_res,
        }

    return {
        "t0_scrna_qc": {
            "P1": q1,
            "P7": q7,
            "P7_gene_median": p7_res["gene_median"],
            "pass": t0_scrna_qc_pass,
        },
        "gene_expr": gene_expr,
        "tf3_eval": tf3_eval,
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()
    if args.dry_run:
        return run_dry_run()

    rng = np.random.default_rng(C.RANDOM_SEED)
    fa = Fasta(str(GENOME), sequence_always_upper=True)
    chrom_sizes = load_chrom_sizes()
    target_genes = {g for tf in CANDIDATE_TFS for g in parse_dimer_genes(tf)}

    print("=== Skikt 1: Bygger M_PERSIST och GC-matchade kontroller på split=='train' ===")
    cohorts, cohort_meta = build_train_cohorts(fa, chrom_sizes, rng)
    print(
        f"  M_PERSIST={len(cohorts['M_PERSIST'])}, "
        f"M_TRANSIENT_GC={len(cohorts['M_TRANSIENT_GC'])}, "
        f"RANDOM_GC={len(cohorts['RANDOM_GC'])}"
    )
    layer1 = run_layer1_pwm(cohorts)

    print("\n=== Skikt 2: Promotoraktivitet (±2 kb RefSeq TSS) + T0_TSS_QC ===")
    layer2 = run_layer2_promoters(chrom_sizes, target_genes)
    print(f"  T0_TSS_QC: {'PASS' if layer2['t0_tss_qc']['pass'] else 'FAIL'}")
    for nm, r_val in layer2["t0_tss_qc"]["replicate_spearman"].items():
        print(f"    replikat Spearman {nm:16}: r = {r_val:.4f}")

    print("\n=== Skikt 3: scRNA-uttryck i GSE137299 (P1 -> P7) + T0_SCRNA_QC ===")
    layer3 = run_layer3_scrna(target_genes)
    q1 = layer3["t0_scrna_qc"]["P1"]
    q7 = layer3["t0_scrna_qc"]["P7"]
    print(
        f"  P1: n_SC={q1['n_sc']}, n_HC={q1['n_hc']} | "
        f"SC-markörkvot={q1['sc_marker_ratio_sc_vs_hc']:.1f}x, "
        f"HC-markörkvot={q1['hc_marker_ratio_hc_vs_sc']:.1f}x"
    )
    print(
        f"  P7: n_SC={q7['n_sc']}, n_HC={q7['n_hc']} | "
        f"SC-markörkvot={q7['sc_marker_ratio_sc_vs_hc']:.1f}x, "
        f"HC-markörkvot={q7['hc_marker_ratio_hc_vs_sc']:.1f}x | "
        f"T0_SCRNA_QC={'PASS' if layer3['t0_scrna_qc']['pass'] else 'FAIL'}"
    )

    # Samlad trianguleringstabell
    tri_rows = []
    for tf, meta in CANDIDATE_TFS.items():
        p1 = bool(layer1["tf1_eval"][tf]["pass"])
        p2 = bool(layer2["tf2_eval"][tf]["pass"])
        p3 = bool(layer3["tf3_eval"][tf]["pass"])
        n_layers = int(p1) + int(p2) + int(p3)
        if n_layers == 3:
            klass = "VALIDERAD_MOGEN_AKTIVATOR"
        elif n_layers >= 1:
            klass = "DELVIS"
        else:
            klass = "EJ_STODD"

        r80 = layer1["tf1_eval"][tf].get("thr_0.80", {})
        r70 = layer1["tf1_eval"][tf].get("thr_0.70", {})
        parts = parse_dimer_genes(tf)
        p2_sub = layer2["tf2_eval"][tf]["per_gene"]
        p3_sub = layer3["tf3_eval"][tf]["per_gene"]

        tri_rows.append({
            "tf": tf,
            "family": meta["family"],
            "genes": parts,
            "matrix_id": layer1["tf1_eval"][tf].get("matrix_id"),
            "tf1_pwm": p1,
            "tf2_promotor": p2,
            "tf3_uttryck": p3,
            "n_layers_passed": n_layers,
            "classification": klass,
            "pwm_or_080": r80.get("or_vs_transient_gc"),
            "pwm_fdr_080": r80.get("fdr_vs_transient_gc"),
            "pwm_or_070": r70.get("or_vs_transient_gc"),
            "pwm_fdr_070": r70.get("fdr_vs_transient_gc"),
            "pwm_persist_frac_080": r80.get("persist_frac_ge1"),
            "pwm_transient_gc_frac_080": r80.get("transient_gc_frac_ge1"),
            "pwm_random_gc_frac_080": r80.get("random_gc_frac_ge1"),
            "min_P21SC_H3K4me1": min(p2_sub[g]["P21SC_H3K4me1"] for g in parts),
            "min_P21SC_CUTAC": min(p2_sub[g]["P21SC_CUTAC"] for g in parts),
            "min_P6SC_H3K4me3": min(p2_sub[g]["P6SC_H3K4me3"] for g in parts),
            "min_P21cSC_H3K4me1": min(p2_sub[g]["P21cSC_H3K4me1"] for g in parts),
            "min_P7_SC_pct_pos": min(p3_sub[g]["P7_SC_pct_pos"] for g in parts),
            "min_P7_SC_mean": min(p3_sub[g]["P7_SC_mean"] for g in parts),
            "min_log2FC_P7_P1_SC": min(p3_sub[g]["log2FC_P7_vs_P1_SC"] for g in parts),
        })

    validated_nr_ap1 = [
        r["tf"]
        for r in tri_rows
        if r["classification"] == "VALIDERAD_MOGEN_AKTIVATOR"
        and r["family"] in ("Nukleär receptor", "AP-1 / bZIP")
    ]
    gfi1_not_val = (
        next(r for r in tri_rows if r["tf"] == "GFI1")["classification"]
        != "VALIDERAD_MOGEN_AKTIVATOR"
    )
    overall_pass = bool(
        layer2["t0_tss_qc"]["pass"]
        and layer3["t0_scrna_qc"]["pass"]
        and len(validated_nr_ap1) >= 1
        and gfi1_not_val
    )

    print("\n=== Trianguleringssammanfattning ===")
    for r in tri_rows:
        or80 = f"{r['pwm_or_080']:.2f}" if r["pwm_or_080"] is not None else "NA"
        print(
            f"  {r['tf']:14} | {r['family']:16} | "
            f"PWM={int(r['tf1_pwm'])} PROM={int(r['tf2_promotor'])} EXPR={int(r['tf3_uttryck'])} "
            f"| OR80={or80:>5} | P7%={r['min_P7_SC_pct_pos']*100:5.1f}% | {r['classification']}"
        )
    print(f"\nMOGEN_TF_TRIANGULERING: {'PASS' if overall_pass else 'FAIL'} ({validated_nr_ap1})")

    git_sha = subprocess.run(
        ["git", "rev-parse", "--short", "HEAD"], cwd=ROOT, capture_output=True, text=True
    ).stdout.strip()

    out = {
        "test": "Triangulering av mogna kokleära stödjecells-TF:er (train enbart)",
        "prereg": "docs/tf_mogen_prereg.md",
        "git_commit": git_sha,
        "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
        "genome_build": C.GENOME_BUILD,
        "contains_alphagenome_output": False,
        "leakage_guard": {
            "split": "train",
            "forbidden_chroms_checked": sorted(FORBIDDEN_CHROMS_PART2),
            **cohort_meta,
        },
        "qc": {
            "T0_TSS_QC": layer2["t0_tss_qc"],
            "T0_SCRNA_QC": layer3["t0_scrna_qc"],
        },
        "layer1_pwm": layer1,
        "layer2_promoter_genes": layer2["gene_profiles"],
        "layer3_scrna_genes": layer3["gene_expr"],
        "triangulation": tri_rows,
        "criteria": {
            "T0_TSS_QC": layer2["t0_tss_qc"]["pass"],
            "T0_SCRNA_QC": layer3["t0_scrna_qc"]["pass"],
            "MOGEN_TF_TRIANGULERING": overall_pass,
            "validated_nr_or_ap1": validated_nr_ap1,
            "gfi1_not_validated": gfi1_not_val,
        },
    }

    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    C.RESULTS.mkdir(parents=True, exist_ok=True)
    out_path = C.RESULTS / f"tf_mogen_{stamp}.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nSparat: {out_path.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
