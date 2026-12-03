#!/usr/bin/env python3
"""Kartlaggning av vad som oppnar i konverterande stodgeceller (tDC_CompE, GSE310785).

Forregistrering: docs/konvertering_oppnar_prereg.md (commit d8fc72b).
Genombygge: mm10. chr6 och chr18 utesluts helt ur samtliga berakningar (T6).

Korning:
    .venv/bin/python -u scripts/konvertering_oppnar.py --dry-run
    .venv/bin/python -u scripts/konvertering_oppnar.py
"""

from __future__ import annotations

import argparse
import datetime as dt
import gzip
import hashlib
import json
import os
import subprocess
import sys
import warnings
from pathlib import Path

import anndata
import numpy as np
import pandas as pd
import scanpy as sc
from pyfaidx import Fasta
from scipy import sparse, stats

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from otoswitch import config as C  # noqa: E402
from otoswitch.aggregera import LAGEN, parbildning  # noqa: E402

PREREG_COMMIT = "d8fc72b"

# Konfigurerbara sokvagar (kan pekas om i hermetiska tester, Regel 15).
GEAR = ROOT / "data" / "raw" / "gEAR_notch" / "annoterad_delmangd.h5ad"
GSE = ROOT / "data" / "raw" / "GSE310785"
MATRIX = ROOT / "data" / "processed" / "peak_matrix.parquet"
MATRIX_V2 = ROOT / "data" / "processed" / "peak_matrix_v2.parquet"
RADATA = ROOT / "data" / "processed" / "radata_matrix.parquet"
KLASS2 = ROOT / "data" / "processed" / "klass2_lika_toppar.bed"
HISTONES = ROOT / "data" / "raw" / "GSE150010_histones"
ATOH1_REP1 = HISTONES / "GSM4519392_E17HC_ATOH1_CutnRun_1.narrowPeak.gz"
ATOH1_REP2 = HISTONES / "GSM4519393_E17HC_ATOH1_CutnRun_2.narrowPeak.gz"
REFSEQ = ROOT / "data" / "raw" / "ucsc_mm10" / "ncbiRefSeqCurated.txt.gz"
GENOME = ROOT / "data" / "raw" / "genome" / "mm10.fa"
DELAD_PROCESSED = Path("/home/cybercore/Skrivbord/OtoSwitch/data/processed")

PROV = {
    "DMSO_rep1": "GSE310785_P0_cochlea_DMSO_rep1_filtered_feature_bc_matrix.h5",
    "DMSO_rep2": "GSE310785_P0_cochlea_DMSO_rep2_filtered_feature_bc_matrix.h5",
    "CompE_rep1": "GSE310785_P0_cochlea_CompE_rep1_filtered_feature_bc_matrix.h5",
    "CompE_rep2": "GSE310785_P0_cochlea_CompE_rep2_filtered_feature_bc_matrix.h5",
}

ROLL = {"DC": "SC", "PC": "SC", "IPhC/BC": "SC", "IHC": "HC", "OHC": "HC", "rDC": "tDC"}
POPULATIONER = ("SC_DMSO", "SC_CompE", "HC_DMSO", "HC_CompE", "tDC_CompE")
UTESLUTNA_CHROMS = ("chr6", "chr18")

BREDD = 1000
MIN_RAKNINGAR = 20
ATAC_PSEUDOCOUNT = 1.0
RNA_PSEUDOCOUNT = 1.0
N_PERM = 200
MAX_TSS_DIST = 50_000
KLASSER = ("tDC_UNIK", "tDC_TILL_HC", "tDC_STANG")


def git_commit() -> str:
    return subprocess.run(
        ["git", "rev-parse", "--short", "HEAD"],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    ).stdout.strip()


def indatafiler() -> list[Path]:
    return [
        GEAR,
        MATRIX,
        MATRIX_V2,
        RADATA,
        KLASS2,
        ATOH1_REP1,
        ATOH1_REP2,
        REFSEQ,
        GENOME,
        *(GSE / f for f in PROV.values()),
    ]


def saknade_filer() -> list[Path]:
    return [p for p in indatafiler() if not p.exists()]


# ---------------------------------------------------------------- rena hjalpfunktioner

def exkludera_kromosomer(win: pd.DataFrame) -> pd.DataFrame:
    """Hard sparr mot chr6 och chr18 (testmangdens budget, T6)."""
    mask = ~win["chrom"].isin(UTESLUTNA_CHROMS)
    ut = win.loc[mask].sort_values(["chrom", "start"]).reset_index(drop=True)
    assert not ut["chrom"].isin(UTESLUTNA_CHROMS).any(), "chr6/chr18 slank igenom sparren"
    return ut


def berakna_cpm(counts: np.ndarray, total_sum: float | None = None) -> np.ndarray:
    """CPM-normalisering over hela den icke-uteslutna mangden."""
    c = np.asarray(counts, dtype=np.float64)
    denom = float(c.sum()) if total_sum is None else float(total_sum)
    if denom <= 0.0:
        return np.zeros_like(c, dtype=np.float64)
    return 1e6 * c / denom


def bygg_projektionsmatris(
    tchrom: np.ndarray,
    tstart: np.ndarray,
    tslut: np.ndarray,
    win: pd.DataFrame,
    lage: str,
    bredd: int = BREDD,
) -> sparse.csr_matrix:
    """Bygg gles projektionsmatris P (n_toppar x n_fonster) bitidentisk med aggregera()."""
    if lage not in LAGEN:
        raise ValueError(f"okant lage {lage!r}, valj bland {LAGEN}")

    n_toppar = len(tstart)
    n_win = len(win)
    rader_list: list[np.ndarray] = []
    kol_list: list[np.ndarray] = []

    for ch, g in win.groupby("chrom", sort=False):
        m = np.flatnonzero(tchrom == ch)
        if len(m) == 0:
            continue
        w_idx = g.index.to_numpy(dtype=np.int64)
        w_start = g["start"].to_numpy(dtype=np.int64)
        tp, fo, ol = parbildning(tstart[m], tslut[m], w_start, bredd)
        if len(tp) == 0:
            continue
        if lage == "max":
            ordning = np.lexsort((fo, -ol, tp))
            tp, fo = tp[ordning], fo[ordning]
            forst = np.concatenate(([True], tp[1:] != tp[:-1]))
            tp, fo = tp[forst], fo[forst]
        rader_list.append(m[tp])
        kol_list.append(w_idx[fo])

    if not rader_list:
        return sparse.csr_matrix((n_toppar, n_win), dtype=np.float64)

    rader = np.concatenate(rader_list)
    kol = np.concatenate(kol_list)
    data = np.ones(len(rader), dtype=np.float64)
    return sparse.csr_matrix((data, (rader, kol)), shape=(n_toppar, n_win), dtype=np.float64)


def klassificera_fonster(
    cpm_tdc: np.ndarray,
    cpm_sc: np.ndarray,
    cpm_hc: np.ndarray,
    cpm_tdc_r1: np.ndarray,
    cpm_sc_r1: np.ndarray,
    cpm_tdc_r2: np.ndarray,
    cpm_sc_r2: np.ndarray,
    raw_sum: np.ndarray,
    min_rakningar: int = MIN_RAKNINGAR,
    pseudocount: float = ATAC_PSEUDOCOUNT,
) -> dict[str, np.ndarray]:
    """Dela in giltiga fonster i de tre disjunkta klasserna tDC_UNIK, tDC_TILL_HC, tDC_STANG."""
    cpm_tdc = np.asarray(cpm_tdc, dtype=np.float64)
    cpm_sc = np.asarray(cpm_sc, dtype=np.float64)
    cpm_hc = np.asarray(cpm_hc, dtype=np.float64)
    cpm_tdc_r1 = np.asarray(cpm_tdc_r1, dtype=np.float64)
    cpm_sc_r1 = np.asarray(cpm_sc_r1, dtype=np.float64)
    cpm_tdc_r2 = np.asarray(cpm_tdc_r2, dtype=np.float64)
    cpm_sc_r2 = np.asarray(cpm_sc_r2, dtype=np.float64)
    raw_sum = np.asarray(raw_sum, dtype=np.float64)

    elig = raw_sum >= min_rakningar
    d_sc = np.log2((cpm_tdc + pseudocount) / (cpm_sc + pseudocount))
    d_hc = np.log2((cpm_tdc + pseudocount) / (cpm_hc + pseudocount))
    d_r1 = np.log2((cpm_tdc_r1 + pseudocount) / (cpm_sc_r1 + pseudocount))
    d_r2 = np.log2((cpm_tdc_r2 + pseudocount) / (cpm_sc_r2 + pseudocount))

    rep_upp = (cpm_tdc_r1 > cpm_sc_r1) & (cpm_tdc_r2 > cpm_sc_r2)
    rep_ner = (cpm_tdc_r1 < cpm_sc_r1) & (cpm_tdc_r2 < cpm_sc_r2)

    ar_unik = elig & (d_sc >= 1.0) & (d_hc >= 0.5) & rep_upp
    ar_till_hc = elig & (d_sc >= 1.0) & (d_hc < 0.5) & rep_upp
    ar_stang = elig & (d_sc <= -1.0) & rep_ner
    ar_oforandrad = elig & (np.abs(d_sc) < 0.25)

    klass = np.full(len(cpm_tdc), "OTILLRACKLIG", dtype=object)
    klass[elig] = "OVRIG"
    klass[ar_unik] = "tDC_UNIK"
    klass[ar_till_hc] = "tDC_TILL_HC"
    klass[ar_stang] = "tDC_STANG"

    return {
        "klass": klass,
        "elig": elig,
        "d_sc": d_sc,
        "d_hc": d_hc,
        "d_r1": d_r1,
        "d_r2": d_r2,
        "rep_upp": rep_upp,
        "rep_ner": rep_ner,
        "ar_oforandrad": ar_oforandrad,
    }


def kor_permutationer(
    c_elig_r1: sparse.csr_matrix,
    lib_r1: np.ndarray,
    n_tdc_r1: int,
    c_elig_r2: sparse.csr_matrix,
    lib_r2: np.ndarray,
    n_tdc_r2: int,
    cpm_hc_elig: np.ndarray,
    rng: np.random.Generator,
    n_perm: int = N_PERM,
    pseudocount: float = ATAC_PSEUDOCOUNT,
) -> dict[str, np.ndarray]:
    """Celletikettpermutation inom CompE_rep1 och CompE_rep2 (bevarar cellantal och totaldjup)."""
    n_c1 = c_elig_r1.shape[0]
    n_c2 = c_elig_r2.shape[0]
    tot_r1 = np.asarray(c_elig_r1.sum(axis=0), dtype=np.float64).ravel()
    tot_r2 = np.asarray(c_elig_r2.sum(axis=0), dtype=np.float64).ravel()
    tot_pool = tot_r1 + tot_r2
    tot_lib_r1 = float(lib_r1.sum())
    tot_lib_r2 = float(lib_r2.sum())
    tot_lib_pool = tot_lib_r1 + tot_lib_r2

    n_oppnar_1 = np.empty(n_perm, dtype=np.int64)
    n_oppnar_2 = np.empty(n_perm, dtype=np.int64)
    n_unik = np.empty(n_perm, dtype=np.int64)
    n_till_hc = np.empty(n_perm, dtype=np.int64)
    n_stang = np.empty(n_perm, dtype=np.int64)
    rho_rep = np.empty(n_perm, dtype=np.float64)

    for b in range(n_perm):
        idx1 = rng.choice(n_c1, size=n_tdc_r1, replace=False)
        idx2 = rng.choice(n_c2, size=n_tdc_r2, replace=False)

        tdc_r1 = np.asarray(c_elig_r1[idx1].sum(axis=0), dtype=np.float64).ravel()
        sc_r1 = tot_r1 - tdc_r1
        tdc_r2 = np.asarray(c_elig_r2[idx2].sum(axis=0), dtype=np.float64).ravel()
        sc_r2 = tot_r2 - tdc_r2

        tdc_lib_r1 = float(lib_r1[idx1].sum())
        sc_lib_r1 = tot_lib_r1 - tdc_lib_r1
        tdc_lib_r2 = float(lib_r2[idx2].sum())
        sc_lib_r2 = tot_lib_r2 - tdc_lib_r2

        cpm_tdc_r1 = berakna_cpm(tdc_r1, tdc_lib_r1)
        cpm_sc_r1 = berakna_cpm(sc_r1, sc_lib_r1)
        cpm_tdc_r2 = berakna_cpm(tdc_r2, tdc_lib_r2)
        cpm_sc_r2 = berakna_cpm(sc_r2, sc_lib_r2)

        tdc_pool = tdc_r1 + tdc_r2
        sc_pool = tot_pool - tdc_pool
        tdc_lib_pool = tdc_lib_r1 + tdc_lib_r2
        sc_lib_pool = tot_lib_pool - tdc_lib_pool

        cpm_tdc = berakna_cpm(tdc_pool, tdc_lib_pool)
        cpm_sc = berakna_cpm(sc_pool, sc_lib_pool)

        d_sc = np.log2((cpm_tdc + pseudocount) / (cpm_sc + pseudocount))
        d_hc = np.log2((cpm_tdc + pseudocount) / (cpm_hc_elig + pseudocount))
        rep_upp = (cpm_tdc_r1 > cpm_sc_r1) & (cpm_tdc_r2 > cpm_sc_r2)
        rep_ner = (cpm_tdc_r1 < cpm_sc_r1) & (cpm_tdc_r2 < cpm_sc_r2)

        opp1 = (d_sc >= 1.0) & rep_upp
        n_oppnar_1[b] = int(opp1.sum())
        n_oppnar_2[b] = int(((d_sc >= 2.0) & rep_upp).sum())
        n_unik[b] = int((opp1 & (d_hc >= 0.5)).sum())
        n_till_hc[b] = int((opp1 & (d_hc < 0.5)).sum())
        n_stang[b] = int(((d_sc <= -1.0) & rep_ner).sum())

        d_r1 = np.log2((cpm_tdc_r1 + pseudocount) / (cpm_sc_r1 + pseudocount))
        d_r2 = np.log2((cpm_tdc_r2 + pseudocount) / (cpm_sc_r2 + pseudocount))
        rho_rep[b] = float(stats.spearmanr(d_r1, d_r2).statistic)

    return {
        "oppnar_1": n_oppnar_1,
        "oppnar_2": n_oppnar_2,
        "tDC_UNIK": n_unik,
        "tDC_TILL_HC": n_till_hc,
        "tDC_STANG": n_stang,
        "rho_rep": rho_rep,
    }


def matcha_gc_och_baslinje(
    gc_mal: np.ndarray,
    bas_mal: np.ndarray,
    gc_pool: np.ndarray,
    bas_pool: np.ndarray,
    rng: np.random.Generator,
) -> np.ndarray:
    """1:1-matchning utan atersattning pa standardiserat avstand i (GC, baslinje)."""
    gc_mal = np.asarray(gc_mal, dtype=np.float64)
    bas_mal = np.asarray(bas_mal, dtype=np.float64)
    gc_pool = np.asarray(gc_pool, dtype=np.float64)
    bas_pool = np.asarray(bas_pool, dtype=np.float64)

    if len(gc_mal) == 0:
        return np.empty(0, dtype=np.int64)
    if len(gc_pool) < len(gc_mal):
        raise ValueError(f"pool ({len(gc_pool)}) mindre an mal ({len(gc_mal)})")

    gc_sd = max(float(np.std(gc_pool)), 1e-6)
    bas_sd = max(float(np.std(bas_pool)), 1e-6)
    z_gc_mal = (gc_mal - float(np.mean(gc_pool))) / gc_sd
    z_bas_mal = (bas_mal - float(np.mean(bas_pool))) / bas_sd
    z_gc_pool = (gc_pool - float(np.mean(gc_pool))) / gc_sd
    z_bas_pool = (bas_pool - float(np.mean(bas_pool))) / bas_sd

    ordning = rng.permutation(len(gc_mal))
    ledig = np.ones(len(gc_pool), dtype=bool)
    valda = np.full(len(gc_mal), -1, dtype=np.int64)
    for i in ordning:
        kand = np.flatnonzero(ledig)
        dist2 = (z_gc_pool[kand] - z_gc_mal[i]) ** 2 + (z_bas_pool[kand] - z_bas_mal[i]) ** 2
        j = kand[int(np.argmin(dist2))]
        valda[i] = j
        ledig[j] = False
    return valda


def overlappar_intervall(
    win: pd.DataFrame,
    bed: pd.DataFrame,
    bredd: int = BREDD,
) -> np.ndarray:
    """Returnerar bool-vektor: overlappar respektive fonster minst ett intervall i bed?"""
    traff = np.zeros(len(win), dtype=bool)
    if len(bed) == 0:
        return traff
    for ch, g_bed in bed.groupby("chrom", sort=False):
        m = (win["chrom"] == ch).to_numpy()
        if not m.any():
            continue
        w_start = win.loc[m, "start"].to_numpy(dtype=np.int64)
        _, fo, _ = parbildning(
            g_bed["start"].to_numpy(dtype=np.int64),
            g_bed["end"].to_numpy(dtype=np.int64),
            w_start,
            bredd,
        )
        if len(fo) > 0:
            idx_m = np.flatnonzero(m)
            traff[idx_m[np.unique(fo)]] = True
    return traff


def max_overlapp_varde(
    win: pd.DataFrame,
    ref: pd.DataFrame,
    col: str,
    bredd: int = BREDD,
) -> np.ndarray:
    """Maximalt overlappande varde fran ref[col] for varje fonster i win."""
    ut = np.zeros(len(win), dtype=np.float64)
    if len(ref) == 0:
        return ut
    for ch, g_ref in ref.groupby("chrom", sort=False):
        m = (win["chrom"] == ch).to_numpy()
        if not m.any():
            continue
        w_start = win.loc[m, "start"].to_numpy(dtype=np.int64)
        vals = g_ref[col].to_numpy(dtype=np.float64)
        tp, fo, _ = parbildning(
            g_ref["start"].to_numpy(dtype=np.int64),
            g_ref["end"].to_numpy(dtype=np.int64),
            w_start,
            bredd,
        )
        if len(fo) > 0:
            lokal = np.zeros(len(w_start), dtype=np.float64)
            np.maximum.at(lokal, fo, vals[tp])
            ut[m] = lokal
    return ut


def koppla_narmaste_gen(
    win: pd.DataFrame,
    tss: pd.DataFrame,
    max_dist: int = MAX_TSS_DIST,
) -> tuple[np.ndarray, np.ndarray]:
    """Koppla varje fonsters mittpunkt till narmaste TSS inom +/- max_dist pa samma kromosom."""
    n = len(win)
    gener = np.full(n, "", dtype=object)
    avst = np.full(n, np.nan, dtype=np.float64)
    if len(tss) == 0:
        return gener, avst

    mid = ((win["start"].to_numpy(dtype=np.int64) + win["end"].to_numpy(dtype=np.int64)) // 2)
    for ch, g_tss in tss.groupby("chrom", sort=False):
        m = (win["chrom"] == ch).to_numpy()
        if not m.any():
            continue
        g_sort = g_tss.sort_values("tss")
        t_pos = g_sort["tss"].to_numpy(dtype=np.int64)
        t_gen = g_sort["gene"].to_numpy(dtype=object)
        w_mid = mid[m]

        pos = np.searchsorted(t_pos, w_mid)
        hi = np.clip(pos, 0, len(t_pos) - 1)
        lo = np.clip(pos - 1, 0, len(t_pos) - 1)
        d_hi = np.abs(t_pos[hi] - w_mid)
        d_lo = np.abs(t_pos[lo] - w_mid)
        valj_lo = d_lo <= d_hi
        bast_idx = np.where(valj_lo, lo, hi)
        bast_d = np.where(valj_lo, d_lo, d_hi)

        inom = bast_d <= max_dist
        idx_m = np.flatnonzero(m)[inom]
        gener[idx_m] = t_gen[bast_idx[inom]]
        avst[idx_m] = bast_d[inom].astype(np.float64)

    return gener, avst


def utvardera_kriterier(
    n_unik: int,
    n_till_hc: int,
    perm_oppnar_p: float,
    perm_oppnar_p95: float,
    med_d_sc_oppnar: float,
    med_d_drug_oppnar: float,
    rho_rep: float,
    rho_rep_ci_lo: float,
    rho_rep_perm_p99: float,
    rep_fisher_or: float,
    rep_fisher_p: float,
    perm_unik_p: float,
    perm_unik_p95: float,
    rna_mwu_p: float,
    rna_med_mal: float,
    rna_med_ktr: float,
) -> dict[str, dict]:
    """Utvardera de fyra forregistrerade kriterierna K1-K4 objektivt."""
    n_oppnar = int(n_unik + n_till_hc)
    k1_del = {
        "perm_p_lt_0_01": bool(perm_oppnar_p < 0.01),
        "over_2x_p95": bool(n_oppnar >= 2.0 * perm_oppnar_p95 and n_oppnar > 0),
        "over_lakemedel_0_5": bool((med_d_sc_oppnar - med_d_drug_oppnar) >= 0.5),
    }
    k2_del = {
        "rho_ci_over_0": bool(rho_rep_ci_lo > 0.0),
        "rho_over_perm_p99": bool(rho_rep > rho_rep_perm_p99),
        "fisher_or_ge_2_och_p_lt_0_01": bool(rep_fisher_or >= 2.0 and rep_fisher_p < 0.01),
    }
    k3_del = {
        "n_unik_ge_50": bool(n_unik >= 50),
        "perm_p_lt_0_01": bool(perm_unik_p < 0.01),
        "over_2x_p95": bool(n_unik >= 2.0 * perm_unik_p95 and n_unik > 0),
    }
    k4_del = {
        "mwu_p_lt_0_01": bool(np.isfinite(rna_mwu_p) and rna_mwu_p < 0.01),
        "delta_median_gt_0": bool(
            np.isfinite(rna_med_mal) and np.isfinite(rna_med_ktr) and (rna_med_mal > rna_med_ktr)
        ),
    }
    return {
        "K1_OVER_SLUMP": {"pass": all(k1_del.values()), "delkrav": k1_del},
        "K2_REPLIKAT": {"pass": all(k2_del.values()), "delkrav": k2_del},
        "K3_TRANSIENT_KLASS": {"pass": all(k3_del.values()), "delkrav": k3_del},
        "K4_RNA_KOPPLING": {"pass": all(k4_del.values()), "delkrav": k4_del},
    }


# ---------------------------------------------------------------- inlasning av riktiga data

def las_annotering() -> pd.DataFrame:
    ad = anndata.read_h5ad(GEAR)
    obs = ad.obs.copy()
    streck = pd.Index(ad.obs_names)
    suffix = streck.str.rsplit("_", n=1).str[-1]
    obs["streckkod"] = streck.str.rsplit("_", n=1).str[0]
    obs["prov"] = obs["orig.ident"].astype(str)

    kors = pd.crosstab(obs["prov"], suffix)
    assert (kors > 0).sum(axis=1).max() == 1, "suffix och orig.ident ar inte ett-till-ett"

    obs["roll"] = obs["celltype"].astype(str).map(ROLL)
    assert obs["roll"].notna().all(), f"oavbildad celltyp: {set(obs.celltype) - set(ROLL)}"
    obs["population"] = obs["roll"] + "_" + obs["treatment"].astype(str)
    return obs[["prov", "streckkod", "celltype", "treatment", "population"]]


def las_refseq_tss(path: Path) -> pd.DataFrame:
    rader = []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 13:
                continue
            ch, strand, tx_start, tx_end, gene = f[2], f[3], int(f[4]), int(f[5]), f[12]
            if ch in UTESLUTNA_CHROMS:
                continue
            tss = tx_start if strand == "+" else tx_end
            rader.append((ch, tss, gene))
    return pd.DataFrame(rader, columns=["chrom", "tss", "gene"]).drop_duplicates()


def las_bed(path: Path) -> pd.DataFrame:
    df = pd.read_csv(
        path, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"]
    )
    df["start"] = df["start"].astype(np.int64)
    df["end"] = df["end"].astype(np.int64)
    return df[~df["chrom"].isin(UTESLUTNA_CHROMS)].reset_index(drop=True)


def gc_halt_kromosomvis(win: pd.DataFrame, genome_path: Path) -> np.ndarray:
    """Snabb och exakt GC-halt per fonster, kromosomvis."""
    fa = Fasta(str(genome_path), sequence_always_upper=True)
    ut = np.zeros(len(win), dtype=np.float64)
    for ch, g in win.groupby("chrom", sort=False):
        seq = str(fa[ch][:].seq)
        idx = g.index.to_numpy()
        starts = g["start"].to_numpy(dtype=np.int64)
        ends = g["end"].to_numpy(dtype=np.int64)
        vals = np.empty(len(idx), dtype=np.float64)
        for k, (s, e) in enumerate(zip(starts, ends, strict=True)):
            sub = seq[s:e]
            vals[k] = (sub.count("G") + sub.count("C")) / max(len(sub), 1)
        ut[idx] = vals
    return ut


def las_prov_atac_och_rna(
    path: Path,
    celler: pd.DataFrame,
    win: pd.DataFrame,
    lagen: tuple[str, ...],
    spara_cellmatris: bool,
) -> dict:
    """Las ett 10x multiome h5-prov: aggregera Peaks (max/alla) och summera Gene Expression."""
    ad = sc.read_10x_h5(path, gex_only=False)
    ad.var_names_make_unique()
    ar_topp = (ad.var["feature_types"] == "Peaks").to_numpy()
    ar_gex = (ad.var["feature_types"] == "Gene Expression").to_numpy()
    assert set(ad.var.loc[ar_topp, "genome"]) == {C.GENOME_BUILD}, "fel genombygge i h5"

    iv = ad.var.loc[ar_topp, "interval"].astype(str)
    delar = iv.str.extract(r"^(?P<chrom>[^:]+):(?P<start>\d+)-(?P<end>\d+)$")
    assert delar.notna().all().all(), "toppintervall gick inte att tolka"
    tchrom = delar["chrom"].to_numpy()
    tstart = delar["start"].to_numpy(dtype=np.int64)
    tslut = delar["end"].to_numpy(dtype=np.int64)

    index = {b: i for i, b in enumerate(ad.obs_names)}
    x_atac = ad[:, ar_topp].X.tocsr()
    x_gex = ad[:, ar_gex].X.tocsr()
    gex_gener = ad.var_names[ar_gex].to_numpy(dtype=object)

    proj = {lage: bygg_projektionsmatris(tchrom, tstart, tslut, win, lage) for lage in lagen}

    atac_ut = {lage: {} for lage in lagen}
    rna_ut = {}
    raa_atac = {}
    raa_rna = {}

    for pop, grupp in celler.groupby("population", observed=True):
        if pop not in POPULATIONER:
            continue
        rader = [index[b] for b in grupp["streckkod"] if b in index]
        assert len(rader) == len(grupp), f"{path.name}/{pop}: streckkoder saknas i h5"
        v_atac = np.asarray(x_atac[rader].sum(axis=0), dtype=np.float64).ravel()
        v_rna = np.asarray(x_gex[rader].sum(axis=0), dtype=np.float64).ravel()
        raa_atac[pop] = {"celler": len(rader), "rakningar": float(v_atac.sum())}
        raa_rna[pop] = {"celler": len(rader), "umi": float(v_rna.sum())}
        rna_ut[pop] = v_rna
        for lage in lagen:
            atac_ut[lage][pop] = np.asarray(v_atac @ proj[lage], dtype=np.float64).ravel()

    cell_mat = {}
    if spara_cellmatris:
        tdc_rader = [
            index[b]
            for b in celler.loc[celler["population"] == "tDC_CompE", "streckkod"]
            if b in index
        ]
        sc_rader = [
            index[b]
            for b in celler.loc[celler["population"] == "SC_CompE", "streckkod"]
            if b in index
        ]
        alla_rader = tdc_rader + sc_rader
        x_sub = x_atac[alla_rader]
        for lage in lagen:
            c_win = (x_sub @ proj[lage]).tocsr()
            lib = np.asarray(c_win.sum(axis=1), dtype=np.float64).ravel()
            cell_mat[lage] = {
                "mat": c_win,
                "lib": lib,
                "n_tdc": len(tdc_rader),
                "n_sc": len(sc_rader),
            }

    del ad, x_atac, x_gex, proj
    return {
        "atac": atac_ut,
        "rna": rna_ut,
        "gex_gener": gex_gener,
        "raa_atac": raa_atac,
        "raa_rna": raa_rna,
        "cell_mat": cell_mat,
    }


def summera_perm(obs: float, perm_vals: np.ndarray) -> dict:
    p_emp = float((1 + int(np.sum(perm_vals >= obs))) / (len(perm_vals) + 1))
    med = float(np.median(perm_vals))
    p95 = float(np.percentile(perm_vals, 95))
    p99 = float(np.percentile(perm_vals, 99))
    mx = float(np.max(perm_vals))
    return {
        "obs": float(obs),
        "perm_median": round(med, 4),
        "perm_p95": round(p95, 4),
        "perm_p99": round(p99, 4),
        "perm_max": round(mx, 4),
        "p_emp": round(p_emp, 5),
        "fdr_median": round(med / obs, 4) if obs > 0 else None,
        "fdr_p95": round(p95 / obs, 4) if obs > 0 else None,
    }


def fisher_andel(mal: np.ndarray, ktr: np.ndarray) -> dict:
    a = int(np.sum(mal))
    b = int(len(mal) - a)
    c = int(np.sum(ktr))
    d = int(len(ktr) - c)
    odds, pval = stats.fisher_exact([[a, b], [c, d]], alternative="two-sided")
    return {
        "mal_n": a,
        "mal_andel": round(a / max(len(mal), 1), 4),
        "ktr_n": c,
        "ktr_andel": round(c / max(len(ktr), 1), 4),
        "odds_ratio": round(float(odds), 4) if np.isfinite(odds) else None,
        "fisher_p": float(pval),
    }


def rho_bootstrap_ci(
    x: np.ndarray,
    y: np.ndarray,
    rng: np.random.Generator,
    n_boot: int = C.N_BOOTSTRAP,
) -> tuple[float, list[float]]:
    rho = float(stats.spearmanr(x, y).statistic)
    k = len(x)
    vals = np.empty(n_boot, dtype=np.float64)
    for i in range(n_boot):
        idx = rng.integers(0, k, k)
        vals[i] = stats.spearmanr(x[idx], y[idx]).statistic
    lo, hi = np.nanpercentile(vals, [2.5, 97.5])
    return rho, [float(lo), float(hi)]


def kor_syntetisk_dry_run() -> None:
    """Verifiera klassificering, permutation och matchning pa syntetiska data."""
    rng = np.random.default_rng(C.RANDOM_SEED)
    n_w = 200
    rvs = lambda s: rng.integers(1, 5, s)  # noqa: E731
    c1 = sparse.random(60, n_w, density=0.15, format="csr", random_state=1, data_rvs=rvs)
    c2 = sparse.random(80, n_w, density=0.15, format="csr", random_state=2, data_rvs=rvs)
    lib1 = np.asarray(c1.sum(axis=1), dtype=np.float64).ravel()
    lib2 = np.asarray(c2.sum(axis=1), dtype=np.float64).ravel()
    hc = rng.uniform(0.5, 10.0, size=n_w)
    perm = kor_permutationer(c1, lib1, 10, c2, lib2, 15, hc, rng, n_perm=10)
    gc = rng.uniform(0.35, 0.65, size=n_w)
    bas = rng.uniform(0.0, 5.0, size=n_w)
    valda = matcha_gc_och_baslinje(gc[:10], bas[:10], gc[10:], bas[10:], rng)
    assert len(valda) == 10 and len(set(valda)) == 10
    print(
        f"--dry-run syntetisk kontroll OK: 10 permutationer "
        f"(median oppnar={np.median(perm['oppnar_1']):.1f}, "
        f"median tDC_UNIK={np.median(perm['tDC_UNIK']):.1f}), matchning 10/10 unik."
    )


def spara_parquet_och_meta(
    df: pd.DataFrame,
    meta: dict,
    out_parquet: Path,
    symlank_dir: Path | None,
) -> tuple[Path, Path]:
    out_parquet.parent.mkdir(parents=True, exist_ok=True)
    df.to_parquet(out_parquet, index=False)
    sha = hashlib.sha256(out_parquet.read_bytes()).hexdigest()
    meta["sha256"] = sha
    out_meta = out_parquet.with_suffix(".meta.json")
    out_meta.write_text(json.dumps(meta, indent=2, ensure_ascii=False) + "\n")

    if symlank_dir is not None and symlank_dir.resolve() != out_parquet.parent.resolve():
        symlank_dir.mkdir(parents=True, exist_ok=True)
        for src in (out_parquet, out_meta):
            dst = symlank_dir / src.name
            if dst.is_symlink() or dst.exists():
                dst.unlink()
            os.symlink(src, dst)
    return out_parquet, out_meta


def analysera_lage(
    lage: str,
    win: pd.DataFrame,
    rakn_pool: dict[str, np.ndarray],
    rakn_rep: dict[str, dict[str, np.ndarray]],
    cell_mat_r1: dict,
    cell_mat_r2: dict,
    gc_alla: np.ndarray,
    kors_df: pd.DataFrame,
    rna_d_sc_map: dict[str, float],
    rna_d_hc_map: dict[str, float],
    rng: np.random.Generator,
) -> tuple[dict, pd.DataFrame]:
    """Kor fullstandig analys for ett aggregeringslage ('max' eller 'alla')."""
    cpm_pool = {pop: berakna_cpm(rakn_pool[pop]) for pop in POPULATIONER}
    cpm_tdc_r1 = berakna_cpm(rakn_rep["CompE_rep1"]["tDC_CompE"])
    cpm_sc_r1 = berakna_cpm(rakn_rep["CompE_rep1"]["SC_CompE"])
    cpm_tdc_r2 = berakna_cpm(rakn_rep["CompE_rep2"]["tDC_CompE"])
    cpm_sc_r2 = berakna_cpm(rakn_rep["CompE_rep2"]["SC_CompE"])

    raw_sum = rakn_pool["tDC_CompE"] + rakn_pool["SC_CompE"]
    kl = klassificera_fonster(
        cpm_pool["tDC_CompE"],
        cpm_pool["SC_CompE"],
        cpm_pool["HC_CompE"],
        cpm_tdc_r1,
        cpm_sc_r1,
        cpm_tdc_r2,
        cpm_sc_r2,
        raw_sum,
    )

    elig = kl["elig"]
    n_elig = int(elig.sum())
    d_drug = np.log2(
        (cpm_pool["SC_CompE"] + ATAC_PSEUDOCOUNT) / (cpm_pool["SC_DMSO"] + ATAC_PSEUDOCOUNT)
    )

    # Celletikettpermutation pa exakt de giltiga fonstren (total tDC+SC ar invariant).
    c_elig_r1 = cell_mat_r1["mat"][:, elig].tocsr()
    c_elig_r2 = cell_mat_r2["mat"][:, elig].tocsr()
    perm = kor_permutationer(
        c_elig_r1,
        cell_mat_r1["lib"],
        cell_mat_r1["n_tdc"],
        c_elig_r2,
        cell_mat_r2["lib"],
        cell_mat_r2["n_tdc"],
        cpm_pool["HC_CompE"][elig],
        rng,
        n_perm=N_PERM,
    )

    klass_vec = kl["klass"]
    n_unik = int(np.sum(klass_vec == "tDC_UNIK"))
    n_till_hc = int(np.sum(klass_vec == "tDC_TILL_HC"))
    n_stang = int(np.sum(klass_vec == "tDC_STANG"))
    n_ovrig = int(np.sum(klass_vec == "OVRIG"))
    n_oppnar_1 = n_unik + n_till_hc
    n_oppnar_2 = int(np.sum(elig & (kl["d_sc"] >= 2.0) & kl["rep_upp"]))

    # Replikatkontroll fore klassfiltrering (over alla giltiga fonster).
    d_r1_e = kl["d_r1"][elig]
    d_r2_e = kl["d_r2"][elig]
    rho_rep, rho_rep_ci = rho_bootstrap_ci(d_r1_e, d_r2_e, rng)
    r1_opp = d_r1_e >= 1.0
    r2_opp = d_r2_e >= 1.0
    a = int(np.sum(r1_opp & r2_opp))
    b = int(np.sum(r1_opp & ~r2_opp))
    c = int(np.sum(~r1_opp & r2_opp))
    d = int(np.sum(~r1_opp & ~r2_opp))
    rep_or, rep_p = stats.fisher_exact([[a, b], [c, d]], alternative="greater")
    jaccard = a / max(a + b + c, 1)

    # Lakemedelskontroll per grupp.
    grupper_mask = {
        "tDC_UNIK": klass_vec == "tDC_UNIK",
        "tDC_TILL_HC": klass_vec == "tDC_TILL_HC",
        "OPPNAR_ALLA": (klass_vec == "tDC_UNIK") | (klass_vec == "tDC_TILL_HC"),
        "tDC_STANG": klass_vec == "tDC_STANG",
        "tDC_OFORANDRAD_pool": kl["ar_oforandrad"],
    }
    lakemedel = {}
    for namn, m in grupper_mask.items():
        if m.sum() == 0:
            lakemedel[namn] = {"n": 0, "median_d_sc": None, "median_d_drug": None}
            continue
        lakemedel[namn] = {
            "n": int(m.sum()),
            "median_d_sc": round(float(np.median(kl["d_sc"][m])), 4),
            "median_d_hc": round(float(np.median(kl["d_hc"][m])), 4),
            "median_d_drug": round(float(np.median(d_drug[m])), 4),
        }

    # Bygg fullstandig tabell over giltiga fonster (sparas for primarlaget 'max').
    elig_idx = np.flatnonzero(elig)
    tab = win.iloc[elig_idx][["chrom", "start", "end", "split"]].copy().reset_index(drop=True)
    for pop in POPULATIONER:
        tab[f"raw_{pop}"] = rakn_pool[pop][elig_idx]
        tab[f"cpm_{pop}"] = cpm_pool[pop][elig_idx]
    tab["cpm_tDC_rep1"] = cpm_tdc_r1[elig_idx]
    tab["cpm_SC_rep1"] = cpm_sc_r1[elig_idx]
    tab["cpm_tDC_rep2"] = cpm_tdc_r2[elig_idx]
    tab["cpm_SC_rep2"] = cpm_sc_r2[elig_idx]
    tab["d_SC"] = kl["d_sc"][elig_idx]
    tab["d_HC"] = kl["d_hc"][elig_idx]
    tab["d_drug"] = d_drug[elig_idx]
    tab["rep_upp"] = kl["rep_upp"][elig_idx]
    tab["rep_ner"] = kl["rep_ner"][elig_idx]
    tab["klass"] = klass_vec[elig_idx]
    tab["ar_oforandrad"] = kl["ar_oforandrad"][elig_idx]
    tab["gc"] = gc_alla[elig_idx]

    for col in kors_df.columns:
        tab[col] = kors_df[col].to_numpy()[elig_idx]

    tab["rna_log2_tDC_SC"] = [
        rna_d_sc_map.get(g, np.nan) if g else np.nan for g in tab["narmaste_gen"]
    ]
    tab["rna_log2_tDC_HC"] = [
        rna_d_hc_map.get(g, np.nan) if g else np.nan for g in tab["narmaste_gen"]
    ]

    # Korskoppling med GC- och baslinjematchad tDC_OFORANDRAD per klass.
    pool_df = tab.loc[tab["ar_oforandrad"]].reset_index(drop=True)
    pool_gc = pool_df["gc"].to_numpy()
    pool_bas = np.log2(pool_df["cpm_SC_CompE"].to_numpy() + ATAC_PSEUDOCOUNT)

    korskoppling = {}
    for namn in ("tDC_UNIK", "tDC_TILL_HC", "OPPNAR_ALLA", "tDC_STANG"):
        if namn == "OPPNAR_ALLA":
            mal_df = tab.loc[tab["klass"].isin(["tDC_UNIK", "tDC_TILL_HC"])].reset_index(drop=True)
        else:
            mal_df = tab.loc[tab["klass"] == namn].reset_index(drop=True)

        if len(mal_df) == 0 or len(pool_df) < len(mal_df):
            korskoppling[namn] = {"n": int(len(mal_df)), "tom": True}
            continue

        mal_gc = mal_df["gc"].to_numpy()
        mal_bas = np.log2(mal_df["cpm_SC_CompE"].to_numpy() + ATAC_PSEUDOCOUNT)
        valda = matcha_gc_och_baslinje(mal_gc, mal_bas, pool_gc, pool_bas, rng)
        ktr_df = pool_df.iloc[valda].reset_index(drop=True)

        # RNA-koppling
        mal_rna = mal_df["rna_log2_tDC_SC"].dropna().to_numpy()
        ktr_rna = ktr_df["rna_log2_tDC_SC"].dropna().to_numpy()
        alt = "less" if namn == "tDC_STANG" else "greater"
        if len(mal_rna) >= 5 and len(ktr_rna) >= 5:
            mwu = stats.mannwhitneyu(mal_rna, ktr_rna, alternative=alt)
            mwu_p = float(mwu.pvalue)
        else:
            mwu_p = float("nan")

        mal_rna_hc = mal_df["rna_log2_tDC_HC"].dropna().to_numpy()
        kopplade = mal_df.dropna(subset=["rna_log2_tDC_SC"])
        rna_rho = (
            float(stats.spearmanr(kopplade["d_SC"], kopplade["rna_log2_tDC_SC"]).statistic)
            if len(kopplade) >= 10
            else float("nan")
        )

        # Topp-gener (rankade pa ATAC d_SC, eller minsta d_SC for tDC_STANG)
        asc = namn == "tDC_STANG"
        topp_df = (
            kopplade.sort_values("d_SC", ascending=asc)
            .drop_duplicates(subset=["narmaste_gen"])
            .head(15)
        )
        topp_gener = [
            {
                "gen": str(r.narmaste_gen),
                "chrom": str(r.chrom),
                "start": int(r.start),
                "tss_avst": int(r.tss_avst),
                "atac_d_sc": round(float(r.d_SC), 3),
                "atac_d_hc": round(float(r.d_HC), 3),
                "rna_d_sc": round(float(r.rna_log2_tDC_SC), 3),
                "rna_d_hc": round(float(r.rna_log2_tDC_HC), 3),
                "atoh1_union": bool(r.ar_atoh1_union),
            }
            for r in topp_df.itertuples()
        ]

        korskoppling[namn] = {
            "n": int(len(mal_df)),
            "matchning": {
                "gc_mal_medel": round(float(mal_gc.mean()), 4),
                "gc_ktr_medel": round(float(ktr_df["gc"].mean()), 4),
                "bas_mal_medel": round(float(mal_bas.mean()), 4),
                "bas_ktr_medel": round(
                    float(np.log2(ktr_df["cpm_SC_CompE"].to_numpy() + ATAC_PSEUDOCOUNT).mean()), 4
                ),
            },
            "klass2": fisher_andel(
                mal_df["ar_klass2"].to_numpy(), ktr_df["ar_klass2"].to_numpy()
            ),
            "atoh1_union": fisher_andel(
                mal_df["ar_atoh1_union"].to_numpy(), ktr_df["ar_atoh1_union"].to_numpy()
            ),
            "atoh1_snitt": fisher_andel(
                mal_df["ar_atoh1_snitt"].to_numpy(), ktr_df["ar_atoh1_snitt"].to_numpy()
            ),
            "brain_p0_atac": {
                "mal_andel_gt0_exakt": round(float((mal_df["brain_p0_atac_exakt"] > 0).mean()), 4),
                "ktr_andel_gt0_exakt": round(float((ktr_df["brain_p0_atac_exakt"] > 0).mean()), 4),
                "mal_median_exakt": round(float(mal_df["brain_p0_atac_exakt"].median()), 4),
                "ktr_median_exakt": round(float(ktr_df["brain_p0_atac_exakt"].median()), 4),
                "mal_andel_gt0_overlapp": round(
                    float((mal_df["brain_p0_atac_max"] > 0).mean()), 4
                ),
                "ktr_andel_gt0_overlapp": round(
                    float((ktr_df["brain_p0_atac_max"] > 0).mean()), 4
                ),
                "mal_median_overlapp": round(float(mal_df["brain_p0_atac_max"].median()), 4),
                "ktr_median_overlapp": round(float(ktr_df["brain_p0_atac_max"].median()), 4),
            },
            "moget_sc": {
                "p21csc_v2_mal_median": round(float(mal_df["p21csc_v2"].median()), 4),
                "p21csc_v2_ktr_median": round(float(ktr_df["p21csc_v2"].median()), 4),
                "p21csc_v2_mal_andel_gt0": round(float((mal_df["p21csc_v2"] > 0).mean()), 4),
                "p21csc_v2_ktr_andel_gt0": round(float((ktr_df["p21csc_v2"] > 0).mean()), 4),
                "p21usc_v2_mal_median": round(float(mal_df["p21usc_v2"].median()), 4),
                "p21usc_v2_ktr_median": round(float(ktr_df["p21usc_v2"].median()), 4),
                "p21csc_radata_mal_median": round(float(mal_df["p21csc_radata"].median()), 4),
                "p21csc_radata_ktr_median": round(float(ktr_df["p21csc_radata"].median()), 4),
                "p21usc_radata_mal_median": round(float(mal_df["p21usc_radata"].median()), 4),
                "p21usc_radata_ktr_median": round(float(ktr_df["p21usc_radata"].median()), 4),
            },
            "rna_koppling": {
                "n_kopplade_fonster": int(len(mal_rna)),
                "n_unika_gener": int(kopplade["narmaste_gen"].nunique()),
                "n_ktr_kopplade": int(len(ktr_rna)),
                "mal_median_rna_d_sc": (
                    round(float(np.median(mal_rna)), 4) if len(mal_rna) else None
                ),
                "ktr_median_rna_d_sc": (
                    round(float(np.median(ktr_rna)), 4) if len(ktr_rna) else None
                ),
                "mal_median_rna_d_hc": (
                    round(float(np.median(mal_rna_hc)), 4) if len(mal_rna_hc) else None
                ),
                "mwu_alt": alt,
                "mwu_p": mwu_p if np.isfinite(mwu_p) else None,
                "spearman_atac_rna": round(rna_rho, 4) if np.isfinite(rna_rho) else None,
                "topp_gener": topp_gener,
            },
        }

    perm_summary = {
        "n_perm": N_PERM,
        "oppnar_1": summera_perm(n_oppnar_1, perm["oppnar_1"]),
        "oppnar_2": summera_perm(n_oppnar_2, perm["oppnar_2"]),
        "tDC_UNIK": summera_perm(n_unik, perm["tDC_UNIK"]),
        "tDC_TILL_HC": summera_perm(n_till_hc, perm["tDC_TILL_HC"]),
        "tDC_STANG": summera_perm(n_stang, perm["tDC_STANG"]),
        "rho_rep": summera_perm(rho_rep, perm["rho_rep"]),
    }

    opp_kors = korskoppling["OPPNAR_ALLA"]
    rna_p = (
        opp_kors["rna_koppling"]["mwu_p"]
        if not opp_kors.get("tom") and opp_kors["rna_koppling"]["mwu_p"] is not None
        else float("nan")
    )
    rna_mal_med = (
        opp_kors["rna_koppling"]["mal_median_rna_d_sc"]
        if not opp_kors.get("tom") and opp_kors["rna_koppling"]["mal_median_rna_d_sc"] is not None
        else float("nan")
    )
    rna_ktr_med = (
        opp_kors["rna_koppling"]["ktr_median_rna_d_sc"]
        if not opp_kors.get("tom") and opp_kors["rna_koppling"]["ktr_median_rna_d_sc"] is not None
        else float("nan")
    )

    kriterier = utvardera_kriterier(
        n_unik=n_unik,
        n_till_hc=n_till_hc,
        perm_oppnar_p=perm_summary["oppnar_1"]["p_emp"],
        perm_oppnar_p95=perm_summary["oppnar_1"]["perm_p95"],
        med_d_sc_oppnar=lakemedel["OPPNAR_ALLA"]["median_d_sc"] or 0.0,
        med_d_drug_oppnar=lakemedel["OPPNAR_ALLA"]["median_d_drug"] or 0.0,
        rho_rep=rho_rep,
        rho_rep_ci_lo=rho_rep_ci[0],
        rho_rep_perm_p99=perm_summary["rho_rep"]["perm_p99"],
        rep_fisher_or=float(rep_or) if np.isfinite(rep_or) else 0.0,
        rep_fisher_p=float(rep_p),
        perm_unik_p=perm_summary["tDC_UNIK"]["p_emp"],
        perm_unik_p95=perm_summary["tDC_UNIK"]["perm_p95"],
        rna_mwu_p=rna_p,
        rna_med_mal=rna_mal_med,
        rna_med_ktr=rna_ktr_med,
    )

    res = {
        "lage": lage,
        "n_fonster_totalt_exkl_chr6_chr18": int(len(win)),
        "n_fonster_giltiga": n_elig,
        "klassantal": {
            "tDC_UNIK": n_unik,
            "tDC_TILL_HC": n_till_hc,
            "OPPNAR_ALLA": n_oppnar_1,
            "OPPNAR_LOG2_GE_2": n_oppnar_2,
            "tDC_STANG": n_stang,
            "OVRIG": n_ovrig,
            "tDC_OFORANDRAD_pool": int(kl["ar_oforandrad"].sum()),
        },
        "replikat": {
            "rho_rep": round(rho_rep, 4),
            "rho_rep_ci": [round(c, 4) for c in rho_rep_ci],
            "rho_rep_perm_p99": perm_summary["rho_rep"]["perm_p99"],
            "rep1_oppnar_n": int(r1_opp.sum()),
            "rep2_oppnar_n": int(r2_opp.sum()),
            "overlapp_n": a,
            "jaccard": round(jaccard, 4),
            "fisher_or": round(float(rep_or), 4) if np.isfinite(rep_or) else None,
            "fisher_p": float(rep_p),
        },
        "permutation": perm_summary,
        "lakemedelskontroll": lakemedel,
        "korskoppling": korskoppling,
        "kriterier": kriterier,
    }
    return res, tab


# ---------------------------------------------------------------- main

def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--dry-run",
        action="store_true",
        help="kontrollera indata och kor syntetisk klassificering + permutation",
    )
    ap.add_argument(
        "--out-parquet",
        type=Path,
        default=None,
        help="sokvag for sparad regiontabell (standard: delad data/processed/)",
    )
    args = ap.parse_args()

    saknade = saknade_filer()
    if saknade:
        for p in saknade:
            print(f"  SAKNAS: {p}")
        return 1
    print(f"indata kompletta ({len(indatafiler())} filer)")

    if args.dry_run:
        celler = las_annotering()
        print(f"annotering: {len(celler)} celler, {celler['prov'].nunique()} prov")
        print(celler["population"].value_counts().to_string())
        win = exkludera_kromosomer(pd.read_parquet(MATRIX))
        print(f"konsensusfonster efter chr6/chr18-uteslutning: {len(win)}")
        kor_syntetisk_dry_run()
        return 0

    celler = las_annotering()
    win_raw = pd.read_parquet(MATRIX)
    assert (win_raw["end"] - win_raw["start"]).eq(BREDD).all(), "fonstren ar inte alla 1000 bp"
    win = exkludera_kromosomer(win_raw)
    print(
        f"konsensusfonster: {len(win)} efter chr6/chr18-uteslutning "
        f"(borttagna: {len(win_raw) - len(win)})"
    )

    rakn_pool = {
        lage: {p: np.zeros(len(win), dtype=np.float64) for p in POPULATIONER} for lage in LAGEN
    }
    rakn_rep = {lage: {} for lage in LAGEN}
    cell_mat_rep = {lage: {} for lage in LAGEN}
    djup_atac: dict[str, dict] = {}
    djup_rna: dict[str, dict] = {}
    rna_pool: dict[str, np.ndarray] = {}
    gex_gener_ref: np.ndarray | None = None

    for prov, fil in PROV.items():
        delm = celler[celler["prov"] == prov]
        ar_compe = prov.startswith("CompE")
        print(f"\nLaser {prov} ({len(delm)} annoterade celler) -> {fil}")
        ut = las_prov_atac_och_rna(GSE / fil, delm, win, LAGEN, spara_cellmatris=ar_compe)

        if gex_gener_ref is None:
            gex_gener_ref = ut["gex_gener"]
        else:
            assert np.array_equal(gex_gener_ref, ut["gex_gener"]), (
                "GEX-gener skiljer sig mellan prov"
            )

        for pop, info in ut["raa_atac"].items():
            djup_atac.setdefault(pop, {"celler": 0, "rakningar": 0.0})
            djup_atac[pop]["celler"] += info["celler"]
            djup_atac[pop]["rakningar"] += info["rakningar"]
            djup_rna.setdefault(pop, {"celler": 0, "umi": 0.0})
            djup_rna[pop]["celler"] += ut["raa_rna"][pop]["celler"]
            djup_rna[pop]["umi"] += ut["raa_rna"][pop]["umi"]
            if pop not in rna_pool:
                rna_pool[pop] = ut["rna"][pop].copy()
            else:
                rna_pool[pop] += ut["rna"][pop]

        for lage in LAGEN:
            rakn_rep[lage][prov] = ut["atac"][lage]
            for pop, vek in ut["atac"][lage].items():
                rakn_pool[lage][pop] += vek
            if ar_compe:
                cell_mat_rep[lage][prov] = ut["cell_mat"][lage]

    assert gex_gener_ref is not None

    # RNA CPM och log2-kvoter per gen i exakt samma celler
    rna_cpm = {pop: berakna_cpm(rna_pool[pop]) for pop in POPULATIONER}
    rna_d_sc = np.log2(
        (rna_cpm["tDC_CompE"] + RNA_PSEUDOCOUNT) / (rna_cpm["SC_CompE"] + RNA_PSEUDOCOUNT)
    )
    rna_d_hc = np.log2(
        (rna_cpm["tDC_CompE"] + RNA_PSEUDOCOUNT) / (rna_cpm["HC_CompE"] + RNA_PSEUDOCOUNT)
    )
    rna_d_sc_map = dict(zip(gex_gener_ref, rna_d_sc, strict=True))
    rna_d_hc_map = dict(zip(gex_gener_ref, rna_d_hc, strict=True))

    # Forbered korskopplingskolumner en gang over alla icke-uteslutna fonster
    print("\nBeraknar GC-halt och korskopplingskolumner...")
    gc_alla = gc_halt_kromosomvis(win, GENOME)
    k2_bed = las_bed(KLASS2)
    at1_bed = las_bed(ATOH1_REP1)
    at2_bed = las_bed(ATOH1_REP2)
    ar_k2 = overlappar_intervall(win, k2_bed)
    ar_at1 = overlappar_intervall(win, at1_bed)
    ar_at2 = overlappar_intervall(win, at2_bed)

    v2 = exkludera_kromosomer(pd.read_parquet(MATRIX_V2))
    v2_exakt = win[["chrom", "start", "end"]].merge(
        v2[["chrom", "start", "end", "BRAIN_P0_ATAC", "P21cSC", "P21uSC"]],
        on=["chrom", "start", "end"],
        how="left",
    )
    brain_exakt = v2_exakt["BRAIN_P0_ATAC"].fillna(0.0).to_numpy(dtype=np.float64)
    p21csc_v2 = v2_exakt["P21cSC"].fillna(0.0).to_numpy(dtype=np.float64)
    p21usc_v2 = v2_exakt["P21uSC"].fillna(0.0).to_numpy(dtype=np.float64)
    brain_max = max_overlapp_varde(win, v2, "BRAIN_P0_ATAC")

    rad = exkludera_kromosomer(pd.read_parquet(RADATA))
    rad_exakt = win[["chrom", "start", "end"]].merge(
        rad[["chrom", "start", "end", "P21cSC", "P21uSC"]],
        on=["chrom", "start", "end"],
        how="left",
    )
    p21csc_rad = rad_exakt["P21cSC"].fillna(0.0).to_numpy(dtype=np.float64)
    p21usc_rad = rad_exakt["P21uSC"].fillna(0.0).to_numpy(dtype=np.float64)

    tss_df = las_refseq_tss(REFSEQ)
    narmaste_gen, tss_avst = koppla_narmaste_gen(win, tss_df, max_dist=MAX_TSS_DIST)

    kors_df = pd.DataFrame(
        {
            "ar_klass2": ar_k2,
            "ar_atoh1_union": ar_at1 | ar_at2,
            "ar_atoh1_snitt": ar_at1 & ar_at2,
            "brain_p0_atac_exakt": brain_exakt,
            "brain_p0_atac_max": brain_max,
            "p21csc_v2": p21csc_v2,
            "p21usc_v2": p21usc_v2,
            "p21csc_radata": p21csc_rad,
            "p21usc_radata": p21usc_rad,
            "narmaste_gen": narmaste_gen,
            "tss_avst": tss_avst,
        }
    )

    rapport = {
        "analys": "Kartlaggning av oppnande regioner i tDC_CompE (GSE310785)",
        "prereg_commit": PREREG_COMMIT,
        "git_commit": git_commit(),
        "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
        "genome_build": C.GENOME_BUILD,
        "contains_alphagenome_output": False,
        "chr6_chr18_excluded": True,
        "uteslutna_chroms": list(UTESLUTNA_CHROMS),
        "parametrar": {
            "bredd_bp": BREDD,
            "min_rakningar": MIN_RAKNINGAR,
            "atac_pseudocount_cpm": ATAC_PSEUDOCOUNT,
            "rna_pseudocount_cpm": RNA_PSEUDOCOUNT,
            "n_perm": N_PERM,
            "max_tss_dist_bp": MAX_TSS_DIST,
            "random_seed": C.RANDOM_SEED,
        },
        "pseudobulk_djup_atac": {
            k: {"celler": v["celler"], "rakningar": int(v["rakningar"])}
            for k, v in djup_atac.items()
        },
        "pseudobulk_djup_rna": {
            k: {"celler": v["celler"], "umi": int(v["umi"])}
            for k, v in djup_rna.items()
        },
        "lagen": {},
    }

    primar_tab: pd.DataFrame | None = None
    for lage in LAGEN:
        print(f"\n{'=' * 68}\nAnalyserar lage: {lage}\n{'=' * 68}")
        rng = np.random.default_rng(C.RANDOM_SEED)
        res, tab = analysera_lage(
            lage=lage,
            win=win,
            rakn_pool=rakn_pool[lage],
            rakn_rep=rakn_rep[lage],
            cell_mat_r1=cell_mat_rep[lage]["CompE_rep1"],
            cell_mat_r2=cell_mat_rep[lage]["CompE_rep2"],
            gc_alla=gc_alla,
            kors_df=kors_df,
            rna_d_sc_map=rna_d_sc_map,
            rna_d_hc_map=rna_d_hc_map,
            rng=rng,
        )
        rapport["lagen"][lage] = res
        if lage == "max":
            primar_tab = tab

        ka = res["klassantal"]
        ps = res["permutation"]
        print(
            f"  Giltiga fonster: {res['n_fonster_giltiga']} | "
            f"tDC_UNIK={ka['tDC_UNIK']} (perm p95={ps['tDC_UNIK']['perm_p95']:.1f}, "
            f"p={ps['tDC_UNIK']['p_emp']:.4f}) | "
            f"tDC_TILL_HC={ka['tDC_TILL_HC']} (perm p95={ps['tDC_TILL_HC']['perm_p95']:.1f}) | "
            f"tDC_STANG={ka['tDC_STANG']}"
        )
        print(
            f"  Replikat: rho={res['replikat']['rho_rep']:+.4f} "
            f"CI={res['replikat']['rho_rep_ci']} "
            f"(perm p99={res['replikat']['rho_rep_perm_p99']:+.4f}), "
            f"OR={res['replikat']['fisher_or']}, p={res['replikat']['fisher_p']:.3g}"
        )
        for knamn, kval in res["kriterier"].items():
            print(f"  {knamn:20}: {'PASS' if kval['pass'] else 'FAIL'}  {kval['delkrav']}")

    assert primar_tab is not None
    if args.out_parquet is not None:
        out_pq = args.out_parquet
        sym_dir = None
    elif DELAD_PROCESSED.exists():
        out_pq = DELAD_PROCESSED / "konvertering_regioner.parquet"
        sym_dir = ROOT / "data" / "processed"
    else:
        out_pq = ROOT / "data" / "processed" / "konvertering_regioner.parquet"
        sym_dir = None

    meta = {
        "prereg_commit": PREREG_COMMIT,
        "git_commit": rapport["git_commit"],
        "timestamp_utc": rapport["timestamp_utc"],
        "genome_build": C.GENOME_BUILD,
        "contains_alphagenome_output": False,
        "chr6_chr18_excluded": True,
        "lage": "max",
        "n_rader": int(len(primar_tab)),
        "klassantal": rapport["lagen"]["max"]["klassantal"],
        "kolumner": list(primar_tab.columns),
    }
    pq_path, meta_path = spara_parquet_och_meta(primar_tab, meta, out_pq, sym_dir)
    rapport["regiontabell"] = {
        "parquet": str(pq_path),
        "meta": str(meta_path),
        "sha256": meta["sha256"],
    }

    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    C.RESULTS.mkdir(parents=True, exist_ok=True)
    json_path = C.RESULTS / f"konvertering_oppnar_{stamp}.json"
    json_path.write_text(json.dumps(rapport, indent=2, ensure_ascii=False) + "\n")
    print(f"\nSparat regiontabell: {pq_path}")
    print(f"Sparat JSON-rapport: {json_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
