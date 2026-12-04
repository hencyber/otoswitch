#!/usr/bin/env python3
"""Audit av AP3 v3 (P21cSC + sub-threshold SOX2) och kartlaggning av mogen SC-grammatik.

Forregistrering: docs/ap3_v3_audit_prereg.md.
Genombygge: mm10 (GRCm38).
Datalackageregel: Del 2 anvander ENBART split == "train" i peak_matrix_v2.parquet
med hard assert att noll chr6/chr18-fonster forekommer.

    .venv/bin/python scripts/audit_ap3_och_mogen_grammatik.py --dry-run
    .venv/bin/python -u scripts/audit_ap3_och_mogen_grammatik.py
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
import pyBigWig
import torch
from pyfaidx import Fasta
from scipy.stats import binomtest, false_discovery_control, fisher_exact, mannwhitneyu, wilcoxon

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

from inbaddning import embed, neutral_flank  # noqa: E402
from motivberoende import dinuc_fill, dinuc_shuffle, pwm_logodds, replace  # noqa: E402
from train_planb import POPS, SmallCNN  # noqa: E402

from otoswitch import config as C  # noqa: E402
from otoswitch import (  # noqa: E402
    encoding,
    jsonio,  # noqa: E402
    motifscan,
    reflock,
)
from otoswitch.maturity import _load as load_histone_narrowpeak  # noqa: E402
from otoswitch.maturity import _profile as histone_profile  # noqa: E402
from otoswitch.maturity import region_score  # noqa: E402

RAW = ROOT / "data" / "raw"
PROCESSED = ROOT / "data" / "processed"
MOTIF_DIR = ROOT / "data" / "motifs"
GENOME = RAW / "genome" / "mm10.fa"
CHROMSIZES = RAW / "genome" / "mm10.chrom.sizes"
REFSEQ = RAW / "ucsc_mm10" / "ncbiRefSeqCurated.txt.gz"
PEAK_MATRIX_V2 = PROCESSED / "peak_matrix_v2.parquet"
DESIGNREF_CORES = PROCESSED / "designref_cores.parquet"
URVAL_CSV = ROOT / "results" / "ap3" / "urval_vatlabb_20261130-194343.csv"
GODKANDA_CSV = ROOT / "results" / "ap3" / "godkanda_20261130-194323.csv"
MODEL = ROOT / "results" / "planb" / "model_best.pt"
EXCL_MODEL = ROOT / "results" / "exklusivitet" / "model_best.pt"
HISTONE_DIR = RAW / "GSE150010_histones"
EXT_DIR = RAW / "GSE224563"
DMR_DIR = RAW / "GSE224563_dmr"

CORE, FULL = 300, 1000
SCAN_DEVICE = "cpu"
FRACS = (0.85, 0.80, 0.75, 0.70, 0.65, 0.60)
N_ABL = 5
TSS_DIST_MIN = 2_000
MIN_ATAC_SIGNAL = 2.0
GC_CALIPER = 0.02
PSEUDOCOUNT_LOG2 = 1e-3
PSEUDOCOUNT_HIST = 0.01
N_PERM_6MER = 1_000
FORBIDDEN_CHROMS_PART2 = {"chr6", "chr18", "chr9", "chr13"}

HISTONE_FILES: dict[str, list[str]] = {
    "P1SC_H3K4me1": [
        "GSM4519368_P1SC_H3K4me1_1.narrowPeak.gz",
        "GSM4519369_P1SC_H3K4me1_2.narrowPeak.gz",
    ],
    "P6SC_H3K4me1": [
        "GSM4519380_P6SC_H3K4me1_1.narrowPeak.gz",
        "GSM4519381_P6SC_H3K4me1_2.narrowPeak.gz",
    ],
    "P21cSC_H3K4me1": [
        "GSM4519386_P21cSC_H3K4me1_1.narrowPeak.gz",
        "GSM4519387_P21cSC_H3K4me1_2.narrowPeak.gz",
    ],
    "P21uSC_H3K4me1": [
        "GSM4519390_P21uSC_H3K4me1_1.narrowPeak.gz",
        "GSM4519391_P21uSC_H3K4me1_2.narrowPeak.gz",
    ],
    "P1SC_H3K27ac": [
        "GSM4519372_P1SC_H3K27ac_1.narrowPeak.gz",
        "GSM4519373_P1SC_H3K27ac_2.narrowPeak.gz",
    ],
    "P1HC_H3K27ac": [
        "GSM4519355_P1HC_H3K27ac_1.narrowPeak.gz",
        "GSM4519356_P1HC_H3K27ac_2.narrowPeak.gz",
    ],
    "P1HC_H3K27me3": [
        "GSM4519357_P1HC_H3K27me3_1.narrowPeak.gz",
        "GSM4519358_P1HC_H3K27me3_2.narrowPeak.gz",
    ],
    "P1SC_H3K27me3": [
        "GSM4519374_P1SC_H3K27me3_1.narrowPeak.gz",
        "GSM4519375_P1SC_H3K27me3_2.narrowPeak.gz",
    ],
}

DMR_SETS = [
    "DMR_de_novo_SC-specific",
    "DMR_de_novo_HC-specific",
    "DMR_de_novo_common",
    "DMR_pre-established",
]


# ------------------------------------------------------------ rena hjalpfunktioner


def gc_content(seq: str) -> float:
    s = seq.upper()
    n = sum(s.count(b) for b in "ACGT")
    return float(sum(s.count(b) for b in "GC") / n) if n else float("nan")


def detect_subthreshold_hits(
    seqs: list[str],
    lo: np.ndarray,
    hi_frac: float = 0.80,
    lo_frac: float = 0.65,
    device: str = SCAN_DEVICE,
) -> list[dict]:
    """Skilj sekvenser med bara >= hi_frac-traffar fran sekvenser med [lo_frac, hi_frac)-traffar.

    Returnerar en post per sekvens med antal traffar vid bada trosklarna samt de extra
    sub-threshold-koordinaterna (sorterade tupler) som endast dyker upp under hi_frac.
    """
    if lo_frac > hi_frac:
        raise ValueError(f"lo_frac ({lo_frac}) far inte overstiga hi_frac ({hi_frac})")
    if not seqs:
        return []
    mx = float(lo.max(axis=0).sum())
    hits_hi = motifscan.scan(seqs, lo, hi_frac * mx, device)
    hits_lo = motifscan.scan(seqs, lo, lo_frac * mx, device)
    out: list[dict] = []
    for h_hi, h_lo in zip(hits_hi, hits_lo, strict=True):
        s_hi = set(h_hi)
        sub = sorted(iv for iv in h_lo if iv not in s_hi)
        occ_hi = {p for a, b in h_hi for p in range(a, b)}
        occ_lo = {p for a, b in h_lo for p in range(a, b)}
        out.append({
            "n_hi": len(h_hi),
            "n_lo": len(h_lo),
            "n_sub": len(sub),
            "has_sub": len(sub) > 0,
            "extra_bases": len(occ_lo - occ_hi),
            "hits_hi": h_hi,
            "hits_lo": h_lo,
            "sub_hits": sub,
        })
    return out


def cmh_2x2(tables: list[tuple[int, int, int, int]]) -> dict:
    """Cochran-Mantel-Haenszel-test over 2x2-tabeller (a, b, c, d) per stratum.

    (a, b) = (fall_exposed, icke_fall_exposed); (c, d) = (fall_ref, icke_fall_ref).
    """
    num_or = 0.0
    den_or = 0.0
    num_stat = 0.0
    var_stat = 0.0
    for a, b, c, d in tables:
        n = a + b + c + d
        if n <= 1:
            continue
        r1, r2 = a + b, c + d
        c1, c2 = a + c, b + d
        if r1 == 0 or r2 == 0 or c1 == 0 or c2 == 0:
            continue
        num_or += (a * d) / n
        den_or += (b * c) / n
        ea = (r1 * c1) / n
        va = (r1 * r2 * c1 * c2) / (n * n * (n - 1))
        num_stat += a - ea
        var_stat += va
    from scipy.stats import chi2

    if var_stat <= 0:
        return {"cmh_or": None, "cmh_chi2": None, "cmh_p": None}
    stat = (num_stat * num_stat) / var_stat
    return {
        "cmh_or": float(num_or / den_or) if den_or > 0 else float("inf"),
        "cmh_chi2": float(stat),
        "cmh_p": float(chi2.sf(stat, df=1)),
    }


def summary_stats(v: np.ndarray) -> dict:
    f = v[np.isfinite(v)]
    if f.size == 0:
        return {"n": 0, "median": None, "p25": None, "p75": None, "mean": None, "sd": None}
    return {
        "n": int(f.size),
        "median": float(np.median(f)),
        "p25": float(np.percentile(f, 25)),
        "p75": float(np.percentile(f, 75)),
        "mean": float(np.mean(f)),
        "sd": float(np.std(f, ddof=1)) if f.size > 1 else 0.0,
    }


def bootstrap_diff_median_ci(
    a: np.ndarray, b: np.ndarray, rng: np.random.Generator, n_boot: int = C.N_BOOTSTRAP
) -> tuple[float, float, float]:
    """Oparad bootstrap 95 %-CI for median(a) - median(b)."""
    obs = float(np.median(a) - np.median(b))
    diffs = np.empty(n_boot, dtype=float)
    na, nb = len(a), len(b)
    for i in range(n_boot):
        sa = a[rng.integers(0, na, size=na)]
        sb = b[rng.integers(0, nb, size=nb)]
        diffs[i] = np.median(sa) - np.median(sb)
    return obs, float(np.percentile(diffs, 2.5)), float(np.percentile(diffs, 97.5))


def paired_bootstrap_mean_ci(
    diff: np.ndarray, rng: np.random.Generator, n_boot: int = C.N_BOOTSTRAP
) -> tuple[float, float, float]:
    """Parad bootstrap 95 %-CI for medelvardet av parade differenser."""
    obs = float(np.mean(diff))
    n = len(diff)
    boots = np.empty(n_boot, dtype=float)
    for i in range(n_boot):
        idx = rng.integers(0, n, size=n)
        boots[i] = np.mean(diff[idx])
    return obs, float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))


def canonical_sixmer_table() -> tuple[np.ndarray, list[str]]:
    """Bygg uppslagstabell 4096 -> kanoniskt index (0..2079) sammanslaget med RC."""
    bases = "ACGT"
    comp = {0: 3, 1: 2, 2: 1, 3: 0}
    canon_map: dict[int, int] = {}
    names: list[str] = []
    lut = np.empty(4096, dtype=np.int32)
    for code in range(4096):
        digits = [(code >> (2 * (5 - j))) & 3 for j in range(6)]
        rc_digits = [comp[d] for d in reversed(digits)]
        rc_code = 0
        for d in rc_digits:
            rc_code = (rc_code << 2) | d
        c_code = min(code, rc_code)
        if c_code not in canon_map:
            canon_map[c_code] = len(names)
            c_digits = [(c_code >> (2 * (5 - j))) & 3 for j in range(6)]
            names.append("".join(bases[d] for d in c_digits))
        lut[code] = canon_map[c_code]
    return lut, names


_BASE_LUT = np.full(256, -1, dtype=np.int16)
for _b, _i in (("A", 0), ("C", 1), ("G", 2), ("T", 3)):
    _BASE_LUT[ord(_b)] = _i
    _BASE_LUT[ord(_b.lower())] = _i


def count_canonical_sixmers(
    seqs: list[str], lut: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Returnera (binary_presence[n_seq, 2080], counts[n_seq, 2080]) utan Python-loop per bas."""
    n_seq = len(seqs)
    n_canon = int(lut.max()) + 1
    pres = np.zeros((n_seq, n_canon), dtype=np.int32)
    cnts = np.zeros((n_seq, n_canon), dtype=np.int32)
    weights = np.array([1024, 256, 64, 16, 4, 1], dtype=np.int32)
    for r, seq in enumerate(seqs):
        b = np.frombuffer(seq.encode("ascii", "replace"), dtype=np.uint8)
        d = _BASE_LUT[b]
        win = np.lib.stride_tricks.sliding_window_view(d, 6)
        valid = (win >= 0).all(axis=1)
        if not valid.any():
            continue
        codes = win[valid].astype(np.int32) @ weights
        idx = lut[codes]
        c = np.bincount(idx, minlength=n_canon)
        cnts[r] = c
        pres[r] = (c > 0).astype(np.int32)
    return pres, cnts


# ------------------------------------------------------------ Del 1 & 2 laddare


def required_files() -> list[Path]:
    files = [
        GENOME,
        CHROMSIZES,
        REFSEQ,
        PEAK_MATRIX_V2,
        DESIGNREF_CORES,
        URVAL_CSV,
        GODKANDA_CSV,
        MODEL,
        EXCL_MODEL,
        ROOT / "reference_lock.json",
        MOTIF_DIR / "index.json",
        MOTIF_DIR / "SOX2_MA0143.5.json",
    ]
    files.extend(sorted(MOTIF_DIR.glob("*.json")))
    for fn in C.MEASURED["P21cSC"] + C.MEASURED["P1SC"]:
        files.append(RAW / C.SERIES / fn)
    for flist in HISTONE_FILES.values():
        for fn in flist:
            files.append(HISTONE_DIR / fn)
    ext_man = json.loads((EXT_DIR / "MANIFEST.json").read_text())
    for k, rec in ext_man.items():
        if rec.get("mark") == "H3K4me1":
            files.append(EXT_DIR / k)
    for dmr_name in DMR_SETS:
        files.append(DMR_DIR / f"GSE224563_{dmr_name}.bed.gz")
    return sorted(set(files))


def load_tss_by_chrom() -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """Ladda {chrom: (sorted_tss_pos, gene_names_aligned)} ur ncbiRefSeqCurated.txt.gz."""
    by_chrom: dict[str, list[tuple[int, str]]] = {}
    with gzip.open(REFSEQ, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            chrom, strand, tx_s, tx_e, name2 = f[2], f[3], int(f[4]), int(f[5]), f[12]
            if "_" in chrom:
                continue
            tss = tx_s if strand == "+" else tx_e
            by_chrom.setdefault(chrom, []).append((tss, name2))
    out: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    for c, pairs in by_chrom.items():
        pairs.sort(key=lambda x: x[0])
        out[c] = (
            np.array([p[0] for p in pairs], dtype=np.int64),
            np.array([p[1] for p in pairs], dtype=object),
        )
    return out


def nearest_tss_info(
    df: pd.DataFrame, tss_by_chrom: dict[str, tuple[np.ndarray, np.ndarray]]
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Returnera (edge_dist_to_tss, midpoint_dist_to_tss, nearest_gene_name) per rad i df."""
    n = len(df)
    edge_dist = np.full(n, np.iinfo(np.int64).max, dtype=np.int64)
    mid_dist = np.full(n, np.iinfo(np.int64).max, dtype=np.int64)
    genes = np.full(n, "", dtype=object)
    starts = df["start"].to_numpy(dtype=np.int64)
    ends = df["end"].to_numpy(dtype=np.int64)
    mids = (starts + ends) // 2

    for chrom, idx in df.groupby("chrom", sort=False).groups.items():
        pos_idx = np.asarray(list(idx), dtype=np.int64)
        # Mappa dataframe-etiketter till positionella index
        loc_idx = df.index.get_indexer(pos_idx)
        t_pair = tss_by_chrom.get(chrom)
        if t_pair is None or len(t_pair[0]) == 0:
            continue
        t_pos, t_name = t_pair
        m = mids[loc_idx]
        s = starts[loc_idx]
        e = ends[loc_idx]

        # Narmaste TSS till mittpunkt
        j = np.searchsorted(t_pos, m)
        j_lo = np.clip(j - 1, 0, len(t_pos) - 1)
        j_hi = np.clip(j, 0, len(t_pos) - 1)
        d_lo = np.abs(m - t_pos[j_lo])
        d_hi = np.abs(t_pos[j_hi] - m)
        pick_hi = d_hi < d_lo
        best_j = np.where(pick_hi, j_hi, j_lo)
        mid_dist[loc_idx] = np.minimum(d_lo, d_hi)
        genes[loc_idx] = t_name[best_j]

        # Narmaste TSS-avstand till hela intervallet [start, end)
        # Om nagot TSS ligger inuti [start, end), ar edge_dist == 0.
        k_s = np.searchsorted(t_pos, s, side="left")
        k_e = np.searchsorted(t_pos, e, side="right")
        inside = k_e > k_s
        left_j = np.clip(k_s - 1, 0, len(t_pos) - 1)
        right_j = np.clip(k_e, 0, len(t_pos) - 1)
        dl = np.where(k_s > 0, s - t_pos[left_j], np.iinfo(np.int64).max)
        dr = np.where(k_e < len(t_pos), t_pos[right_j] - e, np.iinfo(np.int64).max)
        ed = np.minimum(dl, dr)
        ed = np.where(inside, 0, ed)
        edge_dist[loc_idx] = ed

    return edge_dist, mid_dist, genes


def load_atac_peaks_min_sig(fn: str, min_sig: float = MIN_ATAC_SIGNAL) -> dict[str, np.ndarray]:
    """Ladda sorterade (start, end) per kromosom med signalValue >= min_sig."""
    by: dict[str, list[tuple[int, int]]] = {}
    with gzip.open(RAW / C.SERIES / fn, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if "_" in f[0]:
                continue
            if float(f[6]) >= min_sig:
                by.setdefault(f[0], []).append((int(f[1]), int(f[2])))
    out: dict[str, np.ndarray] = {}
    for c, iv in by.items():
        iv.sort()
        # Sla ihop over/inuti-liggande intervall sa att max(end) ar monoton for searchsorted
        merged: list[list[int]] = []
        for a, b in iv:
            if merged and a <= merged[-1][1]:
                if b > merged[-1][1]:
                    merged[-1][1] = b
            else:
                merged.append([a, b])
        out[c] = np.asarray(merged, dtype=np.int64)
    return out


def intervals_overlap_mask(df: pd.DataFrame, merged_by_chrom: dict[str, np.ndarray]) -> np.ndarray:
    """Snabb exakt overlappstest mellan df[chrom, start, end] och sammanslagna intervall."""
    mask = np.zeros(len(df), dtype=bool)
    starts = df["start"].to_numpy(dtype=np.int64)
    ends = df["end"].to_numpy(dtype=np.int64)
    for chrom, idx in df.groupby("chrom", sort=False).groups.items():
        arr = merged_by_chrom.get(chrom)
        if arr is None or len(arr) == 0:
            continue
        loc_idx = df.index.get_indexer(np.asarray(list(idx), dtype=np.int64))
        s = starts[loc_idx]
        e = ends[loc_idx]
        # Eftersom intervallen i arr ar disjunkta och sorterade:
        # forsta intervallet med arr[:, 1] > s maste ocksa ha arr[:, 0] < e.
        j = np.searchsorted(arr[:, 1], s, side="right")
        ok = (j < len(arr))
        hit = np.zeros(len(loc_idx), dtype=bool)
        ok_idx = np.flatnonzero(ok)
        hit[ok_idx] = arr[j[ok_idx], 0] < e[ok_idx]
        mask[loc_idx] = hit
    return mask


def load_dmr_merged(name: str) -> dict[str, np.ndarray]:
    p = DMR_DIR / f"GSE224563_{name}.bed.gz"
    by: dict[str, list[tuple[int, int]]] = {}
    with gzip.open(p, "rt") as fh:
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            if len(f) >= 3 and "_" not in f[0]:
                by.setdefault(f[0], []).append((int(f[1]), int(f[2])))
    out: dict[str, np.ndarray] = {}
    for c, iv in by.items():
        iv.sort()
        merged: list[list[int]] = []
        for a, b in iv:
            if merged and a <= merged[-1][1]:
                if b > merged[-1][1]:
                    merged[-1][1] = b
            else:
                merged.append([a, b])
        out[c] = np.asarray(merged, dtype=np.int64)
    return out


class FastHistoneScorer:
    """Exakt motsvarighet till otoswitch.maturity.region_score med searchsorted-indexering."""

    def __init__(self) -> None:
        self._sorted: dict[tuple[str, str], tuple[np.ndarray, float]] = {}

    def _get(self, filename: str, chrom: str) -> tuple[np.ndarray, float]:
        key = (filename, chrom)
        if key not in self._sorted:
            arrays, gscale = load_histone_narrowpeak(RAW, filename)
            arr = arrays.get(chrom, np.empty((0, 3)))
            if len(arr):
                order = np.argsort(arr[:, 0])
                arr = arr[order]
            self._sorted[key] = (arr, gscale)
        return self._sorted[key]

    def score_many(
        self, mark_key: str, windows: list[tuple[str, int, int]]
    ) -> np.ndarray:
        files = HISTONE_FILES[mark_key]
        out = np.zeros(len(windows), dtype=float)
        # Sorterad start garanterar ej max-end, sa exakt slice passeras till histone_profile
        for r_idx, (chrom, start, end) in enumerate(windows):
            reps = []
            for fn in files:
                arr, gscale = self._get(fn, chrom)
                if len(arr):
                    # Snabb begransning av ovre start, exakt maskning pa overlapp
                    hi = int(np.searchsorted(arr[:, 0], end, side="left"))
                    sub = arr[:hi]
                    if len(sub):
                        sub = sub[sub[:, 1] > start]
                else:
                    sub = arr
                prof = histone_profile(sub, start, end, 100)
                reps.append(prof / gscale)
            out[r_idx] = float(np.mean(reps, axis=0).mean())
        return out


class NguyenExt:
    """GSE224563 H3K4me1 bigWig, genomnormaliserad med sumData / nBasesCovered."""

    def __init__(self) -> None:
        man = json.loads((EXT_DIR / "MANIFEST.json").read_text())
        self.groups: dict[str, list[tuple[str, float]]] = {}
        for key, rec in man.items():
            if rec.get("mark") != "H3K4me1":
                continue
            with pyBigWig.open(str(EXT_DIR / key)) as bw:
                h = bw.header()
            scale = h["sumData"] / max(h["nBasesCovered"], 1)
            self.groups.setdefault(rec["stage"], []).append((key, scale))
        self.handles = {
            k: pyBigWig.open(str(EXT_DIR / k))
            for v in self.groups.values()
            for k, _ in v
        }

    def close(self) -> None:
        for bw in self.handles.values():
            bw.close()

    def score_many(self, stage: str, windows: list[tuple[str, int, int]]) -> np.ndarray:
        out = np.zeros(len(windows), dtype=float)
        for i, (c, a, b) in enumerate(windows):
            vals = []
            for key, scale in self.groups[stage]:
                bw = self.handles[key]
                chroms = bw.chroms()
                if c not in chroms:
                    continue
                lo, hi = max(0, a), min(b, chroms[c])
                if hi <= lo:
                    continue
                v = bw.stats(c, lo, hi, type="mean")[0]
                vals.append((0.0 if v is None else float(v)) / scale)
            out[i] = float(np.mean(vals)) if vals else 0.0
        return out


def match_by_gc(
    target_gc: np.ndarray,
    pool_df: pd.DataFrame,
    pool_gc: np.ndarray,
    caliper: float,
    rng: np.random.Generator,
) -> tuple[pd.DataFrame, np.ndarray]:
    """1:1-matchning utan aterlaggning inom +/- caliper i GC-halt."""
    used = np.zeros(len(pool_df), dtype=bool)
    picked_idx: list[int] = []
    order = rng.permutation(len(target_gc))
    matched_idx_map: dict[int, int] = {}
    for ti in order:
        tg = target_gc[ti]
        cand = np.flatnonzero(~used & (np.abs(pool_gc - tg) <= caliper))
        if len(cand) == 0:
            continue
        # Narmaste bland slumpad ordning vid lika avstand
        diffs = np.abs(pool_gc[cand] - tg)
        best = int(cand[int(np.argmin(diffs))])
        used[best] = True
        matched_idx_map[ti] = best
    picked_idx = [matched_idx_map[ti] for ti in sorted(matched_idx_map)]
    return pool_df.iloc[picked_idx].copy(), pool_gc[picked_idx]


def sample_random_distal_controls(
    target_gc: np.ndarray,
    train_chroms: list[str],
    chrom_sizes: dict[str, int],
    tss_by_chrom: dict[str, tuple[np.ndarray, np.ndarray]],
    exclude_merged: dict[str, np.ndarray],
    fa: Fasta,
    rng: np.random.Generator,
) -> pd.DataFrame:
    """Sampla GC-matchade distala 1000 bp slumpfonster pa samma train-kromosomer."""
    assert not (set(train_chroms) & FORBIDDEN_CHROMS_PART2), "Forbjuden kromosom i slumpkontroll!"
    candidates = []
    n_pool = max(len(target_gc) * 40, 8_000)
    weights = np.array([chrom_sizes[c] for c in train_chroms], dtype=float)
    weights /= weights.sum()
    chosen_c = rng.choice(train_chroms, size=n_pool, p=weights)
    for c in chosen_c:
        sz = chrom_sizes[c]
        if sz < 10_000:
            continue
        a = int(rng.integers(5_000, sz - 5_000 - FULL))
        b = a + FULL
        candidates.append((c, a, b))
    cand_df = pd.DataFrame(candidates, columns=["chrom", "start", "end"])
    edge_dist, _, _ = nearest_tss_info(cand_df, tss_by_chrom)
    cand_df = cand_df[edge_dist > TSS_DIST_MIN].copy().reset_index(drop=True)
    ov = intervals_overlap_mask(cand_df, exclude_merged)
    cand_df = cand_df[~ov].copy().reset_index(drop=True)

    seqs_full, gcs_full, keep = [], [], []
    for i, r in enumerate(cand_df.itertuples(index=False)):
        s = str(fa[r.chrom][r.start:r.end])
        if len(s) != FULL or s.count("N") > FULL // 10:
            continue
        seqs_full.append(s)
        gcs_full.append(gc_content(s))
        keep.append(i)
    cand_df = cand_df.iloc[keep].copy().reset_index(drop=True)
    cand_df["full"] = seqs_full
    cores_list = [s[(FULL - CORE) // 2:(FULL + CORE) // 2] for s in seqs_full]
    cand_df["core"] = cores_list
    cand_df["gc_full"] = np.asarray(gcs_full, dtype=float)
    cand_df["gc_core"] = np.asarray([gc_content(c) for c in cores_list], dtype=float)
    matched, _ = match_by_gc(
        target_gc, cand_df, cand_df["gc_full"].to_numpy(), GC_CALIPER, rng
    )
    return matched.reset_index(drop=True)


# ------------------------------------------------------------ Huvudflode


def run_dry_run() -> int:
    print("TORRKORNING: verifierar filvagar, CUDA/batch och lakagesparr ...")
    missing = [p for p in required_files() if not p.exists()]
    if missing:
        for p in missing:
            print(f"  SAKNAS: {p}")
        return 1
    print(f"  Alla {len(required_files())} kravda filer finns pa disk.")

    if C.CANONICAL_DEVICE == "cuda" and not torch.cuda.is_available():
        print("AVBRYTER: CANONICAL_DEVICE='cuda' men CUDA saknas.")
        return 1
    print(f"  Kanonisk konfiguration: device={C.CANONICAL_DEVICE}, batch={C.CANONICAL_BATCH}")

    lock = reflock.load()
    fa = Fasta(str(GENOME), sequence_always_upper=True)
    flank = neutral_flank(fa, np.random.default_rng(C.RANDOM_SEED))
    fsha = hashlib.sha256(flank.encode()).hexdigest()
    assert fsha == lock["flank_sha256"], (
        f"Flank-hash avviker fran reference_lock.json: {fsha} != {lock['flank_sha256']}"
    )
    print(f"  Neutral flank verifierad: sha256={fsha[:16]}...")

    pm = pd.read_parquet(PEAK_MATRIX_V2)
    train_df = pm[pm["split"] == "train"].copy()
    assert not (set(train_df["chrom"]) & {"chr6", "chr18"}), "LACKAGE: chr6/chr18 i train!"
    assert not (set(train_df["chrom"]) & FORBIDDEN_CHROMS_PART2), "LACKAGE: val/test i train!"
    print(
        f"  LACKAGESPARR OK: train har {len(train_df)} fonster over "
        f"{train_df['chrom'].nunique()} kromosomer (0 pa chr6/chr18/chr9/chr13)."
    )

    # Snabb röktest av kanonisk 4-kanalsmodell + histonparitet på 5 fönster
    ck = torch.load(MODEL, map_location=C.CANONICAL_DEVICE, weights_only=False)
    model = SmallCNN().to(C.CANONICAL_DEVICE)
    model.load_state_dict(ck["state_dict"])
    model.eval()
    urval = pd.read_csv(URVAL_CSV)
    dummy_rng = np.random.default_rng(0)
    emb = [embed(s, "fast_neutral", flank, dummy_rng) for s in urval["seq"].head(5)]
    with torch.no_grad():
        x = encoding.one_hot_batch(emb)
        raw = model(torch.from_numpy(x).to(C.CANONICAL_DEVICE)).cpu().numpy()
    p = np.expm1(np.clip(raw, 0, None))
    print(f"  Modellroktest (5 kandidater): P21cSC={np.round(p[:, 2], 3).tolist()}")

    # Verifiera att FastHistoneScorer ger bitidentiska tal med otoswitch.maturity.region_score
    scorer = FastHistoneScorer()
    sample_win = [
        (r.chrom, int(r.start), int(r.end))
        for r in train_df.head(5).itertuples(index=False)
    ]
    fast_vals = scorer.score_many("P21cSC_H3K4me1", sample_win)
    ref_vals = np.array([
        region_score(RAW, "P21cSC", c, a, b, files=HISTONE_FILES["P21cSC_H3K4me1"])
        for c, a, b in sample_win
    ])
    assert np.allclose(fast_vals, ref_vals, atol=0.0, rtol=0.0), (
        f"FastHistoneScorer avviker fran region_score: {fast_vals} vs {ref_vals}"
    )
    print("  FastHistoneScorer bitidentisk med otoswitch.maturity.region_score.")
    print("TORRKORNING PASSERAD.")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()
    if args.dry_run:
        return run_dry_run()

    if C.CANONICAL_DEVICE == "cuda" and not torch.cuda.is_available():
        print("AVBRYTER: CANONICAL_DEVICE='cuda' men CUDA saknas.")
        return 1

    rng = np.random.default_rng(C.RANDOM_SEED)
    device = C.CANONICAL_DEVICE
    batch_size = C.CANONICAL_BATCH

    fa = Fasta(str(GENOME), sequence_always_upper=True)
    lock = reflock.load()
    flank = neutral_flank(fa, np.random.default_rng(C.RANDOM_SEED))
    flank_sha = hashlib.sha256(flank.encode()).hexdigest()
    assert flank_sha == lock["flank_sha256"], "Flank-sha matchar ej reference_lock.json"

    # ---- Ladda modeller ----
    ck = torch.load(MODEL, map_location=device, weights_only=False)
    model = SmallCNN().to(device)
    model.load_state_dict(ck["state_dict"])
    model.eval()
    i_p1sc, i_p1hc = POPS.index("P1SC"), POPS.index("P1HC")
    i_p21c, i_p21u = POPS.index("P21cSC"), POPS.index("P21uSC")

    def predict_4ch(cores: list[str]) -> np.ndarray:
        """Prediktera [P1SC, P1HC, P21cSC, P21uSC] i expm1-skala med fast_neutral flank."""
        dummy_rng = np.random.default_rng(0)
        emb = [embed(c, "fast_neutral", flank, dummy_rng) for c in cores]
        raw = np.zeros((len(emb), len(POPS)), dtype=np.float32)
        with torch.no_grad():
            for i in range(0, len(emb), batch_size):
                x = encoding.one_hot_batch(emb[i:i + batch_size])
                raw[i:i + x.shape[0]] = model(torch.from_numpy(x).to(device)).cpu().numpy()
        return np.expm1(np.clip(raw, 0.0, None))

    def a1_from_4ch(p: np.ndarray) -> np.ndarray:
        return np.log2((p[:, i_p1sc] + 0.01) / (p[:, i_p1hc] + 0.01))

    def pack_channels(p: np.ndarray) -> dict:
        p1sc = p[:, i_p1sc]
        p1hc = p[:, i_p1hc]
        p21c = p[:, i_p21c]
        p21u = p[:, i_p21u]
        a1 = a1_from_4ch(p)
        l2_cu = np.log2((p21c + 0.01) / (p21u + 0.01))
        l2_ch = np.log2((p21c + 0.01) / (p1hc + 0.01))
        return {
            "n": int(len(p)),
            "P1SC": summary_stats(p1sc),
            "P1HC": summary_stats(p1hc),
            "P21cSC": summary_stats(p21c),
            "P21uSC": summary_stats(p21u),
            "A1_log2_P1SC_P1HC": summary_stats(a1),
            "log2_P21cSC_P21uSC": summary_stats(l2_cu),
            "log2_P21cSC_P1HC": summary_stats(l2_ch),
            "frac_P21cSC_lt_P21uSC": float(np.mean(p21c < p21u)),
            "n_P21cSC_lt_P21uSC": int(np.sum(p21c < p21u)),
        }

    # ================================================================
    # DEL 2 FÖRST FÖR ATT DEFINIERA M_PERSIST (train-kromosomer enbart!)
    # ================================================================
    print("=== Del 2: Identifierar M_PERSIST och M_TRANSIENT pa split=='train' ===")
    pm = pd.read_parquet(PEAK_MATRIX_V2)
    train_df = pm[pm["split"] == "train"].copy().reset_index(drop=True)
    assert not (set(train_df["chrom"]) & {"chr6", "chr18"}), "LACKAGE: chr6/chr18 i Del 2!"
    assert not (set(train_df["chrom"]) & FORBIDDEN_CHROMS_PART2), (
        "LACKAGE: otillaten kromosom i Del 2!"
    )

    tss_by_chrom = load_tss_by_chrom()
    edge_dist, mid_dist, nearest_genes = nearest_tss_info(train_df, tss_by_chrom)
    train_df["tss_edge_dist"] = edge_dist
    train_df["tss_mid_dist"] = mid_dist
    train_df["nearest_gene"] = nearest_genes

    distal_df = train_df[train_df["tss_edge_dist"] > TSS_DIST_MIN].copy().reset_index(drop=True)
    print(f"  train totalt: {len(train_df)}, distala (>2 kb fran alla TSS): {len(distal_df)}")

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
            s = str(fa[r.chrom][int(r.start):int(r.end)])
            if len(s) != FULL or s.count("N") > FULL // 10:
                continue
            c_seq = s[off:off + CORE]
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
    assert not (set(persist_df["chrom"]) & {"chr6", "chr18"})
    assert not (set(transient_df["chrom"]) & {"chr6", "chr18"})
    print(f"  M_PERSIST: {len(persist_df)} fonster | M_TRANSIENT: {len(transient_df)} fonster")

    transient_matched_df, _ = match_by_gc(
        persist_df["gc_full"].to_numpy(),
        transient_df,
        transient_df["gc_full"].to_numpy(),
        GC_CALIPER,
        rng,
    )
    transient_matched_df = transient_matched_df.reset_index(drop=True)
    print(f"  GC-matchad M_TRANSIENT: {len(transient_matched_df)} fonster")

    # Bygg exkluderingsintervall av M_PERSIST + M_TRANSIENT for slumpkontroll
    excl_by_chrom: dict[str, np.ndarray] = {}
    comb = pd.concat([persist_df[["chrom", "start", "end"]],
                      transient_df[["chrom", "start", "end"]]], ignore_index=True)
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

    chrom_sizes = {}
    for ln in CHROMSIZES.read_text().strip().split("\n"):
        c_nm, sz = ln.split("\t")[:2]
        chrom_sizes[c_nm] = int(sz)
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
    print(f"  GC-matchad distal slumpkontroll: {len(rand_ctrl_df)} fonster")

    # ================================================================
    # DEL 1: KVANTITATIV AUDIT AV AP3 V3
    # ================================================================
    print("\n=== Del 1.1: Fyrkanalig omrakning (P1SC, P1HC, P21cSC, P21uSC) ===")
    urval_df = pd.read_csv(URVAL_CSV)
    godk_df = pd.read_csv(GODKANDA_CSV)
    klass2_df = pd.read_parquet(DESIGNREF_CORES)
    klass2_seqs = [
        str(fa[r.chrom][(int(r.start) + int(r.end)) // 2 - CORE // 2:
                        (int(r.start) + int(r.end)) // 2 + CORE // 2])
        for r in klass2_df.itertuples(index=False)
    ]

    p_urval = predict_4ch(urval_df["seq"].tolist())
    p_godk = predict_4ch(godk_df["seq"].tolist())
    p_k2 = predict_4ch(klass2_seqs)
    p_persist = predict_4ch(persist_df["core"].tolist())
    p_trans_gc = predict_4ch(transient_matched_df["core"].tolist())

    # Sekvenskontroller (Regel 2): 10 dinuc_shuffle + 10 GC-matchade slump per kandidat i urval_30
    shuf_seqs: list[str] = []
    rand_seq_ctrls: list[str] = []
    for s in urval_df["seq"]:
        p_gc = gc_content(s)
        probs = np.array([(1 - p_gc) / 2, p_gc / 2, p_gc / 2, (1 - p_gc) / 2])
        for _ in range(10):
            shuf_seqs.append(dinuc_shuffle(s, rng))
            rand_seq_ctrls.append("".join(rng.choice(list("ACGT"), size=CORE, p=probs)))
    p_shuf = predict_4ch(shuf_seqs)
    p_rseq = predict_4ch(rand_seq_ctrls)

    med_mogen_p21c = float(np.median(p_persist[:, i_p21c]))
    med_k2_p21c = float(np.median(p_k2[:, i_p21c]))

    def eval_collapse(p_arr: np.ndarray, label: str) -> dict:
        d = pack_channels(p_arr)
        p21c = p_arr[:, i_p21c]
        p21u = p_arr[:, i_p21u]
        n = len(p_arr)
        k_lt_u = int(np.sum(p21c < p21u))
        k_lt_mogen = int(np.sum(p21c < med_mogen_p21c))
        k_lt_k2 = int(np.sum(p21c < med_k2_p21c))
        d["n_P21cSC_lt_mogen_median"] = k_lt_mogen
        d["frac_P21cSC_lt_mogen_median"] = float(k_lt_mogen / n)
        d["n_P21cSC_lt_klass2_median"] = k_lt_k2
        d["frac_P21cSC_lt_klass2_median"] = float(k_lt_k2 / n)
        d["binom_p_P21cSC_lt_P21uSC"] = float(
            binomtest(k_lt_u, n, 0.5, alternative="greater").pvalue
        )
        d["binom_p_P21cSC_lt_mogen_median"] = float(
            binomtest(k_lt_mogen, n, 0.5, alternative="greater").pvalue
        )
        obs_m, lo_m, hi_m = bootstrap_diff_median_ci(p21c, p_persist[:, i_p21c], rng)
        mw_m = mannwhitneyu(p21c, p_persist[:, i_p21c], alternative="two-sided")
        obs_k, lo_k, hi_k = bootstrap_diff_median_ci(p21c, p_k2[:, i_p21c], rng)
        mw_k = mannwhitneyu(p21c, p_k2[:, i_p21c], alternative="two-sided")
        d["vs_M_PERSIST_P21cSC"] = {
            "median_diff": obs_m,
            "ci95": [lo_m, hi_m],
            "mw_p": float(mw_m.pvalue),
        }
        d["vs_klass2_P21cSC"] = {
            "median_diff": obs_k,
            "ci95": [lo_k, hi_k],
            "mw_p": float(mw_k.pvalue),
        }
        print(
            f"  {label:18} n={n:4}  P1SC={d['P1SC']['median']:6.3f}  "
            f"P21cSC={d['P21cSC']['median']:6.3f}  P21uSC={d['P21uSC']['median']:6.3f}  "
            f"P21c<P21u={d['frac_P21cSC_lt_P21uSC']*100:5.1f}%  "
            f"P21c<mogen={d['frac_P21cSC_lt_mogen_median']*100:5.1f}%"
        )
        return d

    del1_channels = {
        "naturlig_mogen_median_P21cSC": med_mogen_p21c,
        "naturlig_klass2_median_P21cSC": med_k2_p21c,
        "urval_30": eval_collapse(p_urval, "urval_30"),
        "godkanda_285": eval_collapse(p_godk, "godkanda_285"),
        "klass2_4378": eval_collapse(p_k2, "klass2_4378"),
        "M_PERSIST_300bp": eval_collapse(p_persist, "M_PERSIST_300bp"),
        "M_TRANSIENT_GC_300bp": eval_collapse(p_trans_gc, "M_TRANSIENT_GC"),
        "K_blandad_300": eval_collapse(p_shuf, "K_blandad_300"),
        "K_slump_300": eval_collapse(p_rseq, "K_slump_300"),
        "urval_per_stratum": {
            str(s): pack_channels(p_urval[urval_df["stratum"].to_numpy() == s])
            for s in (1, 2, 3)
        },
        "godkanda_per_stratum": {
            str(s): pack_channels(p_godk[godk_df["n_sox"].to_numpy() == s])
            for s in (1, 2, 3)
        },
    }

    # ---- Del 1.2: Sub-threshold SOX2-smuggling ----
    print("\n=== Del 1.2: Sub-threshold SOX2-smuggling ===")
    sox_pfm = json.loads((MOTIF_DIR / "SOX2_MA0143.5.json").read_text())["pfm"]
    lo_sox = pwm_logodds(sox_pfm)
    mx_sox = float(lo_sox.max(axis=0).sum())

    def scan_sweep(seqs: list[str]) -> dict[str, np.ndarray]:
        return {
            f"{fr:.2f}": np.array(
                [len(h) for h in motifscan.scan(seqs, lo_sox, fr * mx_sox, SCAN_DEVICE)],
                dtype=int,
            )
            for fr in FRACS
        }

    sw_urval = scan_sweep(urval_df["seq"].tolist())
    sw_godk = scan_sweep(godk_df["seq"].tolist())
    sw_k2 = scan_sweep(klass2_seqs)
    sw_shuf = scan_sweep(shuf_seqs)

    det_urval = detect_subthreshold_hits(urval_df["seq"].tolist(), lo_sox, 0.80, 0.65, SCAN_DEVICE)
    det_godk = detect_subthreshold_hits(godk_df["seq"].tolist(), lo_sox, 0.80, 0.65, SCAN_DEVICE)
    det_k2 = detect_subthreshold_hits(klass2_seqs, lo_sox, 0.80, 0.65, SCAN_DEVICE)
    det_shuf = detect_subthreshold_hits(shuf_seqs, lo_sox, 0.80, 0.65, SCAN_DEVICE)

    def sweep_summary(sw: dict[str, np.ndarray], det: list[dict], h80: np.ndarray) -> dict:
        out = {}
        for s in (1, 2, 3):
            m = h80 == s
            n = int(m.sum())
            has_sub = np.array([d["has_sub"] for d in det], dtype=bool)[m]
            n_sub = np.array([d["n_sub"] for d in det], dtype=int)[m]
            out[str(s)] = {
                "n": n,
                "mean_hits_by_frac": {
                    k: float(v[m].mean()) if n else None for k, v in sw.items()
                },
                "n_with_sub_065_080": int(has_sub.sum()),
                "frac_with_sub_065_080": float(has_sub.mean()) if n else None,
                "mean_extra_hits_065_080": float(n_sub.mean()) if n else None,
            }
        return out

    h80_urval = sw_urval["0.80"]
    h80_godk = sw_godk["0.80"]
    h80_k2 = sw_k2["0.80"]
    h80_shuf = sw_shuf["0.80"]

    sum_urval = sweep_summary(sw_urval, det_urval, h80_urval)
    sum_godk = sweep_summary(sw_godk, det_godk, h80_godk)
    sum_k2 = sweep_summary(sw_k2, det_k2, h80_k2)
    sum_shuf = sweep_summary(sw_shuf, det_shuf, h80_shuf)

    fisher_godk_vs_k2 = {}
    fisher_urval_vs_k2 = {}
    cmh_tables_godk: list[tuple[int, int, int, int]] = []
    cmh_tables_urval: list[tuple[int, int, int, int]] = []
    for s in ("1", "2", "3"):
        a_g = sum_godk[s]["n_with_sub_065_080"]
        b_g = sum_godk[s]["n"] - a_g
        a_u = sum_urval[s]["n_with_sub_065_080"]
        b_u = sum_urval[s]["n"] - a_u
        c_k = sum_k2[s]["n_with_sub_065_080"]
        d_k = sum_k2[s]["n"] - c_k
        cmh_tables_godk.append((a_g, b_g, c_k, d_k))
        cmh_tables_urval.append((a_u, b_u, c_k, d_k))
        or_g, p_g = fisher_exact([[a_g, b_g], [c_k, d_k]], alternative="two-sided")
        or_u, p_u = fisher_exact([[a_u, b_u], [c_k, d_k]], alternative="two-sided")
        fisher_godk_vs_k2[s] = {"or": float(or_g), "p": float(p_g)}
        fisher_urval_vs_k2[s] = {"or": float(or_u), "p": float(p_u)}
        print(
            f"  stratum h80={s}: godk={a_g}/{sum_godk[s]['n']} "
            f"({sum_godk[s]['frac_with_sub_065_080']*100:.1f}%) "
            f"vs klass2={c_k}/{sum_k2[s]['n']} "
            f"({sum_k2[s]['frac_with_sub_065_080']*100:.1f}%)  "
            f"OR={or_g:.2f}, p={p_g:.2e}"
        )

    cmh_godk = cmh_2x2(cmh_tables_godk)
    cmh_urval = cmh_2x2(cmh_tables_urval)

    # Kausal ablation: >=0.80 vs >=0.65 + langdmatchad slumpablation
    def run_sub_ablation(seqs: list[str], det: list[dict], a1_wt: np.ndarray) -> dict:
        draws_80, draws_65 = [], []
        for d in range(N_ABL):
            abl80, abl65 = [], []
            for seq, info in zip(seqs, det, strict=True):
                r80 = np.random.default_rng([int.from_bytes(seq.encode()[:8], "big"), d])
                r65 = np.random.default_rng([int.from_bytes(seq.encode()[:8], "big"), d])
                abl80.append(replace(seq, info["hits_hi"], r80) if info["hits_hi"] else seq)
                abl65.append(replace(seq, info["hits_lo"], r65) if info["hits_lo"] else seq)
            draws_80.append(a1_from_4ch(predict_4ch(abl80)))
            draws_65.append(a1_from_4ch(predict_4ch(abl65)))
        a1_80 = np.stack(draws_80).mean(axis=0)
        a1_65 = np.stack(draws_65).mean(axis=0)
        d_80 = a1_wt - a1_80
        d_65 = a1_wt - a1_65
        d_rest = a1_80 - a1_65

        # Slumpkontroll for sekvenser med extra_bases > 0
        sub_mask = np.array([info["has_sub"] for info in det], dtype=bool)
        draws_rand = []
        sub_indices = np.flatnonzero(sub_mask)
        w_sox = lo_sox.shape[1]
        for d in range(N_ABL):
            abl_rand = []
            for idx in sub_indices:
                seq = seqs[idx]
                info = det[idx]
                r_seq = np.random.default_rng([int.from_bytes(seq.encode()[:8], "big"), d])
                # Ablerar forst >= 0.80 exakt likadant
                base_seq = replace(seq, info["hits_hi"], r_seq) if info["hits_hi"] else seq
                # Sampla exakt info["extra_bases"] baser utanfor occ_lo
                occ_lo = {p for a, b in info["hits_lo"] for p in range(a, b)}
                free_pos = [p for p in range(len(seq)) if p not in occ_lo]
                n_need = min(info["extra_bases"], len(free_pos))
                if n_need > 0:
                    picks = r_seq.choice(free_pos, size=n_need, replace=False)
                    s_list = list(base_seq)
                    fill = dinuc_fill(n_need, r_seq, seq)
                    for p_i, ch in zip(picks, fill, strict=True):
                        s_list[int(p_i)] = ch
                    base_seq = "".join(s_list)
                abl_rand.append(base_seq)
            if abl_rand:
                draws_rand.append(a1_from_4ch(predict_4ch(abl_rand)))
        if len(sub_indices):
            a1_rand = np.stack(draws_rand).mean(axis=0)
            d_rest_sub = d_rest[sub_indices]
            d_rest_rand = a1_80[sub_indices] - a1_rand
            diff_sr = d_rest_sub - d_rest_rand
            w_res = wilcoxon(d_rest_sub, d_rest_rand, alternative="greater")
            obs_m, lo_m, hi_m = paired_bootstrap_mean_ci(diff_sr, rng)
            extra_ctrl = {
                "n_with_sub": int(len(sub_indices)),
                "A1_after_80": summary_stats(a1_80[sub_indices]),
                "A1_after_65": summary_stats(a1_65[sub_indices]),
                "d_rest_A1": summary_stats(d_rest_sub),
                "d_rest_slump": summary_stats(d_rest_rand),
                "frac_rest_A1_fallen": summary_stats(
                    d_rest_sub / np.maximum(np.abs(a1_80[sub_indices]), 1e-6)
                ),
                "paired_diff_mean": obs_m,
                "paired_diff_ci95": [lo_m, hi_m],
                "wilcoxon_p": float(w_res.pvalue),
                "w_sox_bp": w_sox,
            }
        else:
            extra_ctrl = {"n_with_sub": 0}

        return {
            "n": int(len(seqs)),
            "A1_wt": summary_stats(a1_wt),
            "A1_after_80": summary_stats(a1_80),
            "A1_after_65": summary_stats(a1_65),
            "dSOX_80": summary_stats(d_80),
            "dSOX_65": summary_stats(d_65),
            "d_rest_A1_all": summary_stats(d_rest),
            "among_with_sub": extra_ctrl,
        }

    k2_h123_idx = np.flatnonzero(np.isin(h80_k2, [1, 2, 3]))
    abl_urval = run_sub_ablation(urval_df["seq"].tolist(), det_urval, a1_from_4ch(p_urval))
    abl_godk = run_sub_ablation(godk_df["seq"].tolist(), det_godk, a1_from_4ch(p_godk))
    abl_k2_h123 = run_sub_ablation(
        [klass2_seqs[i] for i in k2_h123_idx],
        [det_k2[i] for i in k2_h123_idx],
        a1_from_4ch(p_k2[k2_h123_idx]),
    )
    print(
        f"  Ablation godkanda (med sub, n={abl_godk['among_with_sub']['n_with_sub']}): "
        f"d_rest_A1={abl_godk['among_with_sub']['d_rest_A1']['median']:+.4f} vs "
        f"d_rest_slump={abl_godk['among_with_sub']['d_rest_slump']['median']:+.4f}, "
        f"Wilcoxon p={abl_godk['among_with_sub']['wilcoxon_p']:.2e}"
    )

    # ================================================================
    # DEL 2: BIOLOGISK KARTLAGGNING AV M_PERSIST VS KONTROLLER
    # ================================================================
    print("\n=== Del 2.1: Alla 9 JASPAR-motiv + ovinklad 6-mer-anrikning ===")
    motif_files = sorted(p for p in MOTIF_DIR.glob("*.json") if p.name != "index.json")
    motif_los = {p.stem: pwm_logodds(json.loads(p.read_text())["pfm"]) for p in motif_files}
    assert len(motif_los) == 9, f"Forvantade 9 motivfiler i data/motifs, fick {len(motif_los)}"

    arms_del2 = {
        "M_PERSIST": persist_df,
        "M_TRANSIENT_GC": transient_matched_df,
        "M_TRANSIENT_ALL": transient_df,
        "RANDOM_GC": rand_ctrl_df,
    }

    motif_results = {}
    for scale_label, col_name in (("1000bp", "full"), ("300bp_core", "core")):
        motif_results[scale_label] = {}
        for frac in (0.80, 0.65):
            f_key = f"thr_{frac:.2f}"
            rows_m = []
            counts_by_arm: dict[str, dict[str, np.ndarray]] = {}
            for arm_nm, arm_df in arms_del2.items():
                seqs_arm = arm_df[col_name].tolist()
                counts_by_arm[arm_nm] = {
                    m_nm: np.array(
                        [
                            len(h)
                            for h in motifscan.scan(
                                seqs_arm, lo, frac * float(lo.max(axis=0).sum()), SCAN_DEVICE
                            )
                        ],
                        dtype=int,
                    )
                    for m_nm, lo in motif_los.items()
                }
            p_vals_gc = []
            m_names = sorted(motif_los)
            for m_nm in m_names:
                cp = counts_by_arm["M_PERSIST"][m_nm]
                ctg = counts_by_arm["M_TRANSIENT_GC"][m_nm]
                cta = counts_by_arm["M_TRANSIENT_ALL"][m_nm]
                cr = counts_by_arm["RANDOM_GC"][m_nm]
                or_gc, pf_gc = fisher_exact(
                    [[int((cp > 0).sum()), int((cp == 0).sum())],
                     [int((ctg > 0).sum()), int((ctg == 0).sum())]]
                )
                or_rnd, pf_rnd = fisher_exact(
                    [[int((cp > 0).sum()), int((cp == 0).sum())],
                     [int((cr > 0).sum()), int((cr == 0).sum())]]
                )
                mw_gc = mannwhitneyu(cp, ctg, alternative="two-sided")
                p_vals_gc.append(float(pf_gc))
                rows_m.append({
                    "motif": m_nm,
                    "persist_frac_ge1": float((cp > 0).mean()),
                    "persist_mean": float(cp.mean()),
                    "transient_gc_frac_ge1": float((ctg > 0).mean()),
                    "transient_gc_mean": float(ctg.mean()),
                    "transient_all_frac_ge1": float((cta > 0).mean()),
                    "random_gc_frac_ge1": float((cr > 0).mean()),
                    "random_gc_mean": float(cr.mean()),
                    "or_vs_transient_gc": float(or_gc),
                    "fisher_p_vs_transient_gc": float(pf_gc),
                    "mw_p_vs_transient_gc": float(mw_gc.pvalue),
                    "or_vs_random_gc": float(or_rnd),
                    "fisher_p_vs_random_gc": float(pf_rnd),
                })
            fdrs = false_discovery_control(p_vals_gc, method="bh")
            for row, q in zip(rows_m, fdrs, strict=True):
                row["fdr_vs_transient_gc"] = float(q)
            motif_results[scale_label][f_key] = rows_m

    # ---- Ovinklad 6-mer-anrikning (2 080 kanoniska 6-merer) ----
    lut6, names6 = canonical_sixmer_table()
    sixmer_results = {}
    for scale_label, col_name in (("300bp_core", "core"), ("1000bp", "full")):
        pres_p, _ = count_canonical_sixmers(persist_df[col_name].tolist(), lut6)
        pres_tg, _ = count_canonical_sixmers(transient_matched_df[col_name].tolist(), lut6)
        pres_r, _ = count_canonical_sixmers(rand_ctrl_df[col_name].tolist(), lut6)
        np_tot, ntg_tot, nr_tot = len(pres_p), len(pres_tg), len(pres_r)
        kp = pres_p.sum(axis=0)
        ktg = pres_tg.sum(axis=0)
        kr = pres_r.sum(axis=0)

        p_vals = np.ones(len(names6), dtype=float)
        ors = np.ones(len(names6), dtype=float)
        for j in range(len(names6)):
            a, b = int(kp[j]), np_tot - int(kp[j])
            c, d = int(ktg[j]), ntg_tot - int(ktg[j])
            o, pv = fisher_exact([[a, b], [c, d]])
            ors[j] = o
            p_vals[j] = pv
        q_vals = false_discovery_control(p_vals, method="bh")
        order = np.argsort(p_vals)
        top_idx = order[:15]
        # Permutations-p for topp 15
        pooled_pres = np.vstack([pres_p, pres_tg])
        obs_diff = (kp[top_idx] / np_tot) - (ktg[top_idx] / ntg_tot)
        ge = np.zeros(len(top_idx), dtype=int)
        for _ in range(N_PERM_6MER):
            perm_idx = rng.permutation(len(pooled_pres))[:np_tot]
            p_perm = pooled_pres[perm_idx][:, top_idx].mean(axis=0)
            t_sum = (
                pooled_pres[:, top_idx].sum(axis=0)
                - pooled_pres[perm_idx][:, top_idx].sum(axis=0)
            )
            t_perm = t_sum / ntg_tot
            ge += (np.abs(p_perm - t_perm) >= np.abs(obs_diff)).astype(int)
        perm_ps = (1 + ge) / (1 + N_PERM_6MER)

        top_list = []
        for idx_rank, j in enumerate(top_idx):
            fp = float(kp[j] / np_tot)
            ft = float(ktg[j] / ntg_tot)
            fr = float(kr[j] / nr_tot)
            same_dir_rand = (fp > ft and fp > fr) or (fp < ft and fp < fr)
            top_list.append({
                "sixmer_canon": names6[j],
                "persist_frac": fp,
                "transient_gc_frac": ft,
                "random_gc_frac": fr,
                "or_vs_transient_gc": float(ors[j]),
                "fisher_p": float(p_vals[j]),
                "fdr_bh": float(q_vals[j]),
                "perm_p": float(perm_ps[idx_rank]),
                "same_direction_vs_random": bool(same_dir_rand),
            })
        n_sig = int(np.sum(q_vals < 0.05))
        sixmer_results[scale_label] = {
            "n_canonical_6mers": len(names6),
            "n_fdr_lt_005": n_sig,
            "top_15": top_list,
        }
        print(
            f"  6-merer ({scale_label}): {n_sig} st med FDR < 0.05 | "
            f"topp={top_list[0]['sixmer_canon']} (OR={top_list[0]['or_vs_transient_gc']:.2f}, "
            f"FDR={top_list[0]['fdr_bh']:.2e})"
        )

    # ---- Del 2.2: Histonmärken i GSE150010_histones ----
    print("\n=== Del 2.2: Histonmarken i GSE150010_histones ===")
    h_scorer = FastHistoneScorer()
    histone_results = {}
    win_by_arm = {
        nm: [(r.chrom, int(r.start), int(r.end)) for r in df_a.itertuples(index=False)]
        for nm, df_a in arms_del2.items()
    }
    raw_hist: dict[str, dict[str, np.ndarray]] = {}
    for arm_nm, wins in win_by_arm.items():
        raw_hist[arm_nm] = {mk: h_scorer.score_many(mk, wins) for mk in HISTONE_FILES}

    for mk in HISTONE_FILES:
        vp = raw_hist["M_PERSIST"][mk]
        vtg = raw_hist["M_TRANSIENT_GC"][mk]
        vta = raw_hist["M_TRANSIENT_ALL"][mk]
        vr = raw_hist["RANDOM_GC"][mk]
        mw_tg = mannwhitneyu(vp, vtg, alternative="two-sided")
        mw_r = mannwhitneyu(vp, vr, alternative="two-sided")
        obs_d, lo_d, hi_d = bootstrap_diff_median_ci(vp, vtg, rng)
        histone_results[mk] = {
            "M_PERSIST": summary_stats(vp),
            "M_TRANSIENT_GC": summary_stats(vtg),
            "M_TRANSIENT_ALL": summary_stats(vta),
            "RANDOM_GC": summary_stats(vr),
            "median_diff_vs_transient_gc": obs_d,
            "ci95_diff": [lo_d, hi_d],
            "mw_p_vs_transient_gc": float(mw_tg.pvalue),
            "mw_p_vs_random_gc": float(mw_r.pvalue),
        }

    # Kontrastkvoter for histoner: P21cSC/P21uSC H3K4me1 och P1SC/P1HC H3K27ac
    hist_ratios = {}
    for ratio_nm, mk_a, mk_b in (
        ("log2_P21cSC_P21uSC_H3K4me1", "P21cSC_H3K4me1", "P21uSC_H3K4me1"),
        ("log2_P1SC_P1HC_H3K27ac", "P1SC_H3K27ac", "P1HC_H3K27ac"),
    ):
        rp = np.log2((raw_hist["M_PERSIST"][mk_a] + PSEUDOCOUNT_HIST)
                     / (raw_hist["M_PERSIST"][mk_b] + PSEUDOCOUNT_HIST))
        rtg = np.log2((raw_hist["M_TRANSIENT_GC"][mk_a] + PSEUDOCOUNT_HIST)
                      / (raw_hist["M_TRANSIENT_GC"][mk_b] + PSEUDOCOUNT_HIST))
        rr = np.log2((raw_hist["RANDOM_GC"][mk_a] + PSEUDOCOUNT_HIST)
                     / (raw_hist["RANDOM_GC"][mk_b] + PSEUDOCOUNT_HIST))
        mw_tg = mannwhitneyu(rp, rtg, alternative="two-sided")
        hist_ratios[ratio_nm] = {
            "M_PERSIST": summary_stats(rp),
            "M_TRANSIENT_GC": summary_stats(rtg),
            "RANDOM_GC": summary_stats(rr),
            "mw_p_vs_transient_gc": float(mw_tg.pvalue),
        }

    # ---- Del 2.3: Nguyen et al. GSE224563 bigWig retention + DMR ----
    print("\n=== Del 2.3: Nguyen et al. (GSE224563) H3K4me1 bigWig & DMR ===")
    ext = NguyenExt()
    try:
        bw_scores: dict[str, dict[str, np.ndarray]] = {}
        for arm_nm, wins in win_by_arm.items():
            bw_scores[arm_nm] = {
                st: ext.score_many(st, wins) for st in ("P1SC", "P8SC", "P21SC", "P1HC")
            }
    finally:
        ext.close()

    nguyen_bw = {}
    for st in ("P1SC", "P8SC", "P21SC", "P1HC"):
        mw = mannwhitneyu(
            bw_scores["M_PERSIST"][st], bw_scores["M_TRANSIENT_GC"][st], alternative="two-sided"
        )
        nguyen_bw[st] = {
            "M_PERSIST": summary_stats(bw_scores["M_PERSIST"][st]),
            "M_TRANSIENT_GC": summary_stats(bw_scores["M_TRANSIENT_GC"][st]),
            "M_TRANSIENT_ALL": summary_stats(bw_scores["M_TRANSIENT_ALL"][st]),
            "RANDOM_GC": summary_stats(bw_scores["RANDOM_GC"][st]),
            "mw_p_vs_transient_gc": float(mw.pvalue),
        }

    ret_p21_p = np.log2((bw_scores["M_PERSIST"]["P21SC"] + PSEUDOCOUNT_HIST)
                        / (bw_scores["M_PERSIST"]["P1SC"] + PSEUDOCOUNT_HIST))
    ret_p21_tg = np.log2((bw_scores["M_TRANSIENT_GC"]["P21SC"] + PSEUDOCOUNT_HIST)
                         / (bw_scores["M_TRANSIENT_GC"]["P1SC"] + PSEUDOCOUNT_HIST))
    ret_p21_ta = np.log2((bw_scores["M_TRANSIENT_ALL"]["P21SC"] + PSEUDOCOUNT_HIST)
                         / (bw_scores["M_TRANSIENT_ALL"]["P1SC"] + PSEUDOCOUNT_HIST))
    ret_p21_r = np.log2((bw_scores["RANDOM_GC"]["P21SC"] + PSEUDOCOUNT_HIST)
                        / (bw_scores["RANDOM_GC"]["P1SC"] + PSEUDOCOUNT_HIST))
    ret_p8_p = np.log2((bw_scores["M_PERSIST"]["P8SC"] + PSEUDOCOUNT_HIST)
                       / (bw_scores["M_PERSIST"]["P1SC"] + PSEUDOCOUNT_HIST))
    ret_p8_tg = np.log2((bw_scores["M_TRANSIENT_GC"]["P8SC"] + PSEUDOCOUNT_HIST)
                        / (bw_scores["M_TRANSIENT_GC"]["P1SC"] + PSEUDOCOUNT_HIST))

    mw_ret21_gt = mannwhitneyu(ret_p21_p, ret_p21_tg, alternative="greater")
    mw_ret21_r = mannwhitneyu(ret_p21_p, ret_p21_r, alternative="greater")
    obs_ret, lo_ret, hi_ret = bootstrap_diff_median_ci(ret_p21_p, ret_p21_tg, rng)
    nguyen_retention = {
        "log2_P21SC_P1SC": {
            "M_PERSIST": summary_stats(ret_p21_p),
            "M_TRANSIENT_GC": summary_stats(ret_p21_tg),
            "M_TRANSIENT_ALL": summary_stats(ret_p21_ta),
            "RANDOM_GC": summary_stats(ret_p21_r),
            "median_diff_vs_transient_gc": obs_ret,
            "ci95_diff": [lo_ret, hi_ret],
            "mw_p_greater_vs_transient_gc": float(mw_ret21_gt.pvalue),
            "mw_p_greater_vs_random_gc": float(mw_ret21_r.pvalue),
        },
        "log2_P8SC_P1SC": {
            "M_PERSIST": summary_stats(ret_p8_p),
            "M_TRANSIENT_GC": summary_stats(ret_p8_tg),
            "mw_p_greater_vs_transient_gc": float(
                mannwhitneyu(ret_p8_p, ret_p8_tg, alternative="greater").pvalue
            ),
        },
    }

    dmr_results = {}
    for dmr_nm in DMR_SETS:
        dmr = load_dmr_merged(dmr_nm)
        hp = intervals_overlap_mask(persist_df, dmr)
        htg = intervals_overlap_mask(transient_matched_df, dmr)
        hta = intervals_overlap_mask(transient_df, dmr)
        hr = intervals_overlap_mask(rand_ctrl_df, dmr)
        or_tg, pv_tg = fisher_exact(
            [[int(hp.sum()), int((~hp).sum())], [int(htg.sum()), int((~htg).sum())]],
            alternative="greater",
        )
        or_r, pv_r = fisher_exact(
            [[int(hp.sum()), int((~hp).sum())], [int(hr.sum()), int((~hr).sum())]],
            alternative="greater",
        )
        dmr_results[dmr_nm] = {
            "persist_hits": int(hp.sum()),
            "persist_frac": float(hp.mean()),
            "transient_gc_hits": int(htg.sum()),
            "transient_gc_frac": float(htg.mean()),
            "transient_all_hits": int(hta.sum()),
            "transient_all_frac": float(hta.mean()),
            "random_gc_hits": int(hr.sum()),
            "random_gc_frac": float(hr.mean()),
            "or_vs_transient_gc": float(or_tg),
            "fisher_p_greater_vs_transient_gc": float(pv_tg),
            "or_vs_random_gc": float(or_r),
            "fisher_p_greater_vs_random_gc": float(pv_r),
        }
        print(
            f"  DMR {dmr_nm:24}: M_PERSIST={hp.mean()*100:5.1f}% vs "
            f"M_TRANSIENT_GC={htg.mean()*100:5.1f}% (OR={or_tg:.2f}, p={pv_tg:.2e})"
        )

    # ---- Del 2.4: Narmaste gener ----
    def gene_summary(sub: pd.DataFrame) -> dict:
        vc = sub["nearest_gene"].value_counts()
        return {
            "n_windows": int(len(sub)),
            "n_unique_genes": int(sub["nearest_gene"].nunique()),
            "tss_mid_dist": summary_stats(sub["tss_mid_dist"].to_numpy(dtype=float)),
            "tss_edge_dist": summary_stats(sub["tss_edge_dist"].to_numpy(dtype=float)),
            "top_25_genes": [{"gene": str(g), "count": int(c)} for g, c in vc.head(25).items()],
        }

    genes_summary = {
        "M_PERSIST": gene_summary(persist_df),
        "M_TRANSIENT_GC": gene_summary(transient_matched_df),
        "M_TRANSIENT_ALL": gene_summary(transient_df),
    }

    # ================================================================
    # FÖRREGISTRERADE KRITERIER
    # ================================================================
    u_ch = del1_channels["urval_30"]
    g_ch = del1_channels["godkanda_285"]
    a1_pass = bool(
        u_ch["frac_P21cSC_lt_P21uSC"] > 0.50
        and u_ch["binom_p_P21cSC_lt_P21uSC"] < 0.05
        and u_ch["frac_P21cSC_lt_mogen_median"] > 0.50
        and u_ch["binom_p_P21cSC_lt_mogen_median"] < 0.05
        and g_ch["frac_P21cSC_lt_P21uSC"] > 0.50
        and g_ch["frac_P21cSC_lt_mogen_median"] > 0.50
    )

    strata_smuggle = [
        (
            fisher_godk_vs_k2[s]["p"] < 0.01
            and fisher_godk_vs_k2[s]["or"] > 2.0
            and sum_godk[s]["frac_with_sub_065_080"] > sum_k2[s]["frac_with_sub_065_080"]
        )
        for s in ("1", "2", "3")
    ]
    cmh_smuggle = (
        cmh_godk["cmh_p"] is not None
        and cmh_godk["cmh_p"] < 0.01
        and (cmh_godk["cmh_or"] or 0.0) > 2.0
    )
    abl_sub = abl_godk["among_with_sub"]
    a2_pass = bool(
        (sum(strata_smuggle) >= 2 or cmh_smuggle)
        and abl_sub.get("n_with_sub", 0) > 0
        and abl_sub["wilcoxon_p"] < 0.01
        and abl_sub["paired_diff_mean"] > 0.0
    )

    any_motif_sig = any(
        row["fdr_vs_transient_gc"] < 0.05
        and (
            (row["persist_frac_ge1"] > row["transient_gc_frac_ge1"]
             and row["persist_frac_ge1"] > row["random_gc_frac_ge1"])
            or (row["persist_frac_ge1"] < row["transient_gc_frac_ge1"]
                and row["persist_frac_ge1"] < row["random_gc_frac_ge1"])
        )
        for scale_d in motif_results.values()
        for frac_d in scale_d.values()
        for row in frac_d
    )
    any_6mer_sig = any(
        item["fdr_bh"] < 0.05 and item["same_direction_vs_random"]
        for sc in sixmer_results.values()
        for item in sc["top_15"]
    )
    b1_pass = bool(any_motif_sig or any_6mer_sig)

    dmr_sc = dmr_results["DMR_de_novo_SC-specific"]["fisher_p_greater_vs_transient_gc"] < 0.01
    dmr_pre = dmr_results["DMR_pre-established"]["fisher_p_greater_vs_transient_gc"] < 0.01
    b2_pass = bool(
        nguyen_retention["log2_P21SC_P1SC"]["mw_p_greater_vs_transient_gc"] < 0.01
        and (dmr_sc or dmr_pre)
    )

    criteria = {
        "A1_P21_KOLLAPS": a1_pass,
        "A2_SOX_SMUGGLING": a2_pass,
        "B1_MOTIV_SIGNATUR": b1_pass,
        "B2_NGUYEN_RETENTION": b2_pass,
    }
    print("\nForregistrerade kriterier (docs/ap3_v3_audit_prereg.md):")
    for k, v in criteria.items():
        print(f"  {k:22}: {'PASS' if v else 'FAIL'}")

    git_sha = subprocess.run(
        ["git", "rev-parse", "--short", "HEAD"], cwd=ROOT, capture_output=True, text=True
    ).stdout.strip()
    out = {
        "test": "Audit av AP3 v3 (P21cSC + sub-threshold SOX2) och mogen koklear SC-grammatik",
        "prereg": "docs/ap3_v3_audit_prereg.md",
        "git_commit": git_sha,
        "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
        "genome_build": C.GENOME_BUILD,
        "contains_alphagenome_output": False,
        "canonical": {
            "device": device,
            "batch": batch_size,
            "flank_sha256": flank_sha,
        },
        "del1_channels": del1_channels,
        "del1_sox2_subthreshold": {
            "motif": "SOX2_MA0143.5",
            "max_score": mx_sox,
            "fracs": list(FRACS),
            "urval_30_by_h80": sum_urval,
            "godkanda_285_by_h80": sum_godk,
            "klass2_4378_by_h80": sum_k2,
            "K_blandad_by_h80": sum_shuf,
            "fisher_godkanda_vs_klass2": fisher_godk_vs_k2,
            "fisher_urval_vs_klass2": fisher_urval_vs_k2,
            "cmh_godkanda_vs_klass2": cmh_godk,
            "cmh_urval_vs_klass2": cmh_urval,
            "ablation": {
                "urval_30": abl_urval,
                "godkanda_285": abl_godk,
                "klass2_h123": abl_k2_h123,
            },
        },
        "del2_mogen_grammatik": {
            "leakage_guard": {
                "split": "train",
                "forbidden_chroms_checked": sorted(FORBIDDEN_CHROMS_PART2),
                "n_train_total": int(len(train_df)),
                "n_distal_gt_2kb": int(len(distal_df)),
            },
            "cohorts": {
                "M_PERSIST": {
                    "n": int(len(persist_df)),
                    "gc_full": summary_stats(persist_df["gc_full"].to_numpy()),
                    "gc_core": summary_stats(persist_df["gc_core"].to_numpy()),
                },
                "M_TRANSIENT_ALL": {
                    "n": int(len(transient_df)),
                    "gc_full": summary_stats(transient_df["gc_full"].to_numpy()),
                    "gc_core": summary_stats(transient_df["gc_core"].to_numpy()),
                },
                "M_TRANSIENT_GC": {
                    "n": int(len(transient_matched_df)),
                    "gc_full": summary_stats(transient_matched_df["gc_full"].to_numpy()),
                    "gc_core": summary_stats(transient_matched_df["gc_core"].to_numpy()),
                },
                "RANDOM_GC": {
                    "n": int(len(rand_ctrl_df)),
                    "gc_full": summary_stats(rand_ctrl_df["gc_full"].to_numpy()),
                    "gc_core": summary_stats(rand_ctrl_df["gc_core"].to_numpy()),
                },
            },
            "jaspar_9_motifs": motif_results,
            "sixmer_enrichment": sixmer_results,
            "gse150010_histones": {
                "marks": histone_results,
                "ratios": hist_ratios,
            },
            "gse224563_nguyen": {
                "bigwig_stages": nguyen_bw,
                "retention": nguyen_retention,
                "dmr_overlap": dmr_results,
            },
            "nearest_genes": genes_summary,
        },
        "criteria": criteria,
    }

    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    out_path = C.RESULTS / f"ap3_v3_audit_{stamp}.json"
    out_path.write_text(jsonio.dumps(out))
    print(f"\nSparat: {out_path.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
