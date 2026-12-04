#!/usr/bin/env python3
"""Cross-species regenerative supporting-cell cis-grammar analysis (GSE273764).

Pre-registration: docs/regen_grammar_prereg.md
Genome builds: danRer11 (GRCz11, Danio rerio) and mm10 (GRCm38, Mus musculus).
AlphaGenome output: NONE (contains_alphagenome_output: false).

Usage:
    .venv/bin/python scripts/regen_grammar.py --dry-run
    .venv/bin/python -u scripts/regen_grammar.py --mouse-data-root /path/to/data
"""

from __future__ import annotations

import argparse
import datetime as dt
import gzip
import hashlib
import json
import re
import shutil
import subprocess
import sys
import time
import urllib.request
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import h5py
import numpy as np
import pandas as pd
import pyBigWig
import torch
from pyfaidx import Fasta
from scipy.stats import false_discovery_control, fisher_exact, spearmanr

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from otoswitch import config as C  # noqa: E402
from otoswitch import kmers as otokmers  # noqa: E402
from otoswitch import motifscan  # noqa: E402

# ---------------------------------------------------------------------------
# Constants (locked in docs/regen_grammar_prereg.md)
# ---------------------------------------------------------------------------

CORE_BP = 300
MAX_N_FRAC = 0.05
MAX_COHORT_PEAKS = 5_000
GC_CALIPER = 0.02
LOG2FC_PSEUDOCOUNT = 0.1
PWM_FRACS = (0.80, 0.70)
SEED = 42
N_PERMUTATIONS = 1_000
SUPERSEDED_PWMS = frozenset({"ATOH1_MA1467.2"})

DANRER11_CHROMS = frozenset(f"chr{i}" for i in range(1, 26))
MM10_CHROMS = frozenset([f"chr{i}" for i in range(1, 20)] + ["chrX", "chrY"])
FORBIDDEN_MOUSE_CHROMS = frozenset({"chr6", "chr18", "chr9", "chr13"})

# Pre-registered RG3 modules (docs/regen_grammar_prereg.md Section 5)
RG3_MODULES: dict[str, dict[str, tuple[str, ...]]] = {
    "SOX": {
        "pwms": ("SOX2_MA0143.5", "SOX9_MA0077.2"),
        "kmers": (),
    },
    "NR_AGGTCA": {
        "pwms": ("NR2F2_MA1111.2", "RORB_MA1150.2", "ESRRA_MA0592.4"),
        "kmers": ("AGGTCA",),
    },
    "AP1_GACTCA": {
        "pwms": ("ATF3_MA1988.2",),
        "kmers": ("GACTCA",),
    },
    "NOTCH_BHLH": {
        "pwms": ("HES1_MA1099.3", "HEY1_MA0823.1"),
        "kmers": (),
    },
}

GSE273764_FILES: dict[str, str] = {
    "GSM8436609_12mpf_SC_possorted_bam.bigwig": (
        "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8436nnn/GSM8436609/suppl/"
        "GSM8436609_12mpf_SC_possorted_bam.bigwig"
    ),
    "GSM8436609_12mpf_HC_possorted_bam.bigwig": (
        "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8436nnn/GSM8436609/suppl/"
        "GSM8436609_12mpf_HC_possorted_bam.bigwig"
    ),
    "GSM8436609_12mpf_zebrafish_ear_Sox10CreUbiswitch_filtered_feature_bc_matrix.h5": (
        "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8436nnn/GSM8436609/suppl/"
        "GSM8436609_12mpf_zebrafish_ear_Sox10CreUbiswitch_filtered_feature_bc_matrix.h5"
    ),
    "GSM8436608_14dpf_SC_possorted_bam.bigwig": (
        "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8436nnn/GSM8436608/suppl/"
        "GSM8436608_14dpf_SC_possorted_bam.bigwig"
    ),
    "GSM8436608_14dpf_HC_possorted_bam.bigwig": (
        "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8436nnn/GSM8436608/suppl/"
        "GSM8436608_14dpf_HC_possorted_bam.bigwig"
    ),
    "GSM8436608_14dpf_zebrafish_ear_Sox10CreUbiswitch_filtered_peak_bc_matrix.h5": (
        "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8436nnn/GSM8436608/suppl/"
        "GSM8436608_14dpf_zebrafish_ear_Sox10CreUbiswitch_filtered_peak_bc_matrix.h5"
    ),
    "danRer11.fa.gz": (
        "https://hgdownload.soe.ucsc.edu/goldenPath/danRer11/bigZips/danRer11.fa.gz"
    ),
}

_PEAK_RE = re.compile(r"^([^:]+):(\d+)-(\d+)$")


@dataclass(frozen=True)
class GenomicPeakSet:
    """Explicit genome-build-tagged peak set (Rule 7)."""

    name: str
    genome_build: str
    df: pd.DataFrame  # columns: chrom, start, end, seq, gc


# ---------------------------------------------------------------------------
# Pure helper functions (tested hermetically in tests/test_regen_grammar.py)
# ---------------------------------------------------------------------------


def pwm_logodds(pfm: dict[str, list[float]]) -> np.ndarray:
    """Log-odds PWM matching scripts/motivberoende.py (Laplace +1, uniform 0.25 bg)."""
    m = np.array([pfm[b] for b in "ACGT"], dtype=float)
    p = (m + 1.0) / (m.sum(axis=0) + 4.0)
    return np.log2(p / 0.25)


def load_pwm_library(
    motifs_dir: Path,
    motifs_mogen_dir: Path,
) -> dict[str, np.ndarray]:
    """Load the union of JASPAR CORE JSON PWMs from both motif directories."""
    pwms: dict[str, np.ndarray] = {}
    for directory in (motifs_dir, motifs_mogen_dir):
        if not directory.exists():
            continue
        for path in sorted(directory.glob("*.json")):
            if path.name == "index.json":
                continue
            key = path.stem
            if key in pwms:
                continue
            data = json.loads(path.read_text(encoding="utf-8"))
            pfm = data["pfm"]
            pwms[key] = pwm_logodds(pfm)
    return dict(sorted(pwms.items()))


def gc_content(seq: str) -> float:
    """GC fraction over valid A/C/G/T bases."""
    s = seq.upper()
    acgt = sum(s.count(b) for b in "ACGT")
    if acgt == 0:
        return 0.0
    return (s.count("G") + s.count("C")) / acgt


def center_window(start: int, end: int, width: int = CORE_BP) -> tuple[int, int]:
    """Return a [c_start, c_end) window of exact `width` centered on (start + end) // 2."""
    mid = (start + end) // 2
    half = width // 2
    return mid - half, mid - half + width


def dinuc_shuffle(seq: str, rng: np.random.Generator) -> str:
    """Exact Altschul-Erickson Eulerian-path dinucleotide-preserving shuffle.

    Preserves exact 1-mer and 2-mer frequencies (including CpG) and first/last base.
    If the sequence contains non-ACGT characters (e.g. N), they are preserved in place
    and the contiguous ACGT segments are dinucleotide-shuffled.
    """
    s = seq.upper()
    if len(s) <= 2:
        return s

    # Build directed multigraph of transitions
    edges: dict[str, list[str]] = {}
    for a, b in zip(s[:-1], s[1:], strict=True):
        edges.setdefault(a, []).append(b)

    last_char = s[-1]
    nodes = list(edges.keys())

    # Retry random spanning arborescence rooted at last_char (Altschul-Erickson 1985)
    for _ in range(200):
        last_edge: dict[str, str] = {}
        for u in nodes:
            if u == last_char:
                continue
            choices = edges[u]
            last_edge[u] = choices[int(rng.integers(len(choices)))]

        # Check that last_edge forms a tree rooted at last_char (no cycles)
        valid = True
        for u in last_edge:
            cur = u
            seen: set[str] = set()
            while cur != last_char:
                if cur in seen or cur not in last_edge:
                    valid = False
                    break
                seen.add(cur)
                cur = last_edge[cur]
            if not valid:
                break
        if not valid:
            continue

        # Order outgoing edges for each node: all non-last edges shuffled, then last_edge
        adj: dict[str, list[str]] = {}
        for u, outs in edges.items():
            pool = list(outs)
            if u in last_edge:
                pool.remove(last_edge[u])
                perm = rng.permutation(len(pool))
                adj[u] = [pool[i] for i in perm] + [last_edge[u]]
            else:
                perm = rng.permutation(len(pool))
                adj[u] = [pool[i] for i in perm]

        out_chars = [s[0]]
        cur = s[0]
        while adj.get(cur):
            nxt = adj[cur].pop(0)
            out_chars.append(nxt)
            cur = nxt
        if len(out_chars) == len(s):
            return "".join(out_chars)

    # Fallback (should never trigger for valid strings): return original
    return s


def canonical_6mer_labels() -> list[str]:
    """Return the 2,080 canonical 6-mer strings ordered by otoswitch.kmers.canonical_index(6)."""
    bases = "ACGT"
    mapping, n_feat = otokmers.canonical_index(6)
    first_idx = np.full(n_feat, -1, dtype=np.int64)
    for raw_i, canon_i in enumerate(mapping):
        if first_idx[canon_i] == -1:
            first_idx[canon_i] = raw_i

    labels: list[str] = []
    for raw_i in first_idx:
        chars = []
        v = int(raw_i)
        for _ in range(6):
            chars.append(bases[v % 4])
            v //= 4
        labels.append("".join(reversed(chars)))
    return labels


def parse_peak_interval(raw: str) -> tuple[str, int, int] | None:
    """Parse 'chr1:100-500' or 'chr1-100-500' peak identifier into (chrom, start, end)."""
    m = _PEAK_RE.match(raw)
    if m:
        return m.group(1), int(m.group(2)), int(m.group(3))
    parts = raw.rsplit("-", 2)
    if len(parts) == 3 and parts[1].isdigit() and parts[2].isdigit():
        return parts[0], int(parts[1]), int(parts[2])
    return None


def load_h5_peaks(h5_path: Path, allowed_chroms: frozenset[str]) -> pd.DataFrame:
    """Extract ATAC peak intervals from a 10x CellRanger ATAC or ARC Multiome .h5 file."""
    with h5py.File(h5_path, "r") as f:
        if "matrix" not in f:
            raise ValueError(f"Expected 'matrix' group in {h5_path}")
        feats = f["matrix"]["features"]
        raw_ids = [
            x.decode("utf-8") if isinstance(x, bytes) else str(x)
            for x in feats["id"][:]
        ]
        if "feature_type" in feats:
            ftypes = [
                x.decode("utf-8") if isinstance(x, bytes) else str(x)
                for x in feats["feature_type"][:]
            ]
            peak_ids = [pid for pid, ft in zip(raw_ids, ftypes, strict=True) if ft == "Peaks"]
        else:
            peak_ids = raw_ids

    rows: list[tuple[str, int, int]] = []
    for pid in peak_ids:
        parsed = parse_peak_interval(pid)
        if parsed is None:
            continue
        chrom, start, end = parsed
        if chrom not in allowed_chroms:
            # Handle bare numeric chromosomes like '1' -> 'chr1'
            if f"chr{chrom}" in allowed_chroms:
                chrom = f"chr{chrom}"
            else:
                continue
        if end > start:
            rows.append((chrom, start, end))

    df = pd.DataFrame(rows, columns=["chrom", "start", "end"]).drop_duplicates()
    return df.reset_index(drop=True)


def normalize_and_select_cohorts(
    peaks_df: pd.DataFrame,
    sig_sc: np.ndarray,
    sig_hc: np.ndarray,
    max_peaks: int = MAX_COHORT_PEAKS,
    pseudocount: float = LOG2FC_PSEUDOCOUNT,
) -> dict[str, pd.DataFrame]:
    """Depth-normalize SC and HC BigWig signals and select SC_SEL, SC_OPEN, HC_SEL cohorts."""
    df = peaks_df.copy()
    mean_sc = float(np.mean(sig_sc)) if len(sig_sc) else 0.0
    mean_hc = float(np.mean(sig_hc)) if len(sig_hc) else 0.0
    if mean_sc <= 0.0 or mean_hc <= 0.0:
        raise ValueError(f"Non-positive mean BigWig signal: mean_sc={mean_sc}, mean_hc={mean_hc}")

    df["sig_sc"] = sig_sc
    df["sig_hc"] = sig_hc
    df["norm_sc"] = sig_sc / mean_sc
    df["norm_hc"] = sig_hc / mean_hc
    df["log2fc_sc_hc"] = np.log2((df["norm_sc"] + pseudocount) / (df["norm_hc"] + pseudocount))

    sc_sel = (
        df[(df["norm_sc"] >= 1.0) & (df["log2fc_sc_hc"] >= 1.0)]
        .sort_values(["log2fc_sc_hc", "norm_sc"], ascending=[False, False])
        .head(max_peaks)
        .reset_index(drop=True)
    )
    sc_open = (
        df[df["norm_sc"] >= 1.0]
        .sort_values("norm_sc", ascending=False)
        .head(max_peaks)
        .reset_index(drop=True)
    )
    hc_sel = (
        df[(df["norm_hc"] >= 1.0) & (df["log2fc_sc_hc"] <= -1.0)]
        .sort_values(["log2fc_sc_hc", "norm_hc"], ascending=[True, False])
        .head(max_peaks)
        .reset_index(drop=True)
    )
    return {"SC_SEL": sc_sel, "SC_OPEN": sc_open, "HC_SEL": hc_sel}


def extract_centered_sequences(
    df: pd.DataFrame,
    fasta: Fasta,
    chrom_sizes: dict[str, int],
    width: int = CORE_BP,
    max_n_frac: float = MAX_N_FRAC,
) -> pd.DataFrame:
    """Extract centered `width`-bp sequences, filtering out-of-bounds and >max_n_frac N."""
    rows: list[dict[str, Any]] = []
    max_n = int(width * max_n_frac)
    for rec in df.itertuples(index=False):
        chrom = str(rec.chrom)
        if chrom not in chrom_sizes or chrom not in fasta:
            continue
        c_start, c_end = center_window(int(rec.start), int(rec.end), width)
        if c_start < 0 or c_end > chrom_sizes[chrom]:
            continue
        seq = str(fasta[chrom][c_start:c_end]).upper()
        if len(seq) != width or seq.count("N") > max_n:
            continue
        row = rec._asdict()
        row["core_start"] = c_start
        row["core_end"] = c_end
        row["seq"] = seq
        row["gc"] = gc_content(seq)
        rows.append(row)
    return pd.DataFrame(rows)


def match_by_gc(
    target_gc: np.ndarray,
    pool_df: pd.DataFrame,
    caliper: float = GC_CALIPER,
    rng: np.random.Generator | None = None,
) -> pd.DataFrame:
    """1:1 greedy nearest-GC matching without replacement within ±caliper."""
    if rng is None:
        rng = np.random.default_rng(SEED)
    pool_gc = pool_df["gc"].to_numpy(dtype=float)
    order = np.argsort(pool_gc)
    sorted_gc = pool_gc[order]
    used = np.zeros(len(pool_df), dtype=bool)
    picked: list[int] = []

    target_order = rng.permutation(len(target_gc))
    for ti in target_order:
        g = float(target_gc[ti])
        lo = int(np.searchsorted(sorted_gc, g - caliper, side="left"))
        hi = int(np.searchsorted(sorted_gc, g + caliper, side="right"))
        best_pos = -1
        best_diff = caliper + 1.0
        for pos in range(lo, hi):
            if used[pos]:
                continue
            diff = abs(sorted_gc[pos] - g)
            if diff < best_diff:
                best_diff = diff
                best_pos = pos
        if best_pos >= 0:
            used[best_pos] = True
            picked.append(int(order[best_pos]))
    return pool_df.iloc[picked].reset_index(drop=True)


def sample_gc_matched_background(
    fg_df: pd.DataFrame,
    exclude_peaks_df: pd.DataFrame,
    fasta: Fasta,
    chrom_sizes: dict[str, int],
    allowed_chroms: frozenset[str],
    width: int = CORE_BP,
    caliper: float = GC_CALIPER,
    seed: int = SEED,
) -> pd.DataFrame:
    """Sample 1:1 GC-matched peak-excluded random genomic windows."""
    rng = np.random.default_rng(seed)
    chroms = sorted(c for c in allowed_chroms if c in chrom_sizes and chrom_sizes[c] > width)
    weights = np.array([chrom_sizes[c] - width for c in chroms], dtype=float)
    weights /= weights.sum()

    # Build sorted exclusion arrays per chromosome
    excl: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    for chrom, grp in exclude_peaks_df.groupby("chrom"):
        starts = grp["start"].to_numpy(dtype=np.int64)
        ends = grp["end"].to_numpy(dtype=np.int64)
        idx = np.argsort(starts)
        excl[str(chrom)] = (starts[idx], ends[idx])

    n_target = len(fg_df)
    pool_size = max(n_target * 12, 2_000)
    max_n = int(width * MAX_N_FRAC)

    cand_rows: list[dict[str, Any]] = []
    attempts = 0
    max_attempts = pool_size * 4
    while len(cand_rows) < pool_size and attempts < max_attempts:
        batch = min(pool_size - len(cand_rows), 2_000) * 2
        chosen_chroms = rng.choice(chroms, size=batch, p=weights)
        for chrom in chosen_chroms:
            attempts += 1
            if len(cand_rows) >= pool_size:
                break
            c_len = chrom_sizes[chrom]
            s = int(rng.integers(0, c_len - width))
            e = s + width
            if chrom in excl:
                ex_s, ex_e = excl[chrom]
                pos = int(np.searchsorted(ex_s, e, side="left"))
                if pos > 0 and ex_e[pos - 1] > s:
                    continue
                if pos < len(ex_s) and ex_s[pos] < e:
                    continue
            seq = str(fasta[chrom][s:e]).upper()
            if len(seq) != width or seq.count("N") > max_n:
                continue
            cand_rows.append(
                {"chrom": chrom, "start": s, "end": e, "seq": seq, "gc": gc_content(seq)}
            )

    pool_df = pd.DataFrame(cand_rows)
    if pool_df.empty:
        raise RuntimeError("Failed to sample any valid peak-excluded background windows")
    return match_by_gc(fg_df["gc"].to_numpy(dtype=float), pool_df, caliper=caliper, rng=rng)


def scan_pwm_presence(
    seqs: list[str],
    pwms: dict[str, np.ndarray],
    frac: float,
    device: str = "cpu",
    batch_size: int = 1024,
) -> dict[str, np.ndarray]:
    """Return boolean presence (n_seq,) per PWM at threshold `frac * max_score`."""
    n = len(seqs)
    out: dict[str, np.ndarray] = {}
    for name, lo in pwms.items():
        thr = frac * float(lo.max(axis=0).sum())
        pres = np.zeros(n, dtype=bool)
        for i in range(0, n, batch_size):
            hits_batch = motifscan.scan(seqs[i : i + batch_size], lo, thr, device=device)
            for j, h in enumerate(hits_batch):
                if h:
                    pres[i + j] = True
        out[name] = pres
    return out


def fisher_enrichment_table(
    fg_pres: dict[str, np.ndarray],
    bg_pres: dict[str, np.ndarray],
    exclude_from_fdr: frozenset[str] = SUPERSEDED_PWMS,
) -> dict[str, dict[str, float | int]]:
    """Compute two-sided Fisher exact test, raw OR, smoothed log2(OR), and BH-FDR."""
    keys = sorted(fg_pres.keys())
    raw_results: dict[str, dict[str, float | int]] = {}
    fdr_keys: list[str] = []
    fdr_pvals: list[float] = []

    for k in keys:
        fg = fg_pres[k]
        bg = bg_pres[k]
        a = int(fg.sum())
        b = int(len(fg) - a)
        c = int(bg.sum())
        d = int(len(bg) - c)
        odds_ratio, pval = fisher_exact([[a, b], [c, d]], alternative="two-sided")
        # Haldane-Anscombe +0.5 smoothed log2(OR) for finite rank correlation
        or_smooth = ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5))
        raw_results[k] = {
            "fg_hits": a,
            "fg_n": int(len(fg)),
            "fg_frac": float(a / len(fg)) if len(fg) else 0.0,
            "bg_hits": c,
            "bg_n": int(len(bg)),
            "bg_frac": float(c / len(bg)) if len(bg) else 0.0,
            "or_raw": float(odds_ratio) if np.isfinite(odds_ratio) else float("inf"),
            "log2_or_smooth": float(np.log2(or_smooth)),
            "p_value": float(pval),
            "fdr": float("nan"),
        }
        if k not in exclude_from_fdr:
            fdr_keys.append(k)
            fdr_pvals.append(float(pval))

    if fdr_pvals:
        fdrs = false_discovery_control(np.asarray(fdr_pvals, dtype=float), method="bh")
        for k, q in zip(fdr_keys, fdrs, strict=True):
            raw_results[k]["fdr"] = float(q)

    return raw_results


def kmer_enrichment(
    fg_seqs: list[str],
    bg_seqs: list[str],
    labels: list[str] | None = None,
) -> dict[str, dict[str, float | int]]:
    """Compute canonical 6-mer presence enrichment (two-sided Fisher + BH-FDR)."""
    if labels is None:
        labels = canonical_6mer_labels()
    fg_c = (otokmers.counts(fg_seqs, k=6) > 0).sum(axis=0).astype(int)
    bg_c = (otokmers.counts(bg_seqs, k=6) > 0).sum(axis=0).astype(int)
    n_fg = len(fg_seqs)
    n_bg = len(bg_seqs)

    pvals = np.empty(len(labels), dtype=float)
    out: dict[str, dict[str, float | int]] = {}
    for i, lab in enumerate(labels):
        a = int(fg_c[i])
        b = n_fg - a
        c = int(bg_c[i])
        d = n_bg - c
        odds_ratio, pval = fisher_exact([[a, b], [c, d]], alternative="two-sided")
        or_smooth = ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5))
        pvals[i] = float(pval)
        out[lab] = {
            "fg_hits": a,
            "fg_n": n_fg,
            "fg_frac": float(a / n_fg) if n_fg else 0.0,
            "bg_hits": c,
            "bg_n": n_bg,
            "bg_frac": float(c / n_bg) if n_bg else 0.0,
            "or_raw": float(odds_ratio) if np.isfinite(odds_ratio) else float("inf"),
            "log2_or_smooth": float(np.log2(or_smooth)),
            "p_value": float(pval),
            "fdr": float("nan"),
        }

    fdrs = false_discovery_control(pvals, method="bh")
    for lab, q in zip(labels, fdrs, strict=True):
        out[lab]["fdr"] = float(q)
    return out


def permutation_spearman(
    x: np.ndarray,
    y: np.ndarray,
    n_perm: int = N_PERMUTATIONS,
    seed: int = SEED,
) -> tuple[float, float, float]:
    """Return (rho, analytic_two_sided_p, permutation_two_sided_p)."""
    res = spearmanr(x, y)
    rho = float(res.statistic)
    pval = float(res.pvalue)
    rng = np.random.default_rng(seed)
    ge = 0
    for _ in range(n_perm):
        yp = rng.permutation(y)
        r_p = float(spearmanr(x, yp).statistic)
        if abs(r_p) >= abs(rho):
            ge += 1
    perm_p = float((ge + 1) / (n_perm + 1))
    return rho, pval, perm_p


def evaluate_criteria(
    zf_sc_sel_n: int,
    zf_hc_sel_n: int,
    gc_diffs: dict[str, float],
    zf_sc_vs_gc_80: dict[str, dict[str, Any]],
    zf_sc_vs_shuf_80: dict[str, dict[str, Any]],
    zf_sc_vs_hc_80: dict[str, dict[str, Any]],
    zf_sc_vs_gc_70: dict[str, dict[str, Any]],
    zf_hc_vs_gc_70: dict[str, dict[str, Any]],
    mm_k2_vs_gc_70: dict[str, dict[str, Any]],
    mm_mp_vs_gc_70: dict[str, dict[str, Any]],
    mm_mp_vs_gc_80: dict[str, dict[str, Any]],
    zf_sc_kmer_gc: dict[str, dict[str, Any]],
    zf_sc_kmer_shuf: dict[str, dict[str, Any]],
    mm_mp_kmer_gc: dict[str, dict[str, Any]],
    n_perm: int = N_PERMUTATIONS,
) -> dict[str, Any]:
    """Evaluate pre-registered criteria RG0, RG1, RG2, RG3 (docs/regen_grammar_prereg.md)."""
    non_redundant = sorted(k for k in zf_sc_vs_gc_80 if k not in SUPERSEDED_PWMS)

    # --- RG0_DATA_QC ---
    max_gc_diff = max((abs(v) for v in gc_diffs.values()), default=0.0)
    hc_markers = {}
    hc_marker_pass = False
    for m in ("ATOH1_MA1467.3", "POU4F3_MA0791.2"):
        if m in zf_sc_vs_hc_80:
            row = zf_sc_vs_hc_80[m]
            # zf_sc_vs_hc_80 has SC as fg and HC as bg, so HC-vs-SC OR is 1 / OR_sc_vs_hc
            or_hc_vs_sc = (
                1.0 / row["or_raw"]
                if row["or_raw"] not in (0.0, float("inf"))
                else (float("inf") if row["or_raw"] == 0.0 else 0.0)
            )
            fdr_val = float(row["fdr"])
            hc_markers[m] = {"or_hc_vs_sc": float(or_hc_vs_sc), "fdr": fdr_val}
            if or_hc_vs_sc > 1.20 and fdr_val < 0.05:
                hc_marker_pass = True

    rg0_pass = (
        zf_sc_sel_n >= 200
        and zf_hc_sel_n >= 200
        and max_gc_diff <= 0.005
        and hc_marker_pass
    )

    # --- RG1_SC_ENRICHMENT ---
    rg1_passing_motifs: list[str] = []
    for k in non_redundant:
        r_gc = zf_sc_vs_gc_80[k]
        r_sh = zf_sc_vs_shuf_80[k]
        r_hc = zf_sc_vs_hc_80[k]
        if (
            r_gc["or_raw"] >= 1.30
            and r_gc["fdr"] < 0.05
            and r_sh["or_raw"] >= 1.30
            and r_sh["fdr"] < 0.05
            and r_hc["or_raw"] > 1.0
        ):
            rg1_passing_motifs.append(k)
    rg1_pass = len(rg1_passing_motifs) >= 3

    # --- RG2_CROSS_SPECIES_CONCORDANCE ---
    v_zf_sc = np.array([zf_sc_vs_gc_70[k]["log2_or_smooth"] for k in non_redundant], dtype=float)
    v_zf_hc = np.array([zf_hc_vs_gc_70[k]["log2_or_smooth"] for k in non_redundant], dtype=float)
    v_mm_k2 = np.array([mm_k2_vs_gc_70[k]["log2_or_smooth"] for k in non_redundant], dtype=float)
    v_mm_mp = np.array([mm_mp_vs_gc_70[k]["log2_or_smooth"] for k in non_redundant], dtype=float)

    rho_sc_k2, p_sc_k2, perm_sc_k2 = permutation_spearman(v_zf_sc, v_mm_k2, n_perm=n_perm)
    rho_sc_mp, p_sc_mp, perm_sc_mp = permutation_spearman(v_zf_sc, v_mm_mp, n_perm=n_perm)
    rho_hc_k2, p_hc_k2, _ = permutation_spearman(v_zf_hc, v_mm_k2, n_perm=min(n_perm, 200))
    rho_hc_mp, p_hc_mp, _ = permutation_spearman(v_zf_hc, v_mm_mp, n_perm=min(n_perm, 200))

    if rho_sc_k2 >= rho_sc_mp:
        best_mouse = "MM_KLASS2"
        best_rho, best_p, best_perm_p = rho_sc_k2, p_sc_k2, perm_sc_k2
        best_delta_hc = rho_sc_k2 - rho_hc_k2
    else:
        best_mouse = "MM_MPERSIST"
        best_rho, best_p, best_perm_p = rho_sc_mp, p_sc_mp, perm_sc_mp
        best_delta_hc = rho_sc_mp - rho_hc_mp

    rg2_pass = bool(
        best_rho >= 0.40 and best_p < 0.05 and best_perm_p < 0.05 and best_delta_hc > 0.10
    )

    # --- RG3_MATURE_GAP_MOTIFS ---
    rg3_details: dict[str, list[dict[str, Any]]] = {}
    rg3_hits: list[dict[str, Any]] = []
    for mod_name, spec in RG3_MODULES.items():
        entries: list[dict[str, Any]] = []
        for pwm in spec["pwms"]:
            if pwm not in zf_sc_vs_gc_80 or pwm not in mm_mp_vs_gc_80:
                continue
            r_zf_gc = zf_sc_vs_gc_80[pwm]
            r_zf_sh = zf_sc_vs_shuf_80[pwm]
            r_mm_gc = mm_mp_vs_gc_80[pwm]
            delta_l2 = float(r_zf_gc["log2_or_smooth"] - r_mm_gc["log2_or_smooth"])
            enriched_zf = bool(
                r_zf_gc["or_raw"] >= 1.30
                and r_zf_gc["fdr"] < 0.05
                and r_zf_sh["or_raw"] >= 1.30
                and r_zf_sh["fdr"] < 0.05
            )
            passes_member = enriched_zf and abs(delta_l2) >= 0.50
            item = {
                "feature": pwm,
                "kind": "pwm_0.80",
                "zf_or_gc": r_zf_gc["or_raw"],
                "zf_fdr_gc": r_zf_gc["fdr"],
                "zf_or_shuf": r_zf_sh["or_raw"],
                "zf_fdr_shuf": r_zf_sh["fdr"],
                "zf_log2_or": r_zf_gc["log2_or_smooth"],
                "mm_mp_or_gc": r_mm_gc["or_raw"],
                "mm_mp_log2_or": r_mm_gc["log2_or_smooth"],
                "delta_log2_or": delta_l2,
                "enriched_zf": enriched_zf,
                "passes": passes_member,
            }
            entries.append(item)
            if passes_member:
                rg3_hits.append({"module": mod_name, **item})

        for kmer in spec["kmers"]:
            if kmer not in zf_sc_kmer_gc or kmer not in mm_mp_kmer_gc:
                continue
            r_zf_gc = zf_sc_kmer_gc[kmer]
            r_zf_sh = zf_sc_kmer_shuf[kmer]
            r_mm_gc = mm_mp_kmer_gc[kmer]
            delta_l2 = float(r_zf_gc["log2_or_smooth"] - r_mm_gc["log2_or_smooth"])
            enriched_zf = bool(
                r_zf_gc["or_raw"] >= 1.30
                and r_zf_gc["fdr"] < 0.05
                and r_zf_sh["or_raw"] >= 1.30
                and r_zf_sh["fdr"] < 0.05
            )
            passes_member = enriched_zf and abs(delta_l2) >= 0.50
            item = {
                "feature": kmer,
                "kind": "kmer_6",
                "zf_or_gc": r_zf_gc["or_raw"],
                "zf_fdr_gc": r_zf_gc["fdr"],
                "zf_or_shuf": r_zf_sh["or_raw"],
                "zf_fdr_shuf": r_zf_sh["fdr"],
                "zf_log2_or": r_zf_gc["log2_or_smooth"],
                "mm_mp_or_gc": r_mm_gc["or_raw"],
                "mm_mp_log2_or": r_mm_gc["log2_or_smooth"],
                "delta_log2_or": delta_l2,
                "enriched_zf": enriched_zf,
                "passes": passes_member,
            }
            entries.append(item)
            if passes_member:
                rg3_hits.append({"module": mod_name, **item})
        rg3_details[mod_name] = entries

    rg3_pass = len(rg3_hits) >= 1

    return {
        "RG0_DATA_QC": {
            "pass": rg0_pass,
            "zf_12mpf_sc_sel_n": zf_sc_sel_n,
            "zf_12mpf_hc_sel_n": zf_hc_sel_n,
            "max_abs_gc_diff": max_gc_diff,
            "hc_positive_controls": hc_markers,
        },
        "RG1_SC_ENRICHMENT": {
            "pass": rg1_pass,
            "n_passing": len(rg1_passing_motifs),
            "passing_motifs": rg1_passing_motifs,
        },
        "RG2_CROSS_SPECIES_CONCORDANCE": {
            "pass": rg2_pass,
            "best_mouse_cohort": best_mouse,
            "best_rho": best_rho,
            "best_p_value": best_p,
            "best_perm_p_value": best_perm_p,
            "best_delta_over_hc": best_delta_hc,
            "rho_sc_vs_klass2": rho_sc_k2,
            "p_sc_vs_klass2": p_sc_k2,
            "perm_p_sc_vs_klass2": perm_sc_k2,
            "rho_hc_vs_klass2": rho_hc_k2,
            "rho_sc_vs_mpersist": rho_sc_mp,
            "p_sc_vs_mpersist": p_sc_mp,
            "perm_p_sc_vs_mpersist": perm_sc_mp,
            "rho_hc_vs_mpersist": rho_hc_mp,
        },
        "RG3_MATURE_GAP_MOTIFS": {
            "pass": rg3_pass,
            "n_divergent_hits": len(rg3_hits),
            "divergent_hits": rg3_hits,
            "modules": rg3_details,
        },
    }


# ---------------------------------------------------------------------------
# I/O, downloading, BigWig scoring, and mouse reference loading
# ---------------------------------------------------------------------------


def sha256_file(path: Path) -> str:
    """Compute SHA256 hex digest of a file in 1 MB chunks."""
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def download_gse273764(raw_dir: Path) -> dict[str, dict[str, Any]]:
    """Download zebrafish GSE273764 files + danRer11.fa.gz and write SHA256 manifest."""
    raw_dir.mkdir(parents=True, exist_ok=True)
    manifest_path = raw_dir / "sha256_manifest.json"
    existing: dict[str, dict[str, Any]] = {}
    if manifest_path.exists():
        existing = json.loads(manifest_path.read_text(encoding="utf-8"))

    manifest: dict[str, dict[str, Any]] = {}
    for fname, url in GSE273764_FILES.items():
        dest = raw_dir / fname
        if not dest.exists():
            print(f"Downloading {fname} ...", flush=True)
            tmp = dest.with_suffix(dest.suffix + ".part")
            urllib.request.urlretrieve(url, tmp)
            tmp.rename(dest)
        size = dest.stat().st_size
        if fname in existing and existing[fname].get("size_bytes") == size:
            digest = existing[fname]["sha256"]
        else:
            print(f"Hashing {fname} ({size / 1e6:.1f} MB) ...", flush=True)
            digest = sha256_file(dest)
        manifest[fname] = {"url": url, "size_bytes": size, "sha256": digest}

    # Decompress danRer11.fa.gz if needed
    fa_gz = raw_dir / "danRer11.fa.gz"
    fa_path = raw_dir / "danRer11.fa"
    if not fa_path.exists():
        print("Decompressing danRer11.fa.gz -> danRer11.fa ...", flush=True)
        tmp_fa = raw_dir / "danRer11.fa.part"
        with gzip.open(fa_gz, "rb") as src, tmp_fa.open("wb") as dst:
            shutil.copyfileobj(src, dst, length=1 << 20)
        tmp_fa.rename(fa_path)

    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return manifest


def score_peaks_bigwig(peaks_df: pd.DataFrame, bw_path: Path) -> np.ndarray:
    """Compute mean BigWig signal across each peak interval."""
    bw = pyBigWig.open(str(bw_path))
    try:
        bw_chroms = bw.chroms()
        vals = np.zeros(len(peaks_df), dtype=float)
        for i, rec in enumerate(peaks_df.itertuples(index=False)):
            chrom = str(rec.chrom)
            if chrom not in bw_chroms:
                alt = chrom[3:] if chrom.startswith("chr") else f"chr{chrom}"
                if alt in bw_chroms:
                    chrom = alt
                else:
                    continue
            c_len = bw_chroms[chrom]
            s = max(0, int(rec.start))
            e = min(c_len, int(rec.end))
            if e <= s:
                continue
            v = bw.stats(chrom, s, e, type="mean", exact=True)[0]
            if v is not None and np.isfinite(v):
                vals[i] = float(v)
        return vals
    finally:
        bw.close()


def benchmark_device(seqs: list[str], pwms: dict[str, np.ndarray]) -> dict[str, Any]:
    """Benchmark CUDA vs CPU on a representative slice (Rule 14)."""
    sample_seqs = seqs[: min(256, len(seqs))]
    sample_pwms = dict(list(pwms.items())[:5])
    timings: dict[str, float] = {}

    t0 = time.perf_counter()
    scan_pwm_presence(sample_seqs, sample_pwms, frac=0.80, device="cpu")
    timings["cpu_ms"] = (time.perf_counter() - t0) * 1000.0

    chosen = "cpu"
    if torch.cuda.is_available():
        # Warmup
        scan_pwm_presence(sample_seqs[:16], sample_pwms, frac=0.80, device="cuda")
        torch.cuda.synchronize()
        t0 = time.perf_counter()
        scan_pwm_presence(sample_seqs, sample_pwms, frac=0.80, device="cuda")
        torch.cuda.synchronize()
        timings["cuda_ms"] = (time.perf_counter() - t0) * 1000.0
        if timings["cuda_ms"] < timings["cpu_ms"]:
            chosen = "cuda"

    return {"chosen_device": chosen, "n_seqs_bench": len(sample_seqs), **timings}


def load_mouse_cohorts(
    mouse_data_root: Path,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, Fasta, dict[str, int]]:
    """Load mouse mm10 klass2 (n=4,378) and train-only distal M_PERSIST (n=591)."""
    mm10_fa_path = mouse_data_root / "raw" / "genome" / "mm10.fa"
    klass2_bed = mouse_data_root / "processed" / "klass2_lika_toppar.bed"
    peak_matrix_v2 = mouse_data_root / "processed" / "peak_matrix_v2.parquet"
    refseq_gz = mouse_data_root / "raw" / "ucsc_mm10" / "ncbiRefSeqCurated.txt.gz"
    p21_r1_path = mouse_data_root / "raw" / "GSE150010" / C.MEASURED["P21cSC"][0]
    p21_r2_path = mouse_data_root / "raw" / "GSE150010" / C.MEASURED["P21cSC"][1]

    for p in (mm10_fa_path, klass2_bed, peak_matrix_v2, refseq_gz, p21_r1_path, p21_r2_path):
        if not p.exists():
            raise FileNotFoundError(f"Missing required mouse reference file: {p}")

    fa = Fasta(str(mm10_fa_path), sequence_always_upper=True)
    chrom_sizes = {k: len(fa[k]) for k in fa.keys()}

    # 1. Mouse neonatal Class 2
    k2_raw = pd.read_csv(
        klass2_bed, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"]
    )
    k2_df = extract_centered_sequences(k2_raw, fa, chrom_sizes)

    # 2. Mouse mature persistent (M_PERSIST, train split only — zero held-out chromosomes)
    pm = pd.read_parquet(peak_matrix_v2)
    train_df = pm[pm["split"] == "train"].copy().reset_index(drop=True)
    if set(train_df["chrom"]) & FORBIDDEN_MOUSE_CHROMS:
        raise AssertionError("Data leakage: held-out chromosomes found in train split!")

    # Load TSSs for distal (>2 kb) filter matching audit_ap3_och_mogen_grammatik.py
    tss_by_chrom: dict[str, np.ndarray] = {}
    tss_lists: dict[str, list[int]] = {}
    with gzip.open(refseq_gz, "rt", encoding="utf-8") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 6:
                continue
            chrom, strand = parts[2], parts[3]
            tss = int(parts[4]) if strand == "+" else int(parts[5])
            tss_lists.setdefault(chrom, []).append(tss)
    for chrom, vals in tss_lists.items():
        tss_by_chrom[chrom] = np.sort(np.unique(np.asarray(vals, dtype=np.int64)))

    distal_mask = np.zeros(len(train_df), dtype=bool)
    for i, rec in enumerate(train_df.itertuples(index=False)):
        arr = tss_by_chrom.get(str(rec.chrom))
        if arr is None or len(arr) == 0:
            distal_mask[i] = True
            continue
        s, e = int(rec.start), int(rec.end)
        pos = int(np.searchsorted(arr, s))
        best = 10**9
        if pos < len(arr):
            if arr[pos] <= e:
                best = 0
            else:
                best = min(best, int(arr[pos] - e))
        if pos > 0:
            best = min(best, int(s - arr[pos - 1]))
        distal_mask[i] = best > 2_000

    distal_df = train_df[distal_mask].copy().reset_index(drop=True)

    def _load_np_intervals(path: Path) -> dict[str, tuple[np.ndarray, np.ndarray]]:
        d: dict[str, list[tuple[int, int]]] = {}
        with gzip.open(path, "rt", encoding="utf-8") as fh:
            for line in fh:
                parts = line.split("\t")
                if len(parts) < 7:
                    continue
                if float(parts[6]) < 2.0:
                    continue
                d.setdefault(parts[0], []).append((int(parts[1]), int(parts[2])))
        out: dict[str, tuple[np.ndarray, np.ndarray]] = {}
        for ch, ivs in d.items():
            ivs.sort()
            out[ch] = (
                np.array([x[0] for x in ivs], dtype=np.int64),
                np.array([x[1] for x in ivs], dtype=np.int64),
            )
        return out

    def _overlaps(df: pd.DataFrame, ivs: dict[str, tuple[np.ndarray, np.ndarray]]) -> np.ndarray:
        mask = np.zeros(len(df), dtype=bool)
        for i, rec in enumerate(df.itertuples(index=False)):
            tup = ivs.get(str(rec.chrom))
            if tup is None:
                continue
            starts, ends = tup
            s, e = int(rec.start), int(rec.end)
            pos = int(np.searchsorted(starts, e, side="left"))
            if pos > 0 and ends[pos - 1] > s:
                mask[i] = True
        return mask

    rep_p21 = _overlaps(distal_df, _load_np_intervals(p21_r1_path)) & _overlaps(
        distal_df, _load_np_intervals(p21_r2_path)
    )
    l2_p21_cu = np.log2(
        (distal_df["P21cSC"].to_numpy() + 0.1) / (distal_df["P21uSC"].to_numpy() + 0.1)
    )
    mp_mask = (
        rep_p21
        & (distal_df["P21cSC"] > 2.0)
        & (distal_df["P1HC"] == 0.0)
        & (distal_df["P21uSC"] < 0.5)
        & (l2_p21_cu > 1.0)
        & (distal_df["BRAIN_P0_ATAC"] == 0.0)
        & (distal_df["BRAIN_P0_H3K27ac"] == 0.0)
    )
    mp_df = extract_centered_sequences(distal_df[mp_mask], fa, chrom_sizes)
    excl_mouse = pm[["chrom", "start", "end"]].copy()
    return k2_df, mp_df, excl_mouse, fa, chrom_sizes


def get_git_commit() -> str:
    """Return current HEAD commit hash."""
    try:
        return subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True
        ).strip()
    except Exception:
        return "unknown"


def _top_kmers(table: dict[str, dict[str, Any]], n: int = 15) -> list[dict[str, Any]]:
    rows = [{"kmer": k, **v} for k, v in table.items() if v["fdr"] < 0.05]
    rows.sort(key=lambda r: (-r["log2_or_smooth"], r["p_value"]))
    return rows[:n]


def run_analysis(args: argparse.Namespace) -> Path | None:
    """Execute full cross-species regenerative cis-grammar analysis."""
    pwms = load_pwm_library(ROOT / "data" / "motifs", ROOT / "data" / "motifs_mogen")
    non_redundant_n = sum(1 for k in pwms if k not in SUPERSEDED_PWMS)
    print(f"Loaded {len(pwms)} unique JASPAR CORE PWMs ({non_redundant_n} non-redundant).")

    raw_dir = Path(args.raw_dir)
    mouse_root = Path(args.mouse_data_root)

    if args.dry_run:
        print("=== DRY RUN (no downloads, no results written) ===")
        print(f"Target GSE273764 download dir: {raw_dir}")
        for fname, url in GSE273764_FILES.items():
            exists = (raw_dir / fname).exists()
            print(f"  [{'CACHED' if exists else 'TO_DOWNLOAD'}] {fname} <- {url}")
        print(f"Mouse data root: {mouse_root}")
        for rel in (
            "raw/genome/mm10.fa",
            "processed/klass2_lika_toppar.bed",
            "processed/peak_matrix_v2.parquet",
        ):
            p = mouse_root / rel
            print(f"  [{'OK' if p.exists() else 'MISSING'}] {p}")
        return None

    manifest = download_gse273764(raw_dir)

    # Load danRer11 FASTA
    zf_fa = Fasta(str(raw_dir / "danRer11.fa"), sequence_always_upper=True)
    zf_chrom_sizes = {k: len(zf_fa[k]) for k in zf_fa.keys()}

    # --- Zebrafish 12 mpf (primary adult regenerative) ---
    print("Loading 12 mpf zebrafish ATAC peaks and BigWig signals (danRer11) ...", flush=True)
    zf12_peaks = load_h5_peaks(
        raw_dir / "GSM8436609_12mpf_zebrafish_ear_Sox10CreUbiswitch_filtered_feature_bc_matrix.h5",
        DANRER11_CHROMS,
    )
    zf12_sc_sig = score_peaks_bigwig(
        zf12_peaks, raw_dir / "GSM8436609_12mpf_SC_possorted_bam.bigwig"
    )
    zf12_hc_sig = score_peaks_bigwig(
        zf12_peaks, raw_dir / "GSM8436609_12mpf_HC_possorted_bam.bigwig"
    )
    zf12_cohorts_raw = normalize_and_select_cohorts(zf12_peaks, zf12_sc_sig, zf12_hc_sig)
    zf12_sc_sel = extract_centered_sequences(zf12_cohorts_raw["SC_SEL"], zf_fa, zf_chrom_sizes)
    zf12_sc_open = extract_centered_sequences(zf12_cohorts_raw["SC_OPEN"], zf_fa, zf_chrom_sizes)
    zf12_hc_sel = extract_centered_sequences(zf12_cohorts_raw["HC_SEL"], zf_fa, zf_chrom_sizes)
    print(
        f"  12 mpf danRer11 peaks={len(zf12_peaks)} | "
        f"SC_SEL={len(zf12_sc_sel)} | SC_OPEN={len(zf12_sc_open)} | HC_SEL={len(zf12_hc_sel)}",
        flush=True,
    )

    # --- Zebrafish 14 dpf (secondary juvenile regenerative) ---
    print("Loading 14 dpf zebrafish ATAC peaks and BigWig signals (danRer11) ...", flush=True)
    zf14_peaks = load_h5_peaks(
        raw_dir / "GSM8436608_14dpf_zebrafish_ear_Sox10CreUbiswitch_filtered_peak_bc_matrix.h5",
        DANRER11_CHROMS,
    )
    zf14_sc_sig = score_peaks_bigwig(
        zf14_peaks, raw_dir / "GSM8436608_14dpf_SC_possorted_bam.bigwig"
    )
    zf14_hc_sig = score_peaks_bigwig(
        zf14_peaks, raw_dir / "GSM8436608_14dpf_HC_possorted_bam.bigwig"
    )
    zf14_cohorts_raw = normalize_and_select_cohorts(zf14_peaks, zf14_sc_sig, zf14_hc_sig)
    zf14_sc_sel = extract_centered_sequences(zf14_cohorts_raw["SC_SEL"], zf_fa, zf_chrom_sizes)
    zf14_hc_sel = extract_centered_sequences(zf14_cohorts_raw["HC_SEL"], zf_fa, zf_chrom_sizes)
    print(
        f"  14 dpf danRer11 peaks={len(zf14_peaks)} | "
        f"SC_SEL={len(zf14_sc_sel)} | HC_SEL={len(zf14_hc_sel)}",
        flush=True,
    )

    # --- GC-matched backgrounds and dinucleotide shuffles (danRer11) ---
    print("Sampling GC-matched backgrounds and dinucleotide shuffles (danRer11) ...", flush=True)
    zf12_sc_bg = sample_gc_matched_background(
        zf12_sc_sel, zf12_peaks, zf_fa, zf_chrom_sizes, DANRER11_CHROMS, seed=SEED
    )
    zf12_open_bg = sample_gc_matched_background(
        zf12_sc_open, zf12_peaks, zf_fa, zf_chrom_sizes, DANRER11_CHROMS, seed=SEED + 1
    )
    zf12_hc_bg = sample_gc_matched_background(
        zf12_hc_sel, zf12_peaks, zf_fa, zf_chrom_sizes, DANRER11_CHROMS, seed=SEED + 2
    )
    zf14_sc_bg = sample_gc_matched_background(
        zf14_sc_sel, zf14_peaks, zf_fa, zf_chrom_sizes, DANRER11_CHROMS, seed=SEED + 3
    )

    rng_shuf = np.random.default_rng(SEED)
    zf12_sc_shuf_seqs = [dinuc_shuffle(s, rng_shuf) for s in zf12_sc_sel["seq"].tolist()]

    # --- Mouse reference cohorts (mm10) ---
    print("Loading mouse mm10 cohorts (klass2 and distal M_PERSIST) ...", flush=True)
    mm_k2, mm_mp, mm_excl, mm_fa, mm_chrom_sizes = load_mouse_cohorts(mouse_root)
    mm_k2_bg = sample_gc_matched_background(
        mm_k2, mm_excl, mm_fa, mm_chrom_sizes, MM10_CHROMS, seed=SEED + 10
    )
    mm_mp_bg = sample_gc_matched_background(
        mm_mp, mm_excl, mm_fa, mm_chrom_sizes, MM10_CHROMS, seed=SEED + 11
    )
    print(
        f"  mm10 KLASS2={len(mm_k2)} (bg={len(mm_k2_bg)}) | "
        f"M_PERSIST={len(mm_mp)} (bg={len(mm_mp_bg)})",
        flush=True,
    )

    gc_diffs = {
        "ZF_12MPF_SC_SEL": float(zf12_sc_sel["gc"].mean() - zf12_sc_bg["gc"].mean()),
        "ZF_12MPF_SC_OPEN": float(zf12_sc_open["gc"].mean() - zf12_open_bg["gc"].mean()),
        "ZF_12MPF_HC_SEL": float(zf12_hc_sel["gc"].mean() - zf12_hc_bg["gc"].mean()),
        "ZF_14DPF_SC_SEL": float(zf14_sc_sel["gc"].mean() - zf14_sc_bg["gc"].mean()),
        "MM_KLASS2": float(mm_k2["gc"].mean() - mm_k2_bg["gc"].mean()),
        "MM_MPERSIST": float(mm_mp["gc"].mean() - mm_mp_bg["gc"].mean()),
    }

    # --- Device benchmark (Rule 14) ---
    dev_bench = benchmark_device(zf12_sc_sel["seq"].tolist(), pwms)
    device = str(dev_bench["chosen_device"])
    print(f"Device benchmark: {dev_bench}", flush=True)

    # --- Scan PWMs at 0.80 and 0.70 ---
    cohort_seqs = {
        "ZF_12MPF_SC_SEL": zf12_sc_sel["seq"].tolist(),
        "ZF_12MPF_SC_BG": zf12_sc_bg["seq"].tolist(),
        "ZF_12MPF_SC_SHUF": zf12_sc_shuf_seqs,
        "ZF_12MPF_SC_OPEN": zf12_sc_open["seq"].tolist(),
        "ZF_12MPF_OPEN_BG": zf12_open_bg["seq"].tolist(),
        "ZF_12MPF_HC_SEL": zf12_hc_sel["seq"].tolist(),
        "ZF_12MPF_HC_BG": zf12_hc_bg["seq"].tolist(),
        "ZF_14DPF_SC_SEL": zf14_sc_sel["seq"].tolist(),
        "ZF_14DPF_SC_BG": zf14_sc_bg["seq"].tolist(),
        "MM_KLASS2": mm_k2["seq"].tolist(),
        "MM_KLASS2_BG": mm_k2_bg["seq"].tolist(),
        "MM_MPERSIST": mm_mp["seq"].tolist(),
        "MM_MPERSIST_BG": mm_mp_bg["seq"].tolist(),
    }

    pres_by_frac: dict[float, dict[str, dict[str, np.ndarray]]] = {}
    for frac in PWM_FRACS:
        print(f"Scanning {len(pwms)} PWMs at {frac:.2f} x max on {device} ...", flush=True)
        pres_by_frac[frac] = {
            cname: scan_pwm_presence(seqs, pwms, frac=frac, device=device)
            for cname, seqs in cohort_seqs.items()
        }

    # --- PWM enrichment tables ---
    def _enr(frac: float, fg: str, bg: str) -> dict[str, dict[str, Any]]:
        return fisher_enrichment_table(pres_by_frac[frac][fg], pres_by_frac[frac][bg])

    zf12_sc_vs_gc_80 = _enr(0.80, "ZF_12MPF_SC_SEL", "ZF_12MPF_SC_BG")
    zf12_sc_vs_shuf_80 = _enr(0.80, "ZF_12MPF_SC_SEL", "ZF_12MPF_SC_SHUF")
    zf12_sc_vs_hc_80 = _enr(0.80, "ZF_12MPF_SC_SEL", "ZF_12MPF_HC_SEL")
    zf12_open_vs_gc_80 = _enr(0.80, "ZF_12MPF_SC_OPEN", "ZF_12MPF_OPEN_BG")
    zf14_sc_vs_gc_80 = _enr(0.80, "ZF_14DPF_SC_SEL", "ZF_14DPF_SC_BG")
    mm_k2_vs_gc_80 = _enr(0.80, "MM_KLASS2", "MM_KLASS2_BG")
    mm_mp_vs_gc_80 = _enr(0.80, "MM_MPERSIST", "MM_MPERSIST_BG")

    zf12_sc_vs_gc_70 = _enr(0.70, "ZF_12MPF_SC_SEL", "ZF_12MPF_SC_BG")
    zf12_hc_vs_gc_70 = _enr(0.70, "ZF_12MPF_HC_SEL", "ZF_12MPF_HC_BG")
    zf14_sc_vs_gc_70 = _enr(0.70, "ZF_14DPF_SC_SEL", "ZF_14DPF_SC_BG")
    mm_k2_vs_gc_70 = _enr(0.70, "MM_KLASS2", "MM_KLASS2_BG")
    mm_mp_vs_gc_70 = _enr(0.70, "MM_MPERSIST", "MM_MPERSIST_BG")

    # Sensitivity correlation at 0.80 x max and 12mpf vs 14dpf stability
    non_red = sorted(k for k in pwms if k not in SUPERSEDED_PWMS)
    rho_12_vs_14_70, p_12_vs_14_70, _ = permutation_spearman(
        np.array([zf12_sc_vs_gc_70[k]["log2_or_smooth"] for k in non_red]),
        np.array([zf14_sc_vs_gc_70[k]["log2_or_smooth"] for k in non_red]),
        n_perm=200,
    )
    rho_sc_k2_80, p_sc_k2_80, _ = permutation_spearman(
        np.array([zf12_sc_vs_gc_80[k]["log2_or_smooth"] for k in non_red]),
        np.array([mm_k2_vs_gc_80[k]["log2_or_smooth"] for k in non_red]),
        n_perm=200,
    )
    rho_sc_mp_80, p_sc_mp_80, _ = permutation_spearman(
        np.array([zf12_sc_vs_gc_80[k]["log2_or_smooth"] for k in non_red]),
        np.array([mm_mp_vs_gc_80[k]["log2_or_smooth"] for k in non_red]),
        n_perm=200,
    )

    # --- Canonical 6-mer enrichment ---
    print("Computing canonical 6-mer enrichments (2,080 6-mers) ...", flush=True)
    kmer_labels = canonical_6mer_labels()
    zf12_kmer_gc = kmer_enrichment(
        cohort_seqs["ZF_12MPF_SC_SEL"], cohort_seqs["ZF_12MPF_SC_BG"], kmer_labels
    )
    zf12_kmer_shuf = kmer_enrichment(
        cohort_seqs["ZF_12MPF_SC_SEL"], cohort_seqs["ZF_12MPF_SC_SHUF"], kmer_labels
    )
    mm_k2_kmer_gc = kmer_enrichment(
        cohort_seqs["MM_KLASS2"], cohort_seqs["MM_KLASS2_BG"], kmer_labels
    )
    mm_mp_kmer_gc = kmer_enrichment(
        cohort_seqs["MM_MPERSIST"], cohort_seqs["MM_MPERSIST_BG"], kmer_labels
    )

    # --- Evaluate pre-registered criteria ---
    criteria = evaluate_criteria(
        zf_sc_sel_n=len(zf12_sc_sel),
        zf_hc_sel_n=len(zf12_hc_sel),
        gc_diffs=gc_diffs,
        zf_sc_vs_gc_80=zf12_sc_vs_gc_80,
        zf_sc_vs_shuf_80=zf12_sc_vs_shuf_80,
        zf_sc_vs_hc_80=zf12_sc_vs_hc_80,
        zf_sc_vs_gc_70=zf12_sc_vs_gc_70,
        zf_hc_vs_gc_70=zf12_hc_vs_gc_70,
        mm_k2_vs_gc_70=mm_k2_vs_gc_70,
        mm_mp_vs_gc_70=mm_mp_vs_gc_70,
        mm_mp_vs_gc_80=mm_mp_vs_gc_80,
        zf_sc_kmer_gc=zf12_kmer_gc,
        zf_sc_kmer_shuf=zf12_kmer_shuf,
        mm_mp_kmer_gc=mm_mp_kmer_gc,
    )

    tracked_kmers = ["AGGTCA", "GACTCA", "AGTCAC", "AACAAT", "ATTGTT", "CANNAG"]
    tracked_kmer_summary = {}
    for km in tracked_kmers:
        if km in zf12_kmer_gc:
            tracked_kmer_summary[km] = {
                "zf_12mpf_vs_gc": zf12_kmer_gc[km],
                "zf_12mpf_vs_shuf": zf12_kmer_shuf[km],
                "mm_klass2_vs_gc": mm_k2_kmer_gc[km],
                "mm_mpersist_vs_gc": mm_mp_kmer_gc[km],
            }

    now = dt.datetime.now(dt.UTC)
    report: dict[str, Any] = {
        "analysis": "regen_grammar",
        "preregistration": "docs/regen_grammar_prereg.md",
        "timestamp_utc": now.isoformat(),
        "git_commit": get_git_commit(),
        "genome_builds": {"zebrafish": "danRer11", "mouse": "mm10"},
        "contains_alphagenome_output": False,
        "dataset_ids": {"zebrafish": "GSE273764", "mouse": "GSE150010"},
        "n_pwms_total": len(pwms),
        "n_pwms_non_redundant": non_redundant_n,
        "superseded_pwms": sorted(SUPERSEDED_PWMS),
        "device_benchmark": dev_bench,
        "sha256_manifest": manifest,
        "cohorts": {
            "ZF_12MPF_TOTAL_PEAKS": len(zf12_peaks),
            "ZF_12MPF_SC_SEL": {
                "genome_build": "danRer11",
                "n": len(zf12_sc_sel),
                "mean_gc": float(zf12_sc_sel["gc"].mean()),
                "bg_mean_gc": float(zf12_sc_bg["gc"].mean()),
            },
            "ZF_12MPF_SC_OPEN": {
                "genome_build": "danRer11",
                "n": len(zf12_sc_open),
                "mean_gc": float(zf12_sc_open["gc"].mean()),
                "bg_mean_gc": float(zf12_open_bg["gc"].mean()),
            },
            "ZF_12MPF_HC_SEL": {
                "genome_build": "danRer11",
                "n": len(zf12_hc_sel),
                "mean_gc": float(zf12_hc_sel["gc"].mean()),
                "bg_mean_gc": float(zf12_hc_bg["gc"].mean()),
            },
            "ZF_14DPF_TOTAL_PEAKS": len(zf14_peaks),
            "ZF_14DPF_SC_SEL": {
                "genome_build": "danRer11",
                "n": len(zf14_sc_sel),
                "mean_gc": float(zf14_sc_sel["gc"].mean()),
                "bg_mean_gc": float(zf14_sc_bg["gc"].mean()),
            },
            "MM_KLASS2": {
                "genome_build": "mm10",
                "n": len(mm_k2),
                "mean_gc": float(mm_k2["gc"].mean()),
                "bg_mean_gc": float(mm_k2_bg["gc"].mean()),
            },
            "MM_MPERSIST": {
                "genome_build": "mm10",
                "n": len(mm_mp),
                "mean_gc": float(mm_mp["gc"].mean()),
                "bg_mean_gc": float(mm_mp_bg["gc"].mean()),
            },
        },
        "criteria": criteria,
        "sensitivity_correlations": {
            "zf_12mpf_vs_14dpf_70": {"rho": rho_12_vs_14_70, "p_value": p_12_vs_14_70},
            "zf_12mpf_vs_mm_klass2_80": {"rho": rho_sc_k2_80, "p_value": p_sc_k2_80},
            "zf_12mpf_vs_mm_mpersist_80": {"rho": rho_sc_mp_80, "p_value": p_sc_mp_80},
        },
        "pwm_enrichment_080": {
            "ZF_12MPF_SC_vs_GC": zf12_sc_vs_gc_80,
            "ZF_12MPF_SC_vs_SHUF": zf12_sc_vs_shuf_80,
            "ZF_12MPF_SC_vs_HC": zf12_sc_vs_hc_80,
            "ZF_12MPF_OPEN_vs_GC": zf12_open_vs_gc_80,
            "ZF_14DPF_SC_vs_GC": zf14_sc_vs_gc_80,
            "MM_KLASS2_vs_GC": mm_k2_vs_gc_80,
            "MM_MPERSIST_vs_GC": mm_mp_vs_gc_80,
        },
        "pwm_enrichment_070": {
            "ZF_12MPF_SC_vs_GC": zf12_sc_vs_gc_70,
            "ZF_12MPF_HC_vs_GC": zf12_hc_vs_gc_70,
            "ZF_14DPF_SC_vs_GC": zf14_sc_vs_gc_70,
            "MM_KLASS2_vs_GC": mm_k2_vs_gc_70,
            "MM_MPERSIST_vs_GC": mm_mp_vs_gc_70,
        },
        "kmer_6_summary": {
            "tracked": tracked_kmer_summary,
            "top_zf_12mpf_vs_gc": _top_kmers(zf12_kmer_gc, 15),
            "top_mm_klass2_vs_gc": _top_kmers(mm_k2_kmer_gc, 15),
            "top_mm_mpersist_vs_gc": _top_kmers(mm_mp_kmer_gc, 15),
        },
    }

    out_dir = Path(args.results_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    ts = now.strftime("%Y%m%d-%H%M%S")
    out_path = out_dir / f"regen_grammar_{ts}.json"
    out_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote provenance report: {out_path}", flush=True)
    return out_path


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dry-run", action="store_true", help="Check paths without downloading")
    parser.add_argument(
        "--raw-dir",
        type=Path,
        default=ROOT / "data" / "raw" / "GSE273764",
        help="Directory for gitignored GSE273764 downloads and danRer11.fa",
    )
    parser.add_argument(
        "--mouse-data-root",
        type=Path,
        default=ROOT / "data",
        help="Data root containing mouse mm10 raw/ and processed/ files",
    )
    parser.add_argument(
        "--results-dir",
        type=Path,
        default=ROOT / "results",
        help="Output directory for provenance JSON",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    run_analysis(args)


if __name__ == "__main__":
    main()
