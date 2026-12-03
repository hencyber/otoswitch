"""Read measured ATAC (narrowPeak) and bin into fixed windows.

Peak calls depend on sequencing depth and caller settings, so we use quantitative
signal strength per bin — never peak presence/absence. See docs/decisions.md.
"""

from __future__ import annotations

import gzip
from functools import lru_cache

import numpy as np
import pandas as pd

from .config import BIN_SIZE, MEASURED, RAW, SERIES

NARROWPEAK_COLS = ["chrom", "start", "end", "name", "score", "strand",
                   "signalValue", "pValue", "qValue", "peak"]


@lru_cache(maxsize=16)
def _load(filename: str) -> pd.DataFrame:
    path = RAW / SERIES / filename
    with gzip.open(path, "rt") as fh:
        return pd.read_csv(fh, sep="\t", header=None, names=NARROWPEAK_COLS)


def peaks_to_bins(df: pd.DataFrame, chrom: str, start: int, end: int,
                  bin_size: int = BIN_SIZE) -> np.ndarray:
    """Max signalValue per bin in [start, end). Bins without a peak get 0.

    Pure function without filesystem access — testable against known answers.
    """
    n_bins = (end - start) // bin_size
    out = np.zeros(n_bins, dtype=float)
    sub = df[(df.chrom == chrom) & (df.end > start) & (df.start < end)]

    for s, e, sig in zip(sub.start.values, sub.end.values, sub.signalValue.values, strict=True):
        lo = max(0, (s - start) // bin_size)
        hi = min(n_bins, int(np.ceil((e - start) / bin_size)))
        if hi > lo:
            np.maximum(out[lo:hi], sig, out=out[lo:hi])
    return out


def binned_signal(filename: str, chrom: str, start: int, end: int) -> np.ndarray:
    return peaks_to_bins(_load(filename), chrom, start, end)


def population_signal(population: str, chrom: str, start: int, end: int) -> np.ndarray:
    """Replicate mean. Each replicate is normalized to mean 1 BEFORE averaging so that
    depth differences between replicates do not re-weight them.

    Normalization is done per window. This is a deliberate choice: global library size
    differs 2.6x across samples (see qc_peaks.csv), and global normalization would let
    distant parts of the genome drive local comparisons.
    """
    reps = []
    for filename in MEASURED[population]:
        sig = binned_signal(filename, chrom, start, end)
        m = sig.mean()
        reps.append(sig / m if m > 0 else sig)
    return np.mean(reps, axis=0)
