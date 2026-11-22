"""Läs uppmätt ATAC (narrowPeak) och binna till fasta fönster.

Peak-calls beror på sekvensdjup och caller-inställningar, så vi använder kvantitativ
signalstyrka per bin - aldrig närvaro/frånvaro av toppar. Se docs/decisions.md.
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


def binned_signal(filename: str, chrom: str, start: int, end: int) -> np.ndarray:
    """Max signalValue per bin i [start, end). Bins utan topp får 0."""
    n_bins = (end - start) // BIN_SIZE
    out = np.zeros(n_bins, dtype=float)

    df = _load(filename)
    sub = df[(df.chrom == chrom) & (df.end > start) & (df.start < end)]

    for s, e, sig in zip(sub.start.values, sub.end.values, sub.signalValue.values):
        lo = max(0, (s - start) // BIN_SIZE)
        hi = min(n_bins, int(np.ceil((e - start) / BIN_SIZE)))
        if hi > lo:
            np.maximum(out[lo:hi], sig, out=out[lo:hi])
    return out


def population_signal(population: str, chrom: str, start: int, end: int) -> np.ndarray:
    """Replikatmedelvärde. Varje replikat normaliseras till medelvärde 1 FÖRE
    medelvärdesbildning, så att djupskillnader mellan replikat inte viktar om dem.

    Normaliseringen görs per fönster. Det är ett medvetet val: den globala
    biblioteksstorleken skiljer 2.6x mellan prover (se qc_peaks.csv), och en global
    normalisering hade låtit avlägsna delar av genomet styra lokala jämförelser.
    """
    reps = []
    for filename in MEASURED[population]:
        sig = binned_signal(filename, chrom, start, end)
        m = sig.mean()
        reps.append(sig / m if m > 0 else sig)
    return np.mean(reps, axis=0)
