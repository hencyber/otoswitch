"""Maturation axis: H3K4me1 across P1SC -> P6SC -> P21cSC/P21uSC, genome-normalized.

Pre-registration: docs/mognadsaxel_prereg.md.

Why a separate module instead of `measured.py`: `population_signal` normalizes each
replicate to mean 1 **within the window**. For the cell-type axis this is right — P1SC
and P1HC share the locus's activity level, so the window mean is purely a depth
difference. For the maturation axis this is destructive: the entire Atoh1 locus is
silenced 6.8x from P1SC to P21cSC, and per-window normalization divides out the exact
signal being measured. It flips the sign at Eh5 (see decisions.md).

`population_signal` is left untouched because already-reported cell-type results rest on it.

Caveat: scaling by the mean `signalValue` across all peaks in the file corrects for the
peak caller's signal scale, not for library depth. That is less wrong for this question,
not right in an absolute sense.
"""

from __future__ import annotations

import gzip
from functools import lru_cache
from pathlib import Path

import numpy as np

HISTONE_DIR = "GSE150010_histones"
BIN = 100
PSEUDOCOUNT = 0.01

# Stage -> list of replicate filenames. Filenames are GEO's own supplementary names, so
# the stage labels are the original authors'.
STAGES: dict[str, list[str]] = {
    "P1SC": ["GSM4519368_P1SC_H3K4me1_1.narrowPeak.gz",
             "GSM4519369_P1SC_H3K4me1_2.narrowPeak.gz"],
    "P1HC": ["GSM4519351_P1HC_H3K4me1_1.narrowPeak.gz",
             "GSM4519352_P1HC_H3K4me1_2.narrowPeak.gz"],
    "P6SC": ["GSM4519380_P6SC_H3K4me1_1.narrowPeak.gz",
             "GSM4519381_P6SC_H3K4me1_2.narrowPeak.gz"],
    "P21cSC": ["GSM4519386_P21cSC_H3K4me1_1.narrowPeak.gz",
               "GSM4519387_P21cSC_H3K4me1_2.narrowPeak.gz"],
    "P21uSC": ["GSM4519390_P21uSC_H3K4me1_1.narrowPeak.gz",
               "GSM4519391_P21uSC_H3K4me1_2.narrowPeak.gz"],
}


@lru_cache(maxsize=16)
def _load(raw: Path, filename: str) -> tuple[dict[str, np.ndarray], float]:
    """Peaks per chromosome plus the file's genome-wide signal scale.

    Returns ({chrom: (start, end, signalValue) as an Nx3 array}, genome_scale), where
    genome_scale is the mean signalValue across ALL peaks in the file — thus independent
    of whichever window is queried later.
    """
    rows: dict[str, list[tuple[int, int, float]]] = {}
    total, count = 0.0, 0
    with gzip.open(raw / HISTONE_DIR / filename, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            sig = float(f[6])
            total += sig
            count += 1
            rows.setdefault(f[0], []).append((int(f[1]), int(f[2]), sig))
    arrays = {c: np.asarray(v, dtype=float) for c, v in rows.items()}
    return arrays, total / max(count, 1)


def _profile(peaks: np.ndarray, start: int, end: int, bin_size: int) -> np.ndarray:
    """Max signalValue per bin in [start, end). Bins without a peak get 0.

    The bin count is rounded UP so the entire region is covered. With floor division,
    all bases past the last full bin were silently dropped: on average 10.9% of each
    class 2-like peak and up to 49.7% (a 199 bp peak was measured as 100 bp). Regions
    narrower than bin_size also yielded an empty profile, and `.mean()` on it gave NaN
    instead of a value or a clear error.

    The last bin may extend past `end`, but the `hit` filter below admits only peaks
    overlapping [start, end), so nothing outside the region is counted.
    """
    span = max(0, end - start)
    n = max(1, -(-span // bin_size))          # ceiling, never empty
    out = np.zeros(n, dtype=float)
    if peaks.size == 0:
        return out
    s, e, sig = peaks[:, 0], peaks[:, 1], peaks[:, 2]
    hit = (e > start) & (s < end)
    for a, b, v in zip(s[hit], e[hit], sig[hit], strict=True):
        lo = max(0, int((a - start) // bin_size))
        hi = min(n, int(-(-(b - start) // bin_size)))
        if hi > lo:
            np.maximum(out[lo:hi], v, out=out[lo:hi])
    return out


def stage_profile(raw: Path, stage: str, chrom: str, start: int, end: int,
                  bin_size: int = BIN, files: list[str] | None = None) -> np.ndarray:
    """Replicate mean, each replicate scaled by ITS OWN genome-wide signal scale.

    `files` lets the caller substitute the file list — used by the permutation arm to
    shuffle stage labels without touching anything else.
    """
    reps = []
    for filename in (files if files is not None else STAGES[stage]):
        arrays, gscale = _load(raw, filename)
        prof = _profile(arrays.get(chrom, np.empty((0, 3))), start, end, bin_size)
        reps.append(prof / gscale)
    return np.mean(reps, axis=0)


def region_score(raw: Path, stage: str, chrom: str, start: int, end: int,
                 files: list[str] | None = None) -> float:
    """Genome-normalized mean signal over the region."""
    return float(stage_profile(raw, stage, chrom, start, end, files=files).mean())


def log_change(early: float, late: float, pseudocount: float = PSEUDOCOUNT) -> float:
    """log2(early / late). Positive = closing with maturation."""
    return float(np.log2((early + pseudocount) / (late + pseudocount)))


def _merge(intervals: np.ndarray) -> list[tuple[int, int]]:
    """Merge overlapping intervals. Expects a sorted (start, end) array."""
    out: list[list[int]] = []
    for s, e in intervals:
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], int(e))
        else:
            out.append([int(s), int(e)])
    return [(a, b) for a, b in out]


def consensus_reproducible(
    reps: list[dict[str, np.ndarray]],
) -> list[tuple[str, int, int]]:
    """Consensus intervals overlapping a peak in ALL replicates.

    Symmetric by construction, and thus independent of which file is listed first.

    The previous implementation iterated over the first replicate's peaks and required
    overlap with the second. That made the set depend on file order: GSM4519366 first
    gave 81,980 reproducible peaks, GSM4519367 first gave 92,441 — a 13% difference.
    A peak called in replicate 2 but not replicate 1 could never enter, even though
    the pre-registration states the condition symmetrically ("called in both P1SC
    replicates").
    """
    chroms = sorted({c for r in reps for c in r})
    out: list[tuple[str, int, int]] = []
    for c in chroms:
        present = [r[c] for r in reps if c in r and len(r[c])]
        if len(present) != len(reps):
            continue                       # called in all replicates required
        union = np.concatenate([a[:, :2] for a in present])
        union = union[np.argsort(union[:, 0])]
        for a, b in _merge(union):
            if all(((arr[:, 1] > a) & (arr[:, 0] < b)).any() for arr in present):
                out.append((c, a, b))
    return out
