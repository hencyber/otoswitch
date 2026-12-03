"""Aggregation of peak counts into fixed, disjoint consensus windows.

Why this exists: CellRanger ARC calls peaks per sample, so four samples from the same
series share zero intervals (measured 2026-12-02, `docs/notch_subpop_prereg.md` T5).
Counts therefore cannot be summed by peak identity. Instead, they are aggregated into
the project's existing 1,000 bp windows.

Two assignment modes are supported, and both are reported:

``"max"``   each peak is assigned to the window it overlaps the most (ties -> lowest index).
            Total counts are preserved: no count is placed in two windows.
``"alla"``  each peak is assigned to every window it overlaps. The total exceeds the
            input; this mode serves as a sensitivity check ensuring the assignment rule
            does not drive the outcome.

Windows are assumed to be disjoint, equal-width, and sorted per chromosome — verified for
`data/processed/peak_matrix.parquet` (all widths 1000, no overlaps).
"""

from __future__ import annotations

import numpy as np

LAGEN = ("max", "alla")


def parbildning(
    topp_start: np.ndarray,
    topp_slut: np.ndarray,
    fonster_start: np.ndarray,
    bredd: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """All overlapping (peak, window) pairs and their overlap length in base pairs.

    Fully vectorized: no Python loops over peaks (project rule 14.1).
    Windows must be sorted by start, disjoint, and equal-width.
    """
    topp_start = np.asarray(topp_start, dtype=np.int64)
    topp_slut = np.asarray(topp_slut, dtype=np.int64)
    fonster_start = np.asarray(fonster_start, dtype=np.int64)

    # A window [w, w+bredd) overlaps [s, e) if and only if s - bredd < w < e.
    lo = np.searchsorted(fonster_start, topp_start - bredd, side="right")
    hi = np.searchsorted(fonster_start, topp_slut, side="left")
    antal = np.maximum(hi - lo, 0)

    if antal.sum() == 0:
        tom = np.empty(0, dtype=np.int64)
        return tom, tom, tom

    tp = np.repeat(np.arange(len(topp_start), dtype=np.int64), antal)
    # Offset 0, 1, 2, ... within each peak's candidate interval, without a loop.
    grans = np.concatenate(([0], np.cumsum(antal)))
    offset = np.arange(antal.sum(), dtype=np.int64) - np.repeat(grans[:-1], antal)
    fo = np.repeat(lo, antal) + offset

    ol = (np.minimum(topp_slut[tp], fonster_start[fo] + bredd)
          - np.maximum(topp_start[tp], fonster_start[fo]))
    return tp, fo, ol


def aggregera(
    rakningar: np.ndarray,
    topp_start: np.ndarray,
    topp_slut: np.ndarray,
    fonster_start: np.ndarray,
    bredd: int,
    lage: str = "max",
) -> np.ndarray:
    """Sum peak counts into windows. Returns a vector with one value per window."""
    if lage not in LAGEN:
        raise ValueError(f"okant lage {lage!r}, valj bland {LAGEN}")
    rakningar = np.asarray(rakningar, dtype=np.float64)
    if len(rakningar) != len(topp_start):
        raise ValueError("rakningar och toppar har olika langd")

    tp, fo, ol = parbildning(topp_start, topp_slut, fonster_start, bredd)
    ut = np.zeros(len(fonster_start), dtype=np.float64)
    if len(tp) == 0:
        return ut

    if lage == "max":
        # Keep one pair per peak: largest overlap, breaking ties by lowest window index.
        ordning = np.lexsort((fo, -ol, tp))
        tp, fo = tp[ordning], fo[ordning]
        forst = np.concatenate(([True], tp[1:] != tp[:-1]))
        tp, fo = tp[forst], fo[forst]

    np.add.at(ut, fo, rakningar[tp])
    return ut
