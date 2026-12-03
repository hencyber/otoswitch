"""Local background correction of coverage.

Why this module exists: `O1` failed, and the only explanation motivated by that failure
is that MACS2's local lambda correction removes a component that does not transfer
between labs. Raw coverage carries that component; background-corrected coverage does not.

This variant was rejected once before, and it is worth remembering why that does not
count: it gave a WORSE evaluation target (rho = +0.4229 vs raw coverage's +0.4442,
results/radata_malkvalitet_20261203-092623.json). `O1` later showed that evaluation
targets and training targets are separate questions, so that number says nothing about
its value as a training target.

Median rather than mean as background: a single strong peak should not lift its own
background and thereby mask itself.
"""

from __future__ import annotations

import numpy as np

FONSTER_PER_SIDA = 10          # 10 x 1000 bp = +/- 10 kb local background
GOLV_ANDEL = 0.01              # floor for the background, as a fraction of the global median


def glidande_median(x: np.ndarray, k: int = FONSTER_PER_SIDA) -> np.ndarray:
    """Median over 2k+1 windows. Edges are mirrored so length is preserved.

    Fully vectorized via sliding_window_view: no Python loop over positions
    (project rule 14.1).
    """
    x = np.asarray(x, dtype=float)
    n = len(x)
    if n == 0:
        return x.copy()
    if n <= 2 * k + 1:
        return np.full(n, float(np.median(x)))
    kantad = np.concatenate([x[1:k + 1][::-1], x, x[-k - 1:-1][::-1]])
    vy = np.lib.stride_tricks.sliding_window_view(kantad, 2 * k + 1)
    return np.median(vy, axis=1)


def korrigera(
    varden: np.ndarray,
    kromosom: np.ndarray,
    k: int = FONSTER_PER_SIDA,
    golv_andel: float = GOLV_ANDEL,
) -> np.ndarray:
    """varden / local background, computed per chromosome.

    Windows must be sorted by position within each chromosome. The background is floored
    at `golv_andel` x global median so empty regions do not divide by near-zero and
    produce huge ratios from pure noise.
    """
    varden = np.asarray(varden, dtype=float)
    kromosom = np.asarray(kromosom)
    if len(varden) != len(kromosom):
        raise ValueError("varden och kromosom har olika langd")
    if len(varden) == 0:
        return varden.copy()
    golv = max(float(np.median(varden)) * golv_andel, np.finfo(float).tiny)
    ut = np.empty(len(varden))
    for ch in np.unique(kromosom):
        m = kromosom == ch
        bg = glidande_median(varden[m], k)
        ut[m] = varden[m] / np.maximum(bg, golv)
    return ut
