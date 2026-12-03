"""Metrics and normalization for AP1.

Separated from runner scripts so every function can be tested against known answers. A
Go/No-Go decision must not rest on untested arithmetic.
"""

from __future__ import annotations

import numpy as np
from scipy import stats

from .config import N_BOOTSTRAP, PSEUDOCOUNT


def norm(x: np.ndarray) -> np.ndarray:
    """Scale to mean 1. All-zero is left untouched (no division by zero)."""
    x = np.asarray(x, dtype=float)
    m = x.mean()
    return x / m if m > 0 else x


def log_ratio(a: np.ndarray, b: np.ndarray, pseudocount: float = PSEUDOCOUNT) -> np.ndarray:
    """log2 ratio between two profiles, each normalized to mean 1 first.

    Normalization makes the ratio independent of depth/scale; the pseudocount keeps it
    finite where one of the profiles is zero.
    """
    return np.log2((norm(a) + pseudocount) / (norm(b) + pseudocount))


def spearman(x: np.ndarray, y: np.ndarray) -> float:
    return float(stats.spearmanr(x, y).statistic)


def bootstrap_ci(
    x: np.ndarray,
    y: np.ndarray,
    rng: np.random.Generator,
    n_boot: int = N_BOOTSTRAP,
) -> tuple[float, float]:
    """95% confidence interval for Spearman rho by resampling regions."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    n = len(x)
    vals = np.empty(n_boot)
    for i in range(n_boot):
        idx = rng.integers(0, n, n)
        vals[i] = stats.spearmanr(x[idx], y[idx]).statistic
    return float(np.nanpercentile(vals, 2.5)), float(np.nanpercentile(vals, 97.5))


def beats_control(main_ci: tuple[float, float], control_ci: tuple[float, float] | None,
                  control_rho: float) -> bool:
    """Does the main signal beat a control arm with non-overlapping intervals?

    Comparison uses ABSOLUTE VALUE: a control that correlates strongly negatively
    carries just as much information as one that correlates positively, and must not
    be treated as weak merely because the sign is reversed.
    """
    control_strength = (abs(control_rho) if control_ci is None
                        else max(abs(control_ci[0]), abs(control_ci[1])))
    return main_ci[0] > control_strength
