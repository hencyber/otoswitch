"""Ceiling for Spearman correlation against a quantized variable.

A variable with many ties cannot correlate perfectly with a continuous variable, no
matter how accurate the latter is. The ceiling must be computed BEFORE locking an
agreement threshold, otherwise the criterion can fail purely due to structure
(project rule 13; docs/radata_prereg.md section 4).
"""

from __future__ import annotations

import numpy as np
from scipy import stats


def tak(v: np.ndarray) -> float:
    """Highest possible Spearman correlation between v and any continuous variable.

    The ceiling is attained by a variable strictly consistent with the ordering of v
    that breaks every tie group internally. Which ordering is chosen within a tie group
    does not affect the correlation with the average ranks of v, so any choice suffices.
    """
    v = np.asarray(v, dtype=float)
    if len(v) < 2:
        raise ValueError("behover minst tva varden")
    ordning = np.argsort(v, kind="stable")
    ideal = np.empty(len(v), dtype=float)
    ideal[ordning] = np.arange(len(v), dtype=float)
    r = stats.spearmanr(stats.rankdata(v), ideal).statistic
    return float(r)


def bindningsprofil(v: np.ndarray) -> dict:
    """Distinct levels, largest tie fraction, and zero fraction — for reporting."""
    v = np.asarray(v, dtype=float)
    _, c = np.unique(v, return_counts=True)
    return {"n": int(len(v)), "nivaer": int(len(c)),
            "storsta_bindning": float(c.max() / len(v)),
            "nollandel": float((v == 0).mean()),
            "tak": tak(v)}
