"""Mått och normalisering för AP1.

Separerad från körskripten så att varje funktion kan testas mot kända svar. Ett
Go/No-Go-beslut får inte vila på otestad aritmetik.
"""

from __future__ import annotations

import numpy as np
from scipy import stats

from .config import N_BOOTSTRAP, PSEUDOCOUNT


def norm(x: np.ndarray) -> np.ndarray:
    """Skala till medelvärde 1. Allt-noll lämnas orört (ingen division med noll)."""
    x = np.asarray(x, dtype=float)
    m = x.mean()
    return x / m if m > 0 else x


def log_ratio(a: np.ndarray, b: np.ndarray, pseudocount: float = PSEUDOCOUNT) -> np.ndarray:
    """log2-kvot mellan två profiler, var och en normaliserad till medelvärde 1 först.

    Normaliseringen gör kvoten oberoende av djup/skala; pseudoräknaren håller den
    ändlig där en av profilerna är noll.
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
    """95 %-konfidensintervall för Spearman rho genom omsampling av regioner."""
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
    """Slår huvudsignalen en kontrollarm med icke-överlappande intervall?

    Jämförelsen sker på ABSOLUTBELOPP: en kontroll som korrelerar starkt negativt bär
    lika mycket information som en som korrelerar positivt, och får inte räknas som
    svag bara för att tecknet är omvänt.
    """
    control_strength = (abs(control_rho) if control_ci is None
                        else max(abs(control_ci[0]), abs(control_ci[1])))
    return main_ci[0] > control_strength
