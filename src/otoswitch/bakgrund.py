"""Lokal bakgrundskorrigering av tackning.

Varfor modulen finns: `O1` foll, och den enda forklaring som blev MOTIVERAD av fallet
ar att MACS2:s lokala lambda-korrigering tar bort en komponent som inte overfor mellan
labb. Rat tackning bar den komponenten; bakgrundskorrigerad gor det inte.

Varianten forkastades en gang, och det ar vart att minnas varfor det inte raknas:
den gav ett SAMRE utvarderingsmal (rho = +0,4229 mot rat tackningens +0,4442,
results/radata_malkvalitet_20261203-092623.json). `O1` visade sedan att
utvarderings- och traningsmal ar skilda fragor, sa det talet sager ingenting om dess
varde som traningsmal.

Median och inte medel som bakgrund: en enstaka stark topp ska inte lyfta sin egen
bakgrund och darmed dolja sig sjalv.
"""

from __future__ import annotations

import numpy as np

FONSTER_PER_SIDA = 10          # 10 x 1000 bp = +/- 10 kb lokal bakgrund
GOLV_ANDEL = 0.01              # golv for bakgrunden, som andel av global median


def glidande_median(x: np.ndarray, k: int = FONSTER_PER_SIDA) -> np.ndarray:
    """Median over 2k+1 fonster. Kanterna speglas, sa langden bevaras.

    Helt vektoriserad via sliding_window_view: ingen Python-loop over positioner
    (projektregel 14.1).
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
    """varden / lokal bakgrund, berakmad per kromosom.

    Fonstren maste vara sorterade pa position inom varje kromosom. Bakgrunden ges ett
    golv pa `golv_andel` x global median, sa tomma trakter inte ger division med
    nastan noll och darmed ett gigantiskt kvottal ur rent brus.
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
