"""Training targets for the retraining arms. Pre-registration: docs/omtraning_prereg.md.

Two arms that must differ in EXACTLY one thing: which ground truth the target comes from.
Everything else — scale and tails — must therefore be controlled, otherwise the
comparison measures normalization rather than target (the same confounder that
invalidated the classifier experiment).

Two adjustments, both measured before locking (see pre-registration section 3.2):

  scale factor  k = median(deras > 0) / median(vart > 0) = 0.062725, computed on train.
                The evaluation metric log_ratio normalizes each profile to mean 1, so k
                affects training but not evaluation.
  winsorization p99.9 per population, computed on train. 410 windows per population
                (0.100%) lie 100-9,400x above the median and would otherwise dominate an
                MSE loss. The adjustment is small: the log1p distribution's SD moves
                from 0.471 to 0.468.

Both bounds are computed on TRAIN ONLY. Otherwise validation and test window values leak
into the target transform, which is project rule 5's leakage in its subtle form.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from .bakgrund import korrigera

WINSOR_PERCENTIL = 99.9

# docs/malvarianter_prereg.md section 2. B_vart is the previous round's name for
# B_winsor and is kept so that run's scripts continue to work unchanged.
ARMAR = ("A_deras", "B_vart", "B_winsor", "C_rat", "D_bgkorr")
WINSORISERAS = {"B_vart", "B_winsor"}


def skalfaktor(deras: np.ndarray, vart: np.ndarray) -> float:
    """median(deras > 0) / median(vart > 0). Both vectors must be train windows."""
    d = np.asarray(deras, dtype=float)
    v = np.asarray(vart, dtype=float)
    dp, vp = d[d > 0], v[v > 0]
    if not len(dp) or not len(vp):
        raise ValueError("bada facit maste ha positiva varden")
    return float(np.median(dp) / np.median(vp))


def winsorgrans(v: np.ndarray, percentil: float = WINSOR_PERCENTIL) -> float:
    return float(np.percentile(np.asarray(v, dtype=float), percentil))


def winsorisera(v: np.ndarray, grans: float) -> np.ndarray:
    """Cap at grans. No floor: zeros are meaningful and do not affect the tail."""
    return np.minimum(np.asarray(v, dtype=float), grans)


def bygg_mal(
    m: pd.DataFrame,
    arm: str,
    pops: list[str],
    train_mask: np.ndarray,
) -> tuple[pd.DataFrame, dict]:
    """Returns (DataFrame with pops columns set for the arm, parameters used).

    `m` must be the merged DataFrame with columns `<pop>_d` and `<pop>_v`.
    `train_mask` determines where bounds are computed — never on val or test.
    """
    if arm not in ARMAR:
        raise ValueError(f"okand arm {arm!r}, valj bland {ARMAR}")
    ut = m[["chrom", "start", "end"]].copy()
    param: dict = {"arm": arm, "n_train_for_granser": int(train_mask.sum())}

    if arm == "A_deras":
        for p in pops:
            ut[p] = m[f"{p}_d"].to_numpy(dtype=float)
        param["ingrepp"] = "inga - facitet anvands som det ar"
        return ut, param

    # D_bgkorr operates on locally background-corrected coverage; all other arms on raw.
    if arm == "D_bgkorr":
        raa_per_pop = {p: korrigera(m[f"{p}_v"].to_numpy(dtype=float),
                                    m["chrom"].to_numpy()) for p in pops}
        param["bakgrundskorrigerad"] = True
    else:
        raa_per_pop = {p: m[f"{p}_v"].to_numpy(dtype=float) for p in pops}
        param["bakgrundskorrigerad"] = False

    alla_d = np.concatenate([m[f"{p}_d"].to_numpy(float)[train_mask] for p in pops])
    alla_v = np.concatenate([raa_per_pop[p][train_mask] for p in pops])
    k = skalfaktor(alla_d, alla_v)
    param["skalfaktor_k"] = k

    if arm in WINSORISERAS:
        param["winsor_percentil"] = WINSOR_PERCENTIL
        param["winsorgranser"] = {}
        param["n_winsoriserade"] = {}
        for p in pops:
            raa = raa_per_pop[p]
            g = winsorgrans(raa[train_mask])
            ut[p] = winsorisera(raa, g) * k
            param["winsorgranser"][p] = g
            param["n_winsoriserade"][p] = int((raa > g).sum())
    else:
        param["winsor_percentil"] = None
        for p in pops:
            ut[p] = raa_per_pop[p] * k
    return ut, param
