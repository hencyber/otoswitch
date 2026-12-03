"""Traningsmal for omtraningsarmarna. Forregistrering: docs/omtraning_prereg.md.

Tva armar som ska skilja sig i EXAKT en sak: vilket facit malet kommer ur. Allt
annat - skala och svansar - maste darfor kontrolleras, annars mater jamforelsen
normalisering i stallet for mal (samma konfundering som ogiltigforklarade
klassificerarexperimentet).

Tva ingrepp, bada uppmatta fore lasning (se forregistreringen avsnitt 3.2):

  skalfaktor    k = median(deras > 0) / median(vart > 0) = 0,062725, berakmad pa
                train. Utvarderingsmattet log_ratio normaliserar varje profil till
                medelvarde 1, sa k paverkar traningen men inte utvarderingen.
  winsorisering p99.9 per population, berakmad pa train. 410 fonster per population
                (0,100 %) ligger 100-9 400x over medianen och skulle annars bara en
                oproportionerlig del av en MSE-forlust. Ingreppet ar litet:
                log1p-fordelningens sd gar fran 0,471 till 0,468.

Bada granserna raknas pa TRAIN ENBART. Annars lacker val- och testfonstrens varden
in i maltransformen, vilket ar projektregel 5:s lacka i sin subtila form.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

WINSOR_PERCENTIL = 99.9


def skalfaktor(deras: np.ndarray, vart: np.ndarray) -> float:
    """median(deras > 0) / median(vart > 0). Bada vektorerna ska vara train-fonster."""
    d = np.asarray(deras, dtype=float)
    v = np.asarray(vart, dtype=float)
    dp, vp = d[d > 0], v[v > 0]
    if not len(dp) or not len(vp):
        raise ValueError("bada facit maste ha positiva varden")
    return float(np.median(dp) / np.median(vp))


def winsorgrans(v: np.ndarray, percentil: float = WINSOR_PERCENTIL) -> float:
    return float(np.percentile(np.asarray(v, dtype=float), percentil))


def winsorisera(v: np.ndarray, grans: float) -> np.ndarray:
    """Tak vid grans. Inget golv: nollor ar meningsfulla och ror inte svansen."""
    return np.minimum(np.asarray(v, dtype=float), grans)


def bygg_mal(
    m: pd.DataFrame,
    arm: str,
    pops: list[str],
    train_mask: np.ndarray,
) -> tuple[pd.DataFrame, dict]:
    """Returnerar (ram med pops-kolumner satta for armen, parametrar som anvandes).

    `m` ska vara den sammanslagna ramen med kolumnerna `<pop>_d` och `<pop>_v`.
    `train_mask` avgor var granserna raknas - aldrig pa val eller test.
    """
    if arm not in ("A_deras", "B_vart"):
        raise ValueError(f"okand arm {arm!r}")
    ut = m[["chrom", "start", "end"]].copy()
    param: dict = {"arm": arm, "n_train_for_granser": int(train_mask.sum())}

    if arm == "A_deras":
        for p in pops:
            ut[p] = m[f"{p}_d"].to_numpy(dtype=float)
        param["ingrepp"] = "inga - facitet anvands som det ar"
        return ut, param

    alla_d = np.concatenate([m[f"{p}_d"].to_numpy(float)[train_mask] for p in pops])
    alla_v = np.concatenate([m[f"{p}_v"].to_numpy(float)[train_mask] for p in pops])
    k = skalfaktor(alla_d, alla_v)
    param["skalfaktor_k"] = k
    param["winsor_percentil"] = WINSOR_PERCENTIL
    param["winsorgranser"] = {}
    param["n_winsoriserade"] = {}
    for p in pops:
        raa = m[f"{p}_v"].to_numpy(dtype=float)
        g = winsorgrans(raa[train_mask])
        ut[p] = winsorisera(raa, g) * k
        param["winsorgranser"][p] = g
        param["n_winsoriserade"][p] = int((raa > g).sum())
    return ut, param
