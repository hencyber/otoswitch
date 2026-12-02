"""Taket for Spearman mot en kvantiserad variabel.

En variabel med manga bindningar kan inte korrelera perfekt med en kontinuerlig
variabel, hur ratt den senare an ar. Taket maste raknas ut INNAN en troskel pa
overensstammelse lases, annars kan kriteriet falla av ren struktur
(projektregel 13; docs/radata_prereg.md avsnitt 4).
"""

from __future__ import annotations

import numpy as np
from scipy import stats


def tak(v: np.ndarray) -> float:
    """Hogsta mojliga Spearman mellan v och nagon kontinuerlig variabel.

    Taket uppnas av en variabel som ar strikt forenlig med v:s ordning och delar
    upp varje bindningsgrupp internt. Vilken uppdelning inom gruppen som valjs
    pverkar inte korrelationen mot v:s medelrangar, sa en godtycklig duger.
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
    """Nivaer, storsta bindningens andel och nollandel - for rapporten."""
    v = np.asarray(v, dtype=float)
    _, c = np.unique(v, return_counts=True)
    return {"n": int(len(v)), "nivaer": int(len(c)),
            "storsta_bindning": float(c.max() / len(v)),
            "nollandel": float((v == 0).mean()),
            "tak": tak(v)}
