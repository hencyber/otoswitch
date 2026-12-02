"""Aggregering av toppräkningar till fasta, disjunkta konsensusfönster.

Varför detta finns: CellRanger ARC anropar toppar per prov, så fyra prov ur samma serie
delar noll intervall (uppmätt 2026-12-02, `docs/notch_subpop_prereg.md` T5). Räkningar kan
därför inte summeras på toppidentitet. De aggregeras i stället till projektets befintliga
1 000 bp-fönster.

Två tilldelningslägen finns, och båda rapporteras:

``"max"``   varje topp går till det fönster den överlappar mest (oavgjort -> lägsta index).
            Totalsumman bevaras: ingen räkning hamnar i två fönster.
``"alla"``  varje topp går till alla fönster den överlappar. Totalsumman blir större än
            indata; läget finns som känslighetskontroll av att tilldelningsregeln inte
            styr utfallet.

Fönstren antas disjunkta, lika breda och sorterade per kromosom — det är verifierat för
`data/processed/peak_matrix.parquet` (alla bredder 1000, inga överlapp).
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
    """Alla överlappande (topp, fönster)-par och deras överlappslängd i baspar.

    Helt vektoriserad: inga Python-loopar över toppar (projektregel 14.1).
    Fönstren måste vara sorterade på start, disjunkta och lika breda.
    """
    topp_start = np.asarray(topp_start, dtype=np.int64)
    topp_slut = np.asarray(topp_slut, dtype=np.int64)
    fonster_start = np.asarray(fonster_start, dtype=np.int64)

    # Ett fönster [w, w+bredd) överlappar [s, e) exakt när s - bredd < w < e.
    lo = np.searchsorted(fonster_start, topp_start - bredd, side="right")
    hi = np.searchsorted(fonster_start, topp_slut, side="left")
    antal = np.maximum(hi - lo, 0)

    if antal.sum() == 0:
        tom = np.empty(0, dtype=np.int64)
        return tom, tom, tom

    tp = np.repeat(np.arange(len(topp_start), dtype=np.int64), antal)
    # Offset 0,1,2,... inom varje topps kandidatintervall, utan loop.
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
    """Summera toppräkningar till fönster. Returnerar en vektor med ett tal per fönster."""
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
        # Behall ett par per topp: storst overlapp, vid lika det lagsta fonsterindexet.
        ordning = np.lexsort((fo, -ol, tp))
        tp, fo = tp[ordning], fo[ordning]
        forst = np.concatenate(([True], tp[1:] != tp[:-1]))
        tp, fo = tp[forst], fo[forst]

    np.add.at(ut, fo, rakningar[tp])
    return ut
