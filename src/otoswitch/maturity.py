"""Mognadsaxeln: H3K4me1 över P1SC → P6SC → P21cSC/P21uSC, genomnormaliserat.

Förregistrering: docs/mognadsaxel_prereg.md.

Varför en egen modul i stället för `measured.py`: `population_signal` normaliserar varje
replikat till medelvärde 1 **inom fönstret**. För celltypsaxeln är det rätt - P1SC och P1HC
delar lokusets aktivitetsnivå, så fönstermedlet är ren djupskillnad. För mognadsaxeln är det
förödande: hela Atoh1-lokuset tystas 6,8x från P1SC till P21cSC, och per-fönster-normalisering
dividerar bort precis den signal vi mäter. Det vänder tecknet vid Eh5 (se decisions.md).

`population_signal` lämnas orörd, eftersom redan rapporterade celltypsresultat vilar på den.

Förbehåll: skalning mot medelvärdet av `signalValue` över alla toppar i filen korrigerar för
peak-callerns signalskala, inte för biblioteksdjup. Det är mindre fel för den här frågan, inte
rätt i absolut mening.
"""

from __future__ import annotations

import gzip
from functools import lru_cache
from pathlib import Path

import numpy as np

HISTONE_DIR = "GSE150010_histones"
BIN = 100
PSEUDOCOUNT = 0.01

# Stadium -> (markor, filnamnsmonster). Filnamnen ar GEO:s egna suppl-namn, sa
# stadieetiketterna ar forfattarnas.
STAGES: dict[str, list[str]] = {
    "P1SC": ["GSM4519368_P1SC_H3K4me1_1.narrowPeak.gz",
             "GSM4519369_P1SC_H3K4me1_2.narrowPeak.gz"],
    "P1HC": ["GSM4519351_P1HC_H3K4me1_1.narrowPeak.gz",
             "GSM4519352_P1HC_H3K4me1_2.narrowPeak.gz"],
    "P6SC": ["GSM4519380_P6SC_H3K4me1_1.narrowPeak.gz",
             "GSM4519381_P6SC_H3K4me1_2.narrowPeak.gz"],
    "P21cSC": ["GSM4519386_P21cSC_H3K4me1_1.narrowPeak.gz",
               "GSM4519387_P21cSC_H3K4me1_2.narrowPeak.gz"],
    "P21uSC": ["GSM4519390_P21uSC_H3K4me1_1.narrowPeak.gz",
               "GSM4519391_P21uSC_H3K4me1_2.narrowPeak.gz"],
}


@lru_cache(maxsize=16)
def _load(raw: Path, filename: str) -> tuple[dict[str, np.ndarray], float]:
    """Toppar per kromosom plus filens genomtackande signalskala.

    Returnerar ({chrom: (start, end, signalValue) som Nx3-array}, genomskala), dar
    genomskalan ar medelvardet av signalValue over SAMTLIGA toppar i filen - alltsa
    oberoende av vilket fonster som sedan efterfragas.
    """
    rows: dict[str, list[tuple[int, int, float]]] = {}
    total, count = 0.0, 0
    with gzip.open(raw / HISTONE_DIR / filename, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            sig = float(f[6])
            total += sig
            count += 1
            rows.setdefault(f[0], []).append((int(f[1]), int(f[2]), sig))
    arrays = {c: np.asarray(v, dtype=float) for c, v in rows.items()}
    return arrays, total / max(count, 1)


def _profile(peaks: np.ndarray, start: int, end: int, bin_size: int) -> np.ndarray:
    """Max signalValue per bin i [start, end). Bins utan topp far 0.

    Antalet bins avrundas UPPAT, sa att hela regionen tacks. Med nedatavrundning
    tappades alla baser efter sista hela binen tyst: i snitt 10,9 % av varje klass
    2-lik topp och som mest 49,7 % (en 199 bp-topp mattes som 100 bp). Regioner
    smalare an bin_size gav dessutom en tom profil, och `.mean()` pa den gav NaN
    i stallet for ett varde eller ett tydligt fel.

    Sista binen kan stracka sig forbi `end`, men `hit`-filtret nedan slapper bara
    in toppar som overlappar [start, end), sa inget utanfor regionen raknas med.
    """
    span = max(0, end - start)
    n = max(1, -(-span // bin_size))          # tak, aldrig tom
    out = np.zeros(n, dtype=float)
    if peaks.size == 0:
        return out
    s, e, sig = peaks[:, 0], peaks[:, 1], peaks[:, 2]
    hit = (e > start) & (s < end)
    for a, b, v in zip(s[hit], e[hit], sig[hit], strict=True):
        lo = max(0, int((a - start) // bin_size))
        hi = min(n, int(-(-(b - start) // bin_size)))
        if hi > lo:
            np.maximum(out[lo:hi], v, out=out[lo:hi])
    return out


def stage_profile(raw: Path, stage: str, chrom: str, start: int, end: int,
                  bin_size: int = BIN, files: list[str] | None = None) -> np.ndarray:
    """Replikatmedelvarde, varje replikat skalat med SIN EGEN genomtackande signalskala.

    `files` later anroparen byta ut filmangden - anvands av permutationsarmen for att
    blanda stadieetiketterna utan att rora nagot annat.
    """
    reps = []
    for filename in (files if files is not None else STAGES[stage]):
        arrays, gscale = _load(raw, filename)
        prof = _profile(arrays.get(chrom, np.empty((0, 3))), start, end, bin_size)
        reps.append(prof / gscale)
    return np.mean(reps, axis=0)


def region_score(raw: Path, stage: str, chrom: str, start: int, end: int,
                 files: list[str] | None = None) -> float:
    """Genomnormaliserad medelsignal over regionen."""
    return float(stage_profile(raw, stage, chrom, start, end, files=files).mean())


def log_change(early: float, late: float, pseudocount: float = PSEUDOCOUNT) -> float:
    """log2(tidigt / sent). Positivt = nedstangning med mognad."""
    return float(np.log2((early + pseudocount) / (late + pseudocount)))


def _merge(intervals: np.ndarray) -> list[tuple[int, int]]:
    """Sla ihop overlappande intervall. Forvantar sorterad (start, end)-array."""
    out: list[list[int]] = []
    for s, e in intervals:
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], int(e))
        else:
            out.append([int(s), int(e)])
    return [(a, b) for a, b in out]


def consensus_reproducible(
    reps: list[dict[str, np.ndarray]],
) -> list[tuple[str, int, int]]:
    """Konsensusintervall som overlappar en topp i SAMTLIGA replikat.

    Symmetrisk av konstruktion, och darmed oberoende av vilken fil som listas forst.

    Den tidigare implementationen itererade over det forsta replikatets toppar och
    kravde overlapp med det andra. Det gjorde mangden beroende av filordningen:
    GSM4519366 forst gav 81 980 reproducerbara toppar, GSM4519367 forst gav 92 441 -
    13 % skillnad. En topp som anropats i replikat 2 men inte i replikat 1 kunde
    aldrig komma in, trots att forregistreringen formulerar villkoret symmetriskt
    ("anropad i bada P1SC-replikaten").
    """
    chroms = sorted({c for r in reps for c in r})
    out: list[tuple[str, int, int]] = []
    for c in chroms:
        present = [r[c] for r in reps if c in r and len(r[c])]
        if len(present) != len(reps):
            continue                       # kallad i alla replikat kravs
        union = np.concatenate([a[:, :2] for a in present])
        union = union[np.argsort(union[:, 0])]
        for a, b in _merge(union):
            if all(((arr[:, 1] > a) & (arr[:, 0] < b)).any() for arr in present):
                out.append((c, a, b))
    return out
