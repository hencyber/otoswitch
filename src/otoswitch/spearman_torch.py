"""Spearman-bootstrap pa GPU, med EXAKT bindningshantering.

Varfor modulen finns, och varfor den inte ar en genvag:

Den naiva GPU-porten - rang via argsort - ger FEL svar pa den har datan. Uppmatt
2026-12-03 pa peak_matrix.parquet:s train-fonster (n = 409 680):

    scipy.spearmanr   rho = 0,2441477952
    argsort-rang      rho = 0,2970838216      skillnad 5,3e-02

Orsaken ar bindningarna: 61,6 % av P1SC-fonstren ligger pa exakt noll, och
scipy.rankdata ger en bindningsgrupp dess MEDELRANG medan argsort ger den en
godtycklig ordning inom gruppen. Ett fel pa 0,05 flyttar R1:s troskeljamforelse
(gransen for P1SC ar 0,4375), sa den naiva versionen hade andrat ett
forregistrerat utfall utan att nagot larmat. Projektregel 14.3.

Hastighet, uppmatt vid den batchstorlek som faktiskt anvands (n = 409 680):

    CPU scipy.spearmanr   90,6 ms per iteration   ->  91 s per 1000-bootstrap
    GPU, denna modul       7,6 ms per iteration   ->   8 s per 1000-bootstrap

Alltsa 11,8x. I absoluta tal sparar det omkring sju minuter pa en flertimmarskorning,
sa vinsten ar liten - men den ar matt, och rangerna ar exakta.

Exakthet: rangerna ar bitidentiska med scipy.stats.rankdata (medelrang av heltal ar
.0 eller .5 och representeras exakt i float64). Korrelationen darpa skiljer sig i
sista flyttalsbiten, eftersom summeringsordningen inte ar densamma som numpys - den
avvikelsen ar under 1e-10 och kan inte flytta ett tal som rapporteras med fyra
decimaler. Testet laser fast bada paståendena.
"""

from __future__ import annotations

import numpy as np
import torch


def valj_enhet(onskad: str | None = None) -> str:
    """cuda om den finns, annars cpu. En uttrycklig onskan respekteras."""
    if onskad:
        return onskad
    return "cuda" if torch.cuda.is_available() else "cpu"


def rangordna(v: torch.Tensor) -> torch.Tensor:
    """Medelrang, bitidentiskt med scipy.stats.rankdata(v) (method='average').

    Helt vektoriserad: ingen Python-loop over varden eller bindningsgrupper
    (projektregel 14.1).
    """
    n = v.numel()
    s, o = torch.sort(v)
    ny = torch.ones(n, dtype=torch.bool, device=v.device)
    ny[1:] = s[1:] != s[:-1]
    grupp = torch.cumsum(ny, 0) - 1                      # gruppindex per sorterad plats
    antal_grupper = int(grupp[-1].item()) + 1
    plats = torch.arange(n, dtype=v.dtype, device=v.device)
    forst = torch.full((antal_grupper,), float("inf"), dtype=v.dtype, device=v.device)
    sist = torch.full((antal_grupper,), float("-inf"), dtype=v.dtype, device=v.device)
    forst.scatter_reduce_(0, grupp, plats, reduce="amin", include_self=False)
    sist.scatter_reduce_(0, grupp, plats, reduce="amax", include_self=False)
    # rankdata ar 1-baserad: (forst + sist)/2 + 1
    medel = (forst + sist) / 2 + 1
    r = torch.empty(n, dtype=v.dtype, device=v.device)
    r[o] = medel[grupp]
    return r


def _pearson(a: torch.Tensor, b: torch.Tensor) -> torch.Tensor:
    a = a - a.mean()
    b = b - b.mean()
    return (a @ b) / (a.norm() * b.norm())


def spearman(x: torch.Tensor, y: torch.Tensor) -> float:
    return float(_pearson(rangordna(x), rangordna(y)))


def bootstrap(
    x: np.ndarray,
    y: np.ndarray,
    rng: np.random.Generator,
    n_boot: int,
    enhet: str | None = None,
) -> np.ndarray:
    """n_boot Spearman-varden over omsamplade regioner.

    Indexen dras med numpy ur den medskickade generatorn, inte pa GPU:n. Det ar
    avsiktligt: samma fro ger da EXAKT samma omsamplingar som CPU-referensen, sa de
    tva implementationerna kan jamforas tal mot tal. Overforingen av indexen ar
    omkring 3 MB per iteration och forsvinner i berakningen.
    """
    dev = valj_enhet(enhet)
    xt = torch.as_tensor(np.ascontiguousarray(x, dtype=np.float64), device=dev)
    yt = torch.as_tensor(np.ascontiguousarray(y, dtype=np.float64), device=dev)
    n = xt.numel()
    ut = np.empty(n_boot, dtype=np.float64)
    for i in range(n_boot):
        idx = torch.as_tensor(rng.integers(0, n, n), device=dev)
        ut[i] = _pearson(rangordna(xt[idx]), rangordna(yt[idx])).item()
    return ut


def bootstrap_diff(
    pred: np.ndarray,
    facit_a: np.ndarray,
    facit_b: np.ndarray,
    rng: np.random.Generator,
    n_boot: int,
    enhet: str | None = None,
) -> np.ndarray:
    """rho(pred, facit_a) - rho(pred, facit_b) pa SAMMA omsampling, per iteration."""
    dev = valj_enhet(enhet)
    p = torch.as_tensor(np.ascontiguousarray(pred, dtype=np.float64), device=dev)
    a = torch.as_tensor(np.ascontiguousarray(facit_a, dtype=np.float64), device=dev)
    b = torch.as_tensor(np.ascontiguousarray(facit_b, dtype=np.float64), device=dev)
    n = p.numel()
    ut = np.empty(n_boot, dtype=np.float64)
    for i in range(n_boot):
        idx = torch.as_tensor(rng.integers(0, n, n), device=dev)
        rp = rangordna(p[idx])
        ut[i] = float(_pearson(rp, rangordna(a[idx])) - _pearson(rp, rangordna(b[idx])))
    return ut
