"""Spearman bootstrap on GPU, with EXACT tie handling.

Why this module exists, and why it is not a shortcut:

The naive GPU port — ranking via argsort — gives the WRONG answer on this data. Measured
2026-12-03 on peak_matrix.parquet's train windows (n = 409,680):

    scipy.spearmanr   rho = 0.2441477952
    argsort rank      rho = 0.2970838216      difference 5.3e-02

The cause is ties: 61.6% of P1SC windows sit at exact zero, and scipy.rankdata assigns a
tie group its AVERAGE RANK whereas argsort assigns an arbitrary order within the group.
An error of 0.05 shifts R1's threshold comparison (the cutoff for P1SC is 0.4375), so the
naive version would have altered a pre-registered outcome without triggering any alarm.
Project rule 14.3.

Speed, measured at the batch size actually used (n = 409,680):

    CPU scipy.spearmanr   90.6 ms per iteration   ->  91 s per 1000-bootstrap
    GPU, this module       7.6 ms per iteration   ->   8 s per 1000-bootstrap

That is 11.8x. In absolute terms it saves around seven minutes on a multi-hour run, so
the gain is modest — but it is measured, and the ranks are exact.

Exactness: ranks are bit-identical to scipy.stats.rankdata (the average rank of integers
is .0 or .5 and is represented exactly in float64). The subsequent correlation differs in
the last floating-point bit because the summation order differs from numpy's — that
deviation is below 1e-10 and cannot move a number reported to four decimal places. Tests
lock down both claims.
"""

from __future__ import annotations

import numpy as np
import torch


def valj_enhet(onskad: str | None = None) -> str:
    """cuda if available, otherwise cpu. An explicit request is respected."""
    if onskad:
        return onskad
    return "cuda" if torch.cuda.is_available() else "cpu"


def rangordna(v: torch.Tensor) -> torch.Tensor:
    """Average ranks, bit-identical to scipy.stats.rankdata(v) (method='average').

    Fully vectorized: no Python loop over values or tie groups (project rule 14.1).
    """
    n = v.numel()
    s, o = torch.sort(v)
    ny = torch.ones(n, dtype=torch.bool, device=v.device)
    ny[1:] = s[1:] != s[:-1]
    grupp = torch.cumsum(ny, 0) - 1                      # group index per sorted position
    antal_grupper = int(grupp[-1].item()) + 1
    plats = torch.arange(n, dtype=v.dtype, device=v.device)
    forst = torch.full((antal_grupper,), float("inf"), dtype=v.dtype, device=v.device)
    sist = torch.full((antal_grupper,), float("-inf"), dtype=v.dtype, device=v.device)
    forst.scatter_reduce_(0, grupp, plats, reduce="amin", include_self=False)
    sist.scatter_reduce_(0, grupp, plats, reduce="amax", include_self=False)
    # rankdata is 1-based: (first + last)/2 + 1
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
    """n_boot Spearman values over resampled regions.

    Indices are drawn with numpy from the passed-in generator, not on the GPU. This is
    intentional: the same seed then yields the EXACT same resamples as the CPU reference,
    allowing value-by-value comparison of the two implementations. Transferring the
    indices is ~3 MB per iteration and is negligible compared to the computation.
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
    """rho(pred, facit_a) - rho(pred, facit_b) on the SAME resample, per iteration."""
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
