"""L2-straffad logistisk regression, full batch med LBFGS.

Finns for att k-mer-armen (C) i docs/mal_vs_komposition_prereg.md inte ska krava ett nytt
beroende i pyproject - CI kor `uv sync`, och ett paket som bara finns lokalt gor sviten
omojlig att kora for den som klonar repot (projektregel 15).

Samma mal som sklearns LogisticRegression(penalty="l2", C=...): minimera
medelvard logistisk forlust + (1/(2*C*n)) * ||w||^2, utan straff pa interceptet.
Testad mot sklearn dar sklearn finns.
"""

from __future__ import annotations

import numpy as np
import torch


def fit(x: np.ndarray, y: np.ndarray, c: float, max_iter: int = 200,
        device: str = "cpu") -> tuple[np.ndarray, float]:
    """Returnerar (vikter, intercept). y ska vara 0/1."""
    xt = torch.from_numpy(np.ascontiguousarray(x, dtype=np.float32)).to(device)
    yt = torch.from_numpy(np.ascontiguousarray(y, dtype=np.float32)).to(device)
    n, d = xt.shape
    w = torch.zeros(d, device=device, requires_grad=True)
    b = torch.zeros(1, device=device, requires_grad=True)
    opt = torch.optim.LBFGS([w, b], max_iter=max_iter, history_size=20,
                            tolerance_grad=1e-9, tolerance_change=1e-12,
                            line_search_fn="strong_wolfe")
    lam = 1.0 / (2.0 * c * n)

    def steg() -> torch.Tensor:
        opt.zero_grad()
        logit = xt @ w + b
        förlust = torch.nn.functional.binary_cross_entropy_with_logits(logit, yt)
        total = förlust + lam * (w * w).sum()
        total.backward()
        return total

    opt.step(steg)
    return w.detach().cpu().numpy(), float(b.detach().cpu().item())


def decision(x: np.ndarray, w: np.ndarray, b: float) -> np.ndarray:
    return x.astype(np.float32) @ w + b
