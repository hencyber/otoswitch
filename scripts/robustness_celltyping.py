#!/usr/bin/env python3
"""Robusthetsanalys av celltypningen i den externa valideringen.

Förregistrering: docs/robusthet_celltypning_prereg.md, commit ca535b5.

Viktigast är A: delar man cellerna slumpmässigt ska korrelationen kollapsa. Gör den inte
det mäter vi något annat än celltyp, och den externa valideringen faller.

Använder modellen från frö 20261122 genomgående, så att skillnaderna kommer från
celltypningen och inget annat.

    python scripts/robustness_celltyping.py
"""

from __future__ import annotations

import datetime as dt
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from scipy import sparse
from scipy.io import mmread

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from otoswitch import config as C  # noqa: E402
from otoswitch.metrics import log_ratio, spearman  # noqa: E402

sys.path.insert(0, str(ROOT / "scripts"))
from eval_planb import predict  # noqa: E402
from external_validation import EXT, PEAK_WIDTH, tss_mask  # noqa: E402
from train_planb import POPS, SmallCNN  # noqa: E402

PREREG = "ca535b5"
N_RANDOM = 20
RHO_MIN = 0.25
RANDOM_MAX = 0.10


class Setup:
    """Laddar data en gang och aterandvander den over alla varianter."""

    def __init__(self) -> None:
        self.regions = json.loads(
            (ROOT / "data" / "regions.json").read_text())["genes"]["mm10"]
        self.peaks = pd.read_csv(EXT / "peaks.bed", sep="\t", header=None,
                                 names=["chrom", "start", "end"])
        self.mat = sparse.csr_matrix(mmread(EXT / "matrix.mtx"))
        self.per_cell = np.maximum(
            np.asarray(self.mat.sum(axis=0)).ravel().astype(float), 1)
        self.n_cells = self.mat.shape[1]

        device = "cuda" if torch.cuda.is_available() else "cpu"
        ck = torch.load(ROOT / "results" / "planb" / "model_best.pt",
                        map_location=device, weights_only=False)
        self.model = SmallCNN().to(device)
        self.model.load_state_dict(ck["state_dict"])
        self.device = device
        self._pred_cache: dict[tuple, np.ndarray] = {}

    def score(self, genes: list[str], pad: int) -> np.ndarray:
        m = tss_mask(self.peaks, genes, self.regions, pad)
        return np.asarray(self.mat[m].sum(axis=0)).ravel().astype(float) / self.per_cell

    def rho(self, sc_cells: np.ndarray, hc_cells: np.ndarray,
            exclude_genes: list[str]) -> tuple[float, int]:
        excl = tss_mask(self.peaks, exclude_genes, self.regions, 50_000)
        ps = np.asarray(self.mat[:, sc_cells].sum(axis=1)).ravel().astype(float)
        ph = np.asarray(self.mat[:, hc_cells].sum(axis=1)).ravel().astype(float)
        keep = (~excl) & ((ps > 0) | (ph > 0)) \
            & self.peaks.chrom.str.match(r"^chr([0-9]+|X)$").values

        key = tuple(np.flatnonzero(keep)[:5].tolist()) + (int(keep.sum()),)
        if key not in self._pred_cache:
            sel = self.peaks[keep].copy().reset_index(drop=True)
            centre = (sel.start + sel.end) // 2
            sel["start"] = centre - PEAK_WIDTH // 2
            sel["end"] = centre + PEAK_WIDTH // 2
            p = predict(self.model, sel, self.device)
            self._pred_cache[key] = log_ratio(p[:, POPS.index("P1SC")],
                                              p[:, POPS.index("P1HC")])
        return spearman(self._pred_cache[key], log_ratio(ps[keep], ph[keep])), int(keep.sum())

    def split(self, hc_genes: list[str], sc_genes: list[str],
              frac: float, pad: int) -> tuple[np.ndarray, np.ndarray]:
        diff = self.score(hc_genes, pad) - self.score(sc_genes, pad)
        order = np.argsort(diff)
        k = int(len(order) * frac)
        return order[:k], order[-k:]


def main() -> int:
    s = Setup()
    print(f"{s.n_cells} celler, {len(s.peaks)} toppar, modell pa {s.device}\n")
    base_hc, base_sc = ["Atoh1", "Pou4f3"], ["Sox2", "Fgfr3"]
    out: dict = {"prereg_commit": PREREG, "variants": {}}

    # ---- A: slumpdelning ----
    print(f"{'=' * 70}\nA. SLUMPDELNING (negativ kontroll, {N_RANDOM} upprepningar)\n{'=' * 70}")
    rnd = []
    for i in range(N_RANDOM):
        rng = np.random.default_rng(C.RANDOM_SEED + 1000 + i)
        perm = rng.permutation(s.n_cells)
        half = s.n_cells // 2
        r, _ = s.rho(perm[:half], perm[half:2 * half], base_hc + base_sc)
        rnd.append(r)
    rnd = np.array(rnd)
    print(f"  rho: medel {rnd.mean():+.4f}, spann [{rnd.min():+.4f}, {rnd.max():+.4f}]")
    a_ok = bool(np.abs(rnd).max() < RANDOM_MAX)
    print(f"  alla |rho| < {RANDOM_MAX}: {'JA' if a_ok else 'NEJ'}")
    out["random_split"] = {"mean": round(float(rnd.mean()), 4),
                           "min": round(float(rnd.min()), 4),
                           "max": round(float(rnd.max()), 4),
                           "max_abs": round(float(np.abs(rnd).max()), 4), "passed": a_ok}

    # ---- B, C, D ----
    variants = [
        ("original (Atoh1,Pou4f3 / Sox2,Fgfr3; 1/3; +/-5kb)", base_hc, base_sc, 1 / 3, 5000),
        ("B1 endast Atoh1 / Sox2", ["Atoh1"], ["Sox2"], 1 / 3, 5000),
        ("B2 endast Pou4f3 / Fgfr3", ["Pou4f3"], ["Fgfr3"], 1 / 3, 5000),
        ("B3 utokad panel (ej validerbar)",
         ["Atoh1", "Pou4f3", "Myo6", "Myo7a"], ["Sox2", "Fgfr3", "Lfng", "Hes5"], 1 / 3, 5000),
        ("C1 andel 20 %", base_hc, base_sc, 0.20, 5000),
        ("C2 andel 50 %", base_hc, base_sc, 0.50, 5000),
        ("D1 TSS +/-2 kb", base_hc, base_sc, 1 / 3, 2000),
        ("D2 TSS +/-10 kb", base_hc, base_sc, 1 / 3, 10000),
    ]
    print(f"\n{'=' * 70}\nB-D. KANSLIGHET\n{'=' * 70}")
    print(f"{'variant':46} {'rho':>8} {'n toppar':>10}")
    rhos = {}
    for label, hc, sc, frac, pad in variants:
        sc_cells, hc_cells = s.split(hc, sc, frac, pad)
        r, n = s.rho(sc_cells, hc_cells, sorted(set(hc + sc + base_hc + base_sc)))
        rhos[label] = r
        out["variants"][label] = {"rho": round(r, 4), "n_peaks": n,
                                  "n_cells_per_group": int(len(sc_cells))}
        print(f"  {label:44} {r:+8.4f} {n:10}")

    arr = np.array(list(rhos.values()))
    base = rhos["original (Atoh1,Pou4f3 / Sox2,Fgfr3; 1/3; +/-5kb)"]
    crit = {
        "1_slumpdelning_under_0.10": a_ok,
        "2_alla_varianter_minst_0.25": bool(arr.min() >= RHO_MIN),
        "3_ingen_variant_overstiger_original_med_0.10": bool((arr - base).max() <= 0.10),
    }
    print(f"\n{'-' * 70}\nForregistrerade kriterier (commit {PREREG}):")
    for k, v in crit.items():
        print(f"  {'PASS' if v else 'FAIL'}  {k}")
    verdict = "ROBUST" if all(crit.values()) else "EJ ROBUST"
    print(f"\n  Celltypningen: {verdict}")

    out.update({"timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
                "genome_build": C.GENOME_BUILD, "model_seed": "20261122",
                "rho_spread": {"min": round(float(arr.min()), 4),
                               "max": round(float(arr.max()), 4),
                               "sd": round(float(arr.std(ddof=1)), 4)},
                "prereg_criteria": crit, "verdict": verdict})
    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    path = C.RESULTS / f"robustness_celltyping_{stamp}.json"
    path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nSparat: {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
