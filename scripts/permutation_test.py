#!/usr/bin/env python3
"""Permutationstest av den externa valideringen, två nollhypoteser.

Förregistrering: docs/extern_permutationstest_prereg.md, commit fdebca7.

Null A: slumpdelning av celler (svag noll, utfall delvis känt från N=20).
Null B: hela celltypningsproceduren med slumpmässiga toppar i stället för markörer.
        Oprövad. Det är denna som avgör.

Modellprediktionerna beräknas EN gång på en fast peakmängd, så alla upprepningar
skiljer sig enbart i celldelningen.

    python scripts/permutation_test.py
"""

from __future__ import annotations

import datetime as dt
import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from scipy import sparse
from scipy.io import mmread

warnings.filterwarnings("ignore", message=".*spmatrix.*")

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from otoswitch import config as C  # noqa: E402
from otoswitch.metrics import log_ratio, spearman  # noqa: E402

sys.path.insert(0, str(ROOT / "scripts"))
from eval_planb import predict  # noqa: E402
from external_validation import EXT, PEAK_WIDTH, tss_mask  # noqa: E402
from train_planb import POPS, SmallCNN  # noqa: E402

PREREG = "fdebca7"
N_PERM = 200
HC_GENES, SC_GENES = ["Atoh1", "Pou4f3"], ["Sox2", "Fgfr3"]
READ_TOLERANCE = 0.30


def main() -> int:
    regions = json.loads((ROOT / "data" / "regions.json").read_text())["genes"]["mm10"]
    peaks = pd.read_csv(EXT / "peaks.bed", sep="\t", header=None,
                        names=["chrom", "start", "end"])
    mat = sparse.csr_matrix(mmread(EXT / "matrix.mtx"))
    per_cell = np.maximum(np.asarray(mat.sum(axis=0)).ravel().astype(float), 1)
    n_cells = mat.shape[1]
    peak_reads = np.asarray(mat.sum(axis=1)).ravel().astype(float)

    # Fast peakmangd for ALLA upprepningar: utesluter markorregionerna, kanoniska
    # kromosomer, och toppar utan lasningar. Sa blir prediktionerna identiska overallt.
    excl = tss_mask(peaks, HC_GENES + SC_GENES, regions, 50_000)
    canon = peaks.chrom.str.match(r"^chr([0-9]+|X)$").values
    keep = (~excl) & canon & (peak_reads > 0)
    print(f"{n_cells} celler, {int(keep.sum())} toppar i analysen "
          f"({int(excl.sum())} uteslutna)")

    sel = peaks[keep].copy().reset_index(drop=True)
    centre = (sel.start + sel.end) // 2
    sel["start"], sel["end"] = centre - PEAK_WIDTH // 2, centre + PEAK_WIDTH // 2

    device = "cuda" if torch.cuda.is_available() else "cpu"
    ck = torch.load(ROOT / "results" / "planb" / "model_best.pt",
                    map_location=device, weights_only=False)
    model = SmallCNN().to(device)
    model.load_state_dict(ck["state_dict"])
    print("beraknar modellprediktioner en gang ...")
    p = predict(model, sel, device)
    pred = log_ratio(p[:, POPS.index("P1SC")], p[:, POPS.index("P1HC")])

    sub = mat[keep]

    def rho(g_sc: np.ndarray, g_hc: np.ndarray) -> float:
        ps = np.asarray(sub[:, g_sc].sum(axis=1)).ravel().astype(float)
        ph = np.asarray(sub[:, g_hc].sum(axis=1)).ravel().astype(float)
        m = (ps > 0) | (ph > 0)
        return spearman(pred[m], log_ratio(ps[m], ph[m]))

    def split_on(mask_hc: np.ndarray, mask_sc: np.ndarray) -> tuple:
        s_hc = np.asarray(mat[mask_hc].sum(axis=0)).ravel().astype(float) / per_cell
        s_sc = np.asarray(mat[mask_sc].sum(axis=0)).ravel().astype(float) / per_cell
        order = np.argsort(s_hc - s_sc)
        k = len(order) // 3
        return order[:k], order[-k:]

    # ---- observerat ----
    m_hc = tss_mask(peaks, HC_GENES, regions, 5000)
    m_sc = tss_mask(peaks, SC_GENES, regions, 5000)
    n_hc, n_sc = int(m_hc.sum()), int(m_sc.sum())
    target_hc, target_sc = peak_reads[m_hc].sum(), peak_reads[m_sc].sum()
    obs = rho(*split_on(m_hc, m_sc))
    print(f"\nobserverat rho = {obs:+.4f}")
    print(f"markortoppar: HC {n_hc} st / {target_hc:.0f} lasningar, "
          f"SC {n_sc} st / {target_sc:.0f} lasningar")

    # ---- Null A ----
    print(f"\nNull A: slumpdelning, {N_PERM} upprepningar ...")
    a = []
    for i in range(N_PERM):
        rng = np.random.default_rng(C.RANDOM_SEED + 5000 + i)
        perm = rng.permutation(n_cells)
        h = n_cells // 2
        a.append(rho(perm[:h], perm[h:2 * h]))
    a = np.array(a)
    p_a = (1 + int((a >= obs).sum())) / (1 + N_PERM)
    print(f"  medel {a.mean():+.4f}, hogst {a.max():+.4f}, p = {p_a:.4f}")

    # ---- Null B ----
    print(f"\nNull B: slumpmassiga markortoppar, {N_PERM} upprepningar ...")
    candidates = np.flatnonzero(peak_reads > 0)

    def sample_matched(rng, n_peaks: int, target: float) -> np.ndarray:
        """Slumpmassig toppmangd med liknande total lasmangd som markorerna."""
        for _ in range(400):
            pick = rng.choice(candidates, n_peaks, replace=False)
            tot = peak_reads[pick].sum()
            if abs(tot - target) <= READ_TOLERANCE * target:
                return pick
        return pick

    b = []
    for i in range(N_PERM):
        rng = np.random.default_rng(C.RANDOM_SEED + 7000 + i)
        mh = np.zeros(len(peaks), dtype=bool)
        ms = np.zeros(len(peaks), dtype=bool)
        mh[sample_matched(rng, n_hc, target_hc)] = True
        ms[sample_matched(rng, n_sc, target_sc)] = True
        b.append(rho(*split_on(mh, ms)))
    b = np.array(b)
    p_b = (1 + int((b >= obs).sum())) / (1 + N_PERM)
    print(f"  medel {b.mean():+.4f}, hogst {b.max():+.4f}, "
          f"95:e percentil {np.percentile(b, 95):+.4f}, p = {p_b:.4f}")

    crit = {
        "1_p_null_A_under_0.01": bool(p_a < 0.01),
        "2_p_null_B_under_0.01": bool(p_b < 0.01),
        "3_rho_minst_0.25": bool(obs >= 0.25),
        "4_djupkontroll_under_halften": bool(0.069 < obs / 2),
    }
    print(f"\n{'-' * 68}\nForregistrerade kriterier (commit {PREREG}):")
    for k, v in crit.items():
        print(f"  {'PASS' if v else 'FAIL'}  {k}")
    verdict = "GODKAND" if all(crit.values()) else "EJ AVGJORD"
    print(f"\n  Extern validering: {verdict}")

    out = {"test": "Permutationstest av extern validering", "prereg_commit": PREREG,
           "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
           "genome_build": C.GENOME_BUILD, "n_permutations": N_PERM,
           "observed_rho": round(obs, 4), "n_peaks": int(keep.sum()),
           "null_A": {"mean": round(float(a.mean()), 4), "max": round(float(a.max()), 4),
                      "p": round(p_a, 4)},
           "null_B": {"mean": round(float(b.mean()), 4), "max": round(float(b.max()), 4),
                      "p95": round(float(np.percentile(b, 95)), 4), "p": round(p_b, 4)},
           "depth_control_rho": 0.069,
           "prereg_criteria": crit, "verdict": verdict}
    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    path = C.RESULTS / f"permutation_test_{stamp}.json"
    path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nSparat: {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
