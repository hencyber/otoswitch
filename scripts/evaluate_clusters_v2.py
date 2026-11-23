#!/usr/bin/env python3
"""Utvärdera klustringen mot de biologiskt motiverade kriterierna i version 2.

Förregistrering: docs/klustring_prereg_v2.md, commit 93c812c.

Klustringen är oförändrad — samma kod, upplösning och frö som i cluster_scatac.py.
Endast godkännandekriterierna är omskrivna, och de bygger på enskilda markörer vars
per-klustervärden inte var beräknade när kriterierna låstes.

    python scripts/evaluate_clusters_v2.py
"""

from __future__ import annotations

import datetime as dt
import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
from scipy.io import mmread
from sklearn.decomposition import TruncatedSVD

warnings.filterwarnings("ignore", message=".*spmatrix.*")

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from otoswitch import config as C  # noqa: E402

sys.path.insert(0, str(ROOT / "scripts"))
from cluster_scatac import (  # noqa: E402
    MIN_CELL_FRACTION,
    MIN_READS_PER_CELL,
    N_LSI,
    PANEL,
    RESOLUTION,
    SEED,
    tfidf,
)
from external_validation import EXT, tss_mask  # noqa: E402

PREREG = "93c812c"

# Kriterium -> (markor, riktning, faktor). "hc" = hogre i harcellsklustret.
CRITERIA = [
    ("1_Ocm_minst_3x", "Ocm", "hc", 3.0),
    ("2_Slc26a5_minst_3x", "Slc26a5", "hc", 3.0),
    ("3_Hes5_minst_2x", "Hes5", "sc", 2.0),
    ("4_Prox1_minst_1.5x", "Prox1", "sc", 1.5),
]
MIN_CELLS = 150


def main() -> int:
    regions = json.loads((ROOT / "data" / "regions.json").read_text())["genes"]["mm10"]
    peaks = pd.read_csv(EXT / "peaks.bed", sep="\t", header=None,
                        names=["chrom", "start", "end"])
    mat = sparse.csr_matrix(mmread(EXT / "matrix.mtx"))
    raw_per_cell = np.asarray(mat.sum(axis=0)).ravel().astype(float)
    binary = (mat > 0).astype(np.float32)

    keep_cells = raw_per_cell >= MIN_READS_PER_CELL
    peak_freq = np.asarray(binary[:, keep_cells].sum(axis=1)).ravel() / keep_cells.sum()
    keep_peaks = peak_freq >= MIN_CELL_FRACTION

    x = binary[keep_peaks][:, keep_cells]
    lsi = TruncatedSVD(n_components=N_LSI, random_state=SEED).fit_transform(
        tfidf(x).T.tocsr())[:, 1:]

    ad = sc.AnnData(X=lsi)
    ad.obsm["X_lsi"] = lsi
    sc.pp.neighbors(ad, use_rep="X_lsi", n_neighbors=15, random_state=SEED)
    sc.tl.leiden(ad, resolution=RESOLUTION, random_state=SEED,
                 flavor="igraph", n_iterations=2, directed=False)
    labels = ad.obs["leiden"].astype(int).to_numpy()
    cell_idx = np.flatnonzero(keep_cells)
    per_cell_full = np.maximum(raw_per_cell, 1)

    def gene_score(gene: str) -> np.ndarray:
        m = tss_mask(peaks, [gene], regions, 5000)
        return np.asarray(mat[m].sum(axis=0)).ravel().astype(float) / per_cell_full

    def panel_score(genes: list[str]) -> np.ndarray:
        m = tss_mask(peaks, [g for g in genes if g in regions], regions, 5000)
        return np.asarray(mat[m].sum(axis=0)).ravel().astype(float) / per_cell_full

    panels = {k: panel_score(v) for k, v in PANEL.items()}
    clusters = sorted(set(labels))
    summary = []
    for cl in clusters:
        cells = cell_idx[labels == cl]
        vals = {k: float(1e4 * s[cells].mean()) for k, s in panels.items()}
        best = max(vals, key=vals.get)
        summary.append({"kluster": int(cl), "n": int(len(cells)), "annotering": best, **vals})

    hc_cl = max((r for r in summary if r["annotering"] == "harcell"),
                key=lambda r: r["harcell"], default=None)
    sc_cl = max((r for r in summary if r["annotering"] == "stodjecell"),
                key=lambda r: r["stodjecell"], default=None)
    if hc_cl is None or sc_cl is None:
        print("Inget hc- eller sc-kluster. FORKASTAD.")
        return 1

    hc_cells = cell_idx[labels == hc_cl["kluster"]]
    sc_cells = cell_idx[labels == sc_cl["kluster"]]
    print(f"harcellskluster {hc_cl['kluster']} ({hc_cl['n']} celler), "
          f"stodjecellskluster {sc_cl['kluster']} ({sc_cl['n']} celler)\n")

    print(f"{'kriterium':24} {'markor':10} {'HC':>9} {'SC':>9} {'kvot':>7} {'krav':>6}  utfall")
    crit, details = {}, {}
    for name, gene, direction, factor in CRITERIA:
        s = gene_score(gene)
        h, sv = float(1e4 * s[hc_cells].mean()), float(1e4 * s[sc_cells].mean())
        ratio = (h / sv) if direction == "hc" else (sv / h)
        ok = bool(ratio >= factor)
        crit[name] = ok
        details[name] = {"gene": gene, "hc": round(h, 4), "sc": round(sv, 4),
                         "ratio": round(float(ratio), 3), "required": factor, "passed": ok}
        print(f"  {name:22} {gene:10} {h:9.3f} {sv:9.3f} {ratio:7.2f} {factor:6.1f}  "
              f"{'PASS' if ok else 'FAIL'}")

    crit["5_ingen_icke_sensorisk_dominans"] = bool(
        hc_cl["annotering"] in ("harcell", "stodjecell")
        and sc_cl["annotering"] in ("harcell", "stodjecell"))
    crit["6_minst_150_celler"] = bool(hc_cl["n"] >= MIN_CELLS and sc_cl["n"] >= MIN_CELLS)

    print(f"\n{'-' * 72}\nForregistrerade kriterier (commit {PREREG}):")
    for k, v in crit.items():
        print(f"  {'PASS' if v else 'FAIL'}  {k}")
    verdict = "ANVANDBAR" if all(crit.values()) else "FORKASTAD"
    print(f"\n  Klustringen: {verdict}")

    if verdict == "ANVANDBAR":
        assign = np.full(mat.shape[1], -1, dtype=int)
        assign[cell_idx] = labels
        out = ROOT / "data" / "processed"
        np.save(out / "scatac_clusters.npy", assign)
        (out / "scatac_cluster_roles.json").write_text(json.dumps(
            {"hc_cluster": hc_cl["kluster"], "sc_cluster": sc_cl["kluster"],
             "prereg_commit": PREREG}, indent=2) + "\n")
        print(f"\nklustertillhorighet sparad i {out}")

    (C.RESULTS / "cluster_eval_v2.json").write_text(json.dumps(
        {"prereg_commit": PREREG,
         "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
         "clusters": summary, "hc_cluster": hc_cl["kluster"], "sc_cluster": sc_cl["kluster"],
         "criteria_detail": details, "prereg_criteria": crit,
         "verdict": verdict}, indent=2) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
