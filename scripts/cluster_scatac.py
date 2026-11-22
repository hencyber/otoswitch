#!/usr/bin/env python3
"""Klustra scATAC-datan själva och annotera med författarnas markörpanel.

Förregistrering: docs/klustring_prereg.md, commit 61397a9.

Etiketterna behöver inte efterfrågas från författarna — allt som krävs för att härleda dem
är publicerat. Upplösning och frö är desamma som de använde (SnapATAC_pipeline.R).

    python scripts/cluster_scatac.py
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
from external_validation import EXT, tss_mask  # noqa: E402

PREREG = "61397a9"
RESOLUTION, SEED = 0.2, 10          # samma som forfattarna
MIN_CELL_FRACTION = 0.01
MIN_READS_PER_CELL = 500
N_LSI = 50

PANEL = {
    "harcell": ["Otof", "Slc26a5", "Myo15", "Ocm", "Pou4f3", "Atoh1"],
    "stodjecell": ["Sox2", "Fgfr3", "Lfng", "Hes5", "Prox1"],
    "mesenkym": ["Pou3f4", "Tbx18"],
    "schwann": ["Fabp7", "Mpz"],
}


def tfidf(x: sparse.csr_matrix) -> sparse.csr_matrix:
    """TF-IDF enligt scATAC-konvention (Signac/ArchR)."""
    per_cell = np.asarray(x.sum(axis=0)).ravel()
    tf = x.multiply(sparse.csr_matrix(1.0 / np.maximum(per_cell, 1)))
    n_cells = x.shape[1]
    peak_cells = np.asarray((x > 0).sum(axis=1)).ravel()
    idf = np.log1p(n_cells / np.maximum(peak_cells, 1))
    return sparse.csr_matrix(tf.multiply(idf[:, None]))


def main() -> int:
    regions = json.loads((ROOT / "data" / "regions.json").read_text())["genes"]["mm10"]
    peaks = pd.read_csv(EXT / "peaks.bed", sep="\t", header=None,
                        names=["chrom", "start", "end"])
    mat = sparse.csr_matrix(mmread(EXT / "matrix.mtx"))
    print(f"indata: {mat.shape[0]} toppar x {mat.shape[1]} celler")

    raw_per_cell = np.asarray(mat.sum(axis=0)).ravel().astype(float)
    binary = (mat > 0).astype(np.float32)

    keep_cells = raw_per_cell >= MIN_READS_PER_CELL
    peak_freq = np.asarray(binary[:, keep_cells].sum(axis=1)).ravel() / keep_cells.sum()
    keep_peaks = peak_freq >= MIN_CELL_FRACTION
    print(f"filtrering: {int(keep_cells.sum())} celler, {int(keep_peaks.sum())} toppar kvar")

    x = binary[keep_peaks][:, keep_cells]
    svd = TruncatedSVD(n_components=N_LSI, random_state=SEED)
    lsi = svd.fit_transform(tfidf(x).T.tocsr())

    depth_corr = abs(np.corrcoef(lsi[:, 0], np.log1p(raw_per_cell[keep_cells]))[0, 1])
    print(f"LSI-komponent 1 mot log-djup: r = {depth_corr:.3f}  -> utesluts (forregistrerat)")
    lsi = lsi[:, 1:]

    ad = sc.AnnData(X=lsi)
    ad.obsm["X_lsi"] = lsi
    sc.pp.neighbors(ad, use_rep="X_lsi", n_neighbors=15, random_state=SEED)
    sc.tl.leiden(ad, resolution=RESOLUTION, random_state=SEED,
                 flavor="igraph", n_iterations=2, directed=False)
    labels = ad.obs["leiden"].astype(int).to_numpy()
    cell_idx = np.flatnonzero(keep_cells)
    print(f"\n{len(set(labels))} kluster: "
          f"{dict(zip(*np.unique(labels, return_counts=True), strict=True))}")

    # Markorpoang per kluster, pa ofiltrerad matris for att inte tappa markortoppar.
    per_cell_full = np.maximum(raw_per_cell, 1)

    def score(genes: list[str]) -> np.ndarray:
        m = tss_mask(peaks, [g for g in genes if g in regions], regions, 5000)
        return np.asarray(mat[m].sum(axis=0)).ravel().astype(float) / per_cell_full

    scores = {k: score(v) for k, v in PANEL.items()}
    rows = []
    for cl in sorted(set(labels)):
        cells = cell_idx[labels == cl]
        r = {"kluster": int(cl), "n_celler": int(len(cells))}
        for k, s in scores.items():
            r[k] = float(1e4 * s[cells].mean())
        best = max(PANEL, key=lambda k: r[k])
        second = sorted((r[k] for k in PANEL), reverse=True)[1]
        r["annotering"] = best if r[best] > second else "oklar"
        rows.append(r)

    df = pd.DataFrame(rows)
    print(f"\n{'kl':>3} {'n':>6} {'harcell':>9} {'stodjec':>9} {'mesenk':>8} "
          f"{'schwann':>8}  annotering")
    for r in rows:
        print(f"{r['kluster']:3} {r['n_celler']:6} {r['harcell']:9.3f} "
              f"{r['stodjecell']:9.3f} {r['mesenkym']:8.3f} {r['schwann']:8.3f}  "
              f"{r['annotering']}")

    hc = df[df.annotering == "harcell"]
    scl = df[df.annotering == "stodjecell"]
    crit = {"1_bada_celltyper_finns": bool(len(hc) and len(scl))}
    if crit["1_bada_celltyper_finns"]:
        hc_i = hc.loc[hc.harcell.idxmax()]
        sc_i = scl.loc[scl.stodjecell.idxmax()]
        crit["2_minst_2x_at_bada_hall"] = bool(
            hc_i.harcell >= 2 * sc_i.harcell and sc_i.stodjecell >= 2 * hc_i.stodjecell)
        crit["3_minst_300_celler"] = bool(hc_i.n_celler + sc_i.n_celler >= 300)
        print(f"\n  HC-kluster {int(hc_i.kluster)} ({int(hc_i.n_celler)} celler): "
              f"harcellspoang {hc_i.harcell:.3f} mot SC-klustrets {sc_i.harcell:.3f} "
              f"= {hc_i.harcell / max(sc_i.harcell, 1e-9):.2f}x")
        print(f"  SC-kluster {int(sc_i.kluster)} ({int(sc_i.n_celler)} celler): "
              f"stodjecellspoang {sc_i.stodjecell:.3f} mot HC-klustrets {hc_i.stodjecell:.3f} "
              f"= {sc_i.stodjecell / max(hc_i.stodjecell, 1e-9):.2f}x")
    else:
        crit["2_minst_2x_at_bada_hall"] = False
        crit["3_minst_300_celler"] = False

    print(f"\n{'-' * 68}\nForregistrerade kriterier (commit {PREREG}):")
    for k, v in crit.items():
        print(f"  {'PASS' if v else 'FAIL'}  {k}")
    verdict = "ANVANDBAR" if all(crit.values()) else "FORKASTAD"
    print(f"\n  Klustringen: {verdict}")

    out_dir = ROOT / "data" / "processed"
    out_dir.mkdir(parents=True, exist_ok=True)
    if verdict == "ANVANDBAR":
        assign = np.full(mat.shape[1], -1, dtype=int)
        assign[cell_idx] = labels
        np.save(out_dir / "scatac_clusters.npy", assign)
        print(f"\nklustertillhorighet sparad: {out_dir / 'scatac_clusters.npy'}")

    meta = {"prereg_commit": PREREG,
            "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
            "resolution": RESOLUTION, "seed": SEED,
            "lsi1_depth_correlation": round(float(depth_corr), 4),
            "n_cells_kept": int(keep_cells.sum()), "n_peaks_kept": int(keep_peaks.sum()),
            "clusters": rows, "prereg_criteria": crit, "verdict": verdict}
    (C.RESULTS / "scatac_clustering.json").write_text(json.dumps(meta, indent=2) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
