#!/usr/bin/env python3
"""AP2: Zero-shot cross-species transfer of mouse-trained Plan B CNN to human fetal cochlea.

Evaluates the 3-seed mouse-trained 1 kb `planb` SmallCNN ensemble (mm10, GSE150010,
zero AlphaGenome output) on human fetal cochlear sn-Multiome data (GRCh38, E-MTAB-16331,
PCW 11/14/16).

Pre-registration: docs/ap2_human_prereg.md (commit 983a758).
Binding caveat: PCW 11-16 is fetal/permissive, NOT adult human.

Usage:
    python scripts/ap2_human_transfer.py --dry-run
    python scripts/ap2_human_transfer.py
"""

from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import re
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scanpy as sc
import torch
from pyfaidx import Fasta
from scipy import sparse, stats

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

from train_planb import POPS, SEQ_LEN, SmallCNN  # noqa: E402

from otoswitch import config as C  # noqa: E402
from otoswitch import spearman_torch as ST  # noqa: E402
from otoswitch.metrics import log_ratio, norm, spearman  # noqa: E402
from otoswitch.motifscan import reverse_complement_pwm  # noqa: E402

PREREG_COMMIT = "983a758"
STUDY_ACCESSION = "E-MTAB-16331"
GENOME_BUILD = "GRCh38"

DEFAULT_DATA_DIR = ROOT / "data" / "raw" / "E-MTAB-16331"
DEFAULT_GENOME = ROOT / "data" / "raw" / "genome" / "hg38.fa"
TIMEPOINT_FILES = {
    "PCW11": "PCW11_matrix.h5",
    "PCW14": "PCW14_matrix.h5",
    "PCW16": "PCW16_matrix.h5",
}
CHECKPOINTS = [
    ("seed20261122", ROOT / "results" / "planb" / "model_best.pt"),
    ("seed20261123", ROOT / "results" / "planb" / "seed20261123" / "model_best.pt"),
    ("seed20261124", ROOT / "results" / "planb" / "seed20261124" / "model_best.pt"),
]

VALID_CHROMS = frozenset({f"chr{i}" for i in range(1, 23)} | {"chrX"})
PEAK_RE = re.compile(r"^(chr[0-9XY]+):(\d+)-(\d+)$")

HC_MARKERS = ["ATOH1", "POU4F3", "MYO7A", "OTOF", "GFI1"]
SC_MARKERS = ["SOX2", "FGFR3", "OTOG", "TECTA", "LFNG", "HES1", "HES5", "GJB2", "GJB6"]
EPITHELIAL_MARKER = "EPCAM"

MIN_GENES_PER_CELL = 200
MIN_RNA_COUNTS_PER_CELL = 500
MIN_HC_CELLS = 30
MIN_SC_CELLS = 100
CONSENSUS_MIN_TOTAL_COUNTS = 10
TIMEPOINT_MIN_TOTAL_COUNTS = 5
MAX_N_FRAC = 0.10
MOTIF_FRAC_OF_MAX = 0.80

MOTIF_SPECS: dict[str, tuple[str, Path]] = {
    "SOX2": ("SOX", ROOT / "data" / "motifs" / "SOX2_MA0143.5.json"),
    "SOX9": ("SOX", ROOT / "data" / "motifs_mogen" / "SOX9_MA0077.2.json"),
    "NR2F1": ("NR", ROOT / "data" / "motifs_mogen" / "NR2F1_MA1538.1.json"),
    "NR2F2": ("NR", ROOT / "data" / "motifs_mogen" / "NR2F2_MA1111.2.json"),
    "ESRRB": ("NR", ROOT / "data" / "motifs_mogen" / "ESRRB_MA0141.4.json"),
    "FOS::JUN": ("AP-1", ROOT / "data" / "motifs_mogen" / "FOS__JUN_MA1126.2.json"),
    "JUNB": ("AP-1", ROOT / "data" / "motifs_mogen" / "JUNB_MA1140.3.json"),
    "ATOH1": ("ATOH1", ROOT / "data" / "motifs" / "ATOH1_MA1467.3.json"),
    "POU4F3": ("HC_secondary", ROOT / "data" / "motifs" / "POU4F3_MA0791.2.json"),
}

# Vectorized ASCII-to-base lookup table: A=0, C=1, G=2, T=3, other=4
_LUT = np.full(256, 4, dtype=np.uint8)
_LUT[ord("A")] = _LUT[ord("a")] = 0
_LUT[ord("C")] = _LUT[ord("c")] = 1
_LUT[ord("G")] = _LUT[ord("g")] = 2
_LUT[ord("T")] = _LUT[ord("t")] = 3


def git_commit() -> str:
    try:
        return subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=ROOT,
            capture_output=True,
            text=True,
            check=True,
        ).stdout.strip()
    except Exception:
        return "unknown"


def sha256_file(path: Path, chunk_size: int = 1 << 20) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        while True:
            chunk = fh.read(chunk_size)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def write_sha256_manifest(data_dir: Path, filenames: list[str]) -> dict[str, dict[str, object]]:
    """Compute and save SHA256 manifest under gitignored data_dir."""
    manifest: dict[str, dict[str, object]] = {}
    for fname in filenames:
        fpath = data_dir / fname
        if fpath.exists():
            manifest[fname] = {
                "size_bytes": fpath.stat().st_size,
                "sha256": sha256_file(fpath),
            }
    out_path = data_dir / "SHA256SUMS.json"
    out_path.write_text(json.dumps(manifest, indent=2) + "\n")
    return manifest


def pwm_logodds(pfm: dict[str, list[float]]) -> np.ndarray:
    m = np.array([pfm[b] for b in "ACGT"], dtype=float)
    p = (m + 1.0) / (m.sum(axis=0) + 4.0)
    return np.log2(p / 0.25)


def encode_sequences_one_hot(seqs: list[str], seq_len: int = SEQ_LEN) -> np.ndarray:
    """Vectorized one-hot encoding (N, 4, seq_len). Non-ACGT bases are all-zero."""
    n = len(seqs)
    out = np.zeros((n, 4, seq_len), dtype=np.float32)
    if n == 0:
        return out
    buf = np.frombuffer("".join(s[:seq_len].ljust(seq_len, "N") for s in seqs).encode("ascii"),
                        dtype=np.uint8).reshape(n, seq_len)
    codes = _LUT[buf]
    for b in range(4):
        out[:, b, :] = (codes == b).astype(np.float32)
    return out


def gc_fraction(seqs: list[str]) -> np.ndarray:
    """Vectorized GC content fraction for fixed-length sequences."""
    if not seqs:
        return np.zeros(0, dtype=np.float64)
    lengths = np.array([max(len(s), 1) for s in seqs], dtype=np.float64)
    gc = np.array(
        [sum(1 for ch in s.upper() if ch in ("G", "C")) for s in seqs],
        dtype=np.float64,
    )
    return gc / lengths


def benjamini_hochberg(pvals: list[float]) -> list[float]:
    """Benjamini-Hochberg FDR adjustment."""
    m = len(pvals)
    if m == 0:
        return []
    order = np.argsort(pvals)
    ranked = np.asarray(pvals, dtype=float)[order]
    adj = np.empty(m, dtype=float)
    running_min = 1.0
    for i in range(m - 1, -1, -1):
        val = ranked[i] * m / (i + 1)
        running_min = min(running_min, val)
        adj[i] = min(running_min, 1.0)
    out = np.empty(m, dtype=float)
    out[order] = adj
    return [float(v) for v in out]


@dataclass
class MultiomeSample:
    name: str
    rna: sparse.csr_matrix        # (n_cells, n_genes)
    gene_names: np.ndarray        # (n_genes,)
    atac: sparse.csr_matrix       # (n_cells, n_peaks)
    peak_names: np.ndarray        # (n_peaks,)
    barcodes: np.ndarray          # (n_cells,)
    genomes: list[str]


def load_multiome_h5(path: Path, name: str) -> MultiomeSample:
    """Load a 10x Cell Ranger ARC Multiome .h5 file and verify GRCh38 genome build."""
    with h5py.File(path, "r") as f:
        m = f["matrix"]
        barcodes = m["barcodes"][:].astype(str)
        ftypes = m["features"]["feature_type"][:].astype(str)
        fnames = m["features"]["name"][:].astype(str)
        genomes = sorted(set(m["features"]["genome"][:].astype(str).tolist()))
        if GENOME_BUILD not in genomes:
            raise ValueError(
                f"{path.name}: expected genome build {GENOME_BUILD}, found {genomes}"
            )
        data = m["data"][:]
        indices = m["indices"][:]
        indptr = m["indptr"][:]
        shape = tuple(int(v) for v in m["shape"][:])

    # CSC (features x cells) -> transpose to CSR (cells x features)
    X_csc = sparse.csc_matrix((data, indices, indptr), shape=shape)
    X_cells = X_csc.T.tocsr()

    rna_mask = ftypes == "Gene Expression"
    atac_mask = ftypes == "Peaks"
    return MultiomeSample(
        name=name,
        rna=X_cells[:, rna_mask].tocsr(),
        gene_names=fnames[rna_mask],
        atac=X_cells[:, atac_mask].tocsr(),
        peak_names=fnames[atac_mask],
        barcodes=barcodes,
        genomes=genomes,
    )


def annotate_sc_hc_rna_only(
    sample: MultiomeSample,
    seed: int = C.RANDOM_SEED,
) -> dict[str, object]:
    """Zero-leakage SC/HC annotation using strictly the RNA modality (Rule 5 & Rule 8)."""
    rna = sample.rna
    n_cells = rna.shape[0]
    n_genes = np.asarray((rna > 0).sum(axis=1)).ravel()
    total_counts = np.asarray(rna.sum(axis=1)).ravel()
    keep = (n_genes >= MIN_GENES_PER_CELL) & (total_counts >= MIN_RNA_COUNTS_PER_CELL)
    keep_idx = np.flatnonzero(keep)

    gene_to_col: dict[str, int] = {}
    for idx, g in enumerate(sample.gene_names):
        if g not in gene_to_col:
            gene_to_col[g] = idx

    # Single-cell marker-gated sensitivity masks (cluster-free, on QC-passing nuclei)
    def col_vec(g: str) -> np.ndarray:
        if g not in gene_to_col:
            return np.zeros(n_cells, dtype=np.float32)
        return np.asarray(rna[:, gene_to_col[g]].toarray()).ravel()

    hc_pos_count = np.zeros(n_cells, dtype=np.int32)
    for g in HC_MARKERS:
        hc_pos_count += (col_vec(g) > 0).astype(np.int32)
    fgfr3 = col_vec("FGFR3")
    tecta = col_vec("TECTA")
    otog = col_vec("OTOG")
    sox2 = col_vec("SOX2")
    epcam = col_vec(EPITHELIAL_MARKER)

    marker_hc_mask = keep & (hc_pos_count >= 2) & (fgfr3 == 0) & (tecta == 0)
    marker_sc_mask = (
        keep
        & (epcam > 0)
        & (sox2 > 0)
        & ((fgfr3 > 0) | (tecta > 0) | (otog > 0))
        & (hc_pos_count == 0)
    )

    if len(keep_idx) < 50:
        return {
            "n_cells_total": int(n_cells),
            "n_cells_qc": int(len(keep_idx)),
            "n_hc": 0,
            "n_sc": 0,
            "hc_mask": np.zeros(n_cells, dtype=bool),
            "sc_mask": np.zeros(n_cells, dtype=bool),
            "marker_hc_mask": marker_hc_mask,
            "marker_sc_mask": marker_sc_mask,
            "n_marker_hc": int(marker_hc_mask.sum()),
            "n_marker_sc": int(marker_sc_mask.sum()),
            "clusters": [],
            "passes_cell_gate": False,
        }

    # Build AnnData with unique gene names for Scanpy clustering
    adata = ad.AnnData(X=rna[keep_idx].astype(np.float32))
    adata.var_names = pd.Index(sample.gene_names.astype(str))
    adata.var_names_make_unique()

    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)

    # Save normalized expression of marker genes before HVG subsetting
    all_markers = list(dict.fromkeys(HC_MARKERS + SC_MARKERS + [EPITHELIAL_MARKER]))
    present_markers = [g for g in all_markers if g in adata.var_names]
    marker_expr = pd.DataFrame(
        adata[:, present_markers].X.toarray(),
        columns=present_markers,
    )

    n_top = min(2000, adata.n_vars)
    sc.pp.highly_variable_genes(adata, n_top_genes=n_top, flavor="seurat")
    adata_hvg = adata[:, adata.var["highly_variable"]].copy()
    n_pcs = min(30, adata_hvg.n_obs - 1, adata_hvg.n_vars - 1)
    sc.tl.pca(adata_hvg, n_comps=n_pcs, random_state=seed)
    sc.pp.neighbors(adata_hvg, n_neighbors=15, n_pcs=n_pcs, random_state=seed)
    sc.tl.leiden(
        adata_hvg,
        resolution=1.0,
        random_state=seed,
        flavor="igraph",
        n_iterations=2,
    )
    labels = adata_hvg.obs["leiden"].astype(str).to_numpy()

    hc_present = [g for g in HC_MARKERS if g in marker_expr.columns]
    sc_present = [g for g in SC_MARKERS if g in marker_expr.columns]

    hc_clusters: set[str] = set()
    sc_clusters: set[str] = set()
    cluster_rows: list[dict[str, object]] = []

    for cl in sorted(set(labels), key=lambda x: int(x) if x.isdigit() else x):
        cl_mask = labels == cl
        sub = marker_expr.iloc[np.flatnonzero(cl_mask)]
        hc_means = {g: float(sub[g].mean()) for g in hc_present}
        sc_means = {g: float(sub[g].mean()) for g in sc_present}
        epcam_mean = float(sub[EPITHELIAL_MARKER].mean()) if EPITHELIAL_MARKER in sub else 0.0
        sox2_mean = sc_means.get("SOX2", 0.0)
        hc_score = float(np.mean(list(hc_means.values()))) if hc_means else 0.0
        sc_score = float(np.mean(list(sc_means.values()))) if sc_means else 0.0
        n_hc_ge_020 = sum(1 for v in hc_means.values() if v >= 0.20)

        is_hc = (hc_score >= 0.30) and (n_hc_ge_020 >= 2) and (hc_score > sc_score)
        is_sc = (
            (not is_hc)
            and (epcam_mean >= 0.20)
            and (sox2_mean >= 0.30)
            and (sc_score >= 0.35)
            and (hc_score < 0.15)
        )
        role = "HC" if is_hc else ("SC" if is_sc else "other")
        if is_hc:
            hc_clusters.add(cl)
        elif is_sc:
            sc_clusters.add(cl)
        cluster_rows.append(
            {
                "cluster": cl,
                "n_cells": int(cl_mask.sum()),
                "role": role,
                "hc_score": round(hc_score, 4),
                "sc_score": round(sc_score, 4),
                "epcam_mean": round(epcam_mean, 4),
                "sox2_mean": round(sox2_mean, 4),
                "n_hc_markers_ge_020": int(n_hc_ge_020),
            }
        )

    hc_mask = np.zeros(n_cells, dtype=bool)
    sc_mask = np.zeros(n_cells, dtype=bool)
    hc_mask[keep_idx[np.isin(labels, list(hc_clusters))]] = True
    sc_mask[keep_idx[np.isin(labels, list(sc_clusters))]] = True

    n_hc = int(hc_mask.sum())
    n_sc = int(sc_mask.sum())
    return {
        "n_cells_total": int(n_cells),
        "n_cells_qc": int(len(keep_idx)),
        "n_hc": n_hc,
        "n_sc": n_sc,
        "hc_clusters": sorted(hc_clusters),
        "sc_clusters": sorted(sc_clusters),
        "hc_mask": hc_mask,
        "sc_mask": sc_mask,
        "marker_hc_mask": marker_hc_mask,
        "marker_sc_mask": marker_sc_mask,
        "n_marker_hc": int(marker_hc_mask.sum()),
        "n_marker_sc": int(marker_sc_mask.sum()),
        "clusters": cluster_rows,
        "passes_cell_gate": (n_hc >= MIN_HC_CELLS) and (n_sc >= MIN_SC_CELLS),
    }


def parse_peaks(peak_names: np.ndarray) -> pd.DataFrame:
    """Parse GRCh38 peak names 'chr:start-end' and filter to VALID_CHROMS."""
    rows = []
    for idx, name in enumerate(peak_names):
        m = PEAK_RE.match(str(name))
        if not m:
            continue
        chrom, s, e = m.group(1), int(m.group(2)), int(m.group(3))
        if chrom in VALID_CHROMS and e > s:
            rows.append((idx, chrom, s, e))
    return pd.DataFrame(rows, columns=["peak_idx", "chrom", "start", "end"])


def pseudobulk_counts(
    atac: sparse.csr_matrix,
    sc_mask: np.ndarray,
    hc_mask: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Sum ATAC counts across SC nuclei and HC nuclei per peak."""
    sc_counts = np.asarray(atac[sc_mask].sum(axis=0), dtype=np.float64).ravel()
    hc_counts = np.asarray(atac[hc_mask].sum(axis=0), dtype=np.float64).ravel()
    return sc_counts, hc_counts


def counts_to_cpm(counts: np.ndarray) -> np.ndarray:
    total = float(counts.sum())
    return (counts * (1e6 / total)) if total > 0 else np.zeros_like(counts, dtype=np.float64)


def build_consensus_peaks(
    per_tp_tables: dict[str, pd.DataFrame],
    min_total_counts: int = CONSENSUS_MIN_TOTAL_COUNTS,
) -> pd.DataFrame:
    """Merge overlapping GRCh38 peaks across passing timepoints and sum SC/HC counts."""
    all_rows = []
    for tp, df in per_tp_tables.items():
        sub = df[["chrom", "start", "end", "sc_count", "hc_count"]].copy()
        sub["timepoint"] = tp
        all_rows.append(sub)
    combined = pd.concat(all_rows, ignore_index=True)

    merged_records = []
    for chrom, grp in combined.groupby("chrom", sort=True):
        grp_sorted = grp.sort_values(["start", "end"]).reset_index(drop=True)
        starts = grp_sorted["start"].to_numpy()
        ends = grp_sorted["end"].to_numpy()
        sc_c = grp_sorted["sc_count"].to_numpy()
        hc_c = grp_sorted["hc_count"].to_numpy()

        cur_s, cur_e = int(starts[0]), int(ends[0])
        cur_sc, cur_hc = float(sc_c[0]), float(hc_c[0])
        cur_n = 1
        for i in range(1, len(grp_sorted)):
            s, e = int(starts[i]), int(ends[i])
            if s < cur_e:
                if e > cur_e:
                    cur_e = e
                cur_sc += float(sc_c[i])
                cur_hc += float(hc_c[i])
                cur_n += 1
            else:
                merged_records.append((chrom, cur_s, cur_e, cur_sc, cur_hc, cur_n))
                cur_s, cur_e = s, e
                cur_sc, cur_hc = float(sc_c[i]), float(hc_c[i])
                cur_n = 1
        merged_records.append((chrom, cur_s, cur_e, cur_sc, cur_hc, cur_n))

    cons = pd.DataFrame(
        merged_records,
        columns=["chrom", "start", "end", "sc_count", "hc_count", "n_source_peaks"],
    )
    cons["sc_cpm"] = counts_to_cpm(cons["sc_count"].to_numpy())
    cons["hc_cpm"] = counts_to_cpm(cons["hc_count"].to_numpy())
    keep = (cons["sc_count"] + cons["hc_count"]) >= min_total_counts
    cons = cons[keep].reset_index(drop=True)
    cons["mid"] = (cons["start"] + cons["end"]) // 2
    cons["win_start"] = cons["mid"] - SEQ_LEN // 2
    cons["win_end"] = cons["win_start"] + SEQ_LEN
    return cons


def extract_windows(df: pd.DataFrame, fasta_path: Path) -> tuple[pd.DataFrame, list[str]]:
    """Extract 1,000 bp GRCh38 sequences, filtering out-of-bounds and high-N windows."""
    fa = Fasta(str(fasta_path), sequence_always_upper=True)
    chrom_lens = {k: len(fa[k]) for k in fa.keys()}

    kept_idx: list[int] = []
    seqs: list[str] = []
    for i, r in enumerate(df.itertuples(index=False)):
        clen = chrom_lens.get(r.chrom, 0)
        if r.win_start < 0 or r.win_end > clen:
            continue
        seq = str(fa[r.chrom][r.win_start:r.win_end])
        if len(seq) != SEQ_LEN:
            continue
        n_frac = (seq.count("N") + seq.count("n")) / SEQ_LEN
        if n_frac > MAX_N_FRAC:
            continue
        kept_idx.append(i)
        seqs.append(seq)
    return df.iloc[kept_idx].reset_index(drop=True), seqs


def predict_planb_ensemble(
    seqs: list[str],
    checkpoints: list[tuple[str, Path]],
    device: str,
    batch_size: int = 256,
) -> tuple[np.ndarray, dict[str, float]]:
    """Predict strand-averaged, 3-seed ensemble accessibility in linear space."""
    models = []
    val_losses: dict[str, float] = {}
    for label, ckpt_path in checkpoints:
        ckpt = torch.load(ckpt_path, map_location=device, weights_only=False)
        model = SmallCNN(n_out=len(POPS)).to(device)
        model.load_state_dict(ckpt["state_dict"])
        model.eval()
        models.append(model)
        val_losses[label] = float(ckpt.get("val_loss", float("nan")))

    n = len(seqs)
    preds = np.zeros((n, len(POPS)), dtype=np.float64)
    with torch.no_grad():
        for start in range(0, n, batch_size):
            batch_seqs = seqs[start:start + batch_size]
            x_fwd = encode_sequences_one_hot(batch_seqs, SEQ_LEN)
            x_rc = x_fwd[:, ::-1, ::-1].copy()
            t_fwd = torch.from_numpy(x_fwd).to(device, non_blocking=True)
            t_rc = torch.from_numpy(x_rc).to(device, non_blocking=True)

            lin_sum = np.zeros((len(batch_seqs), len(POPS)), dtype=np.float64)
            for model in models:
                y_log = 0.5 * (model(t_fwd) + model(t_rc)).cpu().numpy()
                lin_sum += np.expm1(np.clip(y_log, 0.0, None))
            preds[start:start + len(batch_seqs)] = lin_sum / len(models)

    return preds.astype(np.float32), val_losses


def paired_bootstrap_delta_ci(
    main_x: np.ndarray,
    ctrl_x: np.ndarray,
    y: np.ndarray,
    rng: np.random.Generator,
    n_boot: int = C.N_BOOTSTRAP,
    device: str | None = None,
) -> dict[str, object]:
    """Paired bootstrap CI for delta_rho = rho(main, y) - |rho(ctrl, y)| on GPU/CPU."""
    dev = ST.valj_enhet(device)
    m_t = torch.as_tensor(np.ascontiguousarray(main_x, dtype=np.float64), device=dev)
    c_t = torch.as_tensor(np.ascontiguousarray(ctrl_x, dtype=np.float64), device=dev)
    y_t = torch.as_tensor(np.ascontiguousarray(y, dtype=np.float64), device=dev)
    n = y_t.numel()

    point_main = spearman(main_x, y)
    point_ctrl = spearman(ctrl_x, y)
    point_delta = point_main - abs(point_ctrl)

    deltas = np.empty(n_boot, dtype=np.float64)
    for i in range(n_boot):
        idx = torch.as_tensor(rng.integers(0, n, n), device=dev)
        ry = ST.rangordna(y_t[idx])
        r_m = ST._pearson(ST.rangordna(m_t[idx]), ry).item()
        r_c = ST._pearson(ST.rangordna(c_t[idx]), ry).item()
        deltas[i] = r_m - abs(r_c)
    lo, hi = float(np.nanpercentile(deltas, 2.5)), float(np.nanpercentile(deltas, 97.5))
    return {
        "delta_rho": round(float(point_delta), 4),
        "ci95": [round(lo, 4), round(hi, 4)],
        "beats_control": bool(lo > 0.0),
    }


def evaluate_transfer(
    pred_linear: np.ndarray,
    meas_sc_cpm: np.ndarray,
    meas_hc_cpm: np.ndarray,
    seqs: list[str],
    seed: int = C.RANDOM_SEED,
    n_boot: int = C.N_BOOTSTRAP,
    device: str | None = None,
) -> dict[str, object]:
    """Compute H1_TRANSFER and H2_CONTROLS on a peak set (exact tie-aware GPU bootstrap)."""
    dev = ST.valj_enhet(device)
    p = {pop: pred_linear[:, i] for i, pop in enumerate(POPS)}
    meas = log_ratio(meas_sc_cpm, meas_hc_cpm)
    main_x = log_ratio(p["P1SC"], p["P1HC"])

    rng = np.random.default_rng(seed)
    perm_meas = meas.copy()
    rng.shuffle(perm_meas)

    arms = {
        "main_SC_vs_HC": main_x,
        "control_naive_mean": norm(p["P1SC"] + p["P1HC"]),
        "control_wrong_contrast_P21c_vs_P21u": log_ratio(p["P21cSC"], p["P21uSC"]),
        "control_gc_content": gc_fraction(seqs),
    }

    arm_stats: dict[str, dict[str, object]] = {}
    for name, x in arms.items():
        rho = spearman(x, meas)
        vals = ST.bootstrap(x, meas, rng, n_boot=n_boot, enhet=dev)
        lo, hi = float(np.nanpercentile(vals, 2.5)), float(np.nanpercentile(vals, 97.5))
        arm_stats[name] = {
            "spearman_rho": round(rho, 4),
            "ci95": [round(lo, 4), round(hi, 4)],
        }

    perm_rho = spearman(main_x, perm_meas)
    perm_vals = ST.bootstrap(main_x, perm_meas, rng, n_boot=n_boot, enhet=dev)
    perm_lo = float(np.nanpercentile(perm_vals, 2.5))
    perm_hi = float(np.nanpercentile(perm_vals, 97.5))
    arm_stats["control_permuted_labels"] = {
        "spearman_rho": round(perm_rho, 4),
        "ci95": [round(perm_lo, 4), round(perm_hi, 4)],
    }

    paired: dict[str, dict[str, object]] = {}
    for ctrl_name in (
        "control_naive_mean",
        "control_wrong_contrast_P21c_vs_P21u",
        "control_gc_content",
    ):
        paired[ctrl_name] = paired_bootstrap_delta_ci(
            main_x, arms[ctrl_name], meas, rng, n_boot=n_boot, device=dev
        )

    # Paired bootstrap against permuted labels (same resampled peak indices)
    m_t = torch.as_tensor(np.ascontiguousarray(main_x, dtype=np.float64), device=dev)
    y_t = torch.as_tensor(np.ascontiguousarray(meas, dtype=np.float64), device=dev)
    py_t = torch.as_tensor(np.ascontiguousarray(perm_meas, dtype=np.float64), device=dev)
    n = y_t.numel()
    perm_deltas = np.empty(n_boot, dtype=np.float64)
    for i in range(n_boot):
        idx = torch.as_tensor(rng.integers(0, n, n), device=dev)
        rm = ST.rangordna(m_t[idx])
        r_m = ST._pearson(rm, ST.rangordna(y_t[idx])).item()
        r_p = ST._pearson(rm, ST.rangordna(py_t[idx])).item()
        perm_deltas[i] = r_m - abs(r_p)
    p_lo = float(np.nanpercentile(perm_deltas, 2.5))
    p_hi = float(np.nanpercentile(perm_deltas, 97.5))
    paired["control_permuted_labels"] = {
        "delta_rho": round(float(arm_stats["main_SC_vs_HC"]["spearman_rho"] - abs(perm_rho)), 4),
        "ci95": [round(p_lo, 4), round(p_hi, 4)],
        "beats_control": bool(p_lo > 0.0),
    }

    main_rho = float(arm_stats["main_SC_vs_HC"]["spearman_rho"])
    main_lo = float(arm_stats["main_SC_vs_HC"]["ci95"][0])
    h1_pass = (main_rho >= 0.20) and (main_lo > 0.15)
    h2_pass = all(bool(v["beats_control"]) for v in paired.values())

    return {
        "n_peaks": int(len(meas)),
        "arms": arm_stats,
        "paired_bootstrap_vs_controls": paired,
        "H1_TRANSFER": h1_pass,
        "H2_CONTROLS": h2_pass,
    }


def count_motif_hits_batched(
    seqs: list[str],
    lo: np.ndarray,
    thr: float,
    device: str | None = None,
    batch_size: int = 4096,
) -> np.ndarray:
    """Vectorized batched GPU PWM hit counter, exact match to otoswitch.motifscan.scan."""
    n = len(seqs)
    if n == 0:
        return np.zeros(0, dtype=np.int32)
    w = lo.shape[1]
    seq_len = len(seqs[0])
    if seq_len < w:
        return np.zeros(n, dtype=np.int32)
    dev = ST.valj_enhet(device)
    weights = torch.from_numpy(
        np.stack([lo, reverse_complement_pwm(lo)]).astype(np.float32)
    ).to(dev)
    out = np.zeros(n, dtype=np.int32)

    with torch.no_grad():
        for start in range(0, n, batch_size):
            chunk = seqs[start:start + batch_size]
            x = encode_sequences_one_hot(chunk, seq_len=seq_len)
            # A position is invalid (non-ACGT) iff sum across 4 bases == 0
            bad = (x.sum(axis=1) == 0).astype(np.int32)
            cs = np.concatenate(
                [np.zeros((bad.shape[0], 1), dtype=np.int32), np.cumsum(bad, axis=1)],
                axis=1,
            )
            n_pos = seq_len - w + 1
            invalid = (cs[:, w:w + n_pos] - cs[:, :n_pos]) > 0

            scores = torch.nn.functional.conv1d(
                torch.from_numpy(x).to(dev, non_blocking=True), weights
            ).cpu().numpy()
            # Same coordinate hit on both strands counts once (matches motifscan.scan)
            hit_any = ((scores[:, 0, :] >= thr) | (scores[:, 1, :] >= thr)) & ~invalid
            out[start:start + len(chunk)] = hit_any.sum(axis=1).astype(np.int32)
    return out


def evaluate_motif_conservation(
    seqs: list[str],
    meas_sc_vs_hc: np.ndarray,
    pred_sc_vs_hc: np.ndarray,
    motif_specs: dict[str, tuple[str, Path]] = MOTIF_SPECS,
    device: str | None = None,
) -> dict[str, object]:
    """Evaluate H3_MOTIF_CONSERVATION on top 10% SC-biased vs top 10% HC-biased human peaks."""
    p90 = float(np.percentile(meas_sc_vs_hc, 90))
    p10 = float(np.percentile(meas_sc_vs_hc, 10))
    sc_idx = np.flatnonzero(meas_sc_vs_hc >= p90)
    hc_idx = np.flatnonzero(meas_sc_vs_hc <= p10)

    raw_rows: list[dict[str, object]] = []
    pvals: list[float] = []

    for motif_name, (family, path) in motif_specs.items():
        pfm = json.loads(path.read_text())["pfm"]
        lo = pwm_logodds(pfm)
        thr = MOTIF_FRAC_OF_MAX * float(lo.max(axis=0).sum())
        counts = count_motif_hits_batched(seqs, lo, thr, device=device)
        present = counts > 0

        sc_pos = int(present[sc_idx].sum())
        sc_neg = int(len(sc_idx) - sc_pos)
        hc_pos = int(present[hc_idx].sum())
        hc_neg = int(len(hc_idx) - hc_pos)

        odds_ratio, p_fisher = stats.fisher_exact([[sc_pos, sc_neg], [hc_pos, hc_neg]])
        _, p_mwu = stats.mannwhitneyu(
            counts[sc_idx], counts[hc_idx], alternative="two-sided"
        )
        rho_pred = spearman(counts, pred_sc_vs_hc)
        rho_meas = spearman(counts, meas_sc_vs_hc)

        pvals.append(float(p_fisher))
        raw_rows.append(
            {
                "motif": motif_name,
                "family": family,
                "sc_frac": round(sc_pos / max(len(sc_idx), 1), 4),
                "hc_frac": round(hc_pos / max(len(hc_idx), 1), 4),
                "sc_mean_hits": round(float(counts[sc_idx].mean()), 4),
                "hc_mean_hits": round(float(counts[hc_idx].mean()), 4),
                "odds_ratio_sc_vs_hc": round(float(odds_ratio), 4),
                "fisher_p": float(p_fisher),
                "mwu_p": float(p_mwu),
                "spearman_vs_pred_sc_hc": round(rho_pred, 4),
                "spearman_vs_meas_sc_hc": round(rho_meas, 4),
            }
        )

    fdrs = benjamini_hochberg(pvals)
    motifs_out: dict[str, dict[str, object]] = {}
    for row, fdr in zip(raw_rows, fdrs, strict=True):
        row["fisher_fdr"] = float(fdr)
        motifs_out[str(row["motif"])] = row

    sox_pass = any(
        (motifs_out[m]["odds_ratio_sc_vs_hc"] > 1.2) and (motifs_out[m]["fisher_fdr"] < 0.01)
        for m in ("SOX2", "SOX9")
        if m in motifs_out
    )
    atoh1_pass = (
        "ATOH1" in motifs_out
        and (motifs_out["ATOH1"]["odds_ratio_sc_vs_hc"] < 0.83)
        and (motifs_out["ATOH1"]["fisher_fdr"] < 0.01)
    )
    return {
        "n_sc_top10": int(len(sc_idx)),
        "n_hc_top10": int(len(hc_idx)),
        "p90_threshold": round(p90, 4),
        "p10_threshold": round(p10, 4),
        "motifs": motifs_out,
        "sox_conserved_sc": bool(sox_pass),
        "atoh1_conserved_hc": bool(atoh1_pass),
        "H3_MOTIF_CONSERVATION": bool(sox_pass and atoh1_pass),
    }


def compute_verdict(h1: bool, h2: bool, h3: bool) -> str:
    if h1 and h2 and h3:
        return "PASS"
    if h3:
        return "PARTIAL"
    return "FAIL"


def check_inputs(data_dir: Path, genome_path: Path) -> list[str]:
    missing: list[str] = []
    for _, p in CHECKPOINTS:
        if not p.exists():
            missing.append(str(p))
    for _, (_, p) in MOTIF_SPECS.items():
        if not p.exists():
            missing.append(str(p))
    for fname in TIMEPOINT_FILES.values():
        fpath = data_dir / fname
        if not fpath.exists():
            missing.append(str(fpath))
    if not genome_path.exists():
        missing.append(str(genome_path))
    return missing


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data-dir", type=Path, default=DEFAULT_DATA_DIR)
    ap.add_argument("--genome", type=Path, default=DEFAULT_GENOME)
    ap.add_argument("--batch-size", type=int, default=256)
    ap.add_argument("--n-boot", type=int, default=C.N_BOOTSTRAP)
    ap.add_argument(
        "--dry-run",
        action="store_true",
        help="Check inputs, checkpoints, and motifs without running full inference.",
    )
    args = ap.parse_args()

    missing = check_inputs(args.data_dir, args.genome)
    if args.dry_run:
        print(f"AP2 dry-run (prereg commit {PREREG_COMMIT}, genome {GENOME_BUILD})")
        print(f"  checkpoints: {len(CHECKPOINTS)} configured")
        print(f"  motifs:      {len(MOTIF_SPECS)} configured")
        print(f"  data_dir:    {args.data_dir}")
        print(f"  genome:      {args.genome}")
        if missing:
            print(f"  MISSING ({len(missing)}):")
            for m in missing:
                print(f"    - {m}")
            return 1
        print("  All required files present. Ready for full run.")
        return 0

    if missing:
        print("Missing required input files:")
        for m in missing:
            print(f"  - {m}")
        return 1

    device = "cuda" if torch.cuda.is_available() else "cpu"
    print(f"Running AP2 human transfer on device={device} (genome={GENOME_BUILD})")

    manifest = write_sha256_manifest(args.data_dir, list(TIMEPOINT_FILES.values()))

    per_tp_meta: dict[str, dict[str, object]] = {}
    per_tp_tables: dict[str, pd.DataFrame] = {}
    per_tp_marker_tables: dict[str, pd.DataFrame] = {}

    for tp, fname in TIMEPOINT_FILES.items():
        print(f"\n[{tp}] Loading {fname} ...")
        sample = load_multiome_h5(args.data_dir / fname, tp)
        ann = annotate_sc_hc_rna_only(sample, seed=C.RANDOM_SEED)
        print(
            f"  QC cells={ann['n_cells_qc']}/{ann['n_cells_total']} | "
            f"HC={ann['n_hc']} (clusters {ann['hc_clusters']}) | "
            f"SC={ann['n_sc']} (clusters {ann['sc_clusters']}) | "
            f"gate={'PASS' if ann['passes_cell_gate'] else 'FAIL'} | "
            f"marker-gated HC={ann['n_marker_hc']}, SC={ann['n_marker_sc']}"
        )
        per_tp_meta[tp] = {
            "file": fname,
            "genomes": sample.genomes,
            "n_cells_total": ann["n_cells_total"],
            "n_cells_qc": ann["n_cells_qc"],
            "n_peaks_raw": int(len(sample.peak_names)),
            "n_hc": ann["n_hc"],
            "n_sc": ann["n_sc"],
            "hc_clusters": ann["hc_clusters"],
            "sc_clusters": ann["sc_clusters"],
            "passes_cell_gate": ann["passes_cell_gate"],
            "n_marker_hc": ann["n_marker_hc"],
            "n_marker_sc": ann["n_marker_sc"],
            "clusters": ann["clusters"],
        }

        parsed = parse_peaks(sample.peak_names)
        if ann["passes_cell_gate"]:
            sc_c, hc_c = pseudobulk_counts(sample.atac, ann["sc_mask"], ann["hc_mask"])
            tbl = parsed.copy()
            tbl["sc_count"] = sc_c[parsed["peak_idx"].to_numpy()]
            tbl["hc_count"] = hc_c[parsed["peak_idx"].to_numpy()]
            tbl["sc_cpm"] = counts_to_cpm(tbl["sc_count"].to_numpy())
            tbl["hc_cpm"] = counts_to_cpm(tbl["hc_count"].to_numpy())
            per_tp_tables[tp] = tbl

        if ann["n_marker_hc"] >= MIN_HC_CELLS and ann["n_marker_sc"] >= MIN_SC_CELLS:
            msc, mhc = pseudobulk_counts(
                sample.atac, ann["marker_sc_mask"], ann["marker_hc_mask"]
            )
            mtbl = parsed.copy()
            mtbl["sc_count"] = msc[parsed["peak_idx"].to_numpy()]
            mtbl["hc_count"] = mhc[parsed["peak_idx"].to_numpy()]
            mtbl["sc_cpm"] = counts_to_cpm(mtbl["sc_count"].to_numpy())
            mtbl["hc_cpm"] = counts_to_cpm(mtbl["hc_count"].to_numpy())
            per_tp_marker_tables[tp] = mtbl

    if not per_tp_tables:
        print("ERROR: No timepoints passed the minimum SC/HC cell-count gate.")
        return 1

    # Primary: pooled non-overlapping consensus peaks across passing timepoints
    print(f"\nBuilding pooled GRCh38 consensus peaks across {sorted(per_tp_tables)} ...")
    cons_raw = build_consensus_peaks(per_tp_tables, min_total_counts=CONSENSUS_MIN_TOTAL_COUNTS)
    cons, cons_seqs = extract_windows(cons_raw, args.genome)
    print(f"  Consensus windows retained: {len(cons)} (from {len(cons_raw)} pre-sequence filter)")

    print("Running 3-seed Plan B CNN ensemble (forward + reverse complement) ...", flush=True)
    pred_cons, val_losses = predict_planb_ensemble(
        cons_seqs, CHECKPOINTS, device=device, batch_size=args.batch_size
    )
    print("Evaluating H1_TRANSFER and H2_CONTROLS on GPU ...", flush=True)
    primary_eval = evaluate_transfer(
        pred_cons,
        cons["sc_cpm"].to_numpy(),
        cons["hc_cpm"].to_numpy(),
        cons_seqs,
        seed=C.RANDOM_SEED,
        n_boot=args.n_boot,
        device=device,
    )

    meas_cons = log_ratio(cons["sc_cpm"].to_numpy(), cons["hc_cpm"].to_numpy())
    p_cons = {pop: pred_cons[:, i] for i, pop in enumerate(POPS)}
    pred_cons_contrast = log_ratio(p_cons["P1SC"], p_cons["P1HC"])

    print("Running H3_MOTIF_CONSERVATION batched GPU PWM scan ...", flush=True)
    motif_eval = evaluate_motif_conservation(
        cons_seqs,
        meas_cons,
        pred_cons_contrast,
        motif_specs=MOTIF_SPECS,
        device=device,
    )

    # Secondary: per-timepoint native peak replication
    per_tp_eval: dict[str, dict[str, object]] = {}
    for tp, tbl in per_tp_tables.items():
        print(f"Running per-timepoint replication [{tp}] ...", flush=True)
        sub = tbl[(tbl["sc_count"] + tbl["hc_count"]) >= TIMEPOINT_MIN_TOTAL_COUNTS].copy()
        sub["mid"] = (sub["start"] + sub["end"]) // 2
        sub["win_start"] = sub["mid"] - SEQ_LEN // 2
        sub["win_end"] = sub["win_start"] + SEQ_LEN
        sub_ok, sub_seqs = extract_windows(sub, args.genome)
        pred_tp, _ = predict_planb_ensemble(
            sub_seqs, CHECKPOINTS, device=device, batch_size=args.batch_size
        )
        per_tp_eval[tp] = evaluate_transfer(
            pred_tp,
            sub_ok["sc_cpm"].to_numpy(),
            sub_ok["hc_cpm"].to_numpy(),
            sub_seqs,
            seed=C.RANDOM_SEED,
            n_boot=args.n_boot,
            device=device,
        )

    # Sensitivity: cluster-free marker-gated consensus
    marker_sensitivity: dict[str, object] | None = None
    if per_tp_marker_tables:
        print("Running cluster-free marker-gated sensitivity check ...", flush=True)
        mcons_raw = build_consensus_peaks(
            per_tp_marker_tables, min_total_counts=CONSENSUS_MIN_TOTAL_COUNTS
        )
        mcons, mcons_seqs = extract_windows(mcons_raw, args.genome)
        pred_m, _ = predict_planb_ensemble(
            mcons_seqs, CHECKPOINTS, device=device, batch_size=args.batch_size
        )
        marker_sensitivity = evaluate_transfer(
            pred_m,
            mcons["sc_cpm"].to_numpy(),
            mcons["hc_cpm"].to_numpy(),
            mcons_seqs,
            seed=C.RANDOM_SEED,
            n_boot=args.n_boot,
            device=device,
        )

    h1 = bool(primary_eval["H1_TRANSFER"])
    h2 = bool(primary_eval["H2_CONTROLS"])
    h3 = bool(motif_eval["H3_MOTIF_CONSERVATION"])
    verdict = compute_verdict(h1, h2, h3)

    print("\n" + "=" * 72)
    print(f"AP2 HUMAN FETAL COCHLEAR TRANSFER — VERDICT: {verdict}")
    print("=" * 72)
    for arm_name, st in primary_eval["arms"].items():
        print(f"  {arm_name:40s} rho={st['spearman_rho']:+.4f}  CI={st['ci95']}")
    print(f"  H1_TRANSFER:           {'PASS' if h1 else 'FAIL'}")
    print(f"  H2_CONTROLS:           {'PASS' if h2 else 'FAIL'}")
    print(f"  H3_MOTIF_CONSERVATION: {'PASS' if h3 else 'FAIL'}")

    out = {
        "experiment": "AP2_human_fetal_cochlear_cross_species_transfer",
        "study_accession": STUDY_ACCESSION,
        "developmental_stage_caveat": (
            "PCW 11-16 is fetal/permissive human cochlea, NOT adult human. "
            "Tests cross-species sequence-grammar transfer, not adult epigenetic lock-in."
        ),
        "prereg_commit": PREREG_COMMIT,
        "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
        "git_commit": git_commit(),
        "genome_build": GENOME_BUILD,
        "training_genome_build": C.GENOME_BUILD,
        "contains_alphagenome_output": False,
        "device": device,
        "ensemble_checkpoints": [
            {"seed": label, "path": str(p.relative_to(ROOT)), "val_loss": val_losses[label]}
            for label, p in CHECKPOINTS
        ],
        "data_sha256_manifest": manifest,
        "timepoints": per_tp_meta,
        "passing_timepoints": sorted(per_tp_tables),
        "primary_consensus": primary_eval,
        "motif_conservation": motif_eval,
        "per_timepoint_replication": per_tp_eval,
        "marker_gated_sensitivity": marker_sensitivity,
        "prereg_criteria": {
            "H1_TRANSFER": h1,
            "H2_CONTROLS": h2,
            "H3_MOTIF_CONSERVATION": h3,
        },
        "verdict": verdict,
    }

    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    out_path = C.RESULTS / f"ap2_human_transfer_{stamp}.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nSaved provenance JSON: {out_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
