"""Hermetic unit tests for scripts/ap2_human_transfer.py (Rule 15).

All tests construct synthetic inputs in tmp_path and never depend on gitignored
downloads (E-MTAB-16331 or hg38.fa).
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import ap2_human_transfer as ap2  # noqa: E402


def _write_synthetic_multiome_h5(path: Path, genome: str = "GRCh38") -> None:
    """Create a minimal valid 10x Multiome HDF5 file with RNA + Peaks."""
    genes = ["ATOH1", "POU4F3", "MYO7A", "SOX2", "EPCAM"]
    peaks = ["chr1:1000-2000", "chr1:1500-2500", "chrX:5000-6000", "GL000194.1:10-500"]
    fnames = np.array(genes + peaks, dtype="S32")
    ftypes = np.array(["Gene Expression"] * len(genes) + ["Peaks"] * len(peaks), dtype="S16")
    genomes = np.array([genome] * len(fnames), dtype="S16")
    barcodes = np.array([f"CELL{i}-1" for i in range(4)], dtype="S16")

    mat = sparse.csc_matrix(
        np.array(
            [
                [5, 0, 0, 1],  # ATOH1
                [4, 0, 0, 0],  # POU4F3
                [3, 0, 0, 0],  # MYO7A
                [0, 6, 5, 0],  # SOX2
                [1, 4, 3, 0],  # EPCAM
                [10, 2, 1, 0],  # peak 0
                [8, 1, 0, 0],   # peak 1
                [0, 9, 7, 1],   # peak 2
                [1, 1, 1, 1],   # unplaced contig peak
            ],
            dtype=np.int32,
        )
    )
    with h5py.File(path, "w") as f:
        m = f.create_group("matrix")
        m.create_dataset("barcodes", data=barcodes)
        m.create_dataset("data", data=mat.data)
        m.create_dataset("indices", data=mat.indices)
        m.create_dataset("indptr", data=mat.indptr)
        m.create_dataset("shape", data=np.array(mat.shape, dtype=np.int32))
        feat = m.create_group("features")
        feat.create_dataset("name", data=fnames)
        feat.create_dataset("feature_type", data=ftypes)
        feat.create_dataset("genome", data=genomes)


def test_load_multiome_h5_and_genome_guard(tmp_path: Path) -> None:
    ok_path = tmp_path / "ok.h5"
    _write_synthetic_multiome_h5(ok_path, genome="GRCh38")
    sample = ap2.load_multiome_h5(ok_path, "SYN")
    assert sample.genomes == ["GRCh38"]
    assert sample.rna.shape == (4, 5)
    assert sample.atac.shape == (4, 4)

    bad_path = tmp_path / "bad.h5"
    _write_synthetic_multiome_h5(bad_path, genome="mm10")
    with pytest.raises(ValueError, match="GRCh38"):
        ap2.load_multiome_h5(bad_path, "BAD")


def test_parse_peaks_and_consensus_merging() -> None:
    parsed = ap2.parse_peaks(
        np.array(["chr1:1000-2000", "chr1:1500-2500", "chrX:5000-6000", "GL000194.1:10-500"])
    )
    assert list(parsed["chrom"]) == ["chr1", "chr1", "chrX"]

    tp1 = pd.DataFrame(
        {
            "chrom": ["chr1", "chrX"],
            "start": [1000, 5000],
            "end": [2000, 6000],
            "sc_count": [10.0, 2.0],
            "hc_count": [5.0, 1.0],
        }
    )
    tp2 = pd.DataFrame(
        {
            "chrom": ["chr1", "chr1"],
            "start": [1500, 10000],
            "end": [2500, 11000],
            "sc_count": [8.0, 20.0],
            "hc_count": [4.0, 0.0],
        }
    )
    cons = ap2.build_consensus_peaks({"TP1": tp1, "TP2": tp2}, min_total_counts=10)
    # chr1:1000-2000 and chr1:1500-2500 merge into chr1:1000-2500 (sc=18, hc=9)
    # chrX:5000-6000 has total=3 < 10 -> filtered out
    assert len(cons) == 2
    row0 = cons.iloc[0]
    assert (row0["chrom"], row0["start"], row0["end"]) == ("chr1", 1000, 2500)
    assert row0["sc_count"] == pytest.approx(18.0)
    assert row0["hc_count"] == pytest.approx(9.0)
    assert row0["win_end"] - row0["win_start"] == ap2.SEQ_LEN


def test_encode_sequences_one_hot_and_gc() -> None:
    seqs = ["ACGTN" + "A" * (ap2.SEQ_LEN - 5), "GCGC" * (ap2.SEQ_LEN // 4)]
    enc = ap2.encode_sequences_one_hot(seqs, seq_len=ap2.SEQ_LEN)
    assert enc.shape == (2, 4, ap2.SEQ_LEN)
    # Base 0 = A, 1 = C, 2 = G, 3 = T, 4 = N (all zero)
    assert enc[0, :, 0].tolist() == [1.0, 0.0, 0.0, 0.0]
    assert enc[0, :, 1].tolist() == [0.0, 1.0, 0.0, 0.0]
    assert enc[0, :, 2].tolist() == [0.0, 0.0, 1.0, 0.0]
    assert enc[0, :, 3].tolist() == [0.0, 0.0, 0.0, 1.0]
    assert enc[0, :, 4].tolist() == [0.0, 0.0, 0.0, 0.0]

    gc = ap2.gc_fraction(seqs)
    assert gc[0] == pytest.approx(2.0 / ap2.SEQ_LEN)
    assert gc[1] == pytest.approx(1.0)


def test_extract_windows_filters_bounds_and_ns(tmp_path: Path) -> None:
    fa_path = tmp_path / "syn.fa"
    seq_chr1 = "A" * 2000 + "N" * 500 + "C" * 1500
    fa_path.write_text(f">chr1\n{seq_chr1}\n")

    df = pd.DataFrame(
        {
            "chrom": ["chr1", "chr1", "chr1"],
            "win_start": [0, 1800, -100],
            "win_end": [1000, 2800, 900],
        }
    )
    kept, seqs = ap2.extract_windows(df, fa_path)
    # Row 0: clean A*1000 -> kept
    # Row 1: 500 Ns (50% > 10%) -> dropped
    # Row 2: negative start -> dropped
    assert len(kept) == 1
    assert len(seqs) == 1
    assert seqs[0] == "A" * 1000


def test_evaluate_transfer_and_paired_bootstrap() -> None:
    rng = np.random.default_rng(42)
    n = 400
    signal = rng.normal(size=n)
    # Construct measured SC/HC CPM driven by signal
    sc_cpm = np.exp(signal)
    hc_cpm = np.exp(-signal)
    # Construct predictions where P1SC/P1HC matches signal cleanly, P21c/P21u is noise
    pred = np.column_stack(
        [
            np.exp(0.9 * signal + 0.2 * rng.normal(size=n)),   # P1SC
            np.exp(-0.9 * signal + 0.2 * rng.normal(size=n)),  # P1HC
            np.exp(0.2 * rng.normal(size=n)),                  # P21cSC
            np.exp(0.2 * rng.normal(size=n)),                  # P21uSC
        ]
    ).astype(np.float32)
    bases = np.array(list("ACGT"))
    seqs = [
        "".join(bases[rng.integers(0, 4, size=ap2.SEQ_LEN)])
        for _ in range(n)
    ]

    res = ap2.evaluate_transfer(pred, sc_cpm, hc_cpm, seqs, seed=42, n_boot=200)
    assert res["H1_TRANSFER"] is True
    assert res["H2_CONTROLS"] is True
    assert res["arms"]["main_SC_vs_HC"]["spearman_rho"] > 0.8


def test_evaluate_motif_conservation_synthetic(tmp_path: Path) -> None:
    # Build two synthetic JASPAR-style PFMs: SOX2 = "AACAAT", ATOH1 = "CAGCTG"
    def make_pfm(consensus: str) -> dict[str, list[float]]:
        pfm = {b: [1.0] * len(consensus) for b in "ACGT"}
        for i, ch in enumerate(consensus):
            pfm[ch][i] = 100.0
        return pfm

    sox_path = tmp_path / "SOX2.json"
    atoh_path = tmp_path / "ATOH1.json"
    sox_path.write_text(json.dumps({"pfm": make_pfm("AACAAT")}))
    atoh_path.write_text(json.dumps({"pfm": make_pfm("CAGCTG")}))

    # 200 synthetic 100 bp sequences: top 10% SC have AACAAT, bottom 10% HC have CAGCTG
    seqs = []
    meas = np.linspace(-2.0, 2.0, 200)
    for val in meas:
        if val >= np.percentile(meas, 90):
            seqs.append("G" * 40 + "AACAAT" + "G" * 54)
        elif val <= np.percentile(meas, 10):
            seqs.append("T" * 40 + "CAGCTG" + "T" * 54)
        else:
            seqs.append("CG" * 50)

    res = ap2.evaluate_motif_conservation(
        seqs,
        meas,
        meas,
        motif_specs={"SOX2": ("SOX", sox_path), "ATOH1": ("ATOH1", atoh_path)},
        device="cpu",
    )
    assert res["sox_conserved_sc"] is True
    assert res["atoh1_conserved_hc"] is True
    assert res["H3_MOTIF_CONSERVATION"] is True
    assert ap2.compute_verdict(True, True, True) == "PASS"
    assert ap2.compute_verdict(False, True, True) == "PARTIAL"
    assert ap2.compute_verdict(False, False, False) == "FAIL"


def test_check_inputs_detects_missing(tmp_path: Path) -> None:
    missing = ap2.check_inputs(tmp_path / "no_data", tmp_path / "no_genome.fa")
    # Must report at least the 3 H5 files + 1 genome FASTA missing
    assert len(missing) >= 4
    assert any("PCW14_matrix.h5" in m for m in missing)
    assert any("no_genome.fa" in m for m in missing)


def test_write_sha256_manifest(tmp_path: Path) -> None:
    f = tmp_path / "dummy.h5"
    f.write_bytes(b"hello world")
    manifest = ap2.write_sha256_manifest(tmp_path, ["dummy.h5", "missing.h5"])
    assert "dummy.h5" in manifest
    assert "missing.h5" not in manifest
    assert (tmp_path / "SHA256SUMS.json").exists()


def test_batched_motif_counts_exact_match_to_reference() -> None:
    """Rule 14.3: batched GPU/CPU hit counter must match otoswitch.motifscan.scan exactly."""
    from otoswitch.motifscan import scan as ref_scan

    pfm = json.loads((ROOT / "data" / "motifs" / "SOX2_MA0143.5.json").read_text())["pfm"]
    lo = ap2.pwm_logodds(pfm)
    thr = ap2.MOTIF_FRAC_OF_MAX * float(lo.max(axis=0).sum())

    rng = np.random.default_rng(123)
    alphabet = np.array(list("ACGTACGTACGTN"))
    seqs = ["".join(alphabet[rng.integers(0, len(alphabet), size=120)]) for _ in range(30)]
    ref_counts = np.array([len(h) for h in ref_scan(seqs, lo, thr, device="cpu")], dtype=np.int32)
    fast_counts = ap2.count_motif_hits_batched(seqs, lo, thr, device="cpu", batch_size=7)
    assert np.array_equal(fast_counts, ref_counts)
