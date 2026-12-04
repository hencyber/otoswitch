"""Hermetic CI-safe tests for scripts/regen_grammar.py (Rule 15)."""

from __future__ import annotations

import sys
from collections import Counter
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from pyfaidx import Fasta

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import regen_grammar as rg  # noqa: E402


def _dinuc_counts(seq: str) -> Counter[str]:
    return Counter(seq[i : i + 2] for i in range(len(seq) - 1))


def test_dinuc_shuffle_preserves_exact_1mer_and_2mer_counts() -> None:
    rng = np.random.default_rng(123)
    seq = "ACGTACGTCCGGTTAAGGTCAGACTCAATTGTTCGATCGATCG" * 6
    shuf = rg.dinuc_shuffle(seq, rng)
    assert len(shuf) == len(seq)
    assert shuf != seq
    assert shuf[0] == seq[0]
    assert shuf[-1] == seq[-1]
    assert Counter(shuf) == Counter(seq)
    assert _dinuc_counts(shuf) == _dinuc_counts(seq)


def test_load_pwm_library_counts_repo_tracked_motifs() -> None:
    pwms = rg.load_pwm_library(ROOT / "data" / "motifs", ROOT / "data" / "motifs_mogen")
    assert len(pwms) == 34
    assert "SOX2_MA0143.5" in pwms
    assert "NR2F2_MA1111.2" in pwms
    assert "ATF3_MA1988.2" in pwms
    assert "ATOH1_MA1467.3" in pwms
    non_red = [k for k in pwms if k not in rg.SUPERSEDED_PWMS]
    assert len(non_red) == 33


def test_parse_peak_interval_and_load_h5_peaks(tmp_path: Path) -> None:
    h5_path = tmp_path / "synthetic_multiome.h5"
    with h5py.File(h5_path, "w") as f:
        g = f.create_group("matrix/features")
        g.create_dataset(
            "id",
            data=[
                b"ENSDARG00001",
                b"chr1:1000-1500",
                b"chr2:2000-2600",
                b"chrUn_KN149696v1:100-400",
                b"3:5000-5400",
            ],
        )
        g.create_dataset(
            "feature_type",
            data=[b"Gene Expression", b"Peaks", b"Peaks", b"Peaks", b"Peaks"],
        )

    df = rg.load_h5_peaks(h5_path, rg.DANRER11_CHROMS)
    assert len(df) == 3
    assert set(df["chrom"]) == {"chr1", "chr2", "chr3"}


def test_normalize_and_select_cohorts_handles_depth_imbalance() -> None:
    peaks = pd.DataFrame(
        {
            "chrom": ["chr1"] * 4,
            "start": [100, 500, 900, 1300],
            "end": [400, 800, 1200, 1600],
        }
    )
    # HC track has 10x raw depth, but peak 0 is truly SC-enriched and peak 2 is HC-enriched
    sig_sc = np.array([10.0, 1.0, 0.1, 1.0])
    sig_hc = np.array([1.0, 10.0, 100.0, 10.0])
    cohorts = rg.normalize_and_select_cohorts(peaks, sig_sc, sig_hc)
    assert list(cohorts["SC_SEL"]["start"]) == [100]
    assert list(cohorts["HC_SEL"]["start"]) == [900]
    assert len(cohorts["SC_OPEN"]) >= 1


def test_gc_matched_background_excludes_peaks_and_matches_gc(tmp_path: Path) -> None:
    rng = np.random.default_rng(7)
    # Build synthetic 60 kb genome with mixed GC regions
    bases_low = rng.choice(list("AAAT"), size=30_000)
    bases_hi = rng.choice(list("CCGGAT"), size=30_000)
    seq_chr1 = "".join(bases_low) + "".join(bases_hi)
    fa_path = tmp_path / "synth.fa"
    fa_path.write_text(f">chr1\n{seq_chr1}\n", encoding="utf-8")

    fa = Fasta(str(fa_path), sequence_always_upper=True)
    chrom_sizes = {"chr1": len(seq_chr1)}

    fg_peaks = pd.DataFrame(
        {
            "chrom": ["chr1"] * 10,
            "start": [35_000 + i * 500 for i in range(10)],
            "end": [35_300 + i * 500 for i in range(10)],
        }
    )
    fg_df = rg.extract_centered_sequences(fg_peaks, fa, chrom_sizes)
    bg_df = rg.sample_gc_matched_background(
        fg_df, fg_peaks, fa, chrom_sizes, frozenset({"chr1"}), seed=42
    )
    assert len(bg_df) == len(fg_df)
    assert abs(fg_df["gc"].mean() - bg_df["gc"].mean()) <= 0.02
    # Ensure zero overlap with excluded foreground intervals
    for rec in bg_df.itertuples(index=False):
        for fg_rec in fg_peaks.itertuples(index=False):
            assert not (rec.start < fg_rec.end and fg_rec.start < rec.end)


def test_canonical_6mer_enrichment_detects_planted_aggtca() -> None:
    rng = np.random.default_rng(11)
    bg = ["".join(rng.choice(list("ACGT"), size=300)) for _ in range(80)]
    fg = []
    for s in bg:
        fg.append(s[:140] + "AGGTCA" + s[146:])
    enr = rg.kmer_enrichment(fg, bg)
    assert "AGGTCA" in enr
    assert enr["AGGTCA"]["fg_hits"] == 80
    assert enr["AGGTCA"]["or_raw"] > 5.0
    assert enr["AGGTCA"]["fdr"] < 1e-4


def test_evaluate_criteria_pass_and_fail_paths() -> None:
    # Build synthetic 33-PWM enrichment dicts
    pwms = sorted(
        k
        for k in rg.load_pwm_library(ROOT / "data" / "motifs", ROOT / "data" / "motifs_mogen")
        if k not in rg.SUPERSEDED_PWMS
    )

    def _make_table(or_map: dict[str, float], fdr_map: dict[str, float] | None = None) -> dict:
        out = {}
        for i, k in enumerate(pwms):
            o = or_map.get(k, 0.8 + 0.04 * i)
            fdr = (fdr_map or {}).get(k, 0.5)
            out[k] = {
                "fg_hits": 100,
                "fg_n": 300,
                "fg_frac": 1 / 3,
                "bg_hits": 50,
                "bg_n": 300,
                "bg_frac": 1 / 6,
                "or_raw": o,
                "log2_or_smooth": float(np.log2(o)),
                "p_value": fdr,
                "fdr": fdr,
            }
        return out

    # Passing scenario
    sc_gc_80 = _make_table(
        {"SOX2_MA0143.5": 2.5, "SOX9_MA0077.2": 2.1, "NR2F2_MA1111.2": 1.8, "ATF3_MA1988.2": 1.9},
        {
            "SOX2_MA0143.5": 1e-6,
            "SOX9_MA0077.2": 1e-5,
            "NR2F2_MA1111.2": 1e-4,
            "ATF3_MA1988.2": 1e-4,
        },
    )
    sc_hc_80 = _make_table(
        {"SOX2_MA0143.5": 2.0, "SOX9_MA0077.2": 1.8, "NR2F2_MA1111.2": 1.5, "ATOH1_MA1467.3": 0.4},
        {"ATOH1_MA1467.3": 1e-6},
    )
    hc_gc_70 = _make_table({k: 2.0 - 0.03 * i for i, k in enumerate(pwms)})
    mm_mp_80 = _make_table({"SOX2_MA0143.5": 0.65, "SOX9_MA0077.2": 0.60, "NR2F2_MA1111.2": 2.2})
    kmer_pos = {
        "AGGTCA": {"or_raw": 2.0, "log2_or_smooth": 1.0, "fdr": 1e-4},
        "GACTCA": {"or_raw": 1.0, "log2_or_smooth": 0.0, "fdr": 0.9},
    }

    res_pass = rg.evaluate_criteria(
        zf_sc_sel_n=500,
        zf_hc_sel_n=500,
        gc_diffs={"ZF_12MPF_SC_SEL": 0.001},
        zf_sc_vs_gc_80=sc_gc_80,
        zf_sc_vs_shuf_80=sc_gc_80,
        zf_sc_vs_hc_80=sc_hc_80,
        zf_sc_vs_gc_70=sc_gc_80,
        zf_hc_vs_gc_70=hc_gc_70,
        mm_k2_vs_gc_70=sc_gc_80,
        mm_mp_vs_gc_70=mm_mp_80,
        mm_mp_vs_gc_80=mm_mp_80,
        zf_sc_kmer_gc=kmer_pos,
        zf_sc_kmer_shuf=kmer_pos,
        mm_mp_kmer_gc=kmer_pos,
        n_perm=50,
    )
    assert res_pass["RG0_DATA_QC"]["pass"] is True
    assert res_pass["RG1_SC_ENRICHMENT"]["pass"] is True
    assert res_pass["RG2_CROSS_SPECIES_CONCORDANCE"]["pass"] is True
    assert res_pass["RG3_MATURE_GAP_MOTIFS"]["pass"] is True

    # Failing RG0 if HC marker is missing/inverted & failing RG2 if HC matches mouse equally well
    res_fail = rg.evaluate_criteria(
        zf_sc_sel_n=100,
        zf_hc_sel_n=500,
        gc_diffs={"ZF_12MPF_SC_SEL": 0.02},
        zf_sc_vs_gc_80=sc_gc_80,
        zf_sc_vs_shuf_80=sc_gc_80,
        zf_sc_vs_hc_80=_make_table({"ATOH1_MA1467.3": 2.0, "POU4F3_MA0791.2": 2.0}),
        zf_sc_vs_gc_70=sc_gc_80,
        zf_hc_vs_gc_70=sc_gc_80,  # HC identical to SC -> delta_over_hc == 0 -> RG2 FAIL
        mm_k2_vs_gc_70=sc_gc_80,
        mm_mp_vs_gc_70=mm_mp_80,
        mm_mp_vs_gc_80=mm_mp_80,
        zf_sc_kmer_gc=kmer_pos,
        zf_sc_kmer_shuf=kmer_pos,
        mm_mp_kmer_gc=kmer_pos,
        n_perm=50,
    )
    assert res_fail["RG0_DATA_QC"]["pass"] is False
    assert res_fail["RG2_CROSS_SPECIES_CONCORDANCE"]["pass"] is False


def test_dry_run_exits_cleanly_without_downloads(tmp_path: Path) -> None:
    args = rg.parse_args(
        [
            "--dry-run",
            "--raw-dir",
            str(tmp_path / "raw_empty"),
            "--mouse-data-root",
            str(tmp_path / "mouse_empty"),
        ]
    )
    out = rg.run_analysis(args)
    assert out is None
    assert not (tmp_path / "raw_empty").exists()
