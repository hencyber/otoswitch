"""Enhetstester för scripts/fetch_motifs_mogen.py och scripts/kartlagg_tf_mogen.py.

Testar:
1. Dimer-parsning (A::B -> [A, B], monomerer, felhantering).
2. Exakt PWM-namnmatchning mot JASPAR CORE (skiftlägesokänsligt, avvisar UNVALIDATED/delnamn)
   och versionssortering (MA0099.10 > MA0099.2).
3. TSS-promotorfönster (±2 kb, strängmedvetet, exkluderar _-kontiger) och max-aggregering.
4. Hård dataläckagespärr mot icke-train split och förbjudna kromosomer (chr6/chr18/chr9/chr13).
5. Syntetisk bigWig-poängsättning med genomnormalisering (sumData / nBasesCovered).
6. Syntetisk scRNA-klassificering (SC vs HC vs övriga), saknade gener och genmedian.
"""

from __future__ import annotations

import gzip
import json
import sys
from pathlib import Path

import pandas as pd
import pyBigWig
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

fetch_m = pytest.importorskip("fetch_motifs_mogen")
kart = pytest.importorskip("kartlagg_tf_mogen")


def test_parse_dimer_genes() -> None:
    assert kart.parse_dimer_genes("FOS::JUN") == ["FOS", "JUN"]
    assert kart.parse_dimer_genes("fosl2::junb") == ["FOSL2", "JUNB"]
    assert kart.parse_dimer_genes("THRB") == ["THRB"]
    with pytest.raises(ValueError):
        kart.parse_dimer_genes("")
    with pytest.raises(ValueError):
        kart.parse_dimer_genes("::")


def test_match_jaspar_core_exact_and_version_sort() -> None:
    mock_results = [
        {"matrix_id": "MA0099.2", "name": "FOS::JUN", "collection": "CORE", "version": "2"},
        {"matrix_id": "MA0099.10", "name": "fos::jun", "collection": "CORE", "version": "10"},
        {"matrix_id": "MA1126.1", "name": "FOS::JUN", "collection": "UNVALIDATED", "version": "1"},
        {"matrix_id": "MA0488.1", "name": "JUN", "collection": "CORE", "version": "1"},
        {"matrix_id": "MA1134.1", "name": "FOS::JUNB", "collection": "CORE", "version": "1"},
    ]
    hits = fetch_m.match_jaspar_core(mock_results, "FOS::JUN", include_unvalidated=False)
    assert [h["matrix_id"] for h in hits] == ["MA0099.2", "MA0099.10"]
    best = fetch_m.choose_latest_matrix(hits)
    assert best["matrix_id"] == "MA0099.10"
    assert fetch_m.safe_motif_filename("FOS::JUN", "MA0099.10") == "FOS__JUN_MA0099.10.json"


def test_build_gene_promoter_windows_and_max_aggregation(tmp_path: Path) -> None:
    refseq = tmp_path / "ncbiRefSeqCurated.txt.gz"
    lines = [
        # + strand TSS = 500 -> clamped [0, 2500)
        "1\tNM_1\tchr1\t+\t500\t10000\t500\t9000\t1\t500,\t10000,\t0\tThrb\tcmpl\tcmpl\t0,",
        # + strand alternativ TSS = 50000 -> [48000, 52000)
        "2\tNM_2\tchr1\t+\t50000\t60000\t50000\t59000\t1\t50000,\t60000,\t0\tThrb\tcmpl\tcmpl\t0,",
        # - strand TSS = 99500 -> clamped [97500, 100000)
        "3\tNM_3\tchr2\t-\t90000\t99500\t91000\t99000\t1\t90000,\t99500,\t0\tSox9\tcmpl\tcmpl\t0,",
        # random contig ska ignoreras
        "4\tNM_4\tchr1_random\t+\t5000\t8000\t5000\t8000\t1\t5000,\t8000,\t0\tFake\tcmpl\tcmpl\t0,",
    ]
    with gzip.open(refseq, "wt") as fh:
        fh.write("\n".join(lines) + "\n")

    chrom_sizes = {"chr1": 100_000, "chr2": 100_000}
    gw = kart.build_gene_promoter_windows(refseq, chrom_sizes, flank_bp=2000)
    assert set(gw) == {"THRB", "SOX9"}
    assert gw["THRB"] == [("chr1", 0, 2500), ("chr1", 48000, 52000)]
    assert gw["SOX9"] == [("chr2", 97500, 100000)]

    win_scores = {
        ("chr1", 0, 2500): 0.2,
        ("chr1", 48000, 52000): 3.7,
        ("chr2", 97500, 100000): 1.5,
    }
    agg = kart.aggregate_gene_scores_max(gw, win_scores)
    assert agg["THRB"] == pytest.approx(3.7)
    assert agg["SOX9"] == pytest.approx(1.5)


def test_assert_train_only_no_leakage() -> None:
    ok_df = pd.DataFrame({
        "chrom": ["chr1", "chr2", "chr19"],
        "start": [100, 200, 300],
        "end": [1100, 1200, 1300],
        "split": ["train", "train", "train"],
    })
    kart.assert_train_only_no_leakage(ok_df)

    for bad_chrom in ("chr6", "chr18", "chr9", "chr13"):
        bad_df = pd.DataFrame({
            "chrom": ["chr1", bad_chrom],
            "start": [100, 200],
            "end": [1100, 1200],
            "split": ["train", "train"],
        })
        with pytest.raises(AssertionError):
            kart.assert_train_only_no_leakage(bad_df)

    bad_split = pd.DataFrame({
        "chrom": ["chr1", "chr2"],
        "start": [100, 200],
        "end": [1100, 1200],
        "split": ["train", "val"],
    })
    with pytest.raises(AssertionError):
        kart.assert_train_only_no_leakage(bad_split)


def test_score_bigwig_replicate_synthetic(tmp_path: Path) -> None:
    bw_path = tmp_path / "test.bw"
    # chr1 0..1000 = 2.0, 1000..2000 = 6.0 -> sumData = 8000, nBases = 2000 -> scale = 4.0
    with pyBigWig.open(str(bw_path), "w") as bw:
        bw.addHeader([("chr1", 5000)])
        bw.addEntries(["chr1", "chr1"], [0, 1000], ends=[1000, 2000], values=[2.0, 6.0])

    scores = kart.score_bigwig_replicate(
        bw_path, [("chr1", 0, 1000), ("chr1", 1000, 2000), ("chr99", 0, 1000)]
    )
    assert scores[("chr1", 0, 1000)] == pytest.approx(0.5)
    assert scores[("chr1", 1000, 2000)] == pytest.approx(1.5)
    assert scores[("chr99", 0, 1000)] == pytest.approx(0.0)


def test_parse_scrna_stage_synthetic(tmp_path: Path) -> None:
    gz = tmp_path / "P7_Normalized_Counts.txt.gz"
    # 6 celler: 2 SC (c1, c2), 2 HC (c3, c4), 1 dubbelpositiv (c5), 1 mesenkym/negativ (c6)
    cols = ["c1", "c2", "c3", "c4", "c5", "c6"]
    rows = {
        "Sox2": [5.0, 4.0, 0.0, 0.0, 4.0, 0.0],
        "Fgfr3": [3.0, 4.0, 0.0, 0.0, 0.0, 0.0],
        "Prox1": [2.0, 0.0, 0.0, 0.0, 3.0, 0.0],
        "Lfng": [4.0, 3.0, 0.0, 0.0, 0.0, 0.0],
        "Myo7a": [0.0, 0.0, 6.0, 5.0, 5.0, 0.0],
        "Pou4f3": [0.0, 0.0, 4.0, 5.0, 4.0, 0.0],
        "Otof": [0.0, 0.0, 3.0, 0.0, 0.0, 0.0],
        "Thrb": [2.0, 4.0, 0.0, 0.0, 1.0, 0.0],
        "Gfi1": [0.0, 0.0, 4.0, 6.0, 0.0, 0.0],
    }
    with gzip.open(gz, "wt") as fh:
        fh.write("\t".join(cols) + "\n")
        for g, vals in rows.items():
            fh.write(g + "\t" + "\t".join(str(x) for x in vals) + "\n")

    res = kart.parse_scrna_stage(gz, {"THRB", "GFI1", "ESRRB"}, compute_gene_median=True)
    qc = res["marker_qc"]
    assert qc["n_sc"] == 2
    assert qc["n_hc"] == 2
    assert qc["sc_marker_ratio_sc_vs_hc"] > 10.0
    assert qc["hc_marker_ratio_hc_vs_sc"] > 10.0

    assert res["genes"]["THRB"]["sc_pct_pos"] == pytest.approx(1.0)
    assert res["genes"]["THRB"]["sc_mean"] == pytest.approx(3.0)
    assert res["genes"]["GFI1"]["sc_mean"] == pytest.approx(0.0)
    assert res["genes"]["GFI1"]["hc_mean"] == pytest.approx(5.0)
    assert res["genes"]["ESRRB"]["present_in_matrix"] is False
    assert res["genes"]["ESRRB"]["sc_pct_pos"] == pytest.approx(0.0)


def test_motifs_mogen_index_matches_candidates() -> None:
    idx_path = ROOT / "data" / "motifs_mogen" / "index.json"
    if not idx_path.exists():
        pytest.skip("data/motifs_mogen/index.json saknas ännu")
    idx = json.loads(idx_path.read_text())
    assert set(idx["factors"]) == set(fetch_m.CANDIDATE_TFS)
    for tf, info in idx["factors"].items():
        if info.get("chosen") is not None:
            p = ROOT / "data" / "motifs_mogen" / info["file"]
            assert p.exists(), f"Saknad motivfil för {tf}: {p}"
            d = json.loads(p.read_text())
            assert d["factor"] == tf
            assert "pfm" in d and set("ACGT").issubset(d["pfm"])
