"""Enhetstester for scripts/eval_mogen_orakel.py.

Testar:
1. Parad bootstrap (delat omdragningsbrus, positiv och negativ kontroll).
2. Konsensusnormalisering (konstanter enbart ur konsensusfonster, aldrig ur slumpfonster)
   samt exakt intervalloverlapp i max_signal.
3. Bit-exakt likhet mellan encoding.one_hot_batch och eval_planb.one_hot.
4. bigwig_window_means pa syntetiska bigWig-filer och intervall.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

from otoswitch import encoding  # noqa: E402

eval_planb = pytest.importorskip("eval_planb")
eval_mogen = pytest.importorskip("eval_mogen_orakel")


def test_paired_bootstrap_detects_true_advantage_and_rejects_tie() -> None:
    rng = np.random.default_rng(12345)
    n = 300
    signal = np.linspace(0.0, 10.0, n)
    shared_noise = rng.normal(0.0, 2.0, n)
    meas = signal + shared_noise

    # modell har lagre extra brus an kontroll_naiv pa samma delade brus
    arms = {
        "modell": signal + rng.normal(0.0, 0.2, n),
        "kontroll_naiv": signal + rng.normal(0.0, 1.8, n),
        "kontroll_kopia": signal + rng.normal(0.0, 0.2, n),
    }
    res = eval_mogen.paired_bootstrap(arms, meas, rng=np.random.default_rng(99), n_boot=400)

    diff_naiv = res["paired_diff"]["modell_minus_kontroll_naiv"]
    assert diff_naiv["diff"] > 0.0
    assert diff_naiv["ci95"][0] > 0.0
    assert diff_naiv["utesluter_noll_positivt"] is True

    # Identisk prediktor mot sig sjalv ger diff = 0 och utesluter inte noll
    res_tie = eval_mogen.paired_bootstrap(
        {"modell": arms["modell"], "kontroll_lika": arms["modell"].copy()},
        meas,
        rng=np.random.default_rng(99),
        n_boot=200,
    )
    diff_tie = res_tie["paired_diff"]["modell_minus_kontroll_lika"]
    assert diff_tie["diff"] == 0.0
    assert diff_tie["utesluter_noll_positivt"] is False
    assert res_tie["arms"]["kontroll_permuterad"]["ci95"] is None


def test_consensus_normalisation_independent_of_random_windows() -> None:
    consensus = pd.DataFrame({
        "chrom": ["chr1", "chr1", "chr2"],
        "start": [1000, 3000, 1000],
        "end": [2000, 4000, 2000],
    })
    # Bred topp som tacker bade forsta och andra smalare toppen pa chr1 for att testa max_signal
    rep1 = pd.DataFrame({
        "chrom": ["chr1", "chr1", "chr2", "chr1"],
        "start": [900, 1200, 1100, 9000],
        "end": [3500, 1500, 1400, 9500],
        "signalValue": [10.0, 20.0, 30.0, 500.0],
    })
    rep2 = pd.DataFrame({
        "chrom": ["chr1", "chr2", "chr1"],
        "start": [1100, 1100, 9000],
        "end": [1400, 1400, 9500],
        "signalValue": [4.0, 8.0, 200.0],
    })
    # I consensus: rep1 = [20.0, 10.0, 30.0] -> medel = 20.0
    #               rep2 = [4.0, 0.0, 8.0]    -> medel = 4.0
    consts = eval_mogen.consensus_norm_constants({"P21cSC": [rep1, rep2]}, consensus)
    assert np.allclose(consts["P21cSC"], [20.0, 4.0])

    # Slumpfonster med en extrem topp (500 / 200) och mest nollor
    rnd_a = pd.DataFrame({
        "chrom": ["chr1", "chr1", "chr1"],
        "start": [8900, 20000, 30000],
        "end": [9900, 21000, 31000],
    })
    rnd_b = pd.DataFrame({
        "chrom": ["chr1"],
        "start": [8900],
        "end": [9900],
    })
    scores_a = eval_mogen.score_windows_with_constants({"P21cSC": [rep1, rep2]}, consts, rnd_a)
    scores_b = eval_mogen.score_windows_with_constants({"P21cSC": [rep1, rep2]}, consts, rnd_b)

    # Skalningen for det gemensamma fonstret [8900, 9900) far ALDRIG bero pa ovriga slumpfonster:
    # (500/20 + 200/4) / 2 = (25 + 50) / 2 = 37.5
    assert np.allclose(scores_a["P21cSC"], [37.5, 0.0, 0.0])
    assert np.allclose(scores_b["P21cSC"], [37.5])


def test_one_hot_batch_bit_exact_with_eval_planb() -> None:
    rng = np.random.default_rng(20261122)
    alphabets = ["ACGT", "acgtACGT", "ACGTN", "ACGTNRYKMX-"]
    seqs = []
    for alpha in alphabets:
        for length in (300, 1000, 1200):
            seqs.append("".join(rng.choice(list(alpha), length)))

    batch = encoding.one_hot_batch(seqs)
    assert batch.shape == (len(seqs), 4, encoding.SEQ_LEN)
    for k, s in enumerate(seqs):
        ref = eval_planb.one_hot(s)
        assert np.array_equal(batch[k], ref), f"Avvikelse vid sekvens {k}"


def test_bigwig_window_means_synthetic(tmp_path: Path) -> None:
    bw1_path = tmp_path / "rep1.bw"
    bw2_path = tmp_path / "rep2.bw"

    # rep1: chr1 0..1000 = 2.0, 1000..2000 = 6.0 -> tackta baser = 2000, sumData = 8000, medel = 4.0
    # normaliserade varden: [0.5, 1.5]
    with pyBigWig.open(str(bw1_path), "w") as bw:
        bw.addHeader([("chr1", 5000), ("chr6", 5000)])
        bw.addEntries(["chr1", "chr1"], [0, 1000], ends=[1000, 2000], values=[2.0, 6.0])

    # rep2: chr1 0..1000 = 4.0, 1000..2000 = 4.0, chr6 0..1000 = 16.0
    # tackta baser = 3000, sumData = 24000, medel = 8.0
    # normaliserade varden: chr1[0..1000]=0.5, chr1[1000..2000]=0.5, chr6[0..1000]=2.0
    with pyBigWig.open(str(bw2_path), "w") as bw:
        bw.addHeader([("chr1", 5000), ("chr6", 5000)])
        bw.addEntries(
            ["chr1", "chr1", "chr6"],
            [0, 1000, 0],
            ends=[1000, 2000, 1000],
            values=[4.0, 4.0, 16.0],
        )

    win = pd.DataFrame({
        "chrom": ["chr1", "chr1", "chr6", "chr99"],
        "start": [0, 1000, 0, 0],
        "end": [1000, 2000, 1000, 1000],
    })
    cov = eval_mogen.bigwig_window_means([bw1_path, bw2_path], win)

    # medel over rep1 och rep2:
    # chr1[0..1000]: (0.5 + 0.5) / 2 = 0.5
    # chr1[1000..2000]: (1.5 + 0.5) / 2 = 1.0
    # chr6[0..1000]: (0.0 + 2.0) / 2 = 1.0
    # chr99 (saknas i bw): 0.0
    assert np.allclose(cov, [0.5, 1.0, 1.0, 0.0])
