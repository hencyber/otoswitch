"""Enhetstester för orakel_300 (build_matrix_300, train_orakel_300, eval_orakel_300).

Testar:
1. Noll läckage i train-normalisering (val/test påverkar inte konstanterna) + replikatmaskning.
2. Maskerad förlustfunktion ignorerar valid=False (varken förlust eller gradient ändras).
3. Invers-prevalensbalansering på train ger exakt 50/50 viktning mellan positiva och nollor.
4. SmallCNN300 på 300 bp-indata och deterministisk inferens i eval()-läge.
5. Parad bootstrap, exakt AUROC och Altschul-Erickson dinukleotidblandning.
"""

from __future__ import annotations

import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import build_matrix_300 as bm  # noqa: E402
import eval_orakel_300 as ev  # noqa: E402
import train_orakel_300 as tr  # noqa: E402

from otoswitch import encoding  # noqa: E402


def test_zero_leakage_train_normalization_and_replicate_masking() -> None:
    cons = pd.DataFrame({
        "chrom": ["chr1", "chr1", "chr9", "chr6"],
        "start": [1000, 2000, 1000, 1000],
        "end": [1300, 2300, 1300, 1300],
    })
    rep1_base = pd.DataFrame({
        "chrom": ["chr1", "chr1", "chr9", "chr6"],
        "start": [1050, 2050, 1050, 1050],
        "end": [1250, 2250, 1250, 1250],
        "signalValue": [10.0, 30.0, 50.0, 100.0],
    })
    rep2_base = pd.DataFrame({
        "chrom": ["chr1", "chr9", "chr6"],
        "start": [1050, 1050, 1050],
        "end": [1250, 1250, 1250],
        "signalValue": [4.0, 200.0, 400.0],
    })
    # Ändra val (chr9) och test (chr6) extremt: train-konstanten får ALDRIG påverkas
    rep1_mut = rep1_base.copy()
    rep1_mut.loc[rep1_mut.chrom.isin(["chr9", "chr6"]), "signalValue"] = 99999.0
    rep2_mut = rep2_base.copy()
    rep2_mut.loc[rep2_mut.chrom.isin(["chr9", "chr6"]), "signalValue"] = 99999.0

    peaks_a = {p: [rep1_base, rep2_base] for p in bm.POPS_6}
    peaks_b = {p: [rep1_mut, rep2_mut] for p in bm.POPS_6}
    mat_a, consts_a = bm.score_consensus_train_norm(cons, peaks_a)
    mat_b, consts_b = bm.score_consensus_train_norm(cons, peaks_b)

    # train-medel: rep1=(10+30)/2=20.0, rep2=(4+0)/2=2.0
    assert np.allclose(consts_a["P21cSC"], [20.0, 2.0])
    assert np.allclose(consts_a["P21cSC"], consts_b["P21cSC"])
    # train-raderna är identiska trots muterat val/test
    assert np.allclose(
        mat_a.loc[mat_a.split == "train", "P21cSC"],
        mat_b.loc[mat_b.split == "train", "P21cSC"],
    )

    # Rad 1 (chr1:2000-2300): bara rep1 -> pop=0.0, pop_valid=False, pop_raw=(30/20 + 0)/2 = 0.75
    assert mat_a.loc[1, "P21cSC"] == 0.0
    assert bool(mat_a.loc[1, "P21cSC_valid"]) is False
    assert np.isclose(mat_a.loc[1, "P21cSC_raw"], 0.75)

    # Rad 0 (båda): pop = (10/20 + 4/2)/2 = (0.5 + 2.0)/2 = 1.25, valid=True
    assert np.isclose(mat_a.loc[0, "P21cSC"], 1.25)
    assert bool(mat_a.loc[0, "P21cSC_valid"]) is True


def test_reproducible_summits_overlap() -> None:
    r1 = pd.DataFrame({
        "chrom": ["chr1", "chr1"],
        "start": [1000, 5000],
        "end": [1200, 5200],
        "signalValue": [4.0, 5.0],
        "peak": [50, 100],
    })
    r2 = pd.DataFrame({
        "chrom": ["chr1", "chr1"],
        "start": [1199, 8000],
        "end": [1400, 8200],
        "signalValue": [3.0, 6.0],
        "peak": [100, 100],
    })
    rs = bm.reproducible_summits(r1, r2)
    assert sorted(rs.summit.tolist()) == [1050, 1299]


def test_masked_loss_ignores_invalid_entries_and_gradients() -> None:
    torch.manual_seed(0)
    pred1 = torch.tensor(
        [
            [1.0, 2.0, 0.5, 0.3, 0.1, 0.2],
            [0.2, 0.4, 99.0, 0.1, 0.0, 0.0],
        ],
        dtype=torch.float32,
        requires_grad=True,
    )
    pred2 = pred1.detach().clone()
    pred2[1, 2] = -500.0  # Bara den maskerade posten (rad 1, kanal 2 = P21cSC) ändras
    pred2.requires_grad_(True)

    y1 = torch.tensor(
        [
            [1.2, 1.5, 0.4, 0.2, 0.0, 0.1],
            [0.3, 0.5, 10.0, 0.2, 0.0, 0.0],
        ],
        dtype=torch.float32,
    )
    y2 = y1.clone()
    y2[1, 2] = -200.0

    valid = torch.tensor(
        [
            [True, True, True, True, True, True],
            [True, True, False, True, True, True],
        ],
        dtype=torch.bool,
    )
    w_pos = torch.ones(6, dtype=torch.float32) * 2.0
    w_neg = torch.ones(6, dtype=torch.float32) * 0.5

    l1 = tr.masked_balanced_contrast_loss(pred1, y1, valid, w_pos, w_neg)
    l2 = tr.masked_balanced_contrast_loss(pred2, y2, valid, w_pos, w_neg)
    assert torch.isclose(l1, l2, atol=1e-7), f"Maskerad post läckte in i förlust: {l1} vs {l2}"

    l1.backward()
    assert pred1.grad is not None
    assert pred1.grad[1, 2].item() == 0.0, "Gradient läckte till valid=False!"


def test_channel_weights_balance_pos_and_neg_on_train() -> None:
    y_tr = np.array(
        [
            [1.0, 0.0, 0.0, 0.0, 0.0, 0.0],
            [2.0, 1.0, 0.0, 0.0, 0.0, 0.0],
            [0.0, 0.0, 3.0, 0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            [0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
        ],
        dtype=np.float32,
    )
    v_tr = np.ones_like(y_tr, dtype=bool)
    v_tr[5, 2] = False  # En ogiltig nolla i kanal 2
    wp, wn = tr.compute_train_channel_weights(y_tr, v_tr)
    for c in range(6):
        is_p = (y_tr[:, c] > 0) & v_tr[:, c]
        is_n = (y_tr[:, c] == 0) & v_tr[:, c]
        sum_p = float(np.sum(is_p) * wp[c])
        sum_n = float(np.sum(is_n) * wn[c])
        assert np.isclose(sum_p, sum_n)
        assert np.isclose(sum_p + sum_n, len(y_tr))


def test_smallcnn300_shape_and_deterministic_inference() -> None:
    torch.manual_seed(20261122)
    model = tr.SmallCNN300(n_out=6).eval()
    seqs = ["ACGT" * 75, "GGCCAATT" * 37 + "GGCC"]
    x = torch.from_numpy(encoding.one_hot_batch(seqs, seq_len=300))
    assert x.shape == (2, 4, 300)
    with torch.no_grad():
        out1 = model(x)
        out2 = model(x)
    assert out1.shape == (2, 6)
    assert torch.equal(out1, out2)


def test_paired_bootstrap_auroc_and_dinuc_shuffle() -> None:
    rng = np.random.default_rng(20261122)
    n = 250
    sig = np.linspace(0.0, 10.0, n)
    meas = sig + rng.normal(0.0, 1.5, n)
    arms = {
        "modell": sig + rng.normal(0.0, 0.2, n),
        "kontroll_naiv": sig + rng.normal(0.0, 2.5, n),
        "kontroll_gc": rng.normal(0.5, 0.05, n),
    }
    res = ev.paired_bootstrap(arms, meas, rng=np.random.default_rng(7), n_boot=300)
    assert res["paired_diff"]["modell_minus_kontroll_naiv"]["utesluter_noll_positivt"] is True
    assert res["paired_diff"]["modell_minus_kontroll_gc"]["utesluter_noll_positivt"] is True

    # AUROC mot sklearn
    pos = np.array([1.2, 2.5, 3.0, 3.0, 4.1])
    neg = np.array([0.1, 0.5, 2.0, 3.0])
    y_true = np.array([1] * len(pos) + [0] * len(neg))
    y_score = np.concatenate([pos, neg])
    assert np.isclose(ev.auroc_from_scores(pos, neg), roc_auc_score(y_true, y_score))

    # Exakt dinukleotidblandning
    s_orig = "".join(rng.choice(list("ACGT"), 300))
    s_shuf = ev.dinuc_shuffle_exact(s_orig, rng)
    assert len(s_shuf) == 300
    assert Counter(s_orig) == Counter(s_shuf)
    assert Counter(s_orig[i : i + 2] for i in range(299)) == Counter(
        s_shuf[i : i + 2] for i in range(299)
    )
