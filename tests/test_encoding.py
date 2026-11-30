"""encoding.one_hot maste vara BITIDENTISK med train_planb.one_hot.

Kodningen gar in i varje modellanrop i projektet. En avvikelse pa en position andrar
en prediktion, och prediktionerna styr forregistrerade kriterier.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "src"))

from otoswitch import encoding  # noqa: E402

train_planb = pytest.importorskip("train_planb")


def _seqs(n: int, length: int, seed: int, alpha: str = "ACGT") -> list[str]:
    rng = np.random.default_rng(seed)
    return ["".join(rng.choice(list(alpha), length)) for _ in range(n)]


@pytest.mark.parametrize("length", [300, 999, 1000, 1500])
def test_bitidentisk(length: int) -> None:
    for s in _seqs(6, length, seed=length):
        assert np.array_equal(encoding.one_hot(s), train_planb.one_hot(s))


def test_bitidentisk_med_n() -> None:
    """N ska bli all-noll, inte en gissad bas."""
    for s in _seqs(8, 400, seed=7, alpha="ACGTN"):
        a, b = encoding.one_hot(s), train_planb.one_hot(s)
        assert np.array_equal(a, b)
        n_pos = [i for i, ch in enumerate(s) if ch == "N"]
        assert n_pos, "testet provar ingenting utan N"
        assert a[:, n_pos].sum() == 0.0


def test_bitidentisk_med_gemener() -> None:
    """train_planb.one_hot gor .upper() forst - tabellen maste gora samma sak."""
    for s in _seqs(4, 300, seed=11, alpha="acgtACGT"):
        assert np.array_equal(encoding.one_hot(s), train_planb.one_hot(s))


def test_bitidentisk_med_ovantade_tecken() -> None:
    for s in _seqs(4, 200, seed=13, alpha="ACGTNRYKMX-"):
        assert np.array_equal(encoding.one_hot(s), train_planb.one_hot(s))


def test_langre_an_seq_len_klipps() -> None:
    s = "ACGT" * 400                       # 1 600 bp
    a = encoding.one_hot(s)
    assert a.shape == (4, encoding.SEQ_LEN)
    assert np.array_equal(a, train_planb.one_hot(s))


def test_kortare_an_seq_len_nollfylls() -> None:
    a = encoding.one_hot("ACGT")
    assert a.shape == (4, encoding.SEQ_LEN)
    assert a[:, 4:].sum() == 0.0
    assert np.array_equal(a, train_planb.one_hot("ACGT"))


def test_batch_matchar_en_och_en() -> None:
    seqs = _seqs(10, 1000, seed=17, alpha="ACGTN")
    batch = encoding.one_hot_batch(seqs)
    assert batch.shape == (10, 4, encoding.SEQ_LEN)
    for k, s in enumerate(seqs):
        assert np.array_equal(batch[k], train_planb.one_hot(s))


def test_tom_batch() -> None:
    assert encoding.one_hot_batch([]).shape == (0, 4, encoding.SEQ_LEN)
