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


designref = pytest.importorskip("designref")


@pytest.mark.parametrize("length", [50, 300, 1000])
def test_longest_repeat_identisk(length: int) -> None:
    for s in _seqs(10, length, seed=length + 1):
        assert encoding.longest_repeat(s) == designref.longest_repeat(s), s[:30]


def test_longest_repeat_med_n() -> None:
    """N far egen kod: 'ANA' och 'ACA' ar inte samma upprepning."""
    for s in _seqs(10, 300, seed=23, alpha="ACGTN"):
        assert encoding.longest_repeat(s) == designref.longest_repeat(s)


def test_longest_repeat_konstruerad_upprepning() -> None:
    rng = np.random.default_rng(29)
    for k in (10, 25, 30, 40):
        unik = "".join(rng.choice(list("ACGT"), 40))
        motiv = "".join(rng.choice(list("ACGT"), k))
        s = motiv + unik + motiv + "".join(rng.choice(list("ACGT"), 200 - k))
        assert encoding.longest_repeat(s) == designref.longest_repeat(s), k
        assert encoding.longest_repeat(s) >= k


def test_longest_repeat_homopolymer() -> None:
    s = "A" * 300
    assert encoding.longest_repeat(s) == designref.longest_repeat(s)


def test_longest_repeat_kort_sekvens() -> None:
    for s in ("", "A", "ACGT", "ACGTACGT"):
        assert encoding.longest_repeat(s) == designref.longest_repeat(s)


@pytest.mark.parametrize("length", [50, 300, 1000])
def test_longest_repeat_batch_identisk(length: int) -> None:
    seqs = _seqs(12, length, seed=length + 101, alpha="ACGTN")
    assert encoding.longest_repeat_batch(seqs) == [
        designref.longest_repeat(s) for s in seqs]


def test_longest_repeat_batch_lang_upprepning_over_kmax() -> None:
    """En upprepning langre an kmax maste falla tillbaka pa den exakta versionen."""
    rng = np.random.default_rng(31)
    motiv = "".join(rng.choice(list("ACGT"), 80))
    s = motiv + "".join(rng.choice(list("ACGT"), 140)) + motiv
    assert encoding.longest_repeat_batch([s], kmax=60) == [designref.longest_repeat(s)]
    assert designref.longest_repeat(s) >= 80


def test_longest_repeat_batch_olika_langder_och_tom() -> None:
    assert encoding.longest_repeat_batch([]) == []
    seqs = ["ACGTACGT", "A" * 40, "ACGT" * 30]
    assert encoding.longest_repeat_batch(seqs) == [
        designref.longest_repeat(s) for s in seqs]
