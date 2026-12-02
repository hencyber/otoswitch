"""Rena funktioner i scripts/klassificerare.py.

Tva saker kan tyst forstora experimentet utan att nagot larmar: en foldindelning som
later samma kromosom hamna pa bada sidor (lackage mellan folds), och en felvand
RC-forstarkning som lar modellen fel strang. Bada provas mot kanda svar.

Testet ror ingen nedladdad data (projektregel 15).
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import torch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

from otoswitch import encoding  # noqa: E402


def _ladda():
    """Importeras sent: modulen drar in torch och eval_orakel_300."""
    import klassificerare
    return klassificerare


def test_folds_tacker_alla_kromosomer_en_gang():
    k = _ladda()
    s = pd.Series(["chr1"] * 42 + ["chr2"] * 82 + ["chr3"] * 41 + ["chrX"] * 5)
    t = k.folds_per_kromosom(s, 4)
    assert set(t) == {"chr1", "chr2", "chr3", "chrX"}
    # En kromosom far exakt en fold - annars lacker den mellan tranings- och testsidan.
    assert all(isinstance(v, int) and 0 <= v < 4 for v in t.values())


def test_folds_balanserar_positiva():
    k = _ladda()
    antal = {"chr2": 82, "chr1": 42, "chr10": 41, "chr3": 41, "chr11": 38,
             "chr7": 36, "chr5": 33, "chr14": 30, "chr16": 30, "chr4": 29,
             "chr8": 29, "chr12": 26, "chr17": 26, "chr15": 23, "chr19": 19, "chrX": 5}
    s = pd.Series([c for c, n in antal.items() for _ in range(n)])
    t = k.folds_per_kromosom(s, 4)
    last = np.zeros(4, dtype=int)
    for c, n in antal.items():
        last[t[c]] += n
    # Girig balansering ska ge hogst 10 % spridning mellan folds.
    assert (last.max() - last.min()) / last.mean() < 0.10, last.tolist()


def test_folds_ar_deterministisk():
    k = _ladda()
    s = pd.Series(["chr1"] * 10 + ["chr2"] * 20 + ["chr3"] * 15)
    assert k.folds_per_kromosom(s, 3) == k.folds_per_kromosom(s, 3)


@pytest.mark.parametrize("seq", ["ACGTACGTAC", "AAAACCCCGG", "GATTACAGAT"])
def test_rc_batch_ar_omvand_komplement(seq):
    """RC pa en-hot ska ge exakt en-hot av den omvanda komplementsekvensen."""
    k = _ladda()
    komp = {"A": "T", "C": "G", "G": "C", "T": "A"}
    rc_seq = "".join(komp[b] for b in reversed(seq))
    x = torch.from_numpy(encoding.one_hot_batch([seq], seq_len=len(seq)))
    vantat = torch.from_numpy(encoding.one_hot_batch([rc_seq], seq_len=len(seq)))
    assert torch.equal(k.rc_batch(x), vantat)


def test_rc_batch_ar_sin_egen_invers():
    k = _ladda()
    x = torch.from_numpy(encoding.one_hot_batch(["ACGTTGCAAC"], seq_len=10))
    assert torch.equal(k.rc_batch(k.rc_batch(x)), x)
