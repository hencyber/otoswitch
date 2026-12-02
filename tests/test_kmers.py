"""Kanoniska k-mer-rakningar mot langsamma referenser.

T2 i docs/mal_vs_komposition_prereg.md star och faller med att dessa rakningar ar ratt.
En felvand komplementkarta ger en modell som fortfarande fungerar nagorlunda, men mot
fel sardrag - det syns inte i utfallet, bara i slutsatsen.

Ror ingen nedladdad data (projektregel 15).
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from otoswitch.kmers import canonical_index, canonical_map, counts  # noqa: E402

BAS = "ACGT"
KOMP = {"A": "T", "C": "G", "G": "C", "T": "A"}


def ref_rc(s: str) -> str:
    return "".join(KOMP[c] for c in reversed(s))


def idx_till_kmer(i: int, k: int) -> str:
    ut = []
    for _ in range(k):
        ut.append(BAS[i % 4])
        i //= 4
    return "".join(reversed(ut))


@pytest.mark.parametrize("k", [1, 2, 3, 6])
def test_antal_kanoniska_klasser(k):
    """(4^k + 4^(k/2))/2 for jamnt k; for udda k exakt 4^k/2."""
    _, n = canonical_index(k)
    vantat = (4**k + (4 ** (k // 2) if k % 2 == 0 else 0)) // 2
    assert n == vantat


@pytest.mark.parametrize("k", [2, 3, 6])
def test_kanonisk_karta_parar_ihop_omvant_komplement(k):
    karta = canonical_map(k)
    for i in range(4**k):
        s = idx_till_kmer(i, k)
        rc = ref_rc(s)
        j = sum(BAS.index(c) * 4 ** (k - 1 - p) for p, c in enumerate(rc))
        assert karta[i] == karta[j], f"{s} och {rc} hamnade i olika klasser"


def test_rakning_mot_langsam_referens():
    rng = np.random.default_rng(0)
    seqs = ["".join(rng.choice(list(BAS), 120)) for _ in range(20)]
    k = 4
    karta, n_feat = canonical_index(k)
    snabb = counts(seqs, k)
    for i, s in enumerate(seqs):
        ref = np.zeros(n_feat)
        for p in range(len(s) - k + 1):
            j = sum(BAS.index(c) * 4 ** (k - 1 - q) for q, c in enumerate(s[p:p + k]))
            ref[karta[j]] += 1
        assert np.array_equal(snabb[i], ref.astype(np.float32))


def test_strangoberoende():
    """En sekvens och dess omvanda komplement ska ge IDENTISKA kanoniska rakningar."""
    rng = np.random.default_rng(7)
    for _ in range(5):
        s = "".join(rng.choice(list(BAS), 90))
        assert np.array_equal(counts([s], 6)[0], counts([ref_rc(s)], 6)[0])


def test_n_hoppas_over():
    rent = counts(["ACGTACGTACGT"], 6)[0]
    medn = counts(["ACGTACNTACGT"], 6)[0]
    # Sex fonster berors av ett N i mitten; summan ska minska, aldrig oka.
    assert medn.sum() < rent.sum()
    assert (medn <= rent).all()


def test_for_kort_sekvens_ger_nollor():
    assert counts(["ACGT"], 6).sum() == 0
