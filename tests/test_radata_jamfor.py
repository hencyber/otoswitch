"""Jaccard-matter i scripts/radata_jamfor.py mot handraknade svar.

R5:s enda tal ar denna Jaccard. Ar svepet fel blir siffran fel utan att nagot
larmar, sa kravet ar bitidentiskt samma svar som den uppenbart korrekta
mangdberakningen (projektregel 14.3). Inga filer och ingen nedladdad data berors
(projektregel 15).
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

from radata_jamfor import jaccard  # noqa: E402


def bed(rader):
    return pd.DataFrame(rader, columns=["chrom", "start", "end"])


def ref_jaccard(a, b):
    """Uppenbart korrekt: bygg basparmangderna och dela."""
    def baser(df):
        ut = set()
        for r in df.itertuples():
            ut |= {(r.chrom, i) for i in range(r.start, r.end)}
        return ut
    sa, sb = baser(a), baser(b)
    return len(sa & sb) / len(sa | sb) if (sa | sb) else float("nan")


def test_identiska_ger_ett():
    a = bed([("chr1", 0, 100), ("chr1", 500, 600)])
    assert jaccard(a, a) == pytest.approx(1.0)


def test_disjunkta_ger_noll():
    a = bed([("chr1", 0, 100)])
    b = bed([("chr1", 200, 300)])
    assert jaccard(a, b) == pytest.approx(0.0)


def test_halvt_overlapp():
    a = bed([("chr1", 0, 100)])
    b = bed([("chr1", 50, 150)])
    # snitt 50, union 150
    assert jaccard(a, b) == pytest.approx(50 / 150)


def test_olika_kromosomer_raknas_separat():
    a = bed([("chr1", 0, 100)])
    b = bed([("chr2", 0, 100)])
    assert jaccard(a, b) == pytest.approx(0.0)


def test_overlappande_toppar_inom_samma_mangd_dubbelraknas_inte():
    # Tva overlappande toppar i a tacker [0,150). b tacker [0,150). Jaccard = 1.
    a = bed([("chr1", 0, 100), ("chr1", 80, 150)])
    b = bed([("chr1", 0, 150)])
    assert jaccard(a, b) == pytest.approx(1.0)


def test_osorterad_indata():
    a = bed([("chr1", 500, 600), ("chr1", 0, 100)])
    b = bed([("chr1", 50, 550)])
    assert jaccard(a, b) == pytest.approx(ref_jaccard(a, b))


@pytest.mark.parametrize("fro", range(10))
def test_mot_referens(fro):
    import numpy as np
    rng = np.random.default_rng(fro)
    def slump(n):
        ch = rng.choice(["chr1", "chr2"], n)
        s = rng.integers(0, 400, n)
        return bed(list(zip(ch, s, s + rng.integers(1, 60, n), strict=True)))
    a, b = slump(12), slump(15)
    assert jaccard(a, b) == pytest.approx(ref_jaccard(a, b))


def test_tom_mangd():
    a = bed([("chr1", 0, 100)])
    tom = bed([])
    assert jaccard(a, tom) == pytest.approx(0.0)
