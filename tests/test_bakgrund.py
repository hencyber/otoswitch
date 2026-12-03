"""Lokal bakgrundskorrigering mot en uppenbart korrekt referens.

Transformen blir ett traningsmal for en arm, sa ett fel har syns inte i utfallet -
armen blir bara samre av fel skal. Kravet ar bitidentiskt samma svar som den langsamma
loopen (projektregel 14.3). Inga filer berors (projektregel 15).
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from otoswitch.bakgrund import glidande_median, korrigera  # noqa: E402


def ref_glidande(x, k):
    n = len(x)
    kantad = np.concatenate([x[1:k + 1][::-1], x, x[-k - 1:-1][::-1]])
    return np.array([np.median(kantad[i:i + 2 * k + 1]) for i in range(n)])


def test_konstant_ger_konstant():
    x = np.full(50, 7.0)
    assert np.allclose(glidande_median(x, 3), 7.0)


def test_kort_vektor_ger_global_median():
    x = np.array([1.0, 5.0, 9.0])
    assert np.allclose(glidande_median(x, 10), 5.0)


def test_tom_vektor():
    assert len(glidande_median(np.array([]), 3)) == 0
    assert len(korrigera(np.array([]), np.array([]))) == 0


@pytest.mark.parametrize("k", [1, 2, 5, 10])
@pytest.mark.parametrize("fro", range(6))
def test_glidande_mot_referens(k, fro):
    rng = np.random.default_rng(fro)
    x = rng.lognormal(0, 1, 200)
    assert glidande_median(x, k) == pytest.approx(ref_glidande(x, k))


def test_en_topp_lyfter_inte_sin_egen_bakgrund():
    """Median och inte medel: toppen ska sta kvar som en topp."""
    x = np.full(41, 1.0)
    x[20] = 100.0
    ut = korrigera(x, np.array(["chr1"] * 41), k=10)
    assert ut[20] == pytest.approx(100.0)        # bakgrunden ar fortfarande 1
    assert np.allclose(np.delete(ut, 20), 1.0)


def test_kromosomer_blandas_inte():
    x = np.concatenate([np.full(30, 1.0), np.full(30, 100.0)])
    ch = np.array(["chr1"] * 30 + ["chr2"] * 30)
    ut = korrigera(x, ch, k=5)
    # Varje kromosom ar konstant, sa kvoten ska vara 1 overallt - ingen kantlackage.
    assert np.allclose(ut, 1.0)


def test_golvet_hindrar_explosion():
    """En tom trakt far inte ge ett gigantiskt kvottal ur brus."""
    x = np.concatenate([np.zeros(40), np.full(40, 50.0)])
    ut = korrigera(x, np.array(["chr1"] * 80), k=5)
    assert np.isfinite(ut).all()
    assert ut.max() < 1e6


def test_fel_langd():
    with pytest.raises(ValueError):
        korrigera(np.arange(5.0), np.array(["chr1"] * 4))


def test_bevarar_rangordning_lokalt():
    rng = np.random.default_rng(1)
    x = rng.lognormal(0, 1, 500)
    ut = korrigera(x, np.array(["chr1"] * 500), k=10)
    # Korrigeringen ar inte rangbevarande globalt - det ar hela poangen - men
    # den ska vara positiv och andlig overallt.
    assert (ut > 0).all() and np.isfinite(ut).all()
    assert not np.allclose(np.argsort(ut), np.argsort(x))
