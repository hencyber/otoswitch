"""Taket for Spearman mot en kvantiserad variabel, mot kanda svar.

Taket styr varje troskel i docs/radata_prereg.md. Ar det fel blir kriterierna fel
at ratt hall, vilket ar varre an att de ar fel at fel hall. Inga filer berors
(projektregel 15).
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from otoswitch.kvantisering import bindningsprofil, tak  # noqa: E402


def test_utan_bindningar_ar_taket_ett():
    assert tak(np.arange(100.0)) == pytest.approx(1.0)
    assert tak(np.array([3.0, 1.0, 2.0, 9.0])) == pytest.approx(1.0)


def test_alla_lika_ger_inget_tak():
    # Konstant vektor: Spearman ar odefinierad. Den ska inte tysta sig till 1.
    assert np.isnan(tak(np.zeros(50)))


def test_halften_bundna():
    # 50 nollor + 50 unika positiva. Taket ligger under 1 men klart over 0.
    v = np.concatenate([np.zeros(50), np.arange(1.0, 51.0)])
    t = tak(v)
    assert 0.80 < t < 0.95


def test_fler_bindningar_ger_lagre_tak():
    rng = np.random.default_rng(0)
    bas = rng.random(1000)
    takar = []
    for andel in (0.0, 0.3, 0.6, 0.9):
        v = bas.copy()
        v[: int(andel * len(v))] = 0.0
        takar.append(tak(v))
    assert takar == sorted(takar, reverse=True), takar


def test_taket_ar_nabart_men_inte_overskridbart():
    """Ingen kontinuerlig variabel far sla taket; en forenlig ska na det."""
    rng = np.random.default_rng(7)
    v = np.repeat(np.arange(20.0), 25)          # 20 nivaer, 25 per niva
    from scipy import stats as st
    t = tak(v)
    # En forenlig variabel: v plus liten brus inom varje niva -> ska na taket.
    forenlig = v + rng.random(len(v)) * 0.5
    assert st.spearmanr(v, forenlig).statistic == pytest.approx(t, abs=1e-12)
    # Tusen slumpade kontinuerliga variabler far inte overskrida taket.
    for _ in range(200):
        x = rng.random(len(v))
        assert abs(st.spearmanr(v, x).statistic) <= t + 1e-12


def test_profil_racknar_ratt():
    v = np.array([0.0, 0.0, 0.0, 1.0, 2.0])
    p = bindningsprofil(v)
    assert p["n"] == 5 and p["nivaer"] == 3
    assert p["storsta_bindning"] == pytest.approx(0.6)
    assert p["nollandel"] == pytest.approx(0.6)


def test_for_kort():
    with pytest.raises(ValueError):
        tak(np.array([1.0]))
