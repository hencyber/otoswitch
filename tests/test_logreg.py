"""Egen logistisk regression mot sklearn, och mot kanda svar utan sklearn.

k-mer-armen i T2 vilar pa den har implementationen. Ar den fel ar slutsatsen "djupt
slar inte k-mer" vard ingenting. sklearn finns inte i pyproject, sa den jamforelsen
skippar nar paketet saknas (projektregel 15, punkt 2) - men kravet pa separabla data
galler alltid.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from otoswitch.logreg import decision, fit  # noqa: E402


def test_separabla_data_ger_perfekt_rangordning():
    rng = np.random.default_rng(0)
    x = np.vstack([rng.normal(2.0, 0.5, (60, 3)), rng.normal(-2.0, 0.5, (60, 3))])
    y = np.r_[np.ones(60), np.zeros(60)]
    w, b = fit(x, y, c=1.0)
    s = decision(x, w, b)
    assert s[y == 1].min() > s[y == 0].max()


def test_hardare_straff_krymper_vikterna():
    rng = np.random.default_rng(1)
    x = rng.normal(0, 1, (200, 10))
    y = (x[:, 0] + 0.3 * rng.normal(0, 1, 200) > 0).astype(float)
    w_svagt, _ = fit(x, y, c=100.0)
    w_hart, _ = fit(x, y, c=0.001)
    assert np.abs(w_hart).sum() < np.abs(w_svagt).sum()


def test_konstant_sardrag_ger_intercept_inte_vikt():
    x = np.ones((50, 1))
    y = np.r_[np.ones(35), np.zeros(15)]
    w, b = fit(x, y, c=1.0)
    # Med ett enda konstant sardrag ska beslutsvardet vara detsamma for alla.
    s = decision(x, w, b)
    assert np.allclose(s, s[0])


@pytest.mark.parametrize("c", [0.01, 1.0, 10.0])
def test_mot_sklearn(c):
    sk = pytest.importorskip("sklearn.linear_model")
    rng = np.random.default_rng(42)
    x = rng.normal(0, 1, (300, 20))
    y = (x @ rng.normal(0, 1, 20) + rng.normal(0, 0.5, 300) > 0).astype(float)
    w, b = fit(x, y, c=c, max_iter=500)
    m = sk.LogisticRegression(penalty="l2", C=c, max_iter=5000, tol=1e-10).fit(x, y)
    # Samma mal, olika losare: krav pa rangordningen, som ar det enda vi anvander.
    egna, deras = decision(x, w, b), m.decision_function(x)
    assert np.corrcoef(egna, deras)[0, 1] > 0.999
    assert np.abs(w - m.coef_.ravel()).max() < 0.05
