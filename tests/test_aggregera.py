"""Aggregeringen till konsensusfönster mot en uppenbart korrekt referens.

Hela `P1`/`P2` vilar på att en topps räkningar hamnar i rätt fönster. En kantmiss
förskjuter varje log-kvot utan att något larmar, så kravet är BITIDENTISKT samma svar som
den långsamma loopen (projektregel 14.3). Inga filer och ingen nedladdad data berörs
(projektregel 15).
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from otoswitch.aggregera import aggregera, parbildning  # noqa: E402

BREDD = 1000


def ref_aggregera(rak, ts, te, ws, bredd, lage):
    ut = np.zeros(len(ws))
    for s, e, c in zip(ts, te, rak, strict=True):
        kand = [(min(e, w + bredd) - max(s, w), j)
                for j, w in enumerate(ws) if w < e and w + bredd > s]
        if not kand:
            continue
        if lage == "max":
            bast = max(kand, key=lambda t: (t[0], -t[1]))
            ut[bast[1]] += c
        else:
            for _, j in kand:
                ut[j] += c
    return ut


def test_topp_utan_overlapp_faller_bort():
    ut = aggregera([7.0], [5_000], [5_500], np.array([0, 10_000]), BREDD)
    assert ut.tolist() == [0.0, 0.0]


def test_kant_mot_kant_ar_ingen_overlapp():
    # [1000,2000) ror fonstret [0,1000) utan att overlappa.
    assert aggregera([1.0], [1000], [2000], np.array([0]), BREDD).tolist() == [0.0]
    assert aggregera([1.0], [999], [2000], np.array([0]), BREDD).tolist() == [1.0]


def test_max_bevarar_totalsumman():
    rng = np.random.default_rng(3)
    ws = np.arange(0, 40_000, 1000)
    ts = np.sort(rng.integers(0, 39_000, 400))
    te = ts + rng.integers(200, 1500, 400)
    rak = rng.random(400) * 10
    ut = aggregera(rak, ts, te, ws, BREDD, "max")
    # Alla toppar ligger inom fonstertacket, sa ingen faller bort.
    assert ut.sum() == pytest.approx(rak.sum())


def test_alla_dubbelraknar_men_aldrig_mindre():
    ws = np.arange(0, 4000, 1000)
    # Spanner tre fonster.
    m = aggregera([5.0], [500], [2500], ws, BREDD, "max")
    a = aggregera([5.0], [500], [2500], ws, BREDD, "alla")
    assert m.sum() == pytest.approx(5.0)
    assert a.sum() == pytest.approx(15.0)
    assert (a >= m).all()


def test_oavgjord_overlapp_tar_lagsta_index():
    # [500,1500): 500 bp i [0,1000) och 500 bp i [1000,2000). Lagsta index vinner.
    ut = aggregera([2.0], [500], [1500], np.array([0, 1000]), BREDD, "max")
    assert ut.tolist() == [2.0, 0.0]


@pytest.mark.parametrize("lage", ["max", "alla"])
@pytest.mark.parametrize("fro", range(8))
def test_mot_referens(fro, lage):
    rng = np.random.default_rng(fro)
    # Glesa, osorterade fonster med hal - inte det beskedliga fallet.
    ws = np.sort(rng.choice(np.arange(0, 60_000, 1000), 25, replace=False))
    ts = rng.integers(0, 60_000, 300)
    te = ts + rng.integers(1, 2500, 300)
    rak = rng.random(300) * 100
    assert aggregera(rak, ts, te, ws, BREDD, lage) == pytest.approx(
        ref_aggregera(rak, ts, te, ws, BREDD, lage))


def test_parbildning_ger_bara_verkliga_overlapp():
    rng = np.random.default_rng(11)
    ws = np.sort(rng.choice(np.arange(0, 30_000, 1000), 15, replace=False))
    ts = rng.integers(0, 30_000, 200)
    te = ts + rng.integers(1, 1800, 200)
    tp, fo, ol = parbildning(ts, te, ws, BREDD)
    assert (ol > 0).all()
    assert (ws[fo] < te[tp]).all()
    assert (ws[fo] + BREDD > ts[tp]).all()


def test_fel_langd_och_okant_lage():
    with pytest.raises(ValueError):
        aggregera([1.0, 2.0], [0], [100], np.array([0]), BREDD)
    with pytest.raises(ValueError):
        aggregera([1.0], [0], [100], np.array([0]), BREDD, "nagot")
