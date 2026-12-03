"""Maltransformen for omtraningsarmarna.

Transformen bestammer vad bada armarna ser. Ett fel har gor jamforelsen till ett matt
pa normalisering i stallet for pa malet, och det syns inte i utfallet. Inga filer och
ingen nedladdad data berors (projektregel 15).
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from otoswitch.traningsmal import (  # noqa: E402
    bygg_mal,
    skalfaktor,
    winsorgrans,
    winsorisera,
)

POPS = ["P1SC", "P1HC"]


def ram(n=100, fro=0):
    rng = np.random.default_rng(fro)
    d = pd.DataFrame({
        "chrom": ["chr1"] * n, "start": np.arange(n) * 1000,
        "end": np.arange(n) * 1000 + 1000})
    for p in POPS:
        v = rng.random(n) * 10
        v[: n // 3] = 0.0                      # bindningar pa noll som i deras facit
        d[f"{p}_d"] = v
        d[f"{p}_v"] = rng.random(n) * 200      # annan skala
    return d


def test_skalfaktor_ignorerar_nollor():
    d = np.array([0.0, 0.0, 2.0, 4.0])         # median(>0) = 3
    v = np.array([0.0, 10.0, 20.0, 30.0])      # median(>0) = 20
    assert skalfaktor(d, v) == pytest.approx(3 / 20)


def test_skalfaktor_kraver_positiva():
    with pytest.raises(ValueError):
        skalfaktor(np.zeros(5), np.arange(5.0))


def test_winsorisera_ar_tak_utan_golv():
    v = np.array([0.0, 1.0, 5.0, 100.0])
    assert winsorisera(v, 5.0).tolist() == [0.0, 1.0, 5.0, 5.0]


def test_winsorgrans_mot_numpy():
    rng = np.random.default_rng(1)
    v = rng.random(10_000) * 1000
    assert winsorgrans(v, 99.9) == pytest.approx(np.percentile(v, 99.9))


def test_arm_A_ror_inte_facitet():
    m = ram()
    tr = np.ones(len(m), dtype=bool)
    ut, par = bygg_mal(m, "A_deras", POPS, tr)
    for p in POPS:
        assert np.array_equal(ut[p].to_numpy(), m[f"{p}_d"].to_numpy())
    assert "skalfaktor_k" not in par


def test_arm_B_skalar_och_winsoriserar():
    m = ram()
    tr = np.ones(len(m), dtype=bool)
    ut, par = bygg_mal(m, "B_vart", POPS, tr)
    k = par["skalfaktor_k"]
    for p in POPS:
        g = par["winsorgranser"][p]
        vantat = np.minimum(m[f"{p}_v"].to_numpy(), g) * k
        assert np.allclose(ut[p].to_numpy(), vantat)
        assert ut[p].max() <= g * k + 1e-9


def test_granserna_raknas_ENBART_pa_train():
    """Lackagespärren: val-/testfonstrens varden far inte pverka transformen."""
    m = ram(n=200, fro=3)
    tr = np.zeros(len(m), dtype=bool)
    tr[:100] = True
    ut1, par1 = bygg_mal(m, "B_vart", POPS, tr)

    # Satt extrema varden i de fonster som INTE ar train. Transformen ska vara oforandrad.
    m2 = m.copy()
    for p in POPS:
        v = m2[f"{p}_v"].to_numpy().copy()
        v[100:] = 1e9
        m2[f"{p}_v"] = v
    ut2, par2 = bygg_mal(m2, "B_vart", POPS, tr)

    assert par1["skalfaktor_k"] == pytest.approx(par2["skalfaktor_k"])
    for p in POPS:
        assert par1["winsorgranser"][p] == pytest.approx(par2["winsorgranser"][p])
        # Train-fonstren ska ha identiska mal trots de extrema val-vardena.
        assert np.allclose(ut1[p].to_numpy()[:100], ut2[p].to_numpy()[:100])


def test_winsorisering_traffar_ratt_antal():
    m = ram(n=1000, fro=5)
    tr = np.ones(len(m), dtype=bool)
    _, par = bygg_mal(m, "B_vart", POPS, tr)
    for p in POPS:
        n = par["n_winsoriserade"][p]
        # p99.9 av 1000 varden -> omkring ett fonster over gransen
        assert 0 <= n <= 5, (p, n)


def test_okand_arm():
    with pytest.raises(ValueError):
        bygg_mal(ram(), "C", POPS, np.ones(100, dtype=bool))


def test_malen_skiljer_sig_mellan_armarna():
    """Trivialt men bindande: armarna far inte rka bli identiska."""
    m = ram()
    tr = np.ones(len(m), dtype=bool)
    a, _ = bygg_mal(m, "A_deras", POPS, tr)
    b, _ = bygg_mal(m, "B_vart", POPS, tr)
    for p in POPS:
        assert not np.allclose(a[p].to_numpy(), b[p].to_numpy())
