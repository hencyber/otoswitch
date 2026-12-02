"""Intervallaritmetiken i scripts/replikat_idr.py mot en langsam referens.

Overlappsmattet I1 och narvaromatrisen I2 vilar helt pa dessa tva funktioner. En
missad kant forskjuter andelen enreplikatsstodda fonster utan att nagot larmar, sa
kravet ar BITIDENTISKT samma svar som den uppenbart korrekta loopen (projektregel 14.3).
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

from replikat_idr import (  # noqa: E402
    CHROMSIZES,
    MATRIX,
    MODEL,
    indatafiler,
    kontrollera_indatafiler,
    kvantisera,
    main,
    overlappar,
    slasamman,
)

from otoswitch import config as C  # noqa: E402


def ref_slasamman(starts, ends):
    iv = sorted(zip(starts.tolist(), ends.tolist(), strict=True))
    ut = []
    for s, e in iv:
        if ut and s <= ut[-1][1]:
            ut[-1][1] = max(ut[-1][1], e)
        else:
            ut.append([s, e])
    return np.array([a for a, _ in ut]), np.array([b for _, b in ut])


def ref_overlappar(qs, qe, ts, te):
    return np.array([any(b > s and a < e for a, b in zip(ts.tolist(), te.tolist(), strict=True))
                     for s, e in zip(qs.tolist(), qe.tolist(), strict=True)])


def test_slasamman_tom():
    s, e = slasamman(np.array([], dtype=int), np.array([], dtype=int))
    assert len(s) == 0 and len(e) == 0


def test_slasamman_kant_mot_kant():
    # [0,10) och [10,20) ror varandra utan att overlappa. De slas anda samman, och
    # det ar riktigt: baspartackningen ar identisk, sa overlappspredikatet andras inte.
    s, e = slasamman(np.array([0, 10]), np.array([10, 20]))
    assert s.tolist() == [0] and e.tolist() == [20]


def test_slasamman_inneslutet():
    s, e = slasamman(np.array([0, 2]), np.array([100, 5]))
    assert s.tolist() == [0] and e.tolist() == [100]


def test_overlappar_tom_mal():
    assert not overlappar(np.array([0]), np.array([5]),
                          np.array([], dtype=int), np.array([], dtype=int)).any()


def test_overlappar_kant():
    ts, te = np.array([10]), np.array([20])
    # [0,10) slutar precis dar malet borjar -> ingen overlapp
    assert not overlappar(np.array([0]), np.array([10]), ts, te)[0]
    assert overlappar(np.array([0]), np.array([11]), ts, te)[0]
    assert overlappar(np.array([19]), np.array([25]), ts, te)[0]
    assert not overlappar(np.array([20]), np.array([25]), ts, te)[0]


@pytest.mark.parametrize("fro", range(12))
def test_mot_referens(fro):
    rng = np.random.default_rng(fro)
    ts = rng.integers(0, 3000, 200)
    te = ts + rng.integers(1, 400, 200)
    qs = rng.integers(0, 3000, 300)
    qe = qs + rng.integers(1, 400, 300)

    ms, me = slasamman(ts, te)
    rs, re = ref_slasamman(ts, te)
    assert ms.tolist() == rs.tolist()
    assert me.tolist() == re.tolist()

    # Overlapp mot den sammanslagna mangden ska vara identiskt med overlapp mot
    # ravarianten - sammanslagning far inte andra predikatet.
    assert (overlappar(qs, qe, ms, me) == ref_overlappar(qs, qe, ts, te)).all()


def test_kvantisera_nivaer_och_monotoni():
    rng = np.random.default_rng(0)
    x = rng.lognormal(0, 1, 5000)
    q = kvantisera(x, 58)
    assert len(np.unique(q)) <= 58
    # Rangordningen far aldrig kastas om, bara plattas till.
    o = np.argsort(x)
    assert (np.diff(q[o]) >= 0).all()


def test_indatafiler_innehall_och_chromsizes():
    filer = indatafiler()
    assert CHROMSIZES == ROOT / "data" / "raw" / "genome" / "mm10.chrom.sizes"
    assert CHROMSIZES in filer
    assert MATRIX in filer
    assert MODEL in filer
    for rep_filer in C.MEASURED.values():
        assert len(rep_filer) == 2
        for fn in rep_filer:
            assert (C.RAW / C.SERIES / fn) in filer
    assert len(filer) == 11
    assert kontrollera_indatafiler() == []


def test_dry_run_fangar_saknad_fil(monkeypatch, tmp_path):
    import replikat_idr

    saknad = tmp_path / "finns_inte.chrom.sizes"
    monkeypatch.setattr(replikat_idr, "CHROMSIZES", saknad)
    assert kontrollera_indatafiler() == [saknad]

    monkeypatch.setattr(
        replikat_idr,
        "syntetisk",
        lambda *a, **kw: {
            "nivaer": None,
            "gap": 1.0,
            "som_fil": None,
            "n_regioner": 10000,
            "n_kallade": 5000,
            "recall": 0.95,
            "precision": 0.95,
            "idr_konvergens": [],
        },
    )
    monkeypatch.setattr(sys, "argv", ["replikat_idr.py", "--dry-run", "--idr-python", "dummy"])
    assert main() == 1

    monkeypatch.setattr(replikat_idr, "CHROMSIZES", CHROMSIZES)
    assert main() == 0
