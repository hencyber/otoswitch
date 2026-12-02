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


@pytest.fixture
def falsk_indatatrad(monkeypatch, tmp_path):
    """Ett komplett men pahittat indatatrad.

    Testerna nedan provar SPARREN, inte om datan rakar ligga pa just den har
    maskinen. Rodegrunden i CI 2026-12-02 var att de last den riktiga datan, som ar
    gitignorerad: de gick grona har och roda for alla andra. Ett test vars utfall beror
    pa vad som finns nedladdat provar miljon, inte koden.
    """
    import replikat_idr

    rot = tmp_path / "data"
    serie = rot / "raw" / C.SERIES
    serie.mkdir(parents=True)
    namn = {"CHROMSIZES": rot / "raw" / "genome" / "mm10.chrom.sizes",
            "MATRIX": rot / "processed" / "peak_matrix.parquet",
            "MODEL": rot / "results" / "model_best.pt"}
    for p in namn.values():
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text("x")
    for rep_filer in C.MEASURED.values():
        for fn in rep_filer:
            (serie / fn).write_text("x")
    for attr, p in namn.items():
        monkeypatch.setattr(replikat_idr, attr, p)
    monkeypatch.setattr(C, "RAW", rot / "raw")
    return namn


def test_indatafiler_innehall_och_chromsizes():
    """Strukturen: ratt sokvagar, ratt antal. Ingen filsystemsberoende assertion."""
    filer = indatafiler()
    # Sokvagen som orsakade FileNotFoundError 2026-12-01 var ucsc_mm10; den ska vara genome.
    assert CHROMSIZES == ROOT / "data" / "raw" / "genome" / "mm10.chrom.sizes"
    assert CHROMSIZES in filer
    assert MATRIX in filer
    assert MODEL in filer
    for rep_filer in C.MEASURED.values():
        assert len(rep_filer) == 2
        for fn in rep_filer:
            assert (C.RAW / C.SERIES / fn) in filer
    assert len(filer) == 11
    # Sparren far bara rapportera filer som faktiskt saknas, oavsett vad som finns.
    saknade = kontrollera_indatafiler()
    assert set(saknade) <= set(filer)
    assert all(not p.exists() for p in saknade)


def test_sparren_ser_komplett_trad(falsk_indatatrad):
    assert kontrollera_indatafiler() == []


def test_dry_run_fangar_saknad_fil(monkeypatch, falsk_indatatrad):
    import replikat_idr

    saknad = falsk_indatatrad["CHROMSIZES"]
    saknad.unlink()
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

    saknad.write_text("x")
    assert kontrollera_indatafiler() == []
    assert main() == 0
