"""Laset maste utlosa. En vakt som inte larmar ar varre an ingen vakt alls.

Testen provar inte att verify() slapper igenom ratt referens - det ar den latta halvan.
De provar att den AVBRYTER vid varje sorts tyst drift laset finns for: en flyttad
troskel, en bytt peakmangd, en bytt modell, en saknad eller tillkommen troskel.
"""

from __future__ import annotations

import copy
import json
from pathlib import Path

import pytest

from otoswitch import reflock

ROOT = Path(__file__).resolve().parents[1]
REF = ROOT / "data" / "processed" / "designref.json"


def _ref() -> dict:
    if not REF.exists():
        pytest.skip("designref.json saknas - kor scripts/designref.py forst")
    return json.loads(REF.read_text())


def _lock_exists() -> None:
    if not reflock.LOCK.exists():
        pytest.skip("reference_lock.json saknas")


def test_verifierar_den_riktiga_referensen() -> None:
    _lock_exists()
    lock = reflock.verify(_ref())
    assert lock["reference_content_sha256"] == reflock.content_hash(_ref())


def test_innehallshash_struntar_i_tidsstampel_och_commit() -> None:
    """Hela skalet att hasha innehallet: filhashen andras vid varje korning."""
    a = _ref()
    b = copy.deepcopy(a)
    b["timestamp_utc"] = "1999-01-01T00:00:00+00:00"
    b["git_commit"] = "deadbee"
    assert reflock.content_hash(a) == reflock.content_hash(b)


@pytest.mark.parametrize("delta", [1e-9, -1e-9, 0.001, 1.0])
def test_avbryter_nar_en_troskel_flyttats(delta: float) -> None:
    _lock_exists()
    ref = copy.deepcopy(_ref())
    ref["reference"]["undanhallen"]["A1_selektivitet"]["median"] += delta
    with pytest.raises(reflock.ReferenceMismatch) as e:
        reflock.verify(ref)
    assert "D1 golv" in str(e.value)


def test_avbryter_nar_taket_flyttats() -> None:
    _lock_exists()
    ref = copy.deepcopy(_ref())
    ref["reference"]["undanhallen"]["A1_selektivitet"]["p95"] *= 1.5
    with pytest.raises(reflock.ReferenceMismatch) as e:
        reflock.verify(ref)
    assert "D8 tak" in str(e.value)


def test_avbryter_nar_peakmangden_bytts() -> None:
    _lock_exists()
    ref = copy.deepcopy(_ref())
    ref["peakset"]["sha256"] = "0" * 64
    with pytest.raises(reflock.ReferenceMismatch) as e:
        reflock.verify(ref)
    assert "peakmangdens sha256" in str(e.value)


def test_avbryter_nar_modellen_bytts() -> None:
    _lock_exists()
    ref = copy.deepcopy(_ref())
    ref["oracle"]["sha256"] = "1" * 64
    with pytest.raises(reflock.ReferenceMismatch) as e:
        reflock.verify(ref)
    assert "oraklets checkpoint" in str(e.value)


def test_avbryter_nar_flanken_bytts() -> None:
    _lock_exists()
    ref = copy.deepcopy(_ref())
    ref["embedding"]["flank_sha256"] = "2" * 64
    with pytest.raises(reflock.ReferenceMismatch) as e:
        reflock.verify(ref)
    assert "flankens sha256" in str(e.value)


def test_avbryter_nar_ablationsdragningarna_bytts() -> None:
    """dSOX over en dragning i stallet for fem flyttade medianen 9 % i verkligheten."""
    _lock_exists()
    ref = copy.deepcopy(_ref())
    ref["diagnostics"]["dsox_draws"] = 1
    with pytest.raises(reflock.ReferenceMismatch) as e:
        reflock.verify(ref)
    assert "ablationsdragningar" in str(e.value)


def test_avbryter_nar_en_troskel_saknas() -> None:
    _lock_exists()
    ref = copy.deepcopy(_ref())
    del ref["reference"]["undanhallen"]["A5_p21usc"]
    with pytest.raises(reflock.ReferenceMismatch) as e:
        reflock.verify(ref)
    assert "saknas i referensen" in str(e.value)


def test_avbryter_nar_laset_saknas(tmp_path, monkeypatch) -> None:
    monkeypatch.setattr(reflock, "LOCK", tmp_path / "finns_inte.json")
    with pytest.raises(reflock.ReferenceMismatch) as e:
        reflock.verify(_ref())
    assert "--update-lock" in str(e.value)


def test_felmeddelandet_sager_vad_man_ska_gora() -> None:
    _lock_exists()
    ref = copy.deepcopy(_ref())
    ref["reference"]["genomtackande"]["A4_gc"]["p75"] = 0.9
    with pytest.raises(reflock.ReferenceMismatch) as e:
        reflock.verify(ref)
    msg = str(e.value)
    assert "Ingen korning startas" in msg
    assert "--update-lock" in msg
    assert "D4 ovre korridor" in msg


def test_write_och_build_ar_konsistenta(tmp_path, monkeypatch) -> None:
    monkeypatch.setattr(reflock, "LOCK", tmp_path / "las.json")
    ref = _ref()
    path = reflock.write(ref)
    assert json.loads(path.read_text()) == reflock.build(ref)
    assert reflock.verify(ref)["reference_content_sha256"] == reflock.content_hash(ref)


def test_alla_grindande_trosklar_ar_lasta() -> None:
    """Varje tal som grindar en kandidat ska finnas i laset - inga glapp."""
    _lock_exists()
    lock = reflock.load()
    for scope in reflock.SCOPES:
        for arm, stat, why in reflock.LOCKED:
            key = f"{scope}/{arm}/{stat}"
            assert key in lock["thresholds"], f"{why} ({key}) ar inte last"
