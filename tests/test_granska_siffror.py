"""Tests for the figure-provenance screen (METHODOLOGY rules 16 and 17).

The screen was written on 2026-12-13 and used on the whole corpus before it had a single
test, which is the same mistake it exists to catch. These tests pin the tokeniser and the
matching, both of which were found to be wrong by inspection after the fact: thousand
separators were split at the second comma, the Unicode minus was not recognised as a sign,
and a document printing a magnitude where the stored value is signed did not match.

Hermetic: synthetic documents and JSON in tmp_path, no repository data.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from granska_siffror import TAL, granska, kallor, platta  # noqa: E402


def tokens(s: str) -> list[str]:
    return [m.group(1) for m in TAL.finditer(s)]


# --- tokeniser -------------------------------------------------------------

def test_tusenavskiljare_lases_helt():
    """1,492,972 must be one token, not 1,492 and 972."""
    assert tokens("1,492,972 celler") == ["1,492,972"]


def test_tva_grupper_tusenavskiljare():
    assert tokens("105,254 toppar") == ["105,254"]


def test_unicode_minus_ar_ett_tecken():
    """Documents use U+2212 as often as the ASCII hyphen."""
    assert tokens("−0.2527") == ["−0.2527"]


def test_ascii_och_unicode_minus_bada_fangas():
    assert tokens("-0.25 och −0.26") == ["-0.25", "−0.26"]


def test_plustecken_behalls():
    assert tokens("+0.5752") == ["+0.5752"]


def test_decimal_utan_tecken():
    assert tokens("rho 0.4012 har") == ["0.4012"]


def test_inget_tal_ur_ord():
    assert tokens("chr19 och mm10") == []


# --- flattening ------------------------------------------------------------

def test_platta_ger_flera_precisioner():
    ut: set[str] = set()
    platta({"rho": 0.5752}, ut)
    assert "0.5752" in ut
    assert "0.575" in ut
    assert "+0.5752" in ut


def test_platta_ger_belopp_for_negativa():
    """A document may print the magnitude with the sign in another column."""
    ut: set[str] = set()
    platta({"delta": -0.0041}, ut)
    assert "-0.0041" in ut
    assert "0.0041" in ut, "beloppet maste accepteras"


def test_platta_tar_heltal_med_avskiljare():
    ut: set[str] = set()
    platta({"n": 1492972}, ut)
    assert "1,492,972" in ut
    assert "1492972" in ut


def test_platta_hoppar_over_bool():
    ut: set[str] = set()
    platta({"pass": True}, ut)
    assert "1" not in ut and "1.0" not in ut


def test_platta_gar_genom_listor_och_nast():
    ut: set[str] = set()
    platta({"a": [{"b": 0.1234}]}, ut)
    assert "0.1234" in ut


# --- source detection ------------------------------------------------------

def test_kallor_hittar_refererade_filer(tmp_path, monkeypatch):
    import granska_siffror as gs
    (tmp_path / "results").mkdir()
    f = tmp_path / "results" / "x_20260101-000000.json"
    f.write_text("{}")
    monkeypatch.setattr(gs, "ROOT", tmp_path)
    assert kallor("se `results/x_20260101-000000.json` for detaljer") == [f]


def test_kallor_ignorerar_fil_som_inte_finns(tmp_path, monkeypatch):
    import granska_siffror as gs
    monkeypatch.setattr(gs, "ROOT", tmp_path)
    assert kallor("results/finns_inte.json") == []


# --- end to end ------------------------------------------------------------

@pytest.fixture
def projekt(tmp_path, monkeypatch):
    import granska_siffror as gs
    (tmp_path / "results").mkdir()
    (tmp_path / "docs").mkdir()
    monkeypatch.setattr(gs, "ROOT", tmp_path)
    return tmp_path


def _skriv(projekt: Path, varden: dict, text: str) -> Path:
    (projekt / "results" / "r_20260101-000000.json").write_text(json.dumps(varden))
    doc = projekt / "docs" / "d_resultat.md"
    doc.write_text("**Result JSON:** `results/r_20260101-000000.json`\n\n" + text)
    return doc


def test_matchande_tal_flaggas_inte(projekt):
    doc = _skriv(projekt, {"rho": 0.5752}, "Korrelationen var `+0.5752`.")
    _, okanda, utan = granska(doc, tyst=True)
    assert okanda == 0 and utan == 0


def test_omatchat_tal_flaggas(projekt):
    doc = _skriv(projekt, {"rho": 0.5752}, "Korrelationen var `+0.9999`.")
    _, okanda, _ = granska(doc, tyst=True)
    assert okanda == 1


def test_dokument_utan_kalla_rapporteras(projekt):
    doc = projekt / "docs" / "d_resultat.md"
    doc.write_text("Korrelationen var 0.5.")
    _, _, utan = granska(doc, tyst=True)
    assert utan == 1


def test_belopp_mot_lagrat_negativt_matchar(projekt):
    """The real case: the table prints 0.0041, the JSON stores -0.0041."""
    doc = _skriv(projekt, {"delta": -0.0041}, "| skillnad | 0.0041 |")
    _, okanda, _ = granska(doc, tyst=True)
    assert okanda == 0


def test_tusenavskiljare_mot_lagrat_heltal(projekt):
    doc = _skriv(projekt, {"n": 1492972}, "Totalt `1,492,972` fragment.")
    _, okanda, _ = granska(doc, tyst=True)
    assert okanda == 0


def test_kodblock_raknas_inte(projekt):
    doc = _skriv(projekt, {"rho": 0.5}, "Text.\n\n```\nrho = 0.9999\n```\n")
    _, okanda, _ = granska(doc, tyst=True)
    assert okanda == 0, "tal inne i kodblock ar inte pastaenden"


def test_regelhanvisning_undantas(projekt):
    doc = _skriv(projekt, {"rho": 0.5}, "Enligt rule 16.3 galler detta.")
    _, okanda, _ = granska(doc, tyst=True)
    assert okanda == 0
