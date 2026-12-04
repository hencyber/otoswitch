"""JSON writing must survive a strict parser.

Five tracked provenance files could not be read by `JSON.parse` because Python wrote
`NaN`/`Infinity` literals. The repository is public, so a report a reviewer cannot load is
not provenance. These tests pin the guarantee. No files are touched (project rule 15).
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from otoswitch.jsonio import ar_strikt_giltig, dump, dumps, sanera  # noqa: E402


def strikt(s: str):
    def avvisa(c):
        raise ValueError(c)
    return json.loads(s, parse_constant=avvisa)


def test_finita_varden_rors_inte():
    obj = {"a": 1, "b": 2.5, "c": -0.0, "d": "text", "e": True, "f": None}
    assert sanera(obj) == obj


def test_nan_och_inf_blir_null():
    obj = {"nan": float("nan"), "inf": float("inf"), "ninf": float("-inf")}
    assert sanera(obj) == {"nan": None, "inf": None, "ninf": None}


def test_nastlade_strukturer():
    obj = {"x": [1.0, float("nan"), {"y": float("inf")}], "z": (float("-inf"), 2)}
    assert sanera(obj) == {"x": [1.0, None, {"y": None}], "z": [None, 2]}


def test_dumps_ar_strikt_parsbar():
    s = dumps({"or": float("inf"), "fdr": float("nan"), "rho": 0.5474})
    assert "NaN" not in s and "Infinity" not in s
    assert strikt(s) == {"or": None, "fdr": None, "rho": 0.5474}


def test_dumps_slutar_med_radbrytning():
    assert dumps({"a": 1}).endswith("\n")


def test_heltal_forblir_heltal():
    s = dumps({"n": 4378, "andel": 0.5})
    assert '"n": 4378' in s


def test_dump_skriver_fil(tmp_path):
    p = dump({"a": float("nan")}, tmp_path / "r.json")
    assert ar_strikt_giltig(p)
    assert json.loads(p.read_text())["a"] is None


def test_ar_strikt_giltig_fangar_pythons_default(tmp_path):
    """The exact defect: json.dumps writes a file Python reads and JSON.parse will not."""
    p = tmp_path / "trasig.json"
    p.write_text(json.dumps({"or": float("inf")}, indent=2))
    assert json.loads(p.read_text())["or"] == math.inf      # Python laser den
    assert not ar_strikt_giltig(p)                           # strikt parser gor det inte
    dump(json.loads(p.read_text()), p)
    assert ar_strikt_giltig(p)


def test_allow_nan_spar_ar_aktiv(monkeypatch):
    """If sanera ever misses something, dumps must raise rather than write bad JSON."""
    import otoswitch.jsonio as m
    monkeypatch.setattr(m, "sanera", lambda o: o)
    with pytest.raises(ValueError):
        m.dumps({"x": float("inf")})
