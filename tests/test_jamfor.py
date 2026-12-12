"""Tests for the like-for-like guard (METHODOLOGY rule 16.3)."""

from __future__ import annotations

import pytest

from otoswitch.jamfor import OlikaArmar, kontrollera_alla, kontrollera_lika


def test_lika_armar_slapps_igenom():
    a = {"name": "DR1_300", "width": 300, "threshold": 0.70}
    b = {"name": "NONIND_300", "width": 300, "threshold": 0.70}
    kontrollera_lika(a, b)


def test_den_faktiska_buggen_fangas():
    """The real case: 300 bp foreground against a 500 bp control."""
    fg = {"name": "DR1_300", "width": 300, "threshold": 0.70}
    bg = {"name": "NONIND_500", "width": 500, "threshold": 0.70}
    with pytest.raises(OlikaArmar) as e:
        kontrollera_lika(fg, bg)
    assert "width" in str(e.value)
    assert "300" in str(e.value) and "500" in str(e.value)
    assert "DR1_300" in str(e.value) and "NONIND_500" in str(e.value)


def test_troskelskillnad_fangas():
    a = {"name": "a", "width": 300, "threshold": 0.70}
    b = {"name": "b", "width": 300, "threshold": 0.80}
    with pytest.raises(OlikaArmar, match="threshold"):
        kontrollera_lika(a, b)


def test_saknad_axel_ar_ocksa_fel():
    """An axis that was never recorded cannot be shown to match."""
    a = {"name": "a", "width": 300}
    b = {"name": "b", "width": 300, "threshold": 0.70}
    with pytest.raises(OlikaArmar, match="saknas"):
        kontrollera_lika(a, b)


def test_alla_problem_rapporteras_inte_bara_forsta():
    a = {"name": "a", "width": 300, "threshold": 0.70}
    b = {"name": "b", "width": 500, "threshold": 0.80}
    with pytest.raises(OlikaArmar) as e:
        kontrollera_lika(a, b)
    assert "width" in str(e.value) and "threshold" in str(e.value)


def test_egna_krav_kan_anges():
    a = {"name": "a", "width": 300, "threshold": 0.70, "strata": 5}
    b = {"name": "b", "width": 300, "threshold": 0.70, "strata": 10}
    kontrollera_lika(a, b)  # strata inte i standardkrav
    with pytest.raises(OlikaArmar, match="strata"):
        kontrollera_lika(a, b, krav=("width", "threshold", "strata"))


def test_tolerans_ar_noll_som_standard():
    a = {"name": "a", "width": 300, "threshold": 0.70}
    b = {"name": "b", "width": 300, "threshold": 0.7000001}
    with pytest.raises(OlikaArmar):
        kontrollera_lika(a, b)
    kontrollera_lika(a, b, tolerans=1e-6)


def test_bool_behandlas_inte_som_tal():
    """True == 1 numerically; a flag differing from a count must still fail."""
    a = {"name": "a", "width": 300, "threshold": 0.70, "flagga": True}
    b = {"name": "b", "width": 300, "threshold": 0.70, "flagga": 1}
    with pytest.raises(OlikaArmar, match="flagga"):
        kontrollera_lika(a, b, krav=("width", "threshold", "flagga"))


def test_strangvarden_jamfors_exakt():
    a = {"name": "a", "width": 300, "threshold": 0.70, "build": "mm10"}
    b = {"name": "b", "width": 300, "threshold": 0.70, "build": "mm39"}
    with pytest.raises(OlikaArmar, match="build"):
        kontrollera_lika(a, b, krav=("width", "threshold", "build"))


def test_kontrollera_alla_samlar_fel_fran_flera_par():
    armar = {
        "fg5": {"name": "fg5", "width": 500, "threshold": 0.80},
        "bg5": {"name": "bg5", "width": 500, "threshold": 0.80},
        "fg3": {"name": "fg3", "width": 300, "threshold": 0.80},
        "bg5b": {"name": "bg5b", "width": 500, "threshold": 0.70},
    }
    kontrollera_alla(armar, [("fg5", "bg5")])
    with pytest.raises(OlikaArmar) as e:
        kontrollera_alla(armar, [("fg5", "bg5"), ("fg3", "bg5b")])
    assert "width" in str(e.value) and "threshold" in str(e.value)


def test_okand_arm_rapporteras():
    armar = {"a": {"name": "a", "width": 300, "threshold": 0.70}}
    with pytest.raises(OlikaArmar, match="okand arm"):
        kontrollera_alla(armar, [("a", "finns_inte")])


def test_namnlosa_armar_far_lasbart_fel():
    with pytest.raises(OlikaArmar, match="arm A"):
        kontrollera_lika({"width": 300, "threshold": 0.7},
                         {"width": 500, "threshold": 0.7})
