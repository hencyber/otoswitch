"""Tests for the figure classifier (METHODOLOGY rules 16 and 17).

The classifier's output was quoted — "224 result-like figures cannot be traced" — before it
had a single test, and its first `derived` implementation had already been found misleading
once: a combinatorial pairwise sweep explained 91.7 % of random targets for a document with
191 stored values. A tool whose numbers are reported needs tests, which is rule 17 applied to
the checking tools themselves.

Hermetic: synthetic documents and result files in tmp_path.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from klassa_siffror import RESULTATLIK, harledd_i_text, tal_i  # noqa: E402

# --- shape of a result-like figure -----------------------------------------

@pytest.mark.parametrize("s", ["0.123", "+0.1234", "-0.123", "−0.1234", "1.000"])
def test_resultatlika_former(s):
    assert RESULTATLIK.fullmatch(s)


@pytest.mark.parametrize("s", ["0.12", "12.345", "5.0609", "1000", "0.12345"])
def test_icke_resultatlika_former(s):
    assert not RESULTATLIK.fullmatch(s)


# --- reading numbers out of a result file ----------------------------------

def test_tal_i_laser_nastlade_strukturer(tmp_path):
    f = tmp_path / "r.json"
    f.write_text(json.dumps({"a": 0.5, "b": {"c": [1.5, {"d": -0.25}]}}))
    assert tal_i(f) == {0.5, 1.5, -0.25}


def test_tal_i_hoppar_over_bool(tmp_path):
    f = tmp_path / "r.json"
    f.write_text(json.dumps({"pass": True, "fail": False, "x": 0.5}))
    assert tal_i(f) == {0.5}


def test_tal_i_tal_fil_som_inte_ar_json(tmp_path):
    f = tmp_path / "r.json"
    f.write_text("inte json alls")
    assert tal_i(f) == set()


# --- the derivation check, which must stay narrow --------------------------

def test_harledning_accepteras_nar_operanderna_star_pa_raden():
    rad = "Observed +0.4709 against null B's +0.4599, a margin of 0.011."
    assert harledd_i_text(0.011, rad, set(), 5e-4)


def test_harledning_avvisas_nar_operanderna_saknas_pa_raden():
    """The whole point: operands elsewhere in the file do not count."""
    rad = "The margin is 0.011."
    assert harledd_i_text(0.011, rad, {0.4709, 0.4599}, 5e-4) is None


def test_summa_pa_raden():
    rad = "0.2000 plus 0.3000 gives 0.500"
    assert harledd_i_text(0.5, rad, set(), 5e-4)


def test_medelvarde_pa_raden():
    rad = "0.4000 and 0.6000 average 0.500"
    assert harledd_i_text(0.5, rad, set(), 5e-4)


def test_kvot_pa_raden():
    rad = "0.6000 divided by 2.0000 is 0.300"
    assert harledd_i_text(0.3, rad, set(), 5e-4)


def test_unicode_minus_som_operand():
    rad = "from −0.4783 to +0.4004 is 0.8787"
    assert harledd_i_text(0.8787, rad, set(), 5e-4)


def test_malvardet_sjalvt_raknas_inte_som_operand():
    """0.500 - 0.500 = 0 must not make 0.500 explain itself."""
    rad = "the value 0.500 appears here"
    assert harledd_i_text(0.5, rad, set(), 5e-4) is None


def test_slumptal_harleds_sallan_med_radkravet():
    """The measurement that condemned the combinatorial version, as a test.

    With operands confined to one line, a random target should almost never find an
    explanation. The old pairwise sweep over many stored values reached 91.7 %.
    """
    import random
    r = random.Random(42)
    rad = " ".join(f"{r.random():.4f}" for _ in range(8))
    traffar = sum(1 for _ in range(400)
                  if harledd_i_text(round(r.random(), 4), rad, set(), 5e-5))
    assert traffar / 400 < 0.25, f"for slapp: {traffar / 400:.1%}"


def test_toleransen_respekteras():
    rad = "0.5000 minus 0.2000"
    assert harledd_i_text(0.300, rad, set(), 5e-4)
    assert harledd_i_text(0.302, rad, set(), 5e-4) is None
