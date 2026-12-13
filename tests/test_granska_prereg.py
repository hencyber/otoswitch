"""Tests for the pre-registration checker (METHODOLOGY rules 13, 16 and 17).

Written before quoting its output, unlike the two tools before it. Its first run over the
pre-registrations reported eight criteria without a failure scenario; all eight turned out to
be headings that say outright they are not gates, or narrative headings that are not criteria
at all. These tests pin both exclusions, since getting them wrong is what produced the false
alarms.
"""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from granska_prereg import avsnitt, granska  # noqa: E402

GRIND = """### `D1` — Something Gated

- **Requirement:** rho >= 0.40.
- **This criterion fails if** rho stays below 0.40.
"""


def _skriv(tmp_path: Path, text: str) -> Path:
    p = tmp_path / "x_prereg.md"
    p.write_text(text)
    return p


# --- what counts as a criterion -------------------------------------------

def test_backtickad_rubrik_ar_ett_kriterium():
    assert [n for n, _ in avsnitt("### `DR1_INDUCTION` — the gate\n\nfails if nothing.\n")] \
        == ["DR1_INDUCTION"]


def test_rubrik_med_tankstreck_ar_ett_kriterium():
    assert [n for n, _ in avsnitt("### D7 — a gate\n\nfails if x.\n")] == ["D7"]


def test_berattande_rubrik_ar_inget_kriterium():
    """The real false alarm: "### A5 Is an Arm We Did Not Know We Had"."""
    assert avsnitt("### A5 Is an Arm We Did Not Know We Had\n\nSome prose.\n") == []


def test_rubrik_utan_namn_ar_inget_kriterium():
    assert avsnitt("### Summary of the run\n\nprose\n") == []


# --- headings that say they are not gates ---------------------------------

def test_no_threshold_undantas():
    assert avsnitt("### `G3` — Arrangement *(descriptive, no threshold)*\n\nprose\n") == []


def test_without_threshold_undantas():
    """The second D7 heading: "Remains Without Threshold"."""
    assert avsnitt("### D7 Remains Without Threshold — With a Measurement\n\nprose\n") == []


def test_does_not_gate_undantas():
    assert avsnitt("### D7 — GFI1 Site Is Reported, Does Not Gate\n\nprose\n") == []


def test_diagnostic_undantas():
    assert avsnitt("### `P5` — seed spread *(diagnostic, no threshold)*\n\nprose\n") == []


# --- the rule 13 check ----------------------------------------------------

def test_kriterium_med_felscenario_passerar(tmp_path, capsys):
    k, f, _ = granska(_skriv(tmp_path, GRIND), tyst=True)
    assert (k, f) == (1, 0)


def test_kriterium_utan_felscenario_flaggas(tmp_path):
    text = "### `D1` — Something Gated\n\n- **Requirement:** rho >= 0.40.\n"
    k, f, _ = granska(_skriv(tmp_path, text), tyst=True)
    assert (k, f) == (1, 1)


def test_svenskt_felscenario_godtas(tmp_path):
    text = "### `D1` — En grind\n\nKriteriet **faller om** rho understiger 0.40.\n"
    _, f, _ = granska(_skriv(tmp_path, text), tyst=True)
    assert f == 0


def test_flera_kriterier_rapporteras_var_for_sig(tmp_path):
    text = GRIND + "\n### `D2` — Another\n\n- Requirement only.\n"
    k, f, _ = granska(_skriv(tmp_path, text), tyst=True)
    assert (k, f) == (2, 1)


# --- the control note, which must not gate --------------------------------

def test_kontrollnotering_ar_bara_en_notering(tmp_path, capsys):
    """Rule 16.1 cannot be judged from text, so its absence is noted, never failed."""
    _, f, c = granska(_skriv(tmp_path, GRIND), tyst=True)
    assert f == 0, "felscenariot finns, sa regel 13 ar uppfylld"
    assert c == 2, "bade positiv och null saknas, men bara som noteringar"
    assert "noterat" in capsys.readouterr().out


def test_namnd_permutationskontroll_noteras_inte(tmp_path, capsys):
    text = GRIND + "\nControls: 1,000 permutations of the labels.\n"
    _, _, c = granska(_skriv(tmp_path, text), tyst=True)
    assert c == 1, "null-kontrollen ar namnd, bara den positiva saknas"


def test_dokument_utan_kriterier(tmp_path, capsys):
    k, f, c = granska(_skriv(tmp_path, "# Bara prosa\n\nIngenting gated.\n"), tyst=False)
    assert (k, f, c) == (0, 0, 0)
    assert "inga kriterierubriker" in capsys.readouterr().out
