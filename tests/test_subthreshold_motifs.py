"""Enhetstester for sub-threshold motivdetektor i scripts/audit_ap3_och_mogen_grammatik.py.

Verifierar att `detect_subthreshold_hits` exakt skiljer sekvenser som enbart
har >= 0.80 x max SOX2-traffar fran sekvenser som smyger in extra
sub-threshold-traffar i [0.65, 0.80) x max.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "src"))

from audit_ap3_och_mogen_grammatik import detect_subthreshold_hits  # noqa: E402
from motivberoende import pwm_logodds  # noqa: E402

MOTIF_PATH = ROOT / "data" / "motifs" / "SOX2_MA0143.5.json"


def _sox2_lo_and_variants() -> tuple[np.ndarray, str, str, str]:
    """Bygg SOX2 PWM, ren konsensus (>=0.80), enstaka-basmuterad sub-traff ([0.65, 0.80))
    samt ett neutralt 300 bp-bakgrundsfonster helt utan SOX2-traffar."""
    if not MOTIF_PATH.exists():
        pytest.skip("SOX2_MA0143.5.json saknas")
    pfm = json.loads(MOTIF_PATH.read_text())["pfm"]
    lo = pwm_logodds(pfm)
    mx = float(lo.max(axis=0).sum())
    w = lo.shape[1]
    cons = "".join("ACGT"[int(i)] for i in lo.argmax(axis=0))

    # Hitta en 7-mer som exakt faller i [0.65 * mx, 0.80 * mx)
    sub_7mer = None
    for pos in range(w):
        for b in "ACGT":
            cand = list(cons)
            cand[pos] = b
            cand_s = "".join(cand)
            sc = sum(float(lo["ACGT".index(ch), j]) for j, ch in enumerate(cand_s))
            if 0.65 * mx <= sc < 0.80 * mx:
                sub_7mer = cand_s
                break
        if sub_7mer is not None:
            break
    assert sub_7mer is not None, "Kunde inte konstruera [0.65, 0.80)-kandidat for SOX2"

    # Neutral poly-G/C-omgivning utan oavsiktliga SOX2-traffar (konsensus ar AT-rik)
    bg = "GCGC" * 75  # 300 bp
    assert detect_subthreshold_hits([bg], lo, 0.80, 0.65, device="cpu")[0]["n_lo"] == 0
    return lo, cons, sub_7mer, bg


def test_skiljer_ren_080_fran_smugglad_065_080() -> None:
    lo, cons, sub_7mer, bg = _sox2_lo_and_variants()
    w = lo.shape[1]

    # Sekvens A: exakt 1 traff >= 0.80, noll i [0.65, 0.80)
    seq_clean = bg[:60] + cons + bg[60 + w:]
    # Sekvens B: exakt 1 traff >= 0.80 + 1 smugglad traff i [0.65, 0.80)
    seq_smuggled = bg[:60] + cons + bg[60 + w:180] + sub_7mer + bg[180 + w:]
    # Sekvens C: 0 traffar >= 0.80 + 2 smugglade traffar i [0.65, 0.80)
    seq_only_sub = bg[:40] + sub_7mer + bg[40 + w:200] + sub_7mer + bg[200 + w:]

    res = detect_subthreshold_hits(
        [seq_clean, seq_smuggled, seq_only_sub], lo, hi_frac=0.80, lo_frac=0.65, device="cpu"
    )
    assert len(res) == 3

    clean, smuggled, only_sub = res
    assert clean["n_hi"] == 1
    assert clean["n_lo"] == 1
    assert clean["n_sub"] == 0
    assert clean["has_sub"] is False
    assert clean["sub_hits"] == []

    assert smuggled["n_hi"] == 1
    assert smuggled["n_lo"] == 2
    assert smuggled["n_sub"] == 1
    assert smuggled["has_sub"] is True
    assert (180, 180 + w) in smuggled["sub_hits"]
    assert smuggled["extra_bases"] == w

    assert only_sub["n_hi"] == 0
    assert only_sub["n_lo"] == 2
    assert only_sub["n_sub"] == 2
    assert only_sub["has_sub"] is True


def test_tom_lista_och_ogiltig_troskel() -> None:
    lo, _, _, _ = _sox2_lo_and_variants()
    assert detect_subthreshold_hits([], lo) == []
    with pytest.raises(ValueError):
        detect_subthreshold_hits(["ACGT" * 25], lo, hi_frac=0.65, lo_frac=0.80)
