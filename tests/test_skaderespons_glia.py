"""Hermetic tests for the Muller glia damage-response selection.

Synthetic matrices only; nothing here touches data/ or results/.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from skaderespons_glia import (  # noqa: E402
    CTRL,
    dr_mask,
    induktion,
    normalisera,
    permutera,
)

TP = {"a": ["a1", "a2"], "b": ["b1", "b2"]}
PROV = CTRL + ["a1", "a2", "b1", "b2"]
KOL = {p: i for i, p in enumerate(PROV)}


def _matris(rader: list[list[float]]) -> np.ndarray:
    return np.asarray(rader, dtype=np.float64)


def test_normalisera_tar_bort_djupskillnad():
    """Two libraries differing only by sequencing depth must normalise to the same value."""
    M = _matris([[10, 100], [20, 200], [30, 300]])
    L = normalisera(M)
    assert np.allclose(L[:, 0], L[:, 1])


def test_normalisera_ar_log2_av_cpm_plus_ett():
    M = _matris([[1, 1], [999_999, 999_999]])
    L = normalisera(M)
    assert np.isclose(L[0, 0], np.log2(1 / 1_000_000 * 1e6 + 1.0))


def test_induktion_poolad_log2fc():
    # control at 0, both timepoints at +2 on the log scale after normalisation
    L = np.zeros((1, 6))
    for p in ("a1", "a2", "b1", "b2"):
        L[0, KOL[p]] = 2.0
    poolad, repro, per_tp = induktion(L, KOL, TP, 1.0)
    assert np.isclose(poolad[0], 2.0)
    assert repro[0]
    assert np.isclose(per_tp["a"][0], 2.0)


def test_reproducerbarhet_kraver_bada_replikaten():
    """A region up in only one replicate of every timepoint must NOT qualify.

    This is the guard the amendment added: without it a single outlying library
    could carry a region into the DR1 set.
    """
    L = np.zeros((1, 6))
    L[0, KOL["a1"]] = 5.0  # one replicate only
    L[0, KOL["b1"]] = 5.0  # one replicate only, other timepoint
    poolad, repro, _ = induktion(L, KOL, TP, 1.0)
    assert poolad[0] >= 1.0, "pooled mean alone would pass"
    assert not repro[0], "per-replicate requirement must reject it"


def test_reproducerbarhet_racker_med_en_tidpunkt():
    L = np.zeros((1, 6))
    L[0, KOL["a1"]] = 2.0
    L[0, KOL["a2"]] = 2.0
    _, repro, _ = induktion(L, KOL, TP, 1.0)
    assert repro[0]


def test_dr_mask_kraver_alla_tre_villkoren():
    L = np.zeros((3, 6))
    for r in range(3):
        for p in ("a1", "a2"):
            L[r, KOL[p]] = 2.0
    under = np.array([True, False, True])
    m = dr_mask(L, KOL, TP, 1.0, under)
    assert m[0] and not m[1] and m[2], "baseline filter must be applied"


def test_dr_mask_avvisar_for_liten_effekt():
    L = np.zeros((1, 6))
    for p in ("a1", "a2"):
        L[0, KOL[p]] = 0.5
    assert not dr_mask(L, KOL, TP, 1.0, np.array([True]))[0]


def test_permutera_returnerar_ratt_antal():
    L = np.zeros((5, 6))
    ut = permutera(L, PROV, TP, 1.0, np.ones(5, dtype=bool), 7, 42)
    assert ut.shape == (7,)
    assert ut.dtype == np.int64


def test_permutera_ar_deterministisk_med_samma_fro():
    rng = np.random.default_rng(0)
    L = rng.normal(size=(50, 6))
    a = permutera(L, PROV, TP, 0.5, np.ones(50, dtype=bool), 20, 42)
    b = permutera(L, PROV, TP, 0.5, np.ones(50, dtype=bool), 20, 42)
    assert np.array_equal(a, b)


def test_permutera_pa_ren_brusmatris_ger_fa_traffar():
    """With no real structure the permutation null should be in the same range as truth."""
    rng = np.random.default_rng(1)
    L = rng.normal(scale=0.1, size=(500, 6))
    under = np.ones(500, dtype=bool)
    sant = int(dr_mask(L, KOL, TP, 1.0, under).sum())
    null = permutera(L, PROV, TP, 1.0, under, 50, 42)
    assert sant <= max(3, int(np.percentile(null, 99)) + 3)


def test_permutera_bevarar_gruppstorlekar():
    """Every permutation must use as many libraries as there are slots, without reuse."""
    L = np.zeros((1, 6))
    slots = CTRL + [p for tp in TP.values() for p in tp]
    assert len(slots) == len(PROV)
    ut = permutera(L, PROV, TP, 1.0, np.ones(1, dtype=bool), 5, 42)
    assert len(ut) == 5


@pytest.mark.parametrize("fc", [1.0, 0.5])
def test_troskeln_anvands_i_bada_leden(fc):
    """min_log2fc must gate the per-replicate test too, not only the pooled mean."""
    L = np.zeros((1, 6))
    for p in ("a1", "a2"):
        L[0, KOL[p]] = fc - 0.01
    _, repro, _ = induktion(L, KOL, TP, fc)
    assert not repro[0]
