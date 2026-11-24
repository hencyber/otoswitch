"""Tester för mognadsaxelns profilberäkning, mot för hand räknade svar.

`_profile` hade två fel som granskningen 2026-11-24 fann:
  1. bins avrundades nedåt, så regionens svans ignorerades tyst
  2. regioner smalare än bin_size gav en tom profil och därmed NaN

Dessa tester låser fast båda.
"""

from __future__ import annotations

import numpy as np
import pytest

from otoswitch.maturity import (
    _merge,
    _profile,
    consensus_reproducible,
    log_change,
)


def peaks(*rows) -> np.ndarray:
    """(start, end, signalValue) som Nx3-array."""
    return np.asarray(rows, dtype=float)


# ---------------------------------------------------------------- tackning

def test_hela_regionen_tacks_nar_bredden_inte_ar_jamnt_delbar():
    """1096 bp med 100 bp-bins kraver 11 bins, inte 10. Regressionstest."""
    p = _profile(peaks((0, 10_000, 5.0)), 0, 1096, 100)
    assert len(p) == 11
    assert np.all(p == 5.0)


def test_jamnt_delbar_bredd_ger_exakt_antal():
    assert len(_profile(peaks((0, 10_000, 1.0)), 0, 1000, 100)) == 10


def test_region_smalare_an_bin_size_ger_en_bin_inte_tom():
    """99 bp gav tidigare n = 0 -> tom profil -> NaN vid .mean(). Regressionstest."""
    p = _profile(peaks((0, 10_000, 3.0)), 0, 99, 100)
    assert len(p) == 1
    assert p[0] == 3.0
    assert not np.isnan(p.mean())


def test_region_med_bredd_noll_ger_en_bin_utan_krasch():
    p = _profile(peaks((0, 10_000, 3.0)), 500, 500, 100)
    assert len(p) == 1
    assert not np.isnan(p.mean())


def test_svansen_raknas_med_i_medelvardet():
    """En topp som BARA ligger i svansen maste synas.

    Region 0-150, bins om 100. Toppen 120-140 ligger i andra binen, som med
    nedatavrundning inte fanns. Da blev medelvardet 0.
    """
    p = _profile(peaks((120, 140, 8.0)), 0, 150, 100)
    assert len(p) == 2
    assert p[1] == 8.0
    assert p.mean() == pytest.approx(4.0)


# ---------------------------------------------------------------- avgransning

def test_toppar_utanfor_regionen_raknas_inte():
    """Sista binen kan stracka sig forbi end, men hit-filtret ska stoppa det."""
    p = _profile(peaks((1200, 1300, 9.0)), 0, 1050, 100)
    assert len(p) == 11
    assert np.all(p == 0.0)


def test_topp_som_precis_nuddar_regionens_slut_raknas():
    p = _profile(peaks((1040, 1060, 7.0)), 0, 1050, 100)
    assert p[10] == 7.0


def test_topp_som_slutar_pa_start_raknas_inte():
    """Halvoppet intervall: en topp som slutar exakt pa start overlappar inte."""
    p = _profile(peaks((400, 500, 6.0)), 500, 1000, 100)
    assert np.all(p == 0.0)


def test_tom_toppmangd_ger_nollprofil_av_ratt_langd():
    p = _profile(np.empty((0, 3)), 0, 350, 100)
    assert len(p) == 4
    assert np.all(p == 0.0)


# ---------------------------------------------------------------- max per bin

def test_hogsta_signalen_vinner_i_overlappande_bin():
    p = _profile(peaks((0, 1000, 2.0), (0, 1000, 9.0), (0, 1000, 4.0)), 0, 100, 100)
    assert p[0] == 9.0


def test_bins_utan_topp_forblir_noll():
    p = _profile(peaks((0, 100, 5.0)), 0, 300, 100)
    assert list(p) == [5.0, 0.0, 0.0]


# ---------------------------------------------------------------- log_change

def test_log_change_positivt_nar_signalen_faller():
    assert log_change(4.0, 1.0, pseudocount=0.0) == pytest.approx(2.0)


def test_log_change_negativt_nar_signalen_stiger():
    assert log_change(1.0, 4.0, pseudocount=0.0) == pytest.approx(-2.0)


def test_log_change_noll_vid_ingen_forandring():
    assert log_change(3.0, 3.0) == pytest.approx(0.0)


def test_log_change_halls_andlig_av_pseudocount():
    v = log_change(1.0, 0.0, pseudocount=0.01)
    assert np.isfinite(v)
    assert v == pytest.approx(np.log2(1.01 / 0.01))


# ---------------------------------------------------------------- konsensus

def test_konsensus_kraver_overlapp_i_bada_replikaten():
    a = {"chr1": peaks((100, 200, 5.0), (500, 600, 5.0))}
    b = {"chr1": peaks((150, 250, 5.0))}
    out = consensus_reproducible([a, b])
    assert out == [("chr1", 100, 250)]          # 500-600 saknas i b


def test_konsensus_ar_oberoende_av_ordningen():
    """Regressionstest: huvudfelet var att resultatet berodde pa filordningen."""
    a = {"chr1": peaks((100, 200, 1.0), (800, 900, 1.0))}
    b = {"chr1": peaks((150, 250, 1.0), (820, 880, 1.0), (2000, 2100, 1.0))}
    assert consensus_reproducible([a, b]) == consensus_reproducible([b, a])


def test_konsensus_slapper_in_topp_som_bara_finns_i_andra_replikatet():
    """En topp i replikat 2 som overlappar en i replikat 1 ska rakna.

    Med den gamla ankar-logiken kunde intervallet aldrig vaxa utanfor replikat 1.
    """
    a = {"chr1": peaks((100, 150, 1.0))}
    b = {"chr1": peaks((140, 400, 1.0))}
    assert consensus_reproducible([a, b]) == [("chr1", 100, 400)]


def test_konsensus_hoppar_over_kromosom_som_saknas_i_ett_replikat():
    a = {"chr1": peaks((100, 200, 1.0)), "chr2": peaks((10, 20, 1.0))}
    b = {"chr1": peaks((100, 200, 1.0))}
    assert [c for c, _, _ in consensus_reproducible([a, b])] == ["chr1"]


def test_konsensus_med_tre_replikat_kraver_alla():
    a = {"chr1": peaks((100, 200, 1.0))}
    b = {"chr1": peaks((150, 250, 1.0))}
    c = {"chr1": peaks((900, 950, 1.0))}
    assert consensus_reproducible([a, b, c]) == []


def test_konsensus_pa_tom_indata_ger_tom_lista():
    assert consensus_reproducible([{}, {}]) == []


def test_merge_slar_ihop_angransande_intervall():
    assert _merge(np.array([[0, 100], [100, 200], [300, 400]])) == [(0, 200), (300, 400)]
