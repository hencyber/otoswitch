"""Tester för de förregistrerade kriterierna K0-K4, mot för hand räknade svar.

Kriterierna kan inte köras på riktig data förrän experimentet finns (K1-K4 kräver
H3K27ac vid P6 och P21, som inte är publicerat). Därför testas logiken här mot
konstruerade indata där utfallet är känt i förväg.

K0 går att köra på befintlig data och valideras separat i
scripts/run_experiment_criteria.py.
"""

from __future__ import annotations

import numpy as np
import pytest

from otoswitch.criteria import (
    K2_MIN_MARGIN,
    bootstrap_diff_ci,
    bootstrap_median_ci,
    k0_celltype_control,
    k1_loses_h3k27ac,
    k2_specific_vs_background,
    k3_p6_carries_effect,
    k4_canonical_elements,
    permutation_p,
    verdict,
)


@pytest.fixture
def rng():
    return np.random.default_rng(20261122)


# ---------------------------------------------------------------- K0

def test_k0_passerar_nar_sc_overstiger_hc():
    o = k0_celltype_control(np.array([3.5, 4.1, 2.9, 3.8]))
    assert o.passed
    assert o.value == pytest.approx(3.65)


def test_k0_faller_nar_medianen_ar_negativ():
    assert not k0_celltype_control(np.array([-1.0, -2.0, 0.5])).passed


def test_k0_faller_pa_exakt_noll():
    """Kravet ar > 0, inte >= 0. En median pa noll ar ingen SC-anrikning."""
    assert not k0_celltype_control(np.array([-1.0, 1.0])).passed


def test_k0_bar_sitt_misslyckandescenario():
    assert "sorteringen" in k0_celltype_control(np.array([1.0])).failure_scenario


# ---------------------------------------------------------------- K1

def test_k1_passerar_pa_tydlig_nedgang(rng):
    o = k1_loses_h3k27ac(np.full(200, 1.5), rng, n_perm=200)
    assert o.passed
    assert o.value == pytest.approx(1.5)


def test_k1_faller_nar_signalen_ligger_kvar(rng):
    """Medianen kring noll: ingen nedgang, alltsa FAIL aven med stort n."""
    o = k1_loses_h3k27ac(rng.normal(0, 1, 500), rng, n_perm=200)
    assert not o.passed


def test_k1_faller_pa_negativ_median(rng):
    assert not k1_loses_h3k27ac(np.full(100, -0.8), rng, n_perm=200).passed


def test_k1_tom_indata_faller_utan_krasch(rng):
    o = k1_loses_h3k27ac(np.array([]), rng, n_perm=10)
    assert not o.passed


# ---------------------------------------------------------------- K2

def test_k2_passerar_nar_marginalen_racker(rng):
    o = k2_specific_vs_background(np.full(200, 1.2), np.full(200, 0.1), rng, n_perm=200)
    assert o.value == pytest.approx(1.1)
    assert o.passed


def test_k2_faller_nar_marginalen_ar_for_liten(rng):
    """Riktningen ratt men effekten under 0,5 - precis det fall K2 ska fanga."""
    o = k2_specific_vs_background(np.full(200, 0.3), np.full(200, 0.0), rng, n_perm=200)
    assert o.value == pytest.approx(0.3)
    assert not o.passed


def test_k2_graensfall_pa_troskeln_passerar(rng):
    """Kravet ar >= 0,5. Exakt 0,5 ska passera."""
    o = k2_specific_vs_background(np.full(300, K2_MIN_MARGIN), np.zeros(300),
                                  rng, n_perm=200)
    assert o.value == pytest.approx(K2_MIN_MARGIN)
    assert o.passed


def test_k2_faller_nar_bakgrunden_tappar_lika_mycket(rng):
    """Huvudscenariot: bada tappar 1,0 - ingen specificitet."""
    o = k2_specific_vs_background(np.full(200, 1.0), np.full(200, 1.0), rng, n_perm=200)
    assert o.value == pytest.approx(0.0)
    assert not o.passed


# ---------------------------------------------------------------- K3

def test_k3_passerar_nar_p6_bar_mer_an_halften():
    """P1=10, P6=4, P21=2: nedgang 8 totalt, 6 vid P6 -> 0,75."""
    o = k3_p6_carries_effect(np.array([10.0]), np.array([4.0]), np.array([2.0]))
    assert o.value == pytest.approx(0.75)
    assert o.passed


def test_k3_faller_nar_nedgangen_sker_sent():
    """P1=10, P6=9, P21=2: bara 1 av 8 vid P6 -> 0,125."""
    o = k3_p6_carries_effect(np.array([10.0]), np.array([9.0]), np.array([2.0]))
    assert o.value == pytest.approx(0.125)
    assert not o.passed


def test_k3_exakt_halften_passerar():
    o = k3_p6_carries_effect(np.array([10.0]), np.array([6.0]), np.array([2.0]))
    assert o.value == pytest.approx(0.5)
    assert o.passed


def test_k3_ingen_total_nedgang_ger_nan_och_fail():
    """Stiger signalen finns ingen nedgang att fordela - far inte bli PASS."""
    o = k3_p6_carries_effect(np.array([2.0]), np.array([5.0]), np.array([10.0]))
    assert not o.passed
    assert o.value != o.value           # NaN


# ---------------------------------------------------------------- K4

def test_k4_passerar_nar_bada_foljer_gruppen():
    o = k4_canonical_elements(1.2, {"Eh5": 0.9, "Eh7": 1.8, "Eh1": -3.0})
    assert o.passed


def test_k4_faller_nar_ett_element_avviker():
    o = k4_canonical_elements(1.2, {"Eh5": -0.4, "Eh7": 1.8})
    assert not o.passed
    assert o.detail["agreement"] == {"Eh5": False, "Eh7": True}


def test_k4_faller_nar_ett_element_saknas():
    assert not k4_canonical_elements(1.2, {"Eh5": 0.9}).passed


# ---------------------------------------------------------------- permutationstest

def test_permutation_p_identiska_fordelningar_ger_hogt_p(rng):
    a, b = rng.normal(0, 1, 200), rng.normal(0, 1, 200)
    _, p = permutation_p(a, b, rng, n=200)
    assert p > 0.05


def test_permutation_p_degenererar_pa_bimodal_data(rng):
    """Dokumenterar en VERKLIG svaghet, upptackt av dessa tester.

    Tva skarpt separerade konstanta fordelningar ger p ~ 0,5 trots en skillnad pa 5:
    slas de ihop hamnar medianen av varje slumpad halva vid gransen mellan modera och
    hoppar mellan dem. Darfor anvander K1 och K2 bootstrap-CI i stallet.
    """
    d, p = permutation_p(np.full(200, 5.0), np.full(200, 0.0), rng, n=200)
    assert d == pytest.approx(5.0)
    assert p > 0.1, "degenerationen ar vantad - andras detta ar varningen i docstringen fel"


def test_bootstrap_diff_hanterar_bimodal_data(rng):
    """Samma indata genom bootstrap: skillnaden ar saker, till skillnad fran ovan."""
    d, lo = bootstrap_diff_ci(np.full(200, 5.0), np.full(200, 0.0), rng, n=200)
    assert d == pytest.approx(5.0)
    assert lo == pytest.approx(5.0)


def test_bootstrap_median_ci_fangar_osakerhet(rng):
    """Brus kring noll ska ge en nedre grans under noll."""
    _, lo = bootstrap_median_ci(rng.normal(0, 1, 400), rng, n=200)
    assert lo < 0


def test_permutation_p_tom_indata_ger_p_ett(rng):
    _, p = permutation_p(np.array([]), np.array([1.0]), rng, n=10)
    assert p == 1.0


# ---------------------------------------------------------------- Go/No-Go

def test_verdict_k0_faller_ger_ej_tolkbart(rng):
    out = [k0_celltype_control(np.array([-1.0])),
           k1_loses_h3k27ac(np.full(100, 1.5), rng, n_perm=100)]
    assert verdict(out) == "EJ TOLKBART (K0 faller)"


def test_verdict_k1_faller_ger_no_go(rng):
    out = [k0_celltype_control(np.array([3.0])),
           k1_loses_h3k27ac(np.full(100, -1.0), rng, n_perm=100)]
    assert verdict(out) == "NO-GO (K1 faller)"


def test_verdict_k2_faller_ger_delvis(rng):
    out = [k0_celltype_control(np.array([3.0])),
           k1_loses_h3k27ac(np.full(200, 1.5), rng, n_perm=200),
           k2_specific_vs_background(np.full(200, 1.0), np.full(200, 1.0),
                                     rng, n_perm=200)]
    assert verdict(out) == "DELVIS (K1 passerar, K2 faller)"


def test_verdict_allt_passerar_ger_go(rng):
    out = [k0_celltype_control(np.array([3.0])),
           k1_loses_h3k27ac(np.full(200, 1.5), rng, n_perm=200),
           k2_specific_vs_background(np.full(200, 1.2), np.full(200, 0.1),
                                     rng, n_perm=200),
           k3_p6_carries_effect(np.array([10.0]), np.array([4.0]), np.array([2.0])),
           k4_canonical_elements(1.2, {"Eh5": 0.9, "Eh7": 1.8})]
    assert verdict(out) == "GO"


def test_alla_kriterier_bar_ett_misslyckandescenario(rng):
    """Regel 13: inget kriterium far saknas sitt scenario."""
    out = [k0_celltype_control(np.array([3.0])),
           k1_loses_h3k27ac(np.full(50, 1.0), rng, n_perm=50),
           k2_specific_vs_background(np.full(50, 1.0), np.zeros(50), rng, n_perm=50),
           k3_p6_carries_effect(np.array([10.0]), np.array([4.0]), np.array([2.0])),
           k4_canonical_elements(1.0, {"Eh5": 1.0, "Eh7": 1.0})]
    for o in out:
        assert len(o.failure_scenario) > 40
        assert "isslyckas om" in o.failure_scenario


# ---------------------------------------------------------------- ej utvarderat

def test_verdict_skiljer_ej_utvarderat_fran_fallet(rng):
    """Ett kriterium som inte kunnat koras ar INTE ett negativt resultat.

    Regressionstest for en verklig bugg: runnern rapporterade "NO-GO (K1 faller)"
    nar bara K0 hade korts, eftersom K1 saknades i listan. Det hade kunnat lasas som
    ett vetenskapligt utfall for ett experiment som aldrig gjorts.
    """
    v = verdict([k0_celltype_control(np.array([3.0]))])
    assert v.startswith("EJ UTVARDERAT")
    assert "NO-GO" not in v


def test_verdict_namner_vilka_kriterier_som_saknas(rng):
    v = verdict([k0_celltype_control(np.array([3.0])),
                 k1_loses_h3k27ac(np.full(100, 1.5), rng, n_perm=100)])
    assert "K2" in v and "K0" not in v and "K1" not in v


def test_verdict_tom_lista_ar_ej_utvarderat():
    assert verdict([]).startswith("EJ UTVARDERAT")
