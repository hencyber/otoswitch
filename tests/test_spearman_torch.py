"""GPU-Spearman mot scipy, med bindningar som facit.

Hela poangen med modulen ar att den naiva porten ar FEL pa bunden data: argsort-rang
gav rho = 0,2971 dar scipy ger 0,2441 (skillnad 5,3e-02) pa projektets egen matris.
Testerna nedan laser fast att rangerna ar bitidentiska med scipy.stats.rankdata och
att korrelationen darpa stammer till 1e-10. Inga filer berors (projektregel 15), och
testerna kors pa cpu sa de ar oberoende av om maskinen har GPU.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

torch = pytest.importorskip("torch")

from otoswitch.spearman_torch import (  # noqa: E402
    bootstrap,
    bootstrap_diff,
    rangordna,
    spearman,
    valj_enhet,
)

ENHETER = ["cpu"] + (["cuda"] if torch.cuda.is_available() else [])


def tensor(v, enhet):
    return torch.as_tensor(np.asarray(v, dtype=np.float64), device=enhet)


@pytest.mark.parametrize("enhet", ENHETER)
def test_rang_utan_bindningar(enhet):
    v = np.array([3.0, 1.0, 2.0, 9.0])
    assert rangordna(tensor(v, enhet)).cpu().numpy().tolist() == [3.0, 1.0, 2.0, 4.0]


@pytest.mark.parametrize("enhet", ENHETER)
def test_rang_med_bindningar_ar_medelrang(enhet):
    # Tre nollor delar rangerna 1,2,3 -> medelrang 2 var.
    v = np.array([0.0, 0.0, 0.0, 5.0])
    assert rangordna(tensor(v, enhet)).cpu().numpy().tolist() == [2.0, 2.0, 2.0, 4.0]


@pytest.mark.parametrize("enhet", ENHETER)
@pytest.mark.parametrize("nollandel", [0.0, 0.3, 0.616, 0.801, 0.95])
def test_rang_bitidentisk_med_scipy(enhet, nollandel):
    """Bindningsandelarna 0,616 och 0,801 ar P1SC:s och P21cSC:s faktiska."""
    rng = np.random.default_rng(int(nollandel * 1000))
    v = rng.random(5000)
    v[: int(nollandel * len(v))] = 0.0
    rng.shuffle(v)
    vantat = stats.rankdata(v)
    fick = rangordna(tensor(v, enhet)).cpu().numpy()
    # Bitidentiskt, inte "inom rimliga granser" (projektregel 14.3).
    assert np.array_equal(fick, vantat), f"max avvikelse {np.abs(fick - vantat).max()}"


@pytest.mark.parametrize("enhet", ENHETER)
def test_naiv_argsortrang_ar_fel_och_det_ar_skalet(enhet):
    """Regressionsskydd: visar att genvagen hade gett ett annat svar."""
    rng = np.random.default_rng(0)
    x = rng.random(20000)
    x[: int(0.616 * len(x))] = 0.0
    rng.shuffle(x)
    y = rng.random(len(x))
    t = tensor(x, enhet)
    o = torch.argsort(t)
    naiv = torch.empty_like(t)
    naiv[o] = torch.arange(len(x), dtype=t.dtype, device=enhet)
    ratt = rangordna(t)
    # Den naiva rangen skiljer sig fran medelrangen, och inte marginellt.
    assert not torch.allclose(naiv, ratt - 1)
    ref = stats.spearmanr(x, y).statistic
    assert spearman(t, tensor(y, enhet)) == pytest.approx(ref, abs=1e-10)


@pytest.mark.parametrize("enhet", ENHETER)
@pytest.mark.parametrize("fro", range(6))
def test_spearman_mot_scipy(enhet, fro):
    rng = np.random.default_rng(fro)
    n = 4000
    x = rng.lognormal(0, 1, n)
    y = 0.6 * x + rng.normal(0, 1, n)
    x[: n // 3] = 0.0            # bindningar i den ena, inte i den andra
    ref = stats.spearmanr(x, y).statistic
    assert spearman(tensor(x, enhet), tensor(y, enhet)) == pytest.approx(ref, abs=1e-10)


@pytest.mark.parametrize("enhet", ENHETER)
def test_bootstrap_ger_samma_tal_som_cpu_referens(enhet):
    """Samma fro -> samma omsamplingar -> samma rapporterade CI.

    Det ar den operativt bindande likheten: talen som hamnar i rapporten ska vara
    identiska pa fyra decimaler, oavsett enhet.
    """
    rng_data = np.random.default_rng(99)
    n = 3000
    x = rng_data.random(n)
    x[: int(0.6 * n)] = 0.0
    y = rng_data.random(n)

    def cpu_referens(seed, n_boot):
        rng = np.random.default_rng(seed)
        ut = np.empty(n_boot)
        for i in range(n_boot):
            idx = rng.integers(0, n, n)
            ut[i] = stats.spearmanr(x[idx], y[idx]).statistic
        return ut

    ref = cpu_referens(7, 40)
    fick = bootstrap(x, y, np.random.default_rng(7), 40, enhet=enhet)
    assert np.allclose(fick, ref, atol=1e-10)
    for p in (2.5, 97.5):
        assert round(float(np.percentile(fick, p)), 4) == \
               round(float(np.percentile(ref, p)), 4)


@pytest.mark.parametrize("enhet", ENHETER)
def test_bootstrap_diff_mot_cpu(enhet):
    rng_data = np.random.default_rng(5)
    n = 2000
    pred = rng_data.random(n)
    a = 0.5 * pred + rng_data.random(n)
    b = rng_data.random(n)
    b[: n // 2] = 0.0
    rng = np.random.default_rng(3)
    ref = np.empty(30)
    for i in range(30):
        idx = rng.integers(0, n, n)
        ref[i] = (stats.spearmanr(pred[idx], a[idx]).statistic
                  - stats.spearmanr(pred[idx], b[idx]).statistic)
    fick = bootstrap_diff(pred, a, b, np.random.default_rng(3), 30, enhet=enhet)
    assert np.allclose(fick, ref, atol=1e-10)


def test_valj_enhet_respekterar_onskan():
    assert valj_enhet("cpu") == "cpu"
    assert valj_enhet() in ("cpu", "cuda")


@pytest.mark.parametrize("enhet", ENHETER)
def test_konstant_vektor_ger_nan_som_scipy(enhet):
    v = np.zeros(100)
    y = np.arange(100.0)
    assert np.isnan(spearman(tensor(v, enhet), tensor(y, enhet)))
