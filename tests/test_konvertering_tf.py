"""Hermetiska enhetstester för scripts/konvertering_tf.py (Regel 14 & 15)."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy import sparse, stats

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import konvertering_tf as kt  # noqa: E402, I001


# ---------------------------------------------------------------- motivparsning

def test_parsa_motiv_delgener():
    assert kt.parsa_motiv_delgener("ATOH1") == ["Atoh1"]
    assert kt.parsa_motiv_delgener("FOS::JUN") == ["Fos", "Jun"]
    assert kt.parsa_motiv_delgener("FOSL2::JUNB") == ["Fosl2", "Junb"]
    with pytest.raises(ValueError):
        kt.parsa_motiv_delgener("   ")


def test_las_projekt_motiv_syntetisk(tmp_path: Path):
    bas = tmp_path / "bas.json"
    mogen = tmp_path / "mogen.json"
    bas.write_text(json.dumps({
        "factors": {
            "ATOH1": {"chosen": "MA1467.3"},
            "SOX2": {"chosen": "MA0143.5"},
            "GFI1": {"chosen": "MA0038.3"},
        }
    }), encoding="utf-8")
    mogen.write_text(json.dumps({
        "factors": {
            "FOS::JUN": {"family": "AP-1", "chosen": "MA1126.2"},
            "FOS": {"family": "AP-1", "chosen": "MA1951.2"},
            "SOX2": {"family": "Ref", "chosen": "MA0143.5"},
            "GFI1": {"family": "Ref", "chosen": "MA0038.3"},
            "THRB": {"family": "NR", "chosen": "MA1576.2"},
        }
    }), encoding="utf-8")

    poster, unika = kt.las_projekt_motiv(bas, mogen)
    assert len(poster) == 8
    assert set(unika.keys()) == {"Atoh1", "Sox2", "Gfi1", "Fos", "Jun", "Thrb"}
    assert unika["Fos"]["motivposter"] == ["FOS::JUN", "FOS"]
    assert unika["Sox2"]["ar_mogen_kandidat"] is False
    assert unika["Gfi1"]["ar_mogen_kandidat"] is False
    assert unika["Atoh1"]["ar_mogen_kandidat"] is False
    assert unika["Thrb"]["ar_mogen_kandidat"] is True
    assert unika["Jun"]["ar_mogen_kandidat"] is True


# ---------------------------------------------------------------- normalisering

def test_normalisera_cp10k_log1p():
    X = sparse.csr_matrix(np.array([
        [10.0, 30.0, 60.0],
        [0.0, 0.0, 0.0],
        [5.0, 0.0, 5.0],
    ]))
    cp, lg = kt.normalisera_cp10k_log1p(X, target_sum=1e4)
    cp_d = cp.toarray()
    lg_d = lg.toarray()
    np.testing.assert_allclose(cp_d[0], [1000.0, 3000.0, 6000.0])
    np.testing.assert_allclose(cp_d[1], [0.0, 0.0, 0.0])
    np.testing.assert_allclose(cp_d[2], [5000.0, 0.0, 5000.0])
    np.testing.assert_allclose(lg_d, np.log1p(cp_d))


# ---------------------------------------------------------------- statistik

def test_wilcoxon_vektoriserad_matchar_scipy():
    """Regel 14.3: vektoriserad rank-sum ska matcha scipy.stats.mannwhitneyu exakt."""
    rng = np.random.default_rng(42)
    n_a, n_b = 35, 80
    n_tot = n_a + n_b
    mask_a = np.zeros(n_tot, dtype=bool)
    mask_a[:n_a] = True

    # Inkludera glesa noll-tunga kolumner, täta kolumner och en helt konstant kolumn
    col0 = np.concatenate([rng.poisson(0.3, n_a), rng.poisson(2.0, n_b)]).astype(float)
    col1 = np.concatenate([rng.normal(2.0, 1.0, n_a), rng.normal(2.0, 1.0, n_b)])
    col2 = np.zeros(n_tot, dtype=float)
    col3 = np.concatenate([rng.poisson(5.0, n_a), rng.poisson(1.0, n_b)]).astype(float)
    X = np.column_stack([col0, col1, col2, col3])

    _, p_vec = kt.wilcoxon_vektoriserad(X, mask_a)
    for j in range(X.shape[1]):
        if np.all(X[:, j] == X[0, j]):
            assert p_vec[j] == 1.0
        else:
            ref = stats.mannwhitneyu(
                X[mask_a, j], X[~mask_a, j],
                alternative="two-sided", method="asymptotic", use_continuity=False,
            )
            np.testing.assert_allclose(p_vec[j], ref.pvalue, rtol=1e-10, atol=1e-12)


def test_bh_fdr_matchar_scipy():
    p = np.array([0.001, 0.04, 0.03, 0.5, 1.0, 0.0002])
    q_egen = kt.bh_fdr(p)
    q_ref = stats.false_discovery_control(p, method="bh")
    np.testing.assert_allclose(q_egen, q_ref, rtol=1e-12, atol=1e-12)
    assert len(kt.bh_fdr(np.array([]))) == 0


# ---------------------------------------------------------------- klassificering

def test_klassificera_tf_och_replikatkrav():
    # TF_UNIK: signifikant upp och replikatkonsistent i både tDC vs SC och tDC vs HC
    assert kt.klassificera_tf(0.001, 2.0, True, 0.005, 1.2, True) == "TF_UNIK"

    # Om tDC vs HC inte är replikatkonsistent -> nedgraderas till TF_TILL_HC
    assert kt.klassificera_tf(0.001, 2.0, True, 0.005, 1.2, False) == "TF_TILL_HC"

    # TF_TILL_HC: upp mot SC, men lägre eller lika i tDC som i HC
    assert kt.klassificera_tf(0.001, 2.0, True, 0.001, -1.5, True) == "TF_TILL_HC"
    assert kt.klassificera_tf(0.001, 2.0, True, 0.40, 0.3, True) == "TF_TILL_HC"

    # TF_STANG: signifikant ned mot SC och replikatkonsistent
    assert kt.klassificera_tf(0.002, -1.8, True, 0.2, 0.1, True) == "TF_STANG"

    # Replikatinkonsistent i tDC vs SC -> OFORANDRAD trots lågt FDR
    assert kt.klassificera_tf(0.0001, 2.5, False, 0.001, 1.5, True) == "OFORANDRAD"
    assert kt.klassificera_tf(0.0001, -2.5, False, 0.5, 0.0, True) == "OFORANDRAD"

    # Ej signifikant -> OFORANDRAD
    assert kt.klassificera_tf(0.12, 1.5, True, 0.01, 1.0, True) == "OFORANDRAD"


def test_ar_konverteringsspecifik():
    # Ingen signifikant läkemedelseffekt -> konverteringsspecifik
    assert kt.ar_konverteringsspecifik(1.5, 0.25, 2.0) is True
    # Motsatt riktning i läkemedelskontroll -> konverteringsspecifik
    assert kt.ar_konverteringsspecifik(1.5, 0.001, -2.0) is True
    # Svagare läkemedelseffekt i samma riktning -> konverteringsspecifik
    assert kt.ar_konverteringsspecifik(-2.0, 0.001, -0.8) is True
    # Lika stark eller starkare läkemedelseffekt i samma riktning -> INTE konverteringsspecifik
    assert kt.ar_konverteringsspecifik(-1.0, 0.001, -1.5) is False


# ---------------------------------------------------------------- permutation

def test_kor_permutation_noll_och_signal():
    rng = np.random.default_rng(123)
    n_tdc_r1, n_sc_r1 = 25, 75
    n_tdc_r2, n_sc_r2 = 25, 75
    n_tot = n_tdc_r1 + n_sc_r1 + n_tdc_r2 + n_sc_r2

    ar_tdc = np.zeros(n_tot, dtype=bool)
    ar_tdc[:n_tdc_r1] = True
    ar_tdc[n_tdc_r1 + n_sc_r1 : n_tdc_r1 + n_sc_r1 + n_tdc_r2] = True
    ar_rep1 = np.zeros(n_tot, dtype=bool)
    ar_rep1[: n_tdc_r1 + n_sc_r1] = True

    # Gen 0 har stark signal, gener 1..9 är rent brus
    X_cp = rng.poisson(2.0, size=(n_tot, 10)).astype(np.float64) * 50.0
    X_cp[ar_tdc, 0] += 800.0
    X_lg = np.log1p(X_cp)

    z_obs, _ = kt.wilcoxon_vektoriserad(X_lg, ar_tdc)
    p1 = kt.kor_permutation(X_cp, X_lg, ar_tdc, ar_rep1, z_obs, n_perm=100, seed=7)
    p2 = kt.kor_permutation(X_cp, X_lg, ar_tdc, ar_rep1, z_obs, n_perm=100, seed=7)

    # Deterministisk med samma frö
    np.testing.assert_array_equal(p1["p_emp_per_gen"], p2["p_emp_per_gen"])
    # Gen 0 ska ha lägsta möjliga empiriska p-värde
    assert p1["p_emp_per_gen"][0] == pytest.approx(1.0 / 101.0)
    # Falskt signifikanta under permutation ska vara lågt (< 1.0)
    assert p1["falskt_signifikanta_medel"] < 1.0


# ---------------------------------------------------------------- filspärr (Regel 15)

def test_saknade_filer_hermetisk(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    """Regel 15: testa indataspärren i tmp_path, aldrig mot riktiga data/raw/."""
    gear = tmp_path / "annoterad.h5ad"
    bas = tmp_path / "motifs.json"
    mogen = tmp_path / "motifs_mogen.json"
    gse = tmp_path / "gse"
    gse.mkdir()

    for p in (gear, bas, mogen):
        p.write_text("ok", encoding="utf-8")
    for fil in kt.PROV.values():
        (gse / fil).write_text("ok", encoding="utf-8")

    monkeypatch.setattr(kt, "GEAR", gear)
    monkeypatch.setattr(kt, "MOTIFS_BAS", bas)
    monkeypatch.setattr(kt, "MOTIFS_MOGEN", mogen)
    monkeypatch.setattr(kt, "GSE", gse)

    assert kt.saknade_filer() == []

    # Ta bort exakt en fil och kräv exakt det svaret
    en_fil = gse / kt.PROV["CompE_rep2"]
    en_fil.unlink()
    assert kt.saknade_filer() == [en_fil]
