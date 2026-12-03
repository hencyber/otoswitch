"""Hermetiska enhetstester for scripts/konvertering_oppnar.py (Regel 15).

Inga tester antar att gitignorerade filer i data/raw/ eller data/processed/ finns pa disk.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy import sparse

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import konvertering_oppnar as ko  # noqa: E402

from otoswitch.aggregera import aggregera  # noqa: E402


def test_indatafiler_sparr_i_tmp_path(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Bygg komplett pahittat trad i tmp_path och prova saknade_filer()-sparren (Regel 15.1)."""
    gse_dir = tmp_path / "gse"
    gse_dir.mkdir()
    filer = {
        "GEAR": tmp_path / "annot.h5ad",
        "MATRIX": tmp_path / "peak_matrix.parquet",
        "MATRIX_V2": tmp_path / "peak_matrix_v2.parquet",
        "RADATA": tmp_path / "radata_matrix.parquet",
        "KLASS2": tmp_path / "klass2.bed",
        "ATOH1_REP1": tmp_path / "atoh1_1.narrowPeak.gz",
        "ATOH1_REP2": tmp_path / "atoh1_2.narrowPeak.gz",
        "REFSEQ": tmp_path / "refseq.txt.gz",
        "GENOME": tmp_path / "mm10.fa",
    }
    for attr, path in filer.items():
        path.write_text("x")
        monkeypatch.setattr(ko, attr, path)

    monkeypatch.setattr(ko, "GSE", gse_dir)
    for fname in ko.PROV.values():
        (gse_dir / fname).write_text("x")

    assert ko.saknade_filer() == []

    # Ta bort exakt en fil och krav exakt det svaret.
    borttagen = filer["ATOH1_REP2"]
    borttagen.unlink()
    assert ko.saknade_filer() == [borttagen]


def test_chr6_och_chr18_utesluts_helt() -> None:
    """Hard sparr mot chr6 och chr18 (testmangdens budget, T6)."""
    win = pd.DataFrame(
        {
            "chrom": ["chr1", "chr6", "chr18", "chr2", "chr6", "chr13"],
            "start": [1000, 2000, 3000, 4000, 5000, 6000],
            "end": [2000, 3000, 4000, 5000, 6000, 7000],
        }
    )
    ut = ko.exkludera_kromosomer(win)
    assert set(ut["chrom"]) == {"chr1", "chr2", "chr13"}
    assert not ut["chrom"].isin(["chr6", "chr18"]).any()
    assert len(ut) == 3


@pytest.mark.parametrize("lage", ["max", "alla"])
def test_projektionsmatris_bitidentisk_med_aggregera(lage: str) -> None:
    """Projektionsmatrisen maste ge bitidentiskt samma resultat som otoswitch.aggregera."""
    win = pd.DataFrame(
        {
            "chrom": ["chr1", "chr1", "chr1", "chr2", "chr2"],
            "start": [0, 1000, 2000, 0, 1000],
            "end": [1000, 2000, 3000, 1000, 2000],
        }
    )
    tchrom = np.array(["chr1", "chr1", "chr1", "chr2", "chr3"])
    tstart = np.array([100, 800, 1500, 900, 100], dtype=np.int64)
    tslut = np.array([500, 1300, 2200, 1100, 500], dtype=np.int64)
    v = np.array([3.0, 5.0, 7.0, 11.0, 13.0], dtype=np.float64)

    proj = ko.bygg_projektionsmatris(tchrom, tstart, tslut, win, lage=lage, bredd=1000)
    via_proj = np.asarray(v @ proj, dtype=np.float64).ravel()

    via_ref = np.zeros(len(win), dtype=np.float64)
    for ch, g in win.groupby("chrom", sort=False):
        m = tchrom == ch
        if m.any():
            via_ref[g.index.to_numpy()] = aggregera(
                v[m], tstart[m], tslut[m], g["start"].to_numpy(), 1000, lage
            )

    np.testing.assert_array_equal(via_proj, via_ref)


def test_klassificering_disjunkt_och_replikatkrav() -> None:
    """Verifiera de tre disjunkta klasserna, tackningskravet och replikatsparr."""
    # 6 fonster:
    # 0: tDC_UNIK (d_SC >= 1, d_HC >= 0.5, rep1 & rep2 upp)
    # 1: tDC_TILL_HC (d_SC >= 1, d_HC < 0.5, rep1 & rep2 upp)
    # 2: tDC_STANG (d_SC <= -1, rep1 & rep2 ner)
    # 3: OVRIG (d_SC >= 1, men rep2 har motsatt riktning -> stoppas av replikatkrav!)
    # 4: OVRIG + ar_oforandrad (|d_SC| < 0.25)
    # 5: OTILLRACKLIG (raw_sum < 20)
    cpm_tdc = np.array([15.0, 15.0, 1.0, 15.0, 5.0, 20.0])
    cpm_sc = np.array([3.0, 3.0, 15.0, 3.0, 5.0, 2.0])
    cpm_hc = np.array([5.0, 15.0, 5.0, 2.0, 5.0, 2.0])
    cpm_tdc_r1 = np.array([14.0, 14.0, 1.0, 20.0, 5.0, 20.0])
    cpm_sc_r1 = np.array([3.0, 3.0, 14.0, 3.0, 5.0, 2.0])
    cpm_tdc_r2 = np.array([16.0, 16.0, 1.0, 2.0, 5.0, 20.0])
    cpm_sc_r2 = np.array([3.0, 3.0, 16.0, 5.0, 5.0, 2.0])
    raw_sum = np.array([50.0, 50.0, 50.0, 50.0, 50.0, 19.0])

    ut = ko.klassificera_fonster(
        cpm_tdc, cpm_sc, cpm_hc, cpm_tdc_r1, cpm_sc_r1, cpm_tdc_r2, cpm_sc_r2, raw_sum
    )
    assert list(ut["klass"]) == [
        "tDC_UNIK",
        "tDC_TILL_HC",
        "tDC_STANG",
        "OVRIG",
        "OVRIG",
        "OTILLRACKLIG",
    ]
    assert bool(ut["ar_oforandrad"][4]) is True
    assert bool(ut["ar_oforandrad"][0]) is False
    assert bool(ut["elig"][5]) is False


def test_permutation_bevarar_noll_och_fanger_stark_signal() -> None:
    """Permutationen ska skilja ren noll-data fran stark akta tDC_UNIK-signal."""
    rng = np.random.default_rng(42)
    n_tdc_1, n_sc_1 = 15, 60
    n_tdc_2, n_sc_2 = 20, 70
    n_win = 120

    # Basbakgrund: identisk for alla celler
    m1 = rng.poisson(2.0, size=(n_tdc_1 + n_sc_1, n_win)).astype(np.float64)
    m2 = rng.poisson(2.0, size=(n_tdc_2 + n_sc_2, n_win)).astype(np.float64)
    # Injektera stark tDC_UNIK-signal i de forsta 20 fonstren for tDC-cellerna
    m1[:n_tdc_1, :20] += rng.poisson(12.0, size=(n_tdc_1, 20))
    m2[:n_tdc_2, :20] += rng.poisson(12.0, size=(n_tdc_2, 20))

    c1 = sparse.csr_matrix(m1)
    c2 = sparse.csr_matrix(m2)
    lib1 = m1.sum(axis=1)
    lib2 = m2.sum(axis=1)
    cpm_hc = np.full(n_win, 1000.0, dtype=np.float64)  # lag jamfort med tDC i fonster 0..19

    # Berakna observerat antal tDC_UNIK
    tdc_r1, sc_r1 = m1[:n_tdc_1].sum(axis=0), m1[n_tdc_1:].sum(axis=0)
    tdc_r2, sc_r2 = m2[:n_tdc_2].sum(axis=0), m2[n_tdc_2:].sum(axis=0)
    kl = ko.klassificera_fonster(
        ko.berakna_cpm(tdc_r1 + tdc_r2, lib1[:n_tdc_1].sum() + lib2[:n_tdc_2].sum()),
        ko.berakna_cpm(sc_r1 + sc_r2, lib1[n_tdc_1:].sum() + lib2[n_tdc_2:].sum()),
        cpm_hc,
        ko.berakna_cpm(tdc_r1, lib1[:n_tdc_1].sum()),
        ko.berakna_cpm(sc_r1, lib1[n_tdc_1:].sum()),
        ko.berakna_cpm(tdc_r2, lib2[:n_tdc_2].sum()),
        ko.berakna_cpm(sc_r2, lib2[n_tdc_2:].sum()),
        tdc_r1 + sc_r1 + tdc_r2 + sc_r2,
    )
    obs_unik = int(np.sum(kl["klass"] == "tDC_UNIK"))
    assert obs_unik >= 15

    perm = ko.kor_permutationer(
        c1, lib1, n_tdc_1, c2, lib2, n_tdc_2, cpm_hc, rng, n_perm=30
    )
    assert obs_unik > int(np.max(perm["tDC_UNIK"]))


def test_matcha_gc_och_baslinje_utan_atersattning() -> None:
    """1:1-matchning ska vara unik och valja narmaste granne."""
    rng = np.random.default_rng(7)
    gc_mal = np.array([0.40, 0.60])
    bas_mal = np.array([1.0, 4.0])
    gc_pool = np.array([0.59, 0.41, 0.90, 0.10])
    bas_pool = np.array([3.9, 1.1, 8.0, 0.0])

    valda = ko.matcha_gc_och_baslinje(gc_mal, bas_mal, gc_pool, bas_pool, rng)
    assert list(valda) == [1, 0]


def test_koppla_narmaste_gen_tss_och_avstand() -> None:
    """Koppling till narmaste TSS inom +/- 50 kb ska respektera avstandsgransen."""
    win = pd.DataFrame(
        {
            "chrom": ["chr1", "chr1", "chr2"],
            "start": [10_000, 200_000, 5_000],
            "end": [11_000, 201_000, 6_000],
        }
    )
    tss = pd.DataFrame(
        {
            "chrom": ["chr1", "chr1", "chr2"],
            "tss": [12_000, 100_000, 90_000],
            "gene": ["GenA", "GenB", "GenC"],
        }
    )
    gener, avst = ko.koppla_narmaste_gen(win, tss, max_dist=50_000)
    assert gener[0] == "GenA"
    assert avst[0] == pytest.approx(1500.0)
    assert gener[1] == "" and np.isnan(avst[1])  # 100.5 kb > 50 kb
    assert gener[2] == "" and np.isnan(avst[2])  # 84.5 kb > 50 kb


def test_utvardera_kriterier_pass_och_fail() -> None:
    """Kontrollera att K1-K4 slar om till FAIL nar ett enskilt delkrav bryts."""
    base = dict(
        n_unik=120,
        n_till_hc=200,
        perm_oppnar_p=0.005,
        perm_oppnar_p95=40.0,
        med_d_sc_oppnar=1.4,
        med_d_drug_oppnar=0.1,
        rho_rep=0.35,
        rho_rep_ci_lo=0.30,
        rho_rep_perm_p99=0.05,
        rep_fisher_or=5.0,
        rep_fisher_p=1e-10,
        perm_unik_p=0.005,
        perm_unik_p95=20.0,
        rna_mwu_p=1e-4,
        rna_med_mal=0.35,
        rna_med_ktr=0.01,
    )
    res_ok = ko.utvardera_kriterier(**base)
    assert all(v["pass"] for v in res_ok.values())

    # Bryt K3 genom n_unik = 49 (< 50)
    res_k3_fail = ko.utvardera_kriterier(**{**base, "n_unik": 49})
    assert res_k3_fail["K3_TRANSIENT_KLASS"]["pass"] is False
    assert res_k3_fail["K1_OVER_SLUMP"]["pass"] is True

    # Bryt K1 genom stark lakemedelseffekt i SC_CompE (d_sc - d_drug < 0.5)
    res_k1_fail = ko.utvardera_kriterier(**{**base, "med_d_drug_oppnar": 1.1})
    assert res_k1_fail["K1_OVER_SLUMP"]["pass"] is False
