#!/usr/bin/env python3
"""Transkriptionsfaktorer under stödje- till hårcellskonvertering i GSE310785 (scRNA-seq).

Förregistrering: docs/konvertering_tf_prereg.md (commit 0a24bec).
Analyserar den parade Gene Expression-modaliteten (mm10) över exakt de 3 566
författarannoterade cellerna i gEAR_notch/annoterad_delmangd.h5ad.

    .venv/bin/python -u scripts/konvertering_tf.py --dry-run
    .venv/bin/python -u scripts/konvertering_tf.py
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import subprocess
import sys
import warnings
from pathlib import Path

import anndata
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse, stats

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from otoswitch import config as C  # noqa: E402

PREREG = "0a24bec"
GEAR = ROOT / "data" / "raw" / "gEAR_notch" / "annoterad_delmangd.h5ad"
GSE = ROOT / "data" / "raw" / "GSE310785"
MOTIFS_BAS = ROOT / "data" / "motifs" / "index.json"
MOTIFS_MOGEN = ROOT / "data" / "motifs_mogen" / "index.json"

PROV = {
    "DMSO_rep1": "GSE310785_P0_cochlea_DMSO_rep1_filtered_feature_bc_matrix.h5",
    "DMSO_rep2": "GSE310785_P0_cochlea_DMSO_rep2_filtered_feature_bc_matrix.h5",
    "CompE_rep1": "GSE310785_P0_cochlea_CompE_rep1_filtered_feature_bc_matrix.h5",
    "CompE_rep2": "GSE310785_P0_cochlea_CompE_rep2_filtered_feature_bc_matrix.h5",
}
ROLL = {"DC": "SC", "PC": "SC", "IPhC/BC": "SC", "IHC": "HC", "OHC": "HC", "rDC": "tDC"}
POPULATIONER = ["SC_DMSO", "SC_CompE", "tDC_CompE", "HC_CompE", "HC_DMSO"]

TARGET_SUM = 1e4
LOG2FC_EPS = 0.01
MIN_DETEKTIONSANDEL = 0.01
FDR_ALFA = 0.05
N_PERM = 500
TOPP_N = 30
MOGEN_REF_EXKL = {"Sox2", "Gfi1"}


def git_commit() -> str:
    return subprocess.run(
        ["git", "rev-parse", "--short", "HEAD"],
        cwd=ROOT, capture_output=True, text=True, check=False,
    ).stdout.strip()


def indatafiler() -> list[Path]:
    return [
        GEAR,
        MOTIFS_BAS,
        MOTIFS_MOGEN,
        *(GSE / f for f in PROV.values()),
    ]


def saknade_filer() -> list[Path]:
    return [p for p in indatafiler() if not p.exists()]


# ---------------------------------------------------------------- motivparsning

def parsa_motiv_delgener(motivnamn: str) -> list[str]:
    """Dela motivnamn (inkl. dimerer som 'FOS::JUN') till musgensymboler."""
    delar = [p.strip() for p in motivnamn.split("::") if p.strip()]
    if not delar:
        raise ValueError(f"Ogiltigt motivnamn: {motivnamn!r}")
    return [p.capitalize() for p in delar]


def las_projekt_motiv(
    bas_path: Path | None = None,
    mogen_path: Path | None = None,
) -> tuple[list[dict], dict[str, dict]]:
    """Läs de 35 projektmotivposterna och returnera (motivposter, unika_gener)."""
    bas_p = bas_path or MOTIFS_BAS
    mogen_p = mogen_path or MOTIFS_MOGEN

    motivposter: list[dict] = []
    unika: dict[str, dict] = {}

    for kalla, path in (("motifs", bas_p), ("motifs_mogen", mogen_p)):
        data = json.loads(path.read_text(encoding="utf-8"))
        for motiv, info in data["factors"].items():
            delgener = parsa_motiv_delgener(motiv)
            motivposter.append({
                "motiv": motiv,
                "kalla": kalla,
                "familj": info.get("family", "Kärna"),
                "chosen": info.get("chosen", ""),
                "delgener": delgener,
            })
            for gen in delgener:
                post = unika.setdefault(gen, {
                    "gen": gen,
                    "kallor": [],
                    "motivposter": [],
                    "familjer": [],
                })
                if kalla not in post["kallor"]:
                    post["kallor"].append(kalla)
                if motiv not in post["motivposter"]:
                    post["motivposter"].append(motiv)
                fam = info.get("family", "Kärna")
                if fam not in post["familjer"]:
                    post["familjer"].append(fam)

    for gen, post in unika.items():
        post["ar_mogen_kandidat"] = (
            "motifs_mogen" in post["kallor"] and gen not in MOGEN_REF_EXKL
        )
    return motivposter, unika


# ---------------------------------------------------------------- indata & normalisering

def las_annotering(gear_path: Path | None = None) -> pd.DataFrame:
    """Läs författarannoteringen (3 566 celler) och verifiera 1-till-1 prov/suffix."""
    ad = anndata.read_h5ad(gear_path or GEAR)
    obs = ad.obs.copy()
    streck = pd.Index(ad.obs_names)
    suffix = streck.str.rsplit("_", n=1).str[-1]
    obs["streckkod"] = streck.str.rsplit("_", n=1).str[0]
    obs["prov"] = obs["orig.ident"].astype(str)

    kors = pd.crosstab(obs["prov"], suffix)
    assert (kors > 0).sum(axis=1).max() == 1, "suffix och orig.ident är inte 1-till-1"

    obs["roll"] = obs["celltype"].astype(str).map(ROLL)
    assert obs["roll"].notna().all(), f"oavbildad celltyp: {set(obs.celltype) - set(ROLL)}"
    obs["population"] = obs["roll"] + "_" + obs["treatment"].astype(str)
    return obs[["prov", "streckkod", "celltype", "treatment", "population"]].reset_index(drop=True)


def normalisera_cp10k_log1p(
    X: sparse.spmatrix | np.ndarray,
    target_sum: float = TARGET_SUM,
) -> tuple[sparse.csr_matrix, sparse.csr_matrix]:
    """Total-count-normalisera per cell till target_sum (CP10k) och beräkna log1p."""
    X_csr = sparse.csr_matrix(X, dtype=np.float64, copy=True)
    radsum = np.asarray(X_csr.sum(axis=1)).ravel()
    skala = np.zeros_like(radsum, dtype=np.float64)
    positiv = radsum > 0
    skala[positiv] = target_sum / radsum[positiv]
    X_cp10k = sparse.diags(skala) @ X_csr
    X_cp10k = X_cp10k.tocsr()
    X_log1p = X_cp10k.copy()
    X_log1p.data = np.log1p(X_log1p.data)
    return X_cp10k, X_log1p


def las_gex_alla_prov(
    celler: pd.DataFrame,
    gse_dir: Path | None = None,
) -> tuple[sparse.csr_matrix, sparse.csr_matrix, np.ndarray, pd.DataFrame]:
    """Läs GEX från de 4 .h5-filerna, kräv 100 % streckkodsträff och normalisera."""
    base_dir = gse_dir or GSE
    cp10k_delar: list[sparse.csr_matrix] = []
    log1p_delar: list[sparse.csr_matrix] = []
    obs_delar: list[pd.DataFrame] = []
    gennamn_ref: np.ndarray | None = None

    for prov, fil in PROV.items():
        delm = celler[celler["prov"] == prov].reset_index(drop=True)
        path = base_dir / fil
        ad = sc.read_10x_h5(path, gex_only=False)
        ar_gex = (ad.var["feature_types"] == "Gene Expression").to_numpy()
        assert ar_gex.any(), f"{prov}: inga Gene Expression-features"
        genom = set(ad.var.loc[ar_gex, "genome"].astype(str))
        assert genom == {C.GENOME_BUILD}, f"{prov}: fel genombygge {genom} != {C.GENOME_BUILD}"

        ad_gex = ad[:, ar_gex].copy()
        ad_gex.var_names_make_unique()
        namn = ad_gex.var_names.to_numpy(dtype=str)
        if gennamn_ref is None:
            gennamn_ref = namn
        else:
            assert np.array_equal(namn, gennamn_ref), f"{prov}: avvikande GEX-genlista"

        bc_idx = {b: i for i, b in enumerate(ad_gex.obs_names)}
        rader = [bc_idx[b] for b in delm["streckkod"] if b in bc_idx]
        assert len(rader) == len(delm), (
            f"{prov}: endast {len(rader)}/{len(delm)} streckkoder hittades (100 % krävs)"
        )

        X_sub = ad_gex.X[rader]
        X_cp10k, X_log1p = normalisera_cp10k_log1p(X_sub)
        cp10k_delar.append(X_cp10k)
        log1p_delar.append(X_log1p)
        obs_delar.append(delm)
        del ad, ad_gex

    assert gennamn_ref is not None
    X_cp10k_all = sparse.vstack(cp10k_delar, format="csr")
    X_log1p_all = sparse.vstack(log1p_delar, format="csr")
    obs_all = pd.concat(obs_delar, ignore_index=True)
    assert len(obs_all) == len(celler), "cellantalet ändrades vid sammanfogning"
    return X_cp10k_all, X_log1p_all, gennamn_ref, obs_all


# ---------------------------------------------------------------- statistik

def bh_fdr(p_varden: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg FDR-justering."""
    p = np.asarray(p_varden, dtype=np.float64)
    m = len(p)
    if m == 0:
        return np.array([], dtype=np.float64)
    ordning = np.argsort(p, kind="mergesort")
    p_sort = p[ordning]
    rank = np.arange(1, m + 1, dtype=np.float64)
    q_sort = p_sort * (m / rank)
    q_sort = np.minimum.accumulate(q_sort[::-1])[::-1]
    q_sort = np.clip(q_sort, 0.0, 1.0)
    q = np.empty(m, dtype=np.float64)
    q[ordning] = q_sort
    return q


def _tie_korrektion_kolumner(X: np.ndarray) -> np.ndarray:
    """Beräkna sum(t^3 - t) per kolumn för exakt tie-korrigerad Mann-Whitney U."""
    n_obs, n_cols = X.shape
    tie_sum = np.zeros(n_cols, dtype=np.float64)
    if n_obs <= 1:
        return tie_sum
    for j in range(n_cols):
        col = np.sort(X[:, j])
        # Hitta block av lika värden
        diff = np.empty(n_obs + 1, dtype=bool)
        diff[0] = True
        diff[-1] = True
        diff[1:-1] = col[1:] != col[:-1]
        kanter = np.flatnonzero(diff)
        langder = np.diff(kanter).astype(np.float64)
        flera = langder[langder > 1]
        if len(flera):
            tie_sum[j] = float(np.sum(flera ** 3 - flera))
    return tie_sum


def wilcoxon_vektoriserad(
    X: np.ndarray,
    mask_a: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Tvåsidig Mann-Whitney U (asymptotisk, tie-korrigerad) per kolumn i X.

    Matchar scipy.stats.mannwhitneyu(..., alternative='two-sided',
    method='asymptotic', use_continuity=False) ner till maskinprecision.
    """
    X_arr = np.asarray(X, dtype=np.float64)
    mask = np.asarray(mask_a, dtype=bool)
    n_tot, n_cols = X_arr.shape
    n_a = int(mask.sum())
    n_b = n_tot - n_a
    if n_a == 0 or n_b == 0:
        return np.zeros(n_cols), np.ones(n_cols)

    ranker = stats.rankdata(X_arr, axis=0)
    tie_sum = _tie_korrektion_kolumner(X_arr)
    r_a = ranker[mask].sum(axis=0)
    u_a = r_a - n_a * (n_a + 1) / 2.0
    mu = n_a * n_b / 2.0
    var = (n_a * n_b / 12.0) * ((n_tot + 1.0) - tie_sum / (n_tot * (n_tot - 1.0)))
    z = np.zeros(n_cols, dtype=np.float64)
    giltig = var > 0
    z[giltig] = (u_a[giltig] - mu) / np.sqrt(var[giltig])
    p = 2.0 * stats.norm.sf(np.abs(z))
    p = np.clip(p, 0.0, 1.0)
    return z, p


def berakna_log2fc(
    cp10k_a: np.ndarray,
    cp10k_b: np.ndarray,
    eps: float = LOG2FC_EPS,
) -> np.ndarray:
    """Beräkna log2((mean_A + eps) / (mean_B + eps)) kolumnvis."""
    m_a = np.asarray(cp10k_a.mean(axis=0)).ravel()
    m_b = np.asarray(cp10k_b.mean(axis=0)).ravel()
    return np.log2((m_a + eps) / (m_b + eps))


def klassificera_tf(
    fdr_tdc_sc: float,
    lfc_tdc_sc: float,
    rep_kons_tdc_sc: bool,
    fdr_tdc_hc: float,
    lfc_tdc_hc: float,
    rep_kons_tdc_hc: bool,
    alfa: float = FDR_ALFA,
) -> str:
    """Klassificera en TF i TF_UNIK, TF_TILL_HC, TF_STANG eller OFORANDRAD."""
    upp_sc = (fdr_tdc_sc < alfa) and (lfc_tdc_sc > 0.0) and rep_kons_tdc_sc
    ned_sc = (fdr_tdc_sc < alfa) and (lfc_tdc_sc < 0.0) and rep_kons_tdc_sc
    if upp_sc:
        upp_hc = (fdr_tdc_hc < alfa) and (lfc_tdc_hc > 0.0) and rep_kons_tdc_hc
        return "TF_UNIK" if upp_hc else "TF_TILL_HC"
    if ned_sc:
        return "TF_STANG"
    return "OFORANDRAD"


def ar_konverteringsspecifik(
    lfc_tdc_sc: float,
    fdr_compe_dmso: float,
    lfc_compe_dmso: float,
    alfa: float = FDR_ALFA,
) -> bool:
    """Sant om förändringen i tDC vs SC inte förklaras av >= lika stark CompE-effekt."""
    if fdr_compe_dmso >= alfa:
        return True
    samma_riktning = (lfc_tdc_sc * lfc_compe_dmso) > 0.0
    if not samma_riktning:
        return True
    return abs(lfc_compe_dmso) < abs(lfc_tdc_sc)


def kor_kontrast(
    X_cp10k: sparse.csr_matrix,
    X_log1p: sparse.csr_matrix,
    idx_a: np.ndarray,
    idx_b: np.ndarray,
    gen_idx: np.ndarray,
    replikat_par: list[tuple[np.ndarray, np.ndarray]] | None = None,
) -> dict[str, np.ndarray]:
    """Kör tvåsidig Wilcoxon, log2FC, delta_log1p, pct och ev. replikat-log2FC."""
    idx_alla = np.concatenate([idx_a, idx_b])
    mask_a = np.zeros(len(idx_alla), dtype=bool)
    mask_a[: len(idx_a)] = True

    sub_log1p = X_log1p[idx_alla][:, gen_idx].toarray()
    sub_cp10k = X_cp10k[idx_alla][:, gen_idx].toarray()

    z, p = wilcoxon_vektoriserad(sub_log1p, mask_a)
    cp_a, cp_b = sub_cp10k[mask_a], sub_cp10k[~mask_a]
    lg_a, lg_b = sub_log1p[mask_a], sub_log1p[~mask_a]

    lfc = berakna_log2fc(cp_a, cp_b)
    delta_lg = lg_a.mean(axis=0) - lg_b.mean(axis=0)
    pct_a = 100.0 * (cp_a > 0).mean(axis=0)
    pct_b = 100.0 * (cp_b > 0).mean(axis=0)

    ut = {
        "z": z,
        "p": p,
        "fdr": bh_fdr(p),
        "log2fc": lfc,
        "delta_log1p": delta_lg,
        "pct_a": pct_a,
        "pct_b": pct_b,
        "mean_cp10k_a": cp_a.mean(axis=0),
        "mean_cp10k_b": cp_b.mean(axis=0),
    }

    if replikat_par is not None:
        rep_lfcs = []
        for r_a, r_b in replikat_par:
            rcp_a = X_cp10k[r_a][:, gen_idx].toarray()
            rcp_b = X_cp10k[r_b][:, gen_idx].toarray()
            rep_lfcs.append(berakna_log2fc(rcp_a, rcp_b))
        ut["log2fc_rep1"] = rep_lfcs[0]
        ut["log2fc_rep2"] = rep_lfcs[1]
        ut["rep_konsistent"] = (
            ((rep_lfcs[0] > 0.0) & (rep_lfcs[1] > 0.0) & (lfc > 0.0))
            | ((rep_lfcs[0] < 0.0) & (rep_lfcs[1] < 0.0) & (lfc < 0.0))
        )
    return ut


def kor_permutation(
    X_cp10k_panel: np.ndarray,
    X_log1p_panel: np.ndarray,
    ar_tdc: np.ndarray,
    ar_rep1: np.ndarray,
    z_obs: np.ndarray,
    n_perm: int = N_PERM,
    seed: int = C.RANDOM_SEED,
    alfa: float = FDR_ALFA,
) -> dict:
    """Celletikettpermutation (tDC_CompE <-> SC_CompE) separat inom CompE_rep1 och CompE_rep2."""
    rng = np.random.default_rng(seed)
    n_tot, n_gener = X_log1p_panel.shape
    idx_r1 = np.flatnonzero(ar_rep1)
    idx_r2 = np.flatnonzero(~ar_rep1)
    n_tdc_r1 = int(ar_tdc[idx_r1].sum())
    n_tdc_r2 = int(ar_tdc[idx_r2].sum())
    n_a = n_tdc_r1 + n_tdc_r2
    n_b = n_tot - n_a

    # Ranka och tie-korrigera en enda gång över de 33 kolumnerna.
    ranker = stats.rankdata(X_log1p_panel, axis=0)
    tie_sum = _tie_korrektion_kolumner(X_log1p_panel)
    mu = n_a * n_b / 2.0
    var = (n_a * n_b / 12.0) * ((n_tot + 1.0) - tie_sum / (n_tot * (n_tot - 1.0)))
    sd = np.where(var > 0, np.sqrt(var), 1.0)
    giltig = var > 0

    # Bygg permutationsmatriser för snabb matrismultiplikation.
    M_tot = np.zeros((n_perm, n_tot), dtype=np.float64)
    M_r1 = np.zeros((n_perm, len(idx_r1)), dtype=np.float64)
    M_r2 = np.zeros((n_perm, len(idx_r2)), dtype=np.float64)

    for k in range(n_perm):
        p1 = rng.choice(len(idx_r1), size=n_tdc_r1, replace=False)
        p2 = rng.choice(len(idx_r2), size=n_tdc_r2, replace=False)
        M_r1[k, p1] = 1.0
        M_r2[k, p2] = 1.0
        M_tot[k, idx_r1[p1]] = 1.0
        M_tot[k, idx_r2[p2]] = 1.0

    # Vektoriserad rank-sum över alla permutationer samtidigt.
    r_a = M_tot @ ranker
    u_a = r_a - n_a * (n_a + 1.0) / 2.0
    z_perm = np.where(giltig[None, :], (u_a - mu) / sd[None, :], 0.0)
    p_perm_mat = np.clip(2.0 * stats.norm.sf(np.abs(z_perm)), 0.0, 1.0)

    # Replikat-log2FC i varje permutation (för identiskt replikatkrav som i huvudanalysen).
    cp_r1 = X_cp10k_panel[idx_r1]
    cp_r2 = X_cp10k_panel[idx_r2]
    n_sc_r1 = len(idx_r1) - n_tdc_r1
    n_sc_r2 = len(idx_r2) - n_tdc_r2

    sum_r1 = cp_r1.sum(axis=0)[None, :]
    sum_r2 = cp_r2.sum(axis=0)[None, :]
    mean_tdc_r1 = (M_r1 @ cp_r1) / n_tdc_r1
    mean_sc_r1 = (sum_r1 - (M_r1 @ cp_r1)) / n_sc_r1
    mean_tdc_r2 = (M_r2 @ cp_r2) / n_tdc_r2
    mean_sc_r2 = (sum_r2 - (M_r2 @ cp_r2)) / n_sc_r2

    lfc_r1 = np.log2((mean_tdc_r1 + LOG2FC_EPS) / (mean_sc_r1 + LOG2FC_EPS))
    lfc_r2 = np.log2((mean_tdc_r2 + LOG2FC_EPS) / (mean_sc_r2 + LOG2FC_EPS))
    rep_kons = ((lfc_r1 > 0.0) & (lfc_r2 > 0.0)) | ((lfc_r1 < 0.0) & (lfc_r2 < 0.0))

    antal_sig = np.zeros(n_perm, dtype=np.int64)
    for k in range(n_perm):
        fdr_k = bh_fdr(p_perm_mat[k])
        antal_sig[k] = int(((fdr_k < alfa) & rep_kons[k]).sum())

    # Empiriskt tvåsidigt permutations-p-värde per gen.
    p_emp = (1.0 + (np.abs(z_perm) >= np.abs(z_obs)[None, :]).sum(axis=0)) / (n_perm + 1.0)

    return {
        "n_perm": n_perm,
        "seed": seed,
        "p_emp_per_gen": p_emp,
        "antal_sig_per_perm": antal_sig,
        "falskt_signifikanta_medel": float(antal_sig.mean()),
        "falskt_signifikanta_median": float(np.median(antal_sig)),
        "falskt_signifikanta_p99": float(np.percentile(antal_sig, 99)),
        "falskt_signifikanta_max": int(antal_sig.max()),
    }


def _kor_syntetisk_dry_run() -> None:
    """Verifiera klassificering och permutation på syntetisk data (utan tunga h5-läsningar)."""
    rng = np.random.default_rng(C.RANDOM_SEED)
    n_tdc_r1, n_sc_r1 = 20, 60
    n_tdc_r2, n_sc_r2 = 20, 60
    n_hc = 40
    n_tot_comp = n_tdc_r1 + n_sc_r1 + n_tdc_r2 + n_sc_r2

    # 4 syntetiska gener: TF_UNIK, TF_TILL_HC, TF_STANG, OFORANDRAD
    X_tdc = np.column_stack([
        rng.poisson(12, n_tdc_r1 + n_tdc_r2),
        rng.poisson(10, n_tdc_r1 + n_tdc_r2),
        rng.poisson(1, n_tdc_r1 + n_tdc_r2),
        rng.poisson(4, n_tdc_r1 + n_tdc_r2),
    ]).astype(np.float64)
    X_sc = np.column_stack([
        rng.poisson(1, n_sc_r1 + n_sc_r2),
        rng.poisson(1, n_sc_r1 + n_sc_r2),
        rng.poisson(10, n_sc_r1 + n_sc_r2),
        rng.poisson(4, n_sc_r1 + n_sc_r2),
    ]).astype(np.float64)
    X_hc = np.column_stack([
        rng.poisson(1, n_hc),
        rng.poisson(15, n_hc),
        rng.poisson(1, n_hc),
        rng.poisson(4, n_hc),
    ]).astype(np.float64)

    X_all = np.vstack([X_tdc, X_sc, X_hc])
    X_cp10k = sparse.csr_matrix(X_all * 100.0)
    X_log1p = sparse.csr_matrix(np.log1p(X_all * 100.0))

    idx_tdc = np.arange(0, n_tdc_r1 + n_tdc_r2)
    idx_sc = np.arange(len(idx_tdc), n_tot_comp)
    idx_hc = np.arange(n_tot_comp, n_tot_comp + n_hc)
    gidx = np.arange(4)

    res_sc = kor_kontrast(
        X_cp10k, X_log1p, idx_tdc, idx_sc, gidx,
        replikat_par=[(idx_tdc[:n_tdc_r1], idx_sc[:n_sc_r1]),
                      (idx_tdc[n_tdc_r1:], idx_sc[n_sc_r1:])],
    )
    res_hc = kor_kontrast(
        X_cp10k, X_log1p, idx_tdc, idx_hc, gidx,
        replikat_par=[(idx_tdc[:n_tdc_r1], idx_hc[: n_hc // 2]),
                      (idx_tdc[n_tdc_r1:], idx_hc[n_hc // 2 :])],
    )
    klasser = [
        klassificera_tf(
            res_sc["fdr"][i], res_sc["log2fc"][i], bool(res_sc["rep_konsistent"][i]),
            res_hc["fdr"][i], res_hc["log2fc"][i], bool(res_hc["rep_konsistent"][i]),
        )
        for i in range(4)
    ]
    assert klasser == ["TF_UNIK", "TF_TILL_HC", "TF_STANG", "OFORANDRAD"], f"oväntat: {klasser}"

    ar_tdc = np.zeros(n_tot_comp, dtype=bool)
    ar_tdc[: len(idx_tdc)] = True
    ar_rep1 = np.zeros(n_tot_comp, dtype=bool)
    ar_rep1[:n_tdc_r1] = True
    ar_rep1[len(idx_tdc) : len(idx_tdc) + n_sc_r1] = True
    perm = kor_permutation(
        X_cp10k[:n_tot_comp].toarray(),
        X_log1p[:n_tot_comp].toarray(),
        ar_tdc, ar_rep1, res_sc["z"], n_perm=50,
    )
    print(f"syntetisk dry-run OK: klasser={klasser}, "
          f"perm_medel={perm['falskt_signifikanta_medel']:.3f}")


# ---------------------------------------------------------------- huvudflöde

def main() -> int:
    ap = argparse.ArgumentParser(
        description="Konverterings-TF:er i GSE310785 scRNA-seq (förregistrering 0a24bec)."
    )
    ap.add_argument("--dry-run", action="store_true",
                    help="Verifiera indatafiler och kör syntetisk klassificering + permutation")
    args = ap.parse_args()

    saknade = saknade_filer()
    if saknade:
        for p in saknade:
            print(f"  SAKNAS: {p}")
        return 1
    print(f"indata kompletta ({len(indatafiler())} filer)")

    motivposter, unika_tf = las_projekt_motiv()
    print(f"projektmotiv: {len(motivposter)} poster -> {len(unika_tf)} unika musgener")

    if args.dry_run:
        _kor_syntetisk_dry_run()
        return 0

    celler = las_annotering()
    print(f"annotering: {len(celler)} celler, {celler['prov'].nunique()} prov")
    print(pd.crosstab(celler["population"], celler["prov"]).to_string())

    X_cp10k, X_log1p, gennamn, obs = las_gex_alla_prov(celler)
    print(f"\nGEX inläst och normaliserat (CP10k + log1p): "
          f"{X_log1p.shape[0]} celler x {X_log1p.shape[1]} gener (mm10)")

    gen_till_idx = {g: i for i, g in enumerate(gennamn)}
    saknade_tf = [g for g in unika_tf if g not in gen_till_idx]
    assert not saknade_tf, f"Projekt-TF:er saknas i GEX: {saknade_tf}"

    tf_gener = list(unika_tf.keys())
    tf_idx = np.array([gen_till_idx[g] for g in tf_gener], dtype=np.int64)

    def _pop_idx(pop: str, prov: str | None = None) -> np.ndarray:
        m = obs["population"] == pop
        if prov is not None:
            m &= obs["prov"] == prov
        return np.flatnonzero(m.to_numpy())

    idx_tdc = _pop_idx("tDC_CompE")
    idx_sc_compe = _pop_idx("SC_CompE")
    idx_hc_compe = _pop_idx("HC_CompE")
    idx_sc_dmso = _pop_idx("SC_DMSO")
    idx_hc_dmso = _pop_idx("HC_DMSO")

    rep_tdc_sc = [
        (_pop_idx("tDC_CompE", "CompE_rep1"), _pop_idx("SC_CompE", "CompE_rep1")),
        (_pop_idx("tDC_CompE", "CompE_rep2"), _pop_idx("SC_CompE", "CompE_rep2")),
    ]
    rep_tdc_hc = [
        (_pop_idx("tDC_CompE", "CompE_rep1"), _pop_idx("HC_CompE", "CompE_rep1")),
        (_pop_idx("tDC_CompE", "CompE_rep2"), _pop_idx("HC_CompE", "CompE_rep2")),
    ]

    # 1. Projekt-TF-panelen (33 gener) över alla 3 kontraster
    print("\nBeräknar kontraster för 33 projekt-TF-gener...")
    p_tdc_sc = kor_kontrast(X_cp10k, X_log1p, idx_tdc, idx_sc_compe, tf_idx, rep_tdc_sc)
    p_tdc_hc = kor_kontrast(X_cp10k, X_log1p, idx_tdc, idx_hc_compe, tf_idx, rep_tdc_hc)
    p_compe_dmso = kor_kontrast(X_cp10k, X_log1p, idx_sc_compe, idx_sc_dmso, tf_idx)

    # Deskriptiva medelvärden för HC_DMSO
    hc_dmso_cp = X_cp10k[idx_hc_dmso][:, tf_idx].toarray()
    hc_dmso_pct = 100.0 * (hc_dmso_cp > 0).mean(axis=0)
    hc_dmso_mean = hc_dmso_cp.mean(axis=0)

    # 2. Celletikettpermutation (N = 500) inom CompE_rep1 och CompE_rep2
    print(f"Kör celletikettpermutation (N = {N_PERM})...")
    idx_comp_par = np.concatenate([idx_tdc, idx_sc_compe])
    ar_tdc_par = np.zeros(len(idx_comp_par), dtype=bool)
    ar_tdc_par[: len(idx_tdc)] = True
    ar_rep1_par = (obs.iloc[idx_comp_par]["prov"] == "CompE_rep1").to_numpy()
    perm = kor_permutation(
        X_cp10k[idx_comp_par][:, tf_idx].toarray(),
        X_log1p[idx_comp_par][:, tf_idx].toarray(),
        ar_tdc_par, ar_rep1_par, p_tdc_sc["z"],
        n_perm=N_PERM, seed=C.RANDOM_SEED,
    )

    # 3. Ovinklad genomvid analys (>= 1 % detektion i minst en av grupperna)
    print("Kör ovinklad genomvid analys (tDC_CompE vs SC_CompE och vs HC_CompE)...")
    det_tdc = np.asarray((X_cp10k[idx_tdc] > 0).mean(axis=0)).ravel()
    det_sc = np.asarray((X_cp10k[idx_sc_compe] > 0).mean(axis=0)).ravel()
    det_hc = np.asarray((X_cp10k[idx_hc_compe] > 0).mean(axis=0)).ravel()

    uttryckt_sc = (det_tdc >= MIN_DETEKTIONSANDEL) | (det_sc >= MIN_DETEKTIONSANDEL)
    genom_idx = np.flatnonzero(uttryckt_sc)
    g_tdc_sc = kor_kontrast(X_cp10k, X_log1p, idx_tdc, idx_sc_compe, genom_idx, rep_tdc_sc)

    uttryckt_hc = (det_tdc >= MIN_DETEKTIONSANDEL) | (det_hc >= MIN_DETEKTIONSANDEL)
    genom_hc_idx = np.flatnonzero(uttryckt_hc)
    g_tdc_hc = kor_kontrast(X_cp10k, X_log1p, idx_tdc, idx_hc_compe, genom_hc_idx, rep_tdc_hc)

    genom_sc_pos = {int(g): i for i, g in enumerate(genom_idx)}
    genom_hc_pos = {int(g): i for i, g in enumerate(genom_hc_idx)}

    # Bygg resultatlista för de 33 projekt-TF-generna
    tf_resultat: list[dict] = []
    for i, gen in enumerate(tf_gener):
        g_i = int(tf_idx[i])
        fdr_genom_sc = (
            float(g_tdc_sc["fdr"][genom_sc_pos[g_i]]) if g_i in genom_sc_pos else None
        )
        fdr_genom_hc = (
            float(g_tdc_hc["fdr"][genom_hc_pos[g_i]]) if g_i in genom_hc_pos else None
        )
        klass = klassificera_tf(
            float(p_tdc_sc["fdr"][i]), float(p_tdc_sc["log2fc"][i]),
            bool(p_tdc_sc["rep_konsistent"][i]),
            float(p_tdc_hc["fdr"][i]), float(p_tdc_hc["log2fc"][i]),
            bool(p_tdc_hc["rep_konsistent"][i]),
        )
        konv_spec = ar_konverteringsspecifik(
            float(p_tdc_sc["log2fc"][i]),
            float(p_compe_dmso["fdr"][i]),
            float(p_compe_dmso["log2fc"][i]),
        )
        tf_resultat.append({
            "gen": gen,
            "kallor": unika_tf[gen]["kallor"],
            "motivposter": unika_tf[gen]["motivposter"],
            "familjer": unika_tf[gen]["familjer"],
            "ar_mogen_kandidat": unika_tf[gen]["ar_mogen_kandidat"],
            "klass": klass,
            "konverteringsspecifik": konv_spec,
            "p_perm": round(float(perm["p_emp_per_gen"][i]), 6),
            "tdc_vs_sc": {
                "log2fc": round(float(p_tdc_sc["log2fc"][i]), 4),
                "delta_log1p": round(float(p_tdc_sc["delta_log1p"][i]), 4),
                "pct_tdc": round(float(p_tdc_sc["pct_a"][i]), 2),
                "pct_sc": round(float(p_tdc_sc["pct_b"][i]), 2),
                "mean_cp10k_tdc": round(float(p_tdc_sc["mean_cp10k_a"][i]), 4),
                "mean_cp10k_sc": round(float(p_tdc_sc["mean_cp10k_b"][i]), 4),
                "z": round(float(p_tdc_sc["z"][i]), 4),
                "p": float(p_tdc_sc["p"][i]),
                "fdr_panel": float(p_tdc_sc["fdr"][i]),
                "fdr_genom": fdr_genom_sc,
                "log2fc_rep1": round(float(p_tdc_sc["log2fc_rep1"][i]), 4),
                "log2fc_rep2": round(float(p_tdc_sc["log2fc_rep2"][i]), 4),
                "rep_konsistent": bool(p_tdc_sc["rep_konsistent"][i]),
            },
            "tdc_vs_hc": {
                "log2fc": round(float(p_tdc_hc["log2fc"][i]), 4),
                "delta_log1p": round(float(p_tdc_hc["delta_log1p"][i]), 4),
                "pct_hc": round(float(p_tdc_hc["pct_b"][i]), 2),
                "mean_cp10k_hc": round(float(p_tdc_hc["mean_cp10k_b"][i]), 4),
                "z": round(float(p_tdc_hc["z"][i]), 4),
                "p": float(p_tdc_hc["p"][i]),
                "fdr_panel": float(p_tdc_hc["fdr"][i]),
                "fdr_genom": fdr_genom_hc,
                "log2fc_rep1": round(float(p_tdc_hc["log2fc_rep1"][i]), 4),
                "log2fc_rep2": round(float(p_tdc_hc["log2fc_rep2"][i]), 4),
                "rep_konsistent": bool(p_tdc_hc["rep_konsistent"][i]),
            },
            "sc_compe_vs_dmso": {
                "log2fc": round(float(p_compe_dmso["log2fc"][i]), 4),
                "delta_log1p": round(float(p_compe_dmso["delta_log1p"][i]), 4),
                "pct_sc_dmso": round(float(p_compe_dmso["pct_b"][i]), 2),
                "mean_cp10k_sc_dmso": round(float(p_compe_dmso["mean_cp10k_b"][i]), 4),
                "p": float(p_compe_dmso["p"][i]),
                "fdr_panel": float(p_compe_dmso["fdr"][i]),
            },
            "hc_dmso_deskriptiv": {
                "pct_hc_dmso": round(float(hc_dmso_pct[i]), 2),
                "mean_cp10k_hc_dmso": round(float(hc_dmso_mean[i]), 4),
            },
        })

    tf_per_gen = {r["gen"]: r for r in tf_resultat}

    # Koppla tillbaka till de 35 motivposterna
    motiv_resultat = []
    for mp in motivposter:
        motiv_resultat.append({
            **mp,
            "delgen_klasser": {g: tf_per_gen[g]["klass"] for g in mp["delgener"]},
            "delgen_log2fc_tdc_sc": {
                g: tf_per_gen[g]["tdc_vs_sc"]["log2fc"] for g in mp["delgener"]
            },
        })

    # Replikatkonsistens (T2)
    rho_tf = stats.spearmanr(p_tdc_sc["log2fc_rep1"], p_tdc_sc["log2fc_rep2"])
    sig_genom_mask = g_tdc_sc["fdr"] < FDR_ALFA
    n_sig_genom = int(sig_genom_mask.sum())
    if n_sig_genom >= 3:
        rho_genom = stats.spearmanr(
            g_tdc_sc["log2fc_rep1"][sig_genom_mask],
            g_tdc_sc["log2fc_rep2"][sig_genom_mask],
        )
        tecken_genom = float(
            g_tdc_sc["rep_konsistent"][sig_genom_mask].mean()
        )
        rho_genom_val = float(rho_genom.statistic)
        rho_genom_p = float(rho_genom.pvalue)
    else:
        rho_genom_val, rho_genom_p, tecken_genom = 0.0, 1.0, 0.0

    # Ovinklad topp 30 (upp, ned, transient_unik)
    def _genom_rad(pos: int) -> dict:
        g_i = int(genom_idx[pos])
        rad = {
            "gen": str(gennamn[g_i]),
            "log2fc": round(float(g_tdc_sc["log2fc"][pos]), 4),
            "delta_log1p": round(float(g_tdc_sc["delta_log1p"][pos]), 4),
            "pct_tdc": round(float(g_tdc_sc["pct_a"][pos]), 2),
            "pct_sc": round(float(g_tdc_sc["pct_b"][pos]), 2),
            "fdr_genom": float(g_tdc_sc["fdr"][pos]),
            "log2fc_rep1": round(float(g_tdc_sc["log2fc_rep1"][pos]), 4),
            "log2fc_rep2": round(float(g_tdc_sc["log2fc_rep2"][pos]), 4),
            "ar_projekt_tf": str(gennamn[g_i]) in tf_per_gen,
        }
        if g_i in genom_hc_pos:
            hp = genom_hc_pos[g_i]
            rad["tdc_vs_hc_log2fc"] = round(float(g_tdc_hc["log2fc"][hp]), 4)
            rad["tdc_vs_hc_fdr_genom"] = float(g_tdc_hc["fdr"][hp])
            rad["pct_hc"] = round(float(g_tdc_hc["pct_b"][hp]), 2)
        return rad

    sig_kons = sig_genom_mask & g_tdc_sc["rep_konsistent"]
    upp_pos = np.flatnonzero(sig_kons & (g_tdc_sc["log2fc"] > 0.0))
    upp_pos = upp_pos[np.argsort(-g_tdc_sc["log2fc"][upp_pos])]
    ned_pos = np.flatnonzero(sig_kons & (g_tdc_sc["log2fc"] < 0.0))
    ned_pos = ned_pos[np.argsort(g_tdc_sc["log2fc"][ned_pos])]

    unik_pos = []
    for pos in upp_pos:
        g_i = int(genom_idx[pos])
        if g_i not in genom_hc_pos:
            continue
        hp = genom_hc_pos[g_i]
        if (
            g_tdc_hc["fdr"][hp] < FDR_ALFA
            and g_tdc_hc["log2fc"][hp] > 0.0
            and bool(g_tdc_hc["rep_konsistent"][hp])
        ):
            unik_pos.append(int(pos))

    # Utvärdera förregistrerade kriterier T1-T4
    obs_sig_panel = sum(1 for r in tf_resultat if r["klass"] != "OFORANDRAD")
    p_perm_antal = float(
        (1 + (perm["antal_sig_per_perm"] >= obs_sig_panel).sum()) / (N_PERM + 1)
    )

    atoh1_ok = tf_per_gen["Atoh1"]["klass"] in {"TF_UNIK", "TF_TILL_HC"}
    pou4f3_ok = tf_per_gen["Pou4f3"]["klass"] in {"TF_UNIK", "TF_TILL_HC"}
    notch_ned_ok = any(
        tf_per_gen[g]["sc_compe_vs_dmso"]["fdr_panel"] < FDR_ALFA
        and tf_per_gen[g]["sc_compe_vs_dmso"]["log2fc"] < 0.0
        for g in ("Hes1", "Hey1")
    )
    perm_ok = (
        perm["falskt_signifikanta_medel"] < 1.0
        and obs_sig_panel > perm["falskt_signifikanta_p99"]
        and p_perm_antal < 0.01
    )
    t1_pass = bool(atoh1_ok and pou4f3_ok and notch_ned_ok and perm_ok)

    t2_pass = bool(
        float(rho_tf.statistic) > 0.50
        and float(rho_tf.pvalue) < 0.01
        and rho_genom_val > 0.60
        and tecken_genom >= 0.80
    )

    tf_unik_godkanda = [
        r["gen"] for r in tf_resultat
        if r["klass"] == "TF_UNIK" and r["p_perm"] < 0.01
    ]
    t3_pass = bool(len(tf_unik_godkanda) >= 1)

    mogen_sig = [
        r for r in tf_resultat
        if r["ar_mogen_kandidat"] and r["klass"] != "OFORANDRAD" and r["p_perm"] < 0.01
    ]
    mogen_sig_spec = [r["gen"] for r in mogen_sig if r["konverteringsspecifik"]]
    t4_pass = bool(len(mogen_sig) >= 3 and len(mogen_sig_spec) >= 1)

    cellantal = {
        "totalt_annoterade": int(len(obs)),
        "streckkodstraff_procent": 100.0,
        "per_population": {
            str(k): int(v) for k, v in obs["population"].value_counts().sort_index().items()
        },
        "per_prov_population": {
            str(prov): {
                str(pop): int(n)
                for pop, n in grp["population"].value_counts().sort_index().items()
            }
            for prov, grp in obs.groupby("prov", sort=True)
        },
    }

    rapport = {
        "test": "Konverterings-TF:er i GSE310785 scRNA-seq (författarannotering)",
        "prereg_commit": PREREG,
        "git_commit": git_commit(),
        "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
        "genome_build": C.GENOME_BUILD,
        "contains_alphagenome_output": False,
        "forbehall": [
            "P0-kokleaexplantat (neonatala), inte vuxna stödjeceller.",
            "tDC_CompE har n=139 celler (CompE_rep1: 57, CompE_rep2: 82).",
            "Mäter enbart mRNA-uttryck (scRNA-seq), inte kromatintillgänglighet.",
        ],
        "cellantal": cellantal,
        "normalisering": {
            "metod": "CP10k + log1p",
            "target_sum": int(TARGET_SUM),
            "log2fc_eps": LOG2FC_EPS,
            "n_gener_totalt": int(len(gennamn)),
            "n_gener_testade_tdc_vs_sc": int(len(genom_idx)),
            "n_gener_testade_tdc_vs_hc": int(len(genom_hc_idx)),
            "min_detektionsandel": MIN_DETEKTIONSANDEL,
        },
        "permutation": {
            "n_perm": N_PERM,
            "seed": C.RANDOM_SEED,
            "obs_signifikanta_panel": obs_sig_panel,
            "falskt_signifikanta_medel": round(perm["falskt_signifikanta_medel"], 4),
            "falskt_signifikanta_median": round(perm["falskt_signifikanta_median"], 4),
            "falskt_signifikanta_p99": round(perm["falskt_signifikanta_p99"], 4),
            "falskt_signifikanta_max": perm["falskt_signifikanta_max"],
            "p_perm_antal": round(p_perm_antal, 6),
        },
        "replikatkonsistens": {
            "projekt_tf_n": len(tf_gener),
            "projekt_tf_spearman_rho": round(float(rho_tf.statistic), 4),
            "projekt_tf_spearman_p": float(rho_tf.pvalue),
            "genomvid_sig_n": n_sig_genom,
            "genomvid_sig_spearman_rho": round(rho_genom_val, 4),
            "genomvid_sig_spearman_p": rho_genom_p,
            "genomvid_sig_teckenkonsistens": round(tecken_genom, 4),
        },
        "kriterier": {
            "T1_KANONISK_SANITY": {
                "pass": t1_pass,
                "atoh1_ok": atoh1_ok,
                "pou4f3_ok": pou4f3_ok,
                "notch_ned_ok": notch_ned_ok,
                "perm_ok": perm_ok,
            },
            "T2_REPLIKAT": {
                "pass": t2_pass,
                "projekt_tf_rho": round(float(rho_tf.statistic), 4),
                "projekt_tf_p": float(rho_tf.pvalue),
                "genomvid_sig_rho": round(rho_genom_val, 4),
                "genomvid_sig_teckenkonsistens": round(tecken_genom, 4),
            },
            "T3_TRANSIENT_TF": {
                "pass": t3_pass,
                "n_tf_unik": len(tf_unik_godkanda),
                "gener": tf_unik_godkanda,
            },
            "T4_MOGNA_FAKTORER": {
                "pass": t4_pass,
                "n_mogen_kandidater": sum(1 for r in tf_resultat if r["ar_mogen_kandidat"]),
                "n_signifikanta": len(mogen_sig),
                "signifikanta_gener": [r["gen"] for r in mogen_sig],
                "n_konverteringsspecifika": len(mogen_sig_spec),
                "konverteringsspecifika_gener": mogen_sig_spec,
            },
        },
        "klass_summering_panel": {
            k: [r["gen"] for r in tf_resultat if r["klass"] == k]
            for k in ("TF_UNIK", "TF_TILL_HC", "TF_STANG", "OFORANDRAD")
        },
        "projekt_tf_gener": sorted(
            tf_resultat, key=lambda r: -r["tdc_vs_sc"]["log2fc"]
        ),
        "projekt_motivposter": motiv_resultat,
        "ovinklad_topp30": {
            "n_sig_kons_upp": int(len(upp_pos)),
            "n_sig_kons_ned": int(len(ned_pos)),
            "n_sig_kons_transient_unik": int(len(unik_pos)),
            "upp": [_genom_rad(int(p)) for p in upp_pos[:TOPP_N]],
            "ned": [_genom_rad(int(p)) for p in ned_pos[:TOPP_N]],
            "transient_unik": [_genom_rad(int(p)) for p in unik_pos[:TOPP_N]],
        },
    }

    # Skriv sammanfattning till stdout
    print("\n" + "=" * 72)
    print("KRITERIER (T1-T4)")
    print("=" * 72)
    for k, v in rapport["kriterier"].items():
        print(f"  {k:22} {'PASS' if v['pass'] else 'FAIL'}  {v}")

    print("\n" + "=" * 72)
    print("KLASSIFICERING AV 33 PROJEKT-TF-GENER")
    print("=" * 72)
    for klass, gener in rapport["klass_summering_panel"].items():
        print(f"  {klass:12} ({len(gener):2}): {', '.join(gener) if gener else '-'}")

    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    C.RESULTS.mkdir(parents=True, exist_ok=True)
    out_path = C.RESULTS / f"konvertering_tf_{stamp}.json"
    out_path.write_text(json.dumps(rapport, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"\nSparat: {out_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
