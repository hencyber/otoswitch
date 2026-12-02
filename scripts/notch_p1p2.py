#!/usr/bin/env python3
"""P1 och P2 pa forfattarnas cellindelning. Forregistrering: docs/notch_subpop_prereg.md.

Grundplan 9eca0ee, tillagg T1-T5 343ac54/bcd6a85, lackagesparren T6 3488327.

Tre sakerhetssparrar ar inbyggda och far inte tas bort:

  1. P1 raknas ENBART pa chr13/chr9 (oraklets valideringskromosomer). peak_matrix.parquet
     ar oraklets TRANINGSmatris, sa en hog rho pa train-fonstren vore memorering, inte
     overforing (T6). train rapporteras som diagnostik, aldrig som kriterium.
  2. chr6/chr18 utesluts helt. Testmangdens budget star pa tva anvandningar och ett tredje
     uttag ska forregistreras for sin egen skull.
  3. Tilldelningen topp -> fonster rapporteras i BADA lagen ("max" och "alla"), sa att
     regeln inte kan ha styrt utfallet osett.

    .venv/bin/python -u scripts/notch_p1p2.py --dry-run
    .venv/bin/python -u scripts/notch_p1p2.py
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
import torch
from scipy import stats

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from otoswitch import config as C  # noqa: E402
from otoswitch.aggregera import aggregera  # noqa: E402
from otoswitch.metrics import log_ratio, norm, spearman  # noqa: E402

sys.path.insert(0, str(ROOT / "scripts"))
from eval_planb import gc_content, predict  # noqa: E402
from train_planb import POPS, SmallCNN  # noqa: E402

PREREG = "3488327"
GEAR = ROOT / "data" / "raw" / "gEAR_notch" / "annoterad_delmangd.h5ad"
GSE = ROOT / "data" / "raw" / "GSE310785"
MATRIX = ROOT / "data" / "processed" / "peak_matrix.parquet"
KLASS2 = ROOT / "data" / "processed" / "klass2_lika_toppar.bed"
ORAKEL = ROOT / "results" / "planb" / "model_best.pt"

PROV = {
    "DMSO_rep1": "GSE310785_P0_cochlea_DMSO_rep1_filtered_feature_bc_matrix.h5",
    "DMSO_rep2": "GSE310785_P0_cochlea_DMSO_rep2_filtered_feature_bc_matrix.h5",
    "CompE_rep1": "GSE310785_P0_cochlea_CompE_rep1_filtered_feature_bc_matrix.h5",
    "CompE_rep2": "GSE310785_P0_cochlea_CompE_rep2_filtered_feature_bc_matrix.h5",
}
# T2: forfattarnas etiketter -> planens populationer.
ROLL = {"DC": "SC", "PC": "SC", "IPhC/BC": "SC", "IHC": "HC", "OHC": "HC", "rDC": "tDC"}
POPULATIONER = ["SC_DMSO", "SC_CompE", "HC_DMSO", "HC_CompE", "tDC_CompE"]

BREDD = 1000
MIN_RAKNINGAR = 20          # T3, satt fore berakning
VAL_CHROMS = ["chr13", "chr9"]
UTESLUTNA_CHROMS = ["chr6", "chr18"]   # testmangdens budget, T6
P2_ALFA = 0.01
GC_FLANK = 10_000           # kontrollfonster ska ligga minst sa langt fran en klass 2-karna


def git_commit() -> str:
    return subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                          capture_output=True, text=True).stdout.strip()


def indatafiler() -> list[Path]:
    return [GEAR, MATRIX, KLASS2, ORAKEL,
            ROOT / "data" / "raw" / "genome" / "mm10.fa",
            *(GSE / f for f in PROV.values())]


def saknade_filer() -> list[Path]:
    return [p for p in indatafiler() if not p.exists()]


# ---------------------------------------------------------------- indata

def las_annotering() -> pd.DataFrame:
    """En rad per cell: prov, ren streckkod, forfattarnas celltyp, planens population."""
    ad = anndata.read_h5ad(GEAR)
    obs = ad.obs.copy()
    streck = pd.Index(ad.obs_names)
    suffix = streck.str.rsplit("_", n=1).str[-1]
    obs["streckkod"] = streck.str.rsplit("_", n=1).str[0]
    obs["prov"] = obs["orig.ident"].astype(str)

    # Suffixmappningen i T1 ska vara entydig mot provkolumnen, inte antagen.
    kors = pd.crosstab(obs["prov"], suffix)
    assert (kors > 0).sum(axis=1).max() == 1, "suffix och orig.ident ar inte ett-till-ett"

    obs["roll"] = obs["celltype"].astype(str).map(ROLL)
    assert obs["roll"].notna().all(), f"oavbildad celltyp: {set(obs.celltype) - set(ROLL)}"
    obs["population"] = obs["roll"] + "_" + obs["treatment"].astype(str)
    return obs[["prov", "streckkod", "celltype", "treatment", "population"]]


def fonster() -> pd.DataFrame:
    m = pd.read_parquet(MATRIX)
    assert (m.end - m.start).eq(BREDD).all(), "fonstren ar inte alla 1000 bp"
    return m.sort_values(["chrom", "start"]).reset_index(drop=True)


def rakna_prov(path: Path, celler: pd.DataFrame, win: pd.DataFrame,
               lagen: tuple[str, ...]) -> tuple[dict, dict]:
    """Summera toppraakningar per population och aggregera till fonster.

    Returnerar ({lage: {population: vektor over fonster}}, {population: raa toppsumma}).
    """
    ad = sc.read_10x_h5(path, gex_only=False)
    ad.var_names_make_unique()
    ar_topp = (ad.var.feature_types == "Peaks").to_numpy()
    assert set(ad.var.genome[ar_topp]) == {C.GENOME_BUILD}, "fel genombygge i h5"

    iv = ad.var.interval[ar_topp].astype(str)
    delar = iv.str.extract(r"^(?P<chrom>[^:]+):(?P<start>\d+)-(?P<end>\d+)$")
    assert delar.notna().all().all(), "toppintervall gick inte att tolka"
    tchrom = delar.chrom.to_numpy()
    tstart = delar.start.to_numpy(dtype=np.int64)
    tslut = delar.end.to_numpy(dtype=np.int64)

    index = {b: i for i, b in enumerate(ad.obs_names)}
    X = ad[:, ar_topp].X

    ut = {lage: {} for lage in lagen}
    raa = {}
    for pop, grupp in celler.groupby("population", observed=True):
        rader = [index[b] for b in grupp.streckkod if b in index]
        if not rader:
            continue
        v = np.asarray(X[rader].sum(axis=0)).ravel().astype(np.float64)
        raa[pop] = {"celler": len(rader), "celler_i_annotering": len(grupp),
                    "rakningar": float(v.sum())}
        for lage in lagen:
            vek = np.zeros(len(win), dtype=np.float64)
            for ch, g in win.groupby("chrom", sort=False):
                m = tchrom == ch
                if not m.any():
                    continue
                vek[g.index.to_numpy()] = aggregera(
                    v[m], tstart[m], tslut[m], g.start.to_numpy(), BREDD, lage)
            ut[lage][pop] = vek
    del ad, X
    return ut, raa


# ---------------------------------------------------------------- statistik

def parad_bootstrap(huvud: np.ndarray, kontroll: np.ndarray, facit: np.ndarray,
                    rng: np.random.Generator, n: int = C.N_BOOTSTRAP) -> dict:
    """CI for rho(huvud) - rho(kontroll) pa SAMMA omsampling av regioner.

    Marginella CI:n overskattar osakerheten nar armarna delar facit. Forregistreringen
    kraver parad bootstrap.
    """
    k = len(facit)
    diff = np.empty(n)
    for i in range(n):
        idx = rng.integers(0, k, k)
        diff[i] = (stats.spearmanr(huvud[idx], facit[idx]).statistic
                   - abs(stats.spearmanr(kontroll[idx], facit[idx]).statistic))
    lo, hi = np.nanpercentile(diff, [2.5, 97.5])
    return {"marginal": float(np.nanmean(diff)), "ci": [float(lo), float(hi)],
            "slar": bool(lo > 0)}


def rho_ci(x: np.ndarray, y: np.ndarray, rng: np.random.Generator,
           n: int = C.N_BOOTSTRAP) -> tuple[float, list[float]]:
    k = len(y)
    v = np.empty(n)
    for i in range(n):
        idx = rng.integers(0, k, k)
        v[i] = stats.spearmanr(x[idx], y[idx]).statistic
    lo, hi = np.nanpercentile(v, [2.5, 97.5])
    return spearman(x, y), [float(lo), float(hi)]


def gc_matcha(gc_mal: np.ndarray, gc_pool: np.ndarray,
              rng: np.random.Generator) -> np.ndarray:
    """Narmaste-GC-matchning utan atersattning. Returnerar index i poolen."""
    ordning = rng.permutation(len(gc_mal))      # ordningen far inte gynna nagon region
    ledig = np.ones(len(gc_pool), dtype=bool)
    valda = np.full(len(gc_mal), -1, dtype=np.int64)
    for i in ordning:
        kand = np.flatnonzero(ledig)
        if len(kand) == 0:
            break
        j = kand[np.argmin(np.abs(gc_pool[kand] - gc_mal[i]))]
        valda[i], ledig[j] = j, False
    return valda


# ---------------------------------------------------------------- huvudflode

def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true",
                    help="kontrollera indata och uppstallning utan att rakna")
    args = ap.parse_args()

    saknade = saknade_filer()
    if saknade:
        for p in saknade:
            print(f"  SAKNAS: {p}")
        return 1
    print(f"indata kompletta ({len(indatafiler())} filer)")

    celler = las_annotering()
    print(f"annotering: {len(celler)} celler, {celler.prov.nunique()} prov")
    print(pd.crosstab(celler.celltype, celler.treatment).to_string())
    print("\npopulationer:")
    print(celler.population.value_counts().to_string())

    win = fonster()
    print(f"\nkonsensusfonster: {len(win)}")
    if args.dry_run:
        print("\n--dry-run: ingen aggregering, ingen statistik.")
        return 0

    lagen = ("max", "alla")
    rakn = {lage: {p: np.zeros(len(win)) for p in POPULATIONER} for lage in lagen}
    djup = {}
    for prov, fil in PROV.items():
        delm = celler[celler.prov == prov]
        print(f"\n{prov}: {len(delm)} annoterade celler -> {GSE / fil}")
        ut, raa = rakna_prov(GSE / fil, delm, win, lagen)
        for pop, info in raa.items():
            if pop not in POPULATIONER:
                print(f"    {pop:12} {info['celler']:5} celler  anvands inte (T2)")
                continue
            print(f"    {pop:12} {info['celler']:5} celler  "
                  f"{info['rakningar']:12.0f} rakningar")
            assert info["celler"] == info["celler_i_annotering"], \
                f"{prov}/{pop}: streckkoder saknas i h5"
            djup.setdefault(pop, {"celler": 0, "rakningar": 0.0})
            djup[pop]["celler"] += info["celler"]
            djup[pop]["rakningar"] += info["rakningar"]
        for lage in lagen:
            for pop, vek in ut[lage].items():
                if pop not in POPULATIONER:
                    continue          # tDC_DMSO: 5 celler, anvands inte (T2)
                rakn[lage][pop] += vek

    print(f"\n{'=' * 68}\npseudobulk over fonster (lage 'max')\n{'=' * 68}")
    for pop in POPULATIONER:
        v = rakn["max"][pop]
        print(f"  {pop:12} {djup[pop]['celler']:5} celler  "
              f"{v.sum():12.0f} i fonster  av {djup[pop]['rakningar']:12.0f} toppraakningar"
              f"  ({100 * v.sum() / max(djup[pop]['rakningar'], 1):.1f} %)")

    rng = np.random.default_rng(C.RANDOM_SEED)
    device = "cuda" if torch.cuda.is_available() else "cpu"
    ck = torch.load(ORAKEL, map_location=device, weights_only=False)
    modell = SmallCNN().to(device)
    modell.load_state_dict(ck["state_dict"])
    print(f"\norakel: {ORAKEL.relative_to(ROOT)} (val_loss {ck['val_loss']:.4f}) pa {device}")

    rapport = {
        "test": "P1/P2 pa forfattarnas cellindelning (GSE310785 + gEAR)",
        "prereg_commit": PREREG, "git_commit": git_commit(),
        "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
        "genome_build": C.GENOME_BUILD, "contains_alphagenome_output": False,
        "orakel": str(ORAKEL.relative_to(ROOT)), "device": device,
        "pseudobulk_djup": {k: {"celler": v["celler"],
                                "rakningar": int(v["rakningar"])} for k, v in djup.items()},
        "min_rakningar": MIN_RAKNINGAR, "uteslutna_chroms": UTESLUTNA_CHROMS,
        "P1": {}, "P2": {},
    }

    # ------------------------------------------------------------ P1
    print(f"\n{'=' * 68}\nP1  overfor oraklet till scATAC-pseudobulk?\n{'=' * 68}")
    for lage in lagen:
        sc_v, hc_v = rakn[lage]["SC_DMSO"], rakn[lage]["HC_DMSO"]
        tack = (sc_v + hc_v) >= MIN_RAKNINGAR
        for skikt, chroms in (("val", VAL_CHROMS), ("train", None)):
            m = tack & ~win.chrom.isin(UTESLUTNA_CHROMS).to_numpy()
            m &= (win.chrom.isin(chroms).to_numpy() if chroms
                  else (win.split == "train").to_numpy())
            sel = win[m].reset_index(drop=True)
            if len(sel) < 100:
                print(f"  {lage}/{skikt}: bara {len(sel)} fonster - hoppas over")
                continue
            facit = log_ratio(sc_v[m], hc_v[m])
            p = predict(modell, sel, device)
            armar = {
                "huvudsignal": log_ratio(p[:, POPS.index("P1SC")], p[:, POPS.index("P1HC")]),
                "kontroll_naiv": norm(p[:, POPS.index("P1SC")] + p[:, POPS.index("P1HC")]),
                "kontroll_fel_kontrast": log_ratio(p[:, POPS.index("P21cSC")],
                                                   p[:, POPS.index("P21uSC")]),
                "kontroll_gc": gc_content(sel),
            }
            perm = facit.copy()
            rng.shuffle(perm)
            rho, ci = rho_ci(armar["huvudsignal"], facit, rng)
            res = {"n_fonster": int(len(sel)), "rho": round(rho, 4),
                   "ci": [round(c, 4) for c in ci],
                   "rho_permutation": round(spearman(armar["huvudsignal"], perm), 4),
                   "kontroller": {}}
            for k, v in armar.items():
                if k == "huvudsignal":
                    continue
                pb = parad_bootstrap(armar["huvudsignal"], v, facit, rng)
                res["kontroller"][k] = {"rho": round(spearman(v, facit), 4),
                                        "parad_marginal": round(pb["marginal"], 4),
                                        "ci": [round(c, 4) for c in pb["ci"]],
                                        "slar": pb["slar"]}
            res["kontroller"]["kontroll_permutation"] = {
                "rho": res["rho_permutation"],
                "slar": bool(ci[0] > abs(res["rho_permutation"]))}
            res["kriterium"] = bool(ci[0] > 0 and all(
                v["slar"] for v in res["kontroller"].values()))
            rapport["P1"][f"{lage}_{skikt}"] = res
            print(f"\n  [{lage} / {skikt}]  n = {len(sel)}")
            print(f"    huvudsignal          rho {rho:+.4f}  CI [{ci[0]:+.4f}, {ci[1]:+.4f}]")
            for k, v in res["kontroller"].items():
                extra = (f"  parad {v['parad_marginal']:+.4f} "
                         f"[{v['ci'][0]:+.4f}, {v['ci'][1]:+.4f}]" if "ci" in v else "")
                print(f"    {k:20} rho {v['rho']:+.4f}{extra}  "
                      f"{'slar' if v['slar'] else 'SLAR INTE'}")
            print(f"    kriterium (ej bindande for train): "
                  f"{'PASS' if res['kriterium'] else 'FAIL'}")

    # ------------------------------------------------------------ P2
    print(f"\n{'=' * 68}\nP2  ar klass 2-karnorna oppna i de celler som konverterar?\n{'=' * 68}")
    k2 = pd.read_csv(KLASS2, sep="\t", header=None, names=["chrom", "start", "end"])
    gc_alla = None
    for lage in lagen:
        sc_v, tdc_v = rakn[lage]["SC_DMSO"], rakn[lage]["tDC_CompE"]
        tack = (sc_v + tdc_v) >= MIN_RAKNINGAR
        giltig = tack & ~win.chrom.isin(UTESLUTNA_CHROMS).to_numpy() \
            & (win.chrom != "chrX").to_numpy()

        # Klass 2-fonster: nagon overlapp med en karna. Kontrollpool: minst GC_FLANK bort.
        ar_k2 = np.zeros(len(win), dtype=bool)
        nara_k2 = np.zeros(len(win), dtype=bool)
        for ch, g in k2.groupby("chrom"):
            m = (win.chrom == ch).to_numpy()
            if not m.any():
                continue
            ws = win.start.to_numpy()[m]
            s, e = g.start.to_numpy(), g.end.to_numpy()
            # Enkel och exakt: full jamforelse per kromosom (kromosomvis, inte genomvis).
            traff = ((ws[:, None] + BREDD > s[None, :]) & (ws[:, None] < e[None, :]))
            ar_k2[m] = traff.any(axis=1)
            nara = ((ws[:, None] + BREDD + GC_FLANK > s[None, :])
                    & (ws[:, None] - GC_FLANK < e[None, :]))
            nara_k2[m] = nara.any(axis=1)
            del traff, nara

        mal_m = giltig & ar_k2
        pool_m = giltig & ~nara_k2
        if mal_m.sum() < 50 or pool_m.sum() < mal_m.sum():
            print(f"  {lage}: {mal_m.sum()} malfonster, {pool_m.sum()} i pool - for lite")
            continue

        if gc_alla is None:
            gc_alla = {}
        sel_mal = win[mal_m].reset_index(drop=True)
        sel_pool = win[pool_m].reset_index(drop=True)
        gc_mal = gc_alla.setdefault(f"mal_{lage}", gc_content(sel_mal))
        gc_pool = gc_alla.setdefault(f"pool_{lage}", gc_content(sel_pool))
        valda = gc_matcha(gc_mal, gc_pool, np.random.default_rng(C.RANDOM_SEED))

        ns, nt = norm(sc_v[giltig]), norm(tdc_v[giltig])
        # Normalisering sker over HELA den giltiga mangden, sa urvalet inte satter skalan.
        idx_giltig = np.flatnonzero(giltig)
        pos = {v: i for i, v in enumerate(idx_giltig)}
        i_mal = np.array([pos[i] for i in np.flatnonzero(mal_m)])
        i_pool = np.array([pos[i] for i in np.flatnonzero(pool_m)])[valda]

        d_mal = np.log2((nt[i_mal] + C.PSEUDOCOUNT) / (ns[i_mal] + C.PSEUDOCOUNT))
        d_ktr = np.log2((nt[i_pool] + C.PSEUDOCOUNT) / (ns[i_pool] + C.PSEUDOCOUNT))
        w_mal = stats.wilcoxon(nt[i_mal], ns[i_mal])
        w_ktr = stats.wilcoxon(nt[i_pool], ns[i_pool])
        skillnad = float(np.median(d_mal) - np.median(d_ktr))
        bs = np.array([np.median(d_mal[rng.integers(0, len(d_mal), len(d_mal))])
                       - np.median(d_ktr[rng.integers(0, len(d_ktr), len(d_ktr))])
                       for _ in range(C.N_BOOTSTRAP)])
        lo, hi = np.nanpercentile(bs, [2.5, 97.5])

        res = {"n_klass2_fonster": int(mal_m.sum()), "n_pool": int(pool_m.sum()),
               "gc_mal_medel": round(float(gc_mal.mean()), 4),
               "gc_kontroll_medel": round(float(gc_pool[valda].mean()), 4),
               "median_delta_klass2": round(float(np.median(d_mal)), 4),
               "median_delta_kontroll": round(float(np.median(d_ktr)), 4),
               "wilcoxon_klass2_p": float(w_mal.pvalue),
               "wilcoxon_kontroll_p": float(w_ktr.pvalue),
               "skillnad_mot_kontroll": round(skillnad, 4),
               "skillnad_ci": [round(float(lo), 4), round(float(hi), 4)]}
        res["kriterium"] = bool(w_mal.pvalue < P2_ALFA
                                and np.median(d_mal) > 0 and lo > 0)
        rapport["P2"][lage] = res
        print(f"\n  [{lage}]  {mal_m.sum()} klass 2-fonster, pool {pool_m.sum()}")
        print(f"    GC  mal {gc_mal.mean():.4f}   kontroll {gc_pool[valda].mean():.4f}")
        print(f"    median log2(tDC/SC)  klass 2 {np.median(d_mal):+.4f}   "
              f"kontroll {np.median(d_ktr):+.4f}")
        print(f"    Wilcoxon klass 2 p = {w_mal.pvalue:.3g}   "
              f"kontroll p = {w_ktr.pvalue:.3g}")
        print(f"    skillnad {skillnad:+.4f}  CI [{lo:+.4f}, {hi:+.4f}]")
        print(f"    kriterium: {'PASS' if res['kriterium'] else 'FAIL'}")

    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    path = C.RESULTS / f"notch_p1p2_{stamp}.json"
    path.write_text(json.dumps(rapport, indent=2) + "\n")
    print(f"\nSparat: {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
