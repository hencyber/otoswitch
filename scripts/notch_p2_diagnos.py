#!/usr/bin/env python3
"""Post hoc-diagnos av P2:s FAIL. Skriven EFTER utfallet och markerad som sadan.

P2 foll (docs/notch_subpop_resultat.md): klass 2-karnorna ar MINDRE tillgangliga i den
konverterande cellen (rDC) an i obehandlade stodjeceller. Forregistreringen tolkade i
forvag ett fall som "ett tungt negativt besked om designstrategin". Innan den tolkningen
far sta maste tre saker provas (projektregel 12):

  A  Ar artefakt mojlig? tDC-armen ar 8,4x tunnare an SC-armen, och klass 2-fonstren ar
     hogsignalfonster. Ett tackningskrav pa SUMMAN kan da ge skendepletering i den tunna
     armen. Provas genom att matcha kontrollerna pa SC_DMSO-signal i stallet for pa GC.
  B  Var klass 2 redan oppet i SC vid P0? Kriteriets felscenario forutsatte att de var
     stangda. Explantaten ar neonatala, och klass 2 ar per definition oppet da.
  C  Vad ar klass 2 for mangd? Villkor 4 i definitionen ar SC-SELEKTIVITET
     (log2(P1SC/P1HC) >= 0,585, docs/klass2_genomtackande_prereg.md). Om mangden beter
     sig som ett SC-identitetsmodul aven har, bad P2:s kontrast SC-element att oppnas mer
     i celler som lamnar SC-identitet - alltsa fel riktning.

Ingen trosker andras och inget kriterium raknas om. P2 star kvar som FAIL.

    .venv/bin/python -u scripts/notch_p2_diagnos.py
"""

from __future__ import annotations

import datetime as dt
import json
import subprocess
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from eval_planb import gc_content  # noqa: E402
from notch_p1p2 import (  # noqa: E402
    BREDD,
    GC_FLANK,
    GSE,
    KLASS2,
    MIN_RAKNINGAR,
    POPULATIONER,
    PROV,
    UTESLUTNA_CHROMS,
    fonster,
    las_annotering,
    rakna_prov,
    saknade_filer,
)

from otoswitch import config as C  # noqa: E402
from otoswitch.metrics import norm  # noqa: E402


def git_commit() -> str:
    return subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                          capture_output=True, text=True).stdout.strip()


def klass2_masker(win: pd.DataFrame) -> tuple[np.ndarray, np.ndarray]:
    k2 = pd.read_csv(KLASS2, sep="\t", header=None, names=["chrom", "start", "end"])
    ar_k2 = np.zeros(len(win), dtype=bool)
    nara = np.zeros(len(win), dtype=bool)
    for ch, g in k2.groupby("chrom"):
        m = (win.chrom == ch).to_numpy()
        if not m.any():
            continue
        ws = win.start.to_numpy()[m]
        s, e = g.start.to_numpy(), g.end.to_numpy()
        ar_k2[m] = ((ws[:, None] + BREDD > s[None, :]) & (ws[:, None] < e[None, :])).any(1)
        nara[m] = ((ws[:, None] + BREDD + GC_FLANK > s[None, :])
                   & (ws[:, None] - GC_FLANK < e[None, :])).any(1)
    return ar_k2, nara


def matcha(mal: np.ndarray, pool_v: np.ndarray, pool_i: np.ndarray,
           rng: np.random.Generator) -> np.ndarray:
    """Narmaste-varde-matchning utan atersattning, i slumpad ordning."""
    ledig = np.ones(len(pool_i), dtype=bool)
    valda = np.full(len(mal), -1, dtype=np.int64)
    for i in rng.permutation(len(mal)):
        k = np.flatnonzero(ledig)
        if len(k) == 0:
            break
        j = k[np.argmin(np.abs(pool_v[k] - mal[i]))]
        valda[i], ledig[j] = j, False
    return pool_i[valda[valda >= 0]]


def main() -> int:
    if saknade := saknade_filer():
        for p in saknade:
            print(f"  SAKNAS: {p}")
        return 1

    celler = las_annotering()
    win = fonster()
    rakn = {p: np.zeros(len(win)) for p in POPULATIONER}
    for prov, fil in PROV.items():
        ut, _ = rakna_prov(GSE / fil, celler[celler.prov == prov], win, ("max",))
        for pop, v in ut["max"].items():
            if pop in POPULATIONER:
                rakn[pop] += v
        print(f"  {prov} raknat")

    ar_k2, nara = klass2_masker(win)
    bas = ~win.chrom.isin(UTESLUTNA_CHROMS).to_numpy() & (win.chrom != "chrX").to_numpy()
    rng = np.random.default_rng(C.RANDOM_SEED)
    rapport = {"test": "Post hoc-diagnos av P2", "post_hoc": True,
               "git_commit": git_commit(), "genome_build": C.GENOME_BUILD,
               "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
               "contains_alphagenome_output": False}

    def urval(a: str, b: str):
        g = bas & ((rakn[a] + rakn[b]) >= MIN_RAKNINGAR)
        na, nb = norm(rakn[a][g]), norm(rakn[b][g])
        ig = np.flatnonzero(g)
        pos = {v: i for i, v in enumerate(ig)}
        im = np.array([pos[i] for i in np.flatnonzero(g & ar_k2)])
        ip = np.array([pos[i] for i in np.flatnonzero(g & ~nara)])
        return na, nb, im, ip, win[g].reset_index(drop=True)

    # ---- A: matcha pa baslinjesignal i stallet for GC
    na, nb, im, ip, sel = urval("SC_DMSO", "tDC_CompE")
    d = np.log2((nb + C.PSEUDOCOUNT) / (na + C.PSEUDOCOUNT))      # log2(tDC / SC)
    i_bas = matcha(na[im], na[ip], ip, rng)
    skill = float(np.median(d[im]) - np.median(d[i_bas]))
    bs = np.array([np.median(d[im][rng.integers(0, len(im), len(im))])
                   - np.median(d[i_bas][rng.integers(0, len(i_bas), len(i_bas))])
                   for _ in range(C.N_BOOTSTRAP)])
    lo, hi = (float(x) for x in np.nanpercentile(bs, [2.5, 97.5]))
    rho_urval = float(stats.spearmanr(na[ip], d[ip]).statistic)
    rapport["A_baslinjematchad_kontroll"] = {
        "n_klass2": int(len(im)), "n_kontroll": int(len(i_bas)),
        "median_SC_klass2": round(float(np.median(na[im])), 4),
        "median_SC_kontroll": round(float(np.median(na[i_bas])), 4),
        "median_delta_klass2": round(float(np.median(d[im])), 4),
        "median_delta_kontroll": round(float(np.median(d[i_bas])), 4),
        "skillnad": round(skill, 4), "ci": [round(lo, 4), round(hi, 4)],
        "rho_signal_mot_logkvot_i_pool": round(rho_urval, 4)}
    print(f"\nA  baslinjematchad kontroll (n {len(im)} / {len(i_bas)})")
    print(f"     median SC-signal  klass 2 {np.median(na[im]):.4f}  "
          f"kontroll {np.median(na[i_bas]):.4f}")
    print(f"     median log2(tDC/SC)  klass 2 {np.median(d[im]):+.4f}  "
          f"kontroll {np.median(d[i_bas]):+.4f}")
    print(f"     skillnad {skill:+.4f}  CI [{lo:+.4f}, {hi:+.4f}]")
    print(f"     Spearman(SC-signal, log2-kvot) i poolen: {rho_urval:+.4f}"
          f"   (urvalsartefaktens storlek)")

    # ---- B: var klass 2 redan oppet i SC vid P0?
    andel_over = float((na[im] > np.median(na[ip])).mean())
    gc_m, gc_p = gc_content(sel.iloc[im]), gc_content(sel.iloc[ip])
    rapport["B_baslinje_i_SC_DMSO"] = {
        "median_signal_klass2": round(float(np.median(na[im])), 4),
        "median_signal_pool": round(float(np.median(na[ip])), 4),
        "andel_klass2_over_poolens_median": round(andel_over, 4),
        "andel_klass2_over_poolens_75e": round(
            float((na[im] > np.percentile(na[ip], 75)).mean()), 4),
        "gc_klass2": round(float(gc_m.mean()), 4),
        "gc_pool": round(float(gc_p.mean()), 4)}
    print("\nB  klass 2:s baslinje i SC_DMSO vid P0")
    print(f"     median signal  klass 2 {np.median(na[im]):.4f}  "
          f"pool {np.median(na[ip]):.4f}")
    print(f"     andel klass 2 over poolens median {100 * andel_over:.1f} %, "
          f"over 75:e percentilen "
          f"{100 * (na[im] > np.percentile(na[ip], 75)).mean():.1f} %")

    # ---- C: beter sig klass 2 som ett SC-identitetsmodul?
    print("\nC  klass 2 som SC-identitetsmodul (positivt = mer oppet i forsta armen)")
    rapport["C_sc_identitet"] = {}
    for a, b in (("SC_DMSO", "HC_DMSO"), ("SC_CompE", "HC_CompE"),
                 ("SC_DMSO", "tDC_CompE"), ("tDC_CompE", "HC_DMSO")):
        na2, nb2, im2, ip2, _ = urval(a, b)
        d2 = np.log2((na2 + C.PSEUDOCOUNT) / (nb2 + C.PSEUDOCOUNT))
        w = stats.wilcoxon(na2[im2], nb2[im2])
        rapport["C_sc_identitet"][f"{a}_vs_{b}"] = {
            "n_klass2": int(len(im2)),
            "median_log2_klass2": round(float(np.median(d2[im2])), 4),
            "median_log2_pool": round(float(np.median(d2[ip2])), 4),
            "skillnad": round(float(np.median(d2[im2]) - np.median(d2[ip2])), 4),
            "wilcoxon_p": float(w.pvalue)}
        print(f"     {a:11} / {b:11}  n {len(im2):5}  klass 2 "
              f"{np.median(d2[im2]):+.4f}  pool {np.median(d2[ip2]):+.4f}  "
              f"skillnad {np.median(d2[im2]) - np.median(d2[ip2]):+.4f}  "
              f"p {w.pvalue:.2g}")

    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    path = C.RESULTS / f"notch_p2_diagnos_{stamp}.json"
    path.write_text(json.dumps(rapport, indent=2) + "\n")
    print(f"\nSparat: {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
