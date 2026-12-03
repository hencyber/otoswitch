#!/usr/bin/env python3
"""O1-O4: slar B_vart A_deras? Forregistrering: docs/omtraning_prereg.md (6e162e2).

Primarkriteriet mats pa GSE157398 - ett annat labb, scATAC - som INGEN av armarnas mal
ar harledd ur. Utvarderas armarna mot vart eget facit har B en fordel av konstruktion,
och mot deras facit har A det; den cirkulariteten undviks bara av en tredje datamangd.

Celldelningen i GSE157398 aterskapas exakt som i scripts/external_validation.py, och
skriptet AVBRYTER om den inte reproducerar de lagrade talen (455/455 celler,
105 254 toppar, samma valideringsvarden). En aterimplementation som tysi avviker vore
ett annat experiment.

chr3/chr16 ar de undanhallna kromosomerna. chr6/chr18 ror inte den har korningen.

    .venv/bin/python -u scripts/omtraning_eval.py --dry-run
    .venv/bin/python -u scripts/omtraning_eval.py
"""

from __future__ import annotations

import argparse
import datetime as dt
import itertools
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from scipy import sparse, stats
from scipy.io import mmread

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from eval_planb import gc_content, predict  # noqa: E402
from external_validation import (  # noqa: E402
    EXT,
    PEAK_WIDTH,
    SPLIT_HC,
    SPLIT_SC,
    TSS_PAD,
    VALID_HC,
    VALID_SC,
    tss_mask,
)
from train_planb import POPS, SmallCNN  # noqa: E402

from otoswitch import config as C  # noqa: E402
from otoswitch.metrics import log_ratio, norm  # noqa: E402
from otoswitch.spearman_torch import bootstrap_diff, valj_enhet  # noqa: E402

PREREG = "6e162e2"
UT = ROOT / "results" / "omtraning"
DERAS = ROOT / "data" / "processed" / "peak_matrix.parquet"
VART = ROOT / "data" / "processed" / "radata_matrix.parquet"
UNDANHALLNA = ["chr3", "chr16"]
FORBJUDNA = ["chr6", "chr18"]
ARMAR = ["A_deras", "B_vart"]
FRON = [20261122, 20261123, 20261124]

# Lagrade tal fran results/external_validation_20261122-223949.json. Aterskapandet
# maste traffa dem, annars ar celldelningen inte densamma.
ANKARE = {"n_sc": 455, "n_hc": 455, "n_peaks": 105254,
          "hc_markorer": {"hc_group": 0.000143, "sc_group": 0.000125},
          "sc_markorer": {"hc_group": 0.000183, "sc_group": 0.0003}}


def git_commit() -> str:
    return subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                          capture_output=True, text=True).stdout.strip()


def extern_facit() -> tuple[pd.DataFrame, np.ndarray, dict]:
    """GSE157398: celldelning, pseudobulk och kontrast. Ankrad mot lagrade tal."""
    regioner = json.loads((ROOT / "data" / "regions.json").read_text())["genes"]["mm10"]
    peaks = pd.read_csv(EXT / "peaks.bed", sep="\t", header=None,
                        names=["chrom", "start", "end"])
    mat = sparse.csr_matrix(mmread(EXT / "matrix.mtx"))
    if mat.shape[0] != len(peaks):
        raise SystemExit("matris och peaks.bed stammer inte overens")
    per_cell = np.asarray(mat.sum(axis=0)).ravel().astype(float)

    def poang(gener: list[str]) -> np.ndarray:
        m = tss_mask(peaks, gener, regioner, TSS_PAD)
        raa = np.asarray(mat[m].sum(axis=0)).ravel().astype(float)
        return raa / np.maximum(per_cell, 1)

    diff = poang(SPLIT_HC) - poang(SPLIT_SC)
    ordning = np.argsort(diff)
    tredjedel = len(ordning) // 3
    sc_celler, hc_celler = ordning[:tredjedel], ordning[-tredjedel:]

    kontroll = {}
    for namn, gener in (("hc_markorer", VALID_HC), ("sc_markorer", VALID_SC)):
        s = poang(gener)
        kontroll[namn] = {"hc_group": round(float(s[hc_celler].mean()), 6),
                          "sc_group": round(float(s[sc_celler].mean()), 6)}

    # ---- ANKRING: avbryt om celldelningen inte ar densamma som den lagrade
    fel = []
    if len(sc_celler) != ANKARE["n_sc"] or len(hc_celler) != ANKARE["n_hc"]:
        fel.append(f"celler {len(sc_celler)}/{len(hc_celler)} != "
                   f"{ANKARE['n_sc']}/{ANKARE['n_hc']}")
    for namn in ("hc_markorer", "sc_markorer"):
        for grupp, v in ANKARE[namn].items():
            if abs(kontroll[namn][grupp] - v) > 1e-6:
                fel.append(f"{namn}.{grupp} {kontroll[namn][grupp]} != {v}")
    if fel:
        raise SystemExit("ANKRINGEN FALLER - celldelningen avviker fran den lagrade:\n  "
                         + "\n  ".join(fel))
    print(f"  ankring ok: {len(sc_celler)} SC / {len(hc_celler)} HC, "
          f"valideringsvarden identiska")

    excl = tss_mask(peaks, SPLIT_HC + SPLIT_SC, regioner, 50_000)
    ps = np.asarray(mat[:, sc_celler].sum(axis=1)).ravel().astype(float)
    ph = np.asarray(mat[:, hc_celler].sum(axis=1)).ravel().astype(float)
    behall = ((~excl) & ((ps > 0) | (ph > 0))
              & peaks.chrom.str.match(r"^chr([0-9]+|X)$").values)
    if behall.sum() != ANKARE["n_peaks"]:
        raise SystemExit(f"ANKRINGEN FALLER - {behall.sum()} toppar != "
                         f"{ANKARE['n_peaks']}")
    print(f"  ankring ok: {behall.sum()} toppar efter uteslutning")

    sel = peaks[behall].copy().reset_index(drop=True)
    mitt = (sel.start + sel.end) // 2
    sel["start"], sel["end"] = mitt - PEAK_WIDTH // 2, mitt + PEAK_WIDTH // 2
    facit = log_ratio(ps[behall], ph[behall])
    return sel, facit, kontroll


def ladda(arm: str, fro: int, device: str) -> SmallCNN:
    sti = UT / arm / f"seed{fro}" / "model_best.pt"
    ck = torch.load(sti, map_location=device, weights_only=False)
    if ck.get("arm") != arm or ck.get("seed") != fro:
        raise SystemExit(f"{sti}: checkpointens arm/fro stammer inte")
    mod = SmallCNN().to(device)
    mod.load_state_dict(ck["state_dict"])
    mod.eval()
    return mod


def armar_av(p: np.ndarray, gc: np.ndarray) -> dict:
    return {"huvudsignal": log_ratio(p[:, POPS.index("P1SC")], p[:, POPS.index("P1HC")]),
            "kontroll_naiv": norm(p[:, POPS.index("P1SC")] + p[:, POPS.index("P1HC")]),
            "kontroll_fel_kontrast": log_ratio(p[:, POPS.index("P21cSC")],
                                               p[:, POPS.index("P21uSC")]),
            "kontroll_gc": gc}


def parad(a: np.ndarray, b: np.ndarray, facit: np.ndarray,
          rng: np.random.Generator, enhet: str, n: int = C.N_BOOTSTRAP) -> dict:
    d = bootstrap_diff(facit, a, b, rng, n, enhet=enhet)
    lo, hi = (float(x) for x in np.nanpercentile(d, [2.5, 97.5]))
    return {"diff": round(float(np.nanmean(d)), 4), "ci": [round(lo, 4), round(hi, 4)],
            "slar": bool(lo > 0)}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    saknade = [UT / a / f"seed{f}" / "model_best.pt"
               for a in ARMAR for f in FRON]
    saknade = [p for p in saknade if not p.exists()]
    for p in saknade:
        print(f"  SAKNAS: {p}")
    if args.dry_run:
        print("--dry-run: inget beraknas.")
        return 0
    if saknade:
        return 1

    device = "cuda" if torch.cuda.is_available() else "cpu"
    enhet = valj_enhet()
    rng = np.random.default_rng(C.RANDOM_SEED)
    rap = {"test": "O1-O4: omtraning mot kontinuerligt facit", "prereg_commit": PREREG,
           "git_commit": git_commit(), "genome_build": C.GENOME_BUILD,
           "contains_alphagenome_output": False, "device": device,
           "bootstrap_enhet": enhet,
           "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
           "undanhallna": UNDANHALLNA}

    print("=== GSE157398: aterskapar celldelningen ===")
    ext_sel, ext_facit, kontroll = extern_facit()
    rap["extern_celltypning"] = kontroll

    pa_undan = ext_sel.chrom.isin(UNDANHALLNA).to_numpy()
    if ext_sel.chrom.isin(FORBJUDNA).any() and pa_undan.sum() == 0:
        raise SystemExit("ovantat urval")
    e_sel = ext_sel[pa_undan].reset_index(drop=True)
    e_facit = ext_facit[pa_undan]
    print(f"  toppar pa {'+'.join(UNDANHALLNA)}: {len(e_sel)}")
    rap["n_extern_undanhallna"] = int(len(e_sel))

    print("\n=== predikterar, 6 modeller ===")
    e_gc = gc_content(e_sel)
    pred_ext: dict[str, dict[int, dict]] = {a: {} for a in ARMAR}
    for arm in ARMAR:
        for fro in FRON:
            mod = ladda(arm, fro, device)
            pred_ext[arm][fro] = armar_av(predict(mod, e_sel, device), e_gc)
            r = stats.spearmanr(pred_ext[arm][fro]["huvudsignal"], e_facit).statistic
            print(f"  {arm:9} fro {fro}  rho(extern) {r:+.4f}")

    # ---------------------------------------------------------------- O1
    print(f"\n{'=' * 70}\nO1  slar B_vart A_deras pa GSE157398? (primart)\n{'=' * 70}")
    ens = {a: np.mean([pred_ext[a][f]["huvudsignal"] for f in FRON], axis=0)
           for a in ARMAR}
    rho_ens = {a: float(stats.spearmanr(ens[a], e_facit).statistic) for a in ARMAR}
    pb = parad(ens["B_vart"], ens["A_deras"], e_facit, rng, enhet)
    per_fro = {a: [float(stats.spearmanr(pred_ext[a][f]["huvudsignal"],
                                         e_facit).statistic) for f in FRON]
               for a in ARMAR}
    parvis = [(fb, fa, float(stats.spearmanr(pred_ext["B_vart"][fb]["huvudsignal"],
                                             e_facit).statistic)
               - float(stats.spearmanr(pred_ext["A_deras"][fa]["huvudsignal"],
                                       e_facit).statistic))
              for fb, fa in itertools.product(FRON, FRON)]
    alla_nio = all(d > 0 for _, _, d in parvis)
    print(f"  ensemble  A_deras {rho_ens['A_deras']:+.4f}   "
          f"B_vart {rho_ens['B_vart']:+.4f}")
    print(f"  parad skillnad B - A  {pb['diff']:+.4f} "
          f"[{pb['ci'][0]:+.4f}, {pb['ci'][1]:+.4f}]  "
          f"{'utesluter noll' if pb['slar'] else 'rymmer noll'}")
    def fmt(v):
        return "[" + ", ".join(f"{x:+.4f}" for x in v) + "]"
    print(f"  per fro  A {fmt(per_fro['A_deras'])}  B {fmt(per_fro['B_vart'])}")
    print(f"  alla 9 parvisa B > A: {alla_nio}")
    o1 = bool(pb["slar"] and alla_nio)
    rap["O1"] = {"rho_ensemble": {k: round(v, 4) for k, v in rho_ens.items()},
                 "parad": pb, "per_fro": {k: [round(x, 4) for x in v]
                                          for k, v in per_fro.items()},
                 "parvisa_nio": [[int(a), int(b), round(d, 4)] for a, b, d in parvis],
                 "alla_nio_positiva": alla_nio, "pass": o1}
    print(f"  O1 {'PASS' if o1 else 'FAIL'}")

    # ---------------------------------------------------------------- O2
    print(f"\n{'=' * 70}\nO2  slar varje arm sina egna kontroller? (obligatoriskt)\n{'=' * 70}")
    rap["O2"] = {}
    for arm in ARMAR:
        hs = ens[arm]
        kon = {k: np.mean([pred_ext[arm][f][k] for f in FRON], axis=0)
               for k in ("kontroll_naiv", "kontroll_fel_kontrast")}
        kon["kontroll_gc"] = e_gc
        perm = e_facit.copy()
        rng.shuffle(perm)
        rad = {}
        for k, v in kon.items():
            p = parad(hs, v, e_facit, rng, enhet)
            rad[k] = p
            print(f"  {arm:9} {k:22} parad {p['diff']:+.4f} "
                  f"[{p['ci'][0]:+.4f}, {p['ci'][1]:+.4f}]  "
                  f"{'slar' if p['slar'] else 'SLAR INTE'}")
        rp = float(stats.spearmanr(hs, perm).statistic)
        rad["kontroll_permutation"] = {
            "rho": round(rp, 4),
            "slar": bool(stats.spearmanr(hs, e_facit).statistic > abs(rp))}
        print(f"  {arm:9} {'kontroll_permutation':22} rho {rp:+.4f}  "
              f"{'slar' if rad['kontroll_permutation']['slar'] else 'SLAR INTE'}")
        rad["pass"] = bool(all(x["slar"] for x in rad.values() if isinstance(x, dict)))
        rap["O2"][arm] = rad
    o2 = bool(all(rap["O2"][a]["pass"] for a in ARMAR))
    print(f"  O2 {'PASS' if o2 else 'FAIL'}")

    # ---------------------------------------------------------------- O3
    print(f"\n{'=' * 70}\nO3  haller vinsten mot BADA facit? (sekundart)\n{'=' * 70}")
    d = pd.read_parquet(DERAS)
    v = pd.read_parquet(VART)
    m = d.merge(v, on=["chrom", "start", "end"], suffixes=("_d", "_v"),
                validate="one_to_one")
    pa = m.chrom.isin(UNDANHALLNA).to_numpy()
    har = (m.P1SC_d.to_numpy() > 0) | (m.P1HC_d.to_numpy() > 0)
    s = pa & har
    w = m[s][["chrom", "start", "end"]].reset_index(drop=True)
    print(f"  {len(w)} fonster pa {'+'.join(UNDANHALLNA)}")
    f_d = log_ratio(m.P1SC_d.to_numpy()[s], m.P1HC_d.to_numpy()[s])
    f_v = log_ratio(m.P1SC_v.to_numpy()[s], m.P1HC_v.to_numpy()[s])
    w_gc = gc_content(w)
    ens_w = {}
    for arm in ARMAR:
        hs = []
        for fro in FRON:
            mod = ladda(arm, fro, device)
            hs.append(armar_av(predict(mod, w, device), w_gc)["huvudsignal"])
        ens_w[arm] = np.mean(hs, axis=0)
    rap["O3"] = {"n_fonster": int(len(w)), "mot_facit": {}}
    for namn, facit in (("deras", f_d), ("vart", f_v)):
        ra = float(stats.spearmanr(ens_w["A_deras"], facit).statistic)
        rb = float(stats.spearmanr(ens_w["B_vart"], facit).statistic)
        p = parad(ens_w["B_vart"], ens_w["A_deras"], facit, rng, enhet)
        rap["O3"]["mot_facit"][namn] = {"A_deras": round(ra, 4), "B_vart": round(rb, 4),
                                        "parad": p}
        print(f"  mot {namn:6} facit:  A {ra:+.4f}   B {rb:+.4f}   "
              f"parad {p['diff']:+.4f} [{p['ci'][0]:+.4f}, {p['ci'][1]:+.4f}]  "
              f"{'B slar A' if p['slar'] else 'ej signifikant'}")
    o3 = bool(all(rap["O3"]["mot_facit"][n]["parad"]["slar"] for n in ("deras", "vart")))
    rap["O3"]["pass"] = o3
    print(f"  O3 {'PASS' if o3 else 'FAIL'}")

    # ---------------------------------------------------------------- O4
    print(f"\n{'=' * 70}\nO4  frospridning (diagnostik)\n{'=' * 70}")
    rap["O4"] = {}
    for arm in ARMAR:
        x = np.array(per_fro[arm])
        rap["O4"][arm] = {"medel": round(float(x.mean()), 4),
                          "sd": round(float(x.std(ddof=1)), 4),
                          "spann": round(float(x.max() - x.min()), 4)}
        print(f"  {arm:9} medel {x.mean():+.4f}  sd {x.std(ddof=1):.4f}  "
              f"spann {x.max() - x.min():.4f}")

    rap["samlat"] = {"O1": o1, "O2": o2, "O3": o3}
    print(f"\n{'=' * 70}\nSAMLAT\n{'=' * 70}")
    for k, ok in rap["samlat"].items():
        print(f"  {'PASS' if ok else 'FAIL'}  {k}")

    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    sti = C.RESULTS / f"omtraning_eval_{stamp}.json"
    sti.write_text(json.dumps(rap, indent=2) + "\n")
    print(f"\nSparat: {sti}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
