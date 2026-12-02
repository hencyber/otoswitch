#!/usr/bin/env python3
"""Duger GSE224563:s tackning som TRANINGSMAL for mognad? QC fore forregistrering.

Ingen trosket provas och inget utfall avgors - detta ar en premisskontroll. Att
forregistrera en traning mot ett mal utan att ha matt malet vore att gissa.

Fem saker kan sanka idén, och alla mats har, pa ENBART traningskromosomer:

  1. Gleshet      - ar tackningen lika gles som GSE150010:s toppanrop (21,9 % oppna)?
  2. Kvantisering - har signalen ett tie-gitter som det som gjorde IDR omojligt?
  3. Replikat     - ar de tva replikaten overens? (punkt 2 i sjalvgranskningen, nu
                    mojlig att besvara eftersom data ar kontinuerlig)
  4. Mognadsaxel  - varierar P21/P1-kontrasten mellan fonster, eller ar den en
                    global nivaskillnad?
  5. Koppling     - hanger kontrasten ihop med projektets befintliga P21cSC-matt?

    .venv/bin/python -u scripts/qc_mognadsmal.py [--n 30000]
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

from train_orakel_300 import MATRIX  # noqa: E402

from otoswitch import config as C  # noqa: E402
from otoswitch.metrics import spearman  # noqa: E402

BW = ROOT / "data" / "raw" / "GSE224563"
PROV = {
    "P1_SC_H3K4me1": ["GSM7026018_P1_SC_H3K4me1_CutnTag_rep1.bw",
                      "GSM7026019_P1_SC_H3K4me1_CutnTag_rep2.bw"],
    "P8_SC_H3K4me1": ["GSM7026028_P8_SC_H3K4me1_CutnTag_rep1.bw",
                      "GSM7026029_P8_SC_H3K4me1_CutnTag_rep2.bw"],
    "P21_SC_H3K4me1": ["GSM7026030_P21_SC_H3K4me1_CutnTag_rep1.bw",
                       "GSM7026031_P21_SC_H3K4me1_CutnTag_rep2.bw"],
    "P1_HC_H3K4me1": ["GSM7026016_P1_HC_H3K4me1_CutnTag_rep1.bw",
                      "GSM7026017_P1_HC_H3K4me1_CutnTag_rep2.bw"],
    "P1_SC_CUTAC": ["GSM7026034_P1_SC_CUTAC_H3K4me2_CutnTag_rep1.bw",
                    "GSM7026035_P1_SC_CUTAC_H3K4me2_CutnTag_rep2.bw"],
    "P8_SC_CUTAC": ["GSM7026036_P8_SC_CUTAC_H3K4me2_CutnTag_rep1.bw",
                    "GSM7026037_P8_SC_CUTAC_H3K4me2_CutnTag_rep2.bw"],
    "P21_SC_CUTAC": ["GSM7026038_P21_SC_CUTAC_H3K4me2_CutnTag_rep1.bw",
                     "GSM7026039_P21_SC_CUTAC_H3K4me2_CutnTag_rep2.bw"],
    "P1_HC_CUTAC": ["GSM7026032_P1_HC_CUTAC_H3K4me2_CutnTag_rep1.bw",
                    "GSM7026033_P1_HC_CUTAC_H3K4me2_CutnTag_rep2.bw"],
}


def tackning(fil: Path, df: pd.DataFrame) -> np.ndarray:
    bw = pyBigWig.open(str(fil))
    ch = bw.chroms()
    ut = np.full(len(df), np.nan, dtype=np.float64)
    for i, r in enumerate(df.itertuples(index=False)):
        if r.chrom not in ch or int(r.end) > ch[r.chrom]:
            continue
        v = bw.stats(r.chrom, int(r.start), int(r.end), type="mean")[0]
        ut[i] = 0.0 if v is None else float(v)
    bw.close()
    return ut


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=30000)
    args = ap.parse_args()
    rng = np.random.default_rng(C.RANDOM_SEED)

    saknas = [f for v in PROV.values() for f in v if not (BW / f).exists()]
    if saknas:
        print("AVBRYTER: filer saknas:")
        for f in saknas:
            print(f"  {f}")
        return 1

    mat = pd.read_parquet(MATRIX)
    tr = mat[mat.split == "train"].reset_index(drop=True)
    pick = rng.choice(len(tr), min(args.n, len(tr)), replace=False)
    w = tr.iloc[np.sort(pick)].reset_index(drop=True)
    print(f"QC pa {len(w)} slumpade 300 bp-fonster ur train "
          f"({w.chrom.nunique()} kromosomer)\n")

    varden = {}
    print(f"{'prov':18} {'repl':>5} {'andel>0':>9} {'unika':>8} {'storsta tie':>12} "
          f"{'median|>0':>10} {'max':>9}")
    for namn, filer in PROV.items():
        reps = []
        for k, f in enumerate(filer):
            v = tackning(BW / f, w)
            reps.append(v)
            pos = v[v > 0]
            u, cnt = np.unique(v[~np.isnan(v)], return_counts=True)
            print(f"  {namn:16} {k + 1:5d} {np.mean(v > 0):9.3f} {len(u):8d} "
                  f"{cnt.max() / len(v):11.1%} "
                  f"{np.median(pos) if len(pos) else 0:10.3f} {np.nanmax(v):9.1f}")
        varden[namn] = reps

    print(f"\n{'prov':18} {'Spearman replikat':>19}  (punkt 2: ar de overens?)")
    repl = {}
    for namn, reps in varden.items():
        m = ~(np.isnan(reps[0]) | np.isnan(reps[1]))
        rho = spearman(reps[0][m], reps[1][m])
        repl[namn] = round(rho, 4)
        print(f"  {namn:16} {rho:19.4f}")

    print("\nmognadsaxeln: log2((P21 + 0,01) / (P1 + 0,01)), replikatmedel")
    axel = {}
    for assay in ("H3K4me1", "CUTAC"):
        p1 = np.mean(varden[f"P1_SC_{assay}"], axis=0)
        p21 = np.mean(varden[f"P21_SC_{assay}"], axis=0)
        m = ~(np.isnan(p1) | np.isnan(p21))
        k = np.log2((p21[m] + 0.01) / (p1[m] + 0.01))
        axel[assay] = {"median": round(float(np.median(k)), 4),
                       "sd": round(float(k.std()), 4),
                       "p05": round(float(np.percentile(k, 5)), 4),
                       "p95": round(float(np.percentile(k, 95)), 4),
                       "andel_over_1": round(float((k > 1).mean()), 4),
                       "andel_under_minus1": round(float((k < -1).mean()), 4)}
        a = axel[assay]
        print(f"  {assay:9} median {a['median']:+.3f}  sd {a['sd']:.3f}  "
              f"[p05 {a['p05']:+.3f}; p95 {a['p95']:+.3f}]  "
              f"andel |k|>1: {a['andel_over_1'] + a['andel_under_minus1']:.1%}")

    print("\nkoppling till projektets befintliga matt (Spearman mot kolumn i matrisen)")
    kopp = {}
    for assay in ("H3K4me1", "CUTAC"):
        p21 = np.mean(varden[f"P21_SC_{assay}"], axis=0)
        m = ~np.isnan(p21)
        for kol in ("P21cSC", "P1SC"):
            rho = spearman(p21[m], w[kol].to_numpy()[m])
            kopp[f"{assay}_vs_{kol}"] = round(rho, 4)
            print(f"  P21_SC_{assay:9} mot {kol:7} {rho:+.4f}")

    ut = {"test": "QC: duger GSE224563:s tackning som traningsmal?",
          "ar_premisskontroll_inte_kriterium": True,
          "git_commit": subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                                       capture_output=True, text=True).stdout.strip(),
          "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
          "genome_build": C.GENOME_BUILD, "contains_alphagenome_output": False,
          "n_fonster": int(len(w)), "split": "train",
          "andel_over_noll": {n: round(float(np.mean(np.mean(v, axis=0) > 0)), 4)
                              for n, v in varden.items()},
          "unika_varden": {n: int(len(np.unique(v[0][~np.isnan(v[0])])))
                           for n, v in varden.items()},
          "replikat_spearman": repl, "mognadsaxel": axel,
          "koppling_till_matris": kopp, "random_seed": C.RANDOM_SEED}
    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    p = C.RESULTS / f"qc_mognadsmal_{stamp}.json"
    p.write_text(json.dumps(ut, indent=2) + "\n")
    print(f"\nSparat: {p.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
