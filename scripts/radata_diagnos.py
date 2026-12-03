#!/usr/bin/env python3
"""Post hoc-diagnos av R0a:s fall. Skriven EFTER utfallet och markerad som sadan.

R0a foll pa 6 av 8 tecken (kravet var 7). Tva HC-markorer kom ut positiva i var
tackning: Myo7a +0,5066 och Gfi1 +0,0957, dar forfattarnas varden ger -0,9439 och
-1,4562. Forregistreringen sager att ett fall pa R0 betyder pipelinefel och att
R1-R5 da inte far tolkas. Innan det star fast maste alternativet provas
(projektregel 12).

Misstanken, och den kommer ur projektets EGEN regel 2: markorerna ar PROMOTORER, och
promotorer ar oppna i nastan alla celltyper. Forfattarnas tal ar MACS2 signalValue -
fold enrichment mot lokalt lambda - som forstarker en fokal topp, medan vart tal ar
rat basdjup som ocksa raknar den oppna bakgrunden. Vid en promotor som ar oppen i
bada celltyperna trycks darfor var kvot mot noll medan deras forblir stor.

Om det ar forklaringen ska kontrasten aterkomma vid DISTALA celltypsspecifika
regioner, dar bakgrunden inte ar oppen i bada. Det ar vad D3 provar.

Faller aven D3 ar pipelinen fel och R1-R3 ska forkastas.

    .venv/bin/python -u scripts/radata_diagnos.py
"""

from __future__ import annotations

import datetime as dt
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from maturity_axis_part1 import load_tss  # noqa: E402

from otoswitch import config as C  # noqa: E402
from otoswitch.metrics import log_ratio  # noqa: E402

DERAS = ROOT / "data" / "processed" / "peak_matrix.parquet"
VART = ROOT / "data" / "processed" / "radata_matrix.parquet"
UTESLUTNA = ["chr6", "chr18"]
PROMOTOR = 2000        # samma flank som R0a anvande
DISTAL = 10_000        # langre an sa fran narmaste TSS = distal


def git_commit() -> str:
    return subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                          capture_output=True, text=True).stdout.strip()


def avstand_till_tss(win: pd.DataFrame) -> np.ndarray:
    """Avstand fran fonstermitt till narmaste TSS, vektoriserat per kromosom."""
    tss = load_tss()
    mitt = ((win.start + win.end) // 2).to_numpy()
    ut = np.full(len(win), np.iinfo(np.int64).max, dtype=np.int64)
    for ch, poster in tss.items():
        m = (win.chrom == ch).to_numpy()
        if not m.any():
            continue
        p = np.sort(np.array([t for _, t in poster], dtype=np.int64))
        i = np.searchsorted(p, mitt[m])
        vanster = np.where(i > 0, mitt[m] - p[np.clip(i - 1, 0, len(p) - 1)],
                           np.iinfo(np.int64).max)
        hoger = np.where(i < len(p), p[np.clip(i, 0, len(p) - 1)] - mitt[m],
                         np.iinfo(np.int64).max)
        ut[m] = np.minimum(vanster, hoger)
    return ut


def main() -> int:
    d = pd.read_parquet(DERAS)
    v = pd.read_parquet(VART)
    m = d.merge(v, on=["chrom", "start", "end"], suffixes=("_d", "_v"),
                validate="one_to_one")
    bas = (~m.chrom.isin(UTESLUTNA).to_numpy()) & (m.split_d == "train").to_numpy()
    print(f"train-fonster utanfor chr6/chr18: {bas.sum()}")

    print("\nberaknar avstand till narmaste TSS ...", flush=True)
    avst = avstand_till_tss(m)
    prom = avst <= PROMOTOR
    distal = avst > DISTAL
    print(f"  promotornara (<= {PROMOTOR} bp): {(prom & bas).sum()}")
    print(f"  distala (> {DISTAL} bp):        {(distal & bas).sum()}")

    kd = log_ratio(m.P1SC_d.to_numpy(), m.P1HC_d.to_numpy())
    kv = log_ratio(m.P1SC_v.to_numpy(), m.P1HC_v.to_numpy())
    rap = {"test": "Post hoc-diagnos av R0a", "post_hoc": True,
           "git_commit": git_commit(), "genome_build": C.GENOME_BUILD,
           "contains_alphagenome_output": False,
           "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds")}

    # ---- D1: ar promotorer oppna i bada celltyperna i var tackning?
    print("\n=== D1  promotorer mot distala regioner, var tackning ===")
    rap["D1"] = {}
    for namn, mask in (("promotornara", prom & bas), ("distala", distal & bas)):
        sc = m.P1SC_v.to_numpy()[mask]
        hc = m.P1HC_v.to_numpy()[mask]
        alla_sc = m.P1SC_v.to_numpy()[bas]
        rap["D1"][namn] = {
            "n": int(mask.sum()),
            "median_P1SC": round(float(np.median(sc)), 4),
            "median_P1HC": round(float(np.median(hc)), 4),
            "kvot_mot_genomsnittet": round(float(np.median(sc) / np.median(alla_sc)), 3)}
        print(f"  {namn:14} n {mask.sum():>7}  median P1SC {np.median(sc):8.4f}  "
              f"P1HC {np.median(hc):8.4f}  "
              f"{np.median(sc) / np.median(alla_sc):5.2f}x genomsnittet")

    # ---- D2: TSS-anrikning, standard-QC for ATAC
    anr = float(np.median(m.P1SC_v.to_numpy()[prom & bas])
                / np.median(m.P1SC_v.to_numpy()[distal & bas]))
    rap["D2_tss_anrikning"] = round(anr, 3)
    print(f"\n=== D2  TSS-anrikning (median promotor / median distal) = {anr:.2f}x ===")
    print("  En trasig inriktning ger ingen TSS-anrikning. Varde klart over 1 "
          "visar att\n  biblioteken ar riktig ATAC och att inriktningen traffar ratt.")

    # ---- D3: aterkommer kontrasten distalt? Det avgorande testet.
    print("\n=== D3  aterges SC/HC-kontrasten dar deras data sager att den finns? ===")
    rap["D3"] = {}
    for namn, urval in (("HC-specifika (deras log2 <= -1)", kd <= -1),
                        ("SC-specifika (deras log2 >= +1)", kd >= 1)):
        for plats, pmask in (("promotornara", prom), ("distala", distal)):
            s = bas & urval & pmask
            if s.sum() < 50:
                print(f"  {namn:32} {plats:14} n {s.sum()} - for fa")
                continue
            med_v = float(np.median(kv[s]))
            med_d = float(np.median(kd[s]))
            ratt = (med_v < 0) if "HC-specifika" in namn else (med_v > 0)
            rap["D3"][f"{namn}|{plats}"] = {
                "n": int(s.sum()), "var_median_log2": round(med_v, 4),
                "deras_median_log2": round(med_d, 4), "tecken_ratt": bool(ratt)}
            print(f"  {namn:32} {plats:14} n {s.sum():>6}  "
                  f"vart {med_v:+8.4f}  deras {med_d:+8.4f}  "
                  f"{'ok' if ratt else 'FEL TECKEN'}")

    # ---- D4: markorerna om, men distalt i stallet for vid promotorn
    print("\n=== D4  R0a:s markorgener, distala element i stallet for promotorn ===")
    regioner = json.loads((ROOT / "data" / "regions.json").read_text())["genes"]["mm10"]
    rap["D4"] = {}
    for roll, gener in (("SC", ["Sox2", "Fabp7", "Lfng", "Hes5"]),
                        ("HC", ["Myo7a", "Gfi1", "Otof", "Ocm"])):
        for g in gener:
            r = regioner[g]
            # +/- 50 kb kring genen, men ENBART distala fonster (> 10 kb fran TSS)
            nara = ((m.chrom == r["chrom"])
                    & (m.end > r["tss"] - 50_000)
                    & (m.start < r["tss"] + 50_000)).to_numpy()
            s = nara & distal & bas
            if s.sum() < 3:
                print(f"  {roll}  {g:8} bara {s.sum()} distala fonster - hoppas over")
                continue
            med_v, med_d = float(np.median(kv[s])), float(np.median(kd[s]))
            ratt = (med_v > 0) if roll == "SC" else (med_v < 0)
            rap["D4"][g] = {"roll": roll, "n": int(s.sum()),
                            "var_median_log2": round(med_v, 4),
                            "deras_median_log2": round(med_d, 4),
                            "tecken_ratt": bool(ratt)}
            print(f"  {roll}  {g:8} n {s.sum():>4}  vart {med_v:+8.4f}  "
                  f"deras {med_d:+8.4f}  {'ok' if ratt else 'FEL TECKEN'}")
    if rap["D4"]:
        ok = sum(x["tecken_ratt"] for x in rap["D4"].values())
        print(f"  tecken ratt: {ok}/{len(rap['D4'])}")
        rap["D4_tecken_ratt"] = f"{ok}/{len(rap['D4'])}"

    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    sti = C.RESULTS / f"radata_diagnos_{stamp}.json"
    sti.write_text(json.dumps(rap, indent=2) + "\n")
    print(f"\nSparat: {sti}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
