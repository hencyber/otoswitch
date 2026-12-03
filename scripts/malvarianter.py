#!/usr/bin/env python3
"""Tranar de fyra malvariantarmarna. Forregistrering: docs/malvarianter_prereg.md (df0f12d).

Tva armar som skiljer sig i exakt en sak - vilket facit malet kommer ur - och tre fron
var. Allt annat ar identiskt: arkitektur, hyperparametrar, fonstermangd, checkpointval.

  A_deras   mal ur data/processed/peak_matrix.parquet (signalValue)
  B_vart    mal ur data/processed/radata_matrix.parquet (egen tackning), skalad och
            winsoriserad enligt src/otoswitch/traningsmal.py

chr3 och chr16 halls undan fran BADA armarnas traning och anvands till utvarderingen.
chr6/chr18 ror inte den har korningen alls - spärr nedan avbryter om de smyger in.

    .venv/bin/python -u scripts/malvarianter.py --dry-run
    .venv/bin/python -u scripts/malvarianter.py            # alla tolv
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from torch import nn

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from train_planb import GENOME, POPS, PeakData, SmallCNN  # noqa: E402

from otoswitch import config as C  # noqa: E402
from otoswitch.traningsmal import bygg_mal  # noqa: E402

PREREG = "df0f12d"
DERAS = ROOT / "data" / "processed" / "peak_matrix.parquet"
VART = ROOT / "data" / "processed" / "radata_matrix.parquet"
UT = ROOT / "results" / "malvarianter"

UNDANHALLNA = ["chr4", "chr19"]        # forhandsbestamd regel, se forregistreringen 2.1
FORBJUDNA = ["chr6", "chr18"]          # testmangdens budget
VAL_CHROMS = ["chr13", "chr9"]
ARMAR = ["A_deras", "B_winsor", "C_rat", "D_bgkorr"]
FRON = [20261122, 20261123, 20261124]
EPOKER, BATCH, LR, WD = 12, 128, 1e-3, 1e-2


def git_commit() -> str:
    return subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                          capture_output=True, text=True).stdout.strip()


def las_matriser() -> tuple[pd.DataFrame, np.ndarray, np.ndarray, np.ndarray]:
    d = pd.read_parquet(DERAS)
    v = pd.read_parquet(VART)
    m = d.merge(v, on=["chrom", "start", "end"], suffixes=("_d", "_v"),
                validate="one_to_one")
    if len(m) != len(d):
        raise SystemExit(f"sammanslagning gav {len(m)} rader, vantade {len(d)}")
    chrom = m.chrom.to_numpy()
    train = ((m.split_d == "train").to_numpy()
             & ~np.isin(chrom, UNDANHALLNA) & ~np.isin(chrom, FORBJUDNA))
    val = np.isin(chrom, VAL_CHROMS) & ~np.isin(chrom, FORBJUDNA)
    undan = np.isin(chrom, UNDANHALLNA)
    return m, train, val, undan


def trana(mal: pd.DataFrame, train: np.ndarray, val: np.ndarray,
          arm: str, fro: int) -> dict:
    torch.manual_seed(fro)
    np.random.seed(fro)
    train_df = mal[train].reset_index(drop=True)
    val_df = mal[val].reset_index(drop=True)

    # Sparr: varken testkromosomer eller de undanhallna far na traning eller val.
    sett = set(train_df.chrom) | set(val_df.chrom)
    if sett & set(FORBJUDNA):
        raise SystemExit(f"TESTKROMOSOM I TRANING/VAL: {sett & set(FORBJUDNA)}")
    if sett & set(UNDANHALLNA):
        raise SystemExit(f"UNDANHALLEN KROMOSOM I TRANING/VAL: {sett & set(UNDANHALLNA)}")

    device = "cuda" if torch.cuda.is_available() else "cpu"
    laddare = {
        k: torch.utils.data.DataLoader(
            PeakData(df, GENOME), batch_size=BATCH, shuffle=(k == "train"),
            num_workers=6, pin_memory=(device == "cuda"), persistent_workers=True,
            drop_last=(k == "train"))
        for k, df in (("train", train_df), ("val", val_df))}

    modell = SmallCNN().to(device)
    opt = torch.optim.AdamW(modell.parameters(), lr=LR, weight_decay=WD)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=EPOKER)
    forlust = nn.MSELoss()

    mapp = UT / arm / f"seed{fro}"
    mapp.mkdir(parents=True, exist_ok=True)
    bast, historik, t0 = float("inf"), [], time.time()
    for epok in range(1, EPOKER + 1):
        modell.train()
        s, n = 0.0, 0
        for x, y in laddare["train"]:
            x, y = x.to(device, non_blocking=True), y.to(device, non_blocking=True)
            opt.zero_grad(set_to_none=True)
            lo = forlust(modell(x), y)
            lo.backward()
            opt.step()
            s += lo.item() * len(x)
            n += len(x)
        tl = s / max(n, 1)
        modell.eval()
        s, n = 0.0, 0
        with torch.no_grad():
            for x, y in laddare["val"]:
                x, y = x.to(device, non_blocking=True), y.to(device, non_blocking=True)
                s += forlust(modell(x), y).item() * len(x)
                n += len(x)
        vl = s / max(n, 1)
        sched.step()
        historik.append({"epok": epok, "train": round(tl, 5), "val": round(vl, 5)})
        marke = ""
        if vl < bast:
            bast = vl
            torch.save({"state_dict": modell.state_dict(), "pops": POPS,
                        "val_loss": vl, "arm": arm, "seed": fro,
                        "prereg": PREREG}, mapp / "model_best.pt")
            marke = "  *"
        print(f"    epok {epok:2}/{EPOKER}  train {tl:.5f}  val {vl:.5f}{marke}",
              flush=True)
    return {"arm": arm, "seed": fro, "best_val_loss": round(bast, 5),
            "sekunder": round(time.time() - t0, 1), "historik": historik,
            "n_train": int(len(train_df)), "n_val": int(len(val_df))}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--arm", choices=ARMAR, default=None)
    ap.add_argument("--seed", type=int, default=None)
    args = ap.parse_args()

    if not GENOME.exists() or not DERAS.exists() or not VART.exists():
        for p in (GENOME, DERAS, VART):
            if not p.exists():
                print(f"  SAKNAS: {p}")
        return 1

    m, train, val, undan = las_matriser()
    # Fonstren maste ligga i positionsordning: bakgrundskorrigeringen i D_bgkorr ar
    # en glidande median over narliggande fonster och blir fel pa osorterad indata.
    if not m.sort_values(["chrom", "start"]).index.equals(m.index):
        raise SystemExit("matrisen ar inte sorterad pa chrom/start")
    print(f"fonster totalt {len(m)}")
    print(f"  train (minus {'+'.join(UNDANHALLNA)} och {'+'.join(FORBJUDNA)}): "
          f"{train.sum()}")
    print(f"  val ({'+'.join(VAL_CHROMS)}): {val.sum()}")
    print(f"  undanhallna ({'+'.join(UNDANHALLNA)}): {undan.sum()}")

    mal, parametrar = {}, {}
    for arm in ARMAR:
        mal[arm], parametrar[arm] = bygg_mal(m, arm, POPS, train)
        p = parametrar[arm]
        if arm == "A_deras":
            print(f"\n  {arm}: {p['ingrepp']}")
        elif p["winsor_percentil"] is None:
            print(f"\n  {arm}: k = {p['skalfaktor_k']:.6f}, ingen winsorisering, "
                  f"bakgrundskorrigerad {p['bakgrundskorrigerad']}")
        else:
            print(f"\n  {arm}: k = {p['skalfaktor_k']:.6f}, winsor "
                  f"p{p['winsor_percentil']}, bakgrundskorrigerad "
                  f"{p['bakgrundskorrigerad']}")
            for pop in POPS:
                print(f"    {pop:8} grans {p['winsorgranser'][pop]:10.1f}  "
                      f"{p['n_winsoriserade'][pop]} fonster over")

    jobb = [(a, f) for a in (ARMAR if args.arm is None else [args.arm])
            for f in (FRON if args.seed is None else [args.seed])]
    print(f"\n{len(jobb)} traningskorningar: "
          f"{', '.join(f'{a}/{f}' for a, f in jobb)}")
    if args.dry_run:
        print("--dry-run: ingen traning.")
        return 0

    rapporter = []
    for arm, fro in jobb:
        print(f"\n{'=' * 64}\n{arm}  fro {fro}\n{'=' * 64}", flush=True)
        r = trana(mal[arm], train, val, arm, fro)
        r["malparametrar"] = parametrar[arm]
        rapporter.append(r)
        print(f"  bast val {r['best_val_loss']:.5f} pa {r['sekunder'] / 60:.1f} min")
        (UT / arm / f"seed{fro}" / "historik.json").write_text(
            json.dumps(r, indent=2, default=str) + "\n")

    sammanstallning = {
        "test": "Malvarianter: var O1:s fall winsoriseringen?", "prereg_commit": PREREG,
        "git_commit": git_commit(), "genome_build": C.GENOME_BUILD,
        "contains_alphagenome_output": False,
        "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
        "undanhallna": UNDANHALLNA, "forbjudna": FORBJUDNA,
        "hyperparametrar": {"epoker": EPOKER, "batch": BATCH, "lr": LR, "wd": WD},
        "korningar": rapporter}
    UT.mkdir(parents=True, exist_ok=True)
    (UT / "sammanstallning.json").write_text(
        json.dumps(sammanstallning, indent=2, default=str) + "\n")
    print(f"\nSparat: {UT / 'sammanstallning.json'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
