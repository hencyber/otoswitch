#!/usr/bin/env python3
"""Känslighetsanalys: tål slutsatsen hur AG2:s prediktioner sammanfattas?

Vårt huvudresultat är "Plan B slår AlphaGenome 2". AG2 förutsäger i 1 bp-upplösning och vi
medelvärdesbildade över 1000 bp-fönster för att matcha vår modells format. `mean` var ett
val — och ett val som kan missgynna AG2.

Detta skript upprepar jämförelsen med fyra olika sätt att sammanfatta AG2:s spår. Vänder
slutsatsen vid något av dem står den inte.

Punkt 5 i docs/sjalvgranskning.md. Kör på CPU som standard för att inte konkurrera med
pågående träning om GPU-minnet.

    python scripts/sensitivity_aggregation.py
"""

from __future__ import annotations

import datetime as dt
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from dotenv import load_dotenv

ROOT = Path(__file__).resolve().parents[1]
load_dotenv(ROOT / ".env")
sys.path.insert(0, str(ROOT / "src"))
from otoswitch import config as C  # noqa: E402
from otoswitch.metrics import bootstrap_ci, log_ratio, spearman  # noqa: E402
from otoswitch.predict import Predictor  # noqa: E402

sys.path.insert(0, str(ROOT / "scripts"))
from compare_headtohead import extra_windows  # noqa: E402
from eval_planb import predict  # noqa: E402
from train_planb import MATRIX, POPS, SmallCNN  # noqa: E402

CENTRE_BP = 200  # bredd pa toppcentrum for den centrerade varianten


def aggregate(bins: np.ndarray, win_start: int, windows: pd.DataFrame,
              how: str) -> np.ndarray:
    out = np.zeros(len(windows), dtype=float)
    for k, r in enumerate(windows.itertuples()):
        lo = max(0, (r.start - win_start) // C.BIN_SIZE)
        hi = min(len(bins), int(np.ceil((r.end - win_start) / C.BIN_SIZE)))
        if hi <= lo:
            continue
        seg = bins[lo:hi]
        if how == "mean":
            out[k] = seg.mean()
        elif how == "max":
            out[k] = seg.max()
        elif how == "sum":
            out[k] = seg.sum()
        elif how == "centre":
            mid = (lo + hi) // 2
            half = max(1, (CENTRE_BP // C.BIN_SIZE) // 2)
            out[k] = bins[max(lo, mid - half):min(hi, mid + half + 1)].mean()
    return out


def main() -> int:
    device = "cpu"          # traningen anvander GPU:n
    ckpt = torch.load(ROOT / "results" / "planb" / "model_best.pt",
                      map_location=device, weights_only=False)
    model = SmallCNN().to(device)
    model.load_state_dict(ckpt["state_dict"])

    predictor = Predictor()
    mat = pd.read_parquet(MATRIX)
    regions = json.loads((ROOT / "data" / "regions.json").read_text())["genes"]["mm10"]

    base = []
    for gene in ("Atoh1", "Pou4f3"):
        g = regions[gene]
        mid = (g["start"] + g["end"]) // 2
        base.append((gene, g["chrom"], mid - C.WINDOW // 2, mid + C.WINDOW // 2))
    sizes = {}
    for line in (ROOT / "data" / "raw" / "genome" / "mm10.chrom.sizes").read_text().splitlines():
        k, v = line.split("\t")
        sizes[k] = int(v)
    all_windows = base + extra_windows(base, sizes)

    frames, ag2 = [], {h: [] for h in ("mean", "max", "sum", "centre")}
    for _, chrom, st, en in all_windows:
        sub = mat[(mat.chrom == chrom) & (mat.start >= st) & (mat.end <= en)
                  & (mat.split == "test")].copy()
        sub = sub[(sub.P1SC > 0) | (sub.P1HC > 0)]
        if len(sub) < 10:
            continue
        sc = predictor.atac(C.CONDITIONS["SC"], chrom, st, en)
        hc = predictor.atac(C.CONDITIONS["HC"], chrom, st, en)
        for how in ag2:
            ag2[how].append(np.column_stack([aggregate(sc, st, sub, how),
                                             aggregate(hc, st, sub, how)]))
        frames.append(sub)

    df = pd.concat(frames, ignore_index=True)
    print(f"{len(df)} gemensamma fonster, {len(frames)} fonsterblock\n")

    planb = predict(model, df, device)
    d_planb = log_ratio(planb[:, POPS.index("P1SC")], planb[:, POPS.index("P1HC")])
    meas = log_ratio(df.P1SC.to_numpy(), df.P1HC.to_numpy())

    rng = np.random.default_rng(C.RANDOM_SEED)
    lo_p, hi_p = bootstrap_ci(d_planb, meas, rng)
    rho_planb = spearman(d_planb, meas)
    print(f"Plan B (oforandrad): rho = {rho_planb:+.4f}  [{lo_p:+.3f}, {hi_p:+.3f}]\n")

    hdr = f"{'AG2-aggregering':16} {'rho_AG2':>9} {'skillnad':>10}"
    print(f"{hdr} {'CI for skillnad':>22}  slutsats")
    res = {}
    for how in ("mean", "max", "sum", "centre"):
        arr = np.vstack(ag2[how])
        d_ag2 = log_ratio(arr[:, 0], arr[:, 1])
        rho_ag2 = spearman(d_ag2, meas)
        diffs = []
        for _ in range(C.N_BOOTSTRAP):
            i = rng.integers(0, len(df), len(df))
            diffs.append(spearman(d_planb[i], meas[i]) - spearman(d_ag2[i], meas[i]))
        lo, hi = float(np.percentile(diffs, 2.5)), float(np.percentile(diffs, 97.5))
        holds = lo > 0
        res[how] = {"rho_ag2": round(rho_ag2, 4), "delta": round(rho_planb - rho_ag2, 4),
                    "delta_ci95": [round(lo, 4), round(hi, 4)], "conclusion_holds": holds}
        print(f"  {how:14} {rho_ag2:+9.4f} {rho_planb - rho_ag2:+10.4f}  "
              f"[{lo:+.4f}, {hi:+.4f}]  {'HALLER' if holds else 'VANDER'}")

    robust = all(v["conclusion_holds"] for v in res.values())
    print(f"\n  Slutsatsen ar {'ROBUST' if robust else 'INTE ROBUST'} "
          f"mot val av aggregering.")

    out = {"test": "Kanslighetsanalys - AG2-aggregering",
           "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
           "genome_build": C.GENOME_BUILD,
           "n_windows": int(len(df)),
           "rho_planb": round(rho_planb, 4),
           "planb_ci95": [round(lo_p, 4), round(hi_p, 4)],
           "aggregations": res, "robust": robust}
    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    path = C.RESULTS / f"sensitivity_aggregation_{stamp}.json"
    path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nSparat: {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
