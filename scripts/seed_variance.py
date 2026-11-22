#!/usr/bin/env python3
"""Hur mycket varierar Plan B:s resultat mellan träningskörningar?

Punkt 3 i docs/sjalvgranskning.md. Huvudresultatet (rho = 0,426 och skillnaden +0,198 mot
AG2) kom från EN modell med ETT slumpfrö. Är körningsvariationen stor står slutsatsen inte.

Varje frö utvärderas på exakt samma två sätt som originalmodellen:
  1. hela testmängden (chr6 + chr18)
  2. de 1 809 fönster där AG2-prediktioner finns, jämfört mot AG2

Inget här ändrar någon tröskel. Det mäter bara osäkerheten i det vi redan rapporterat.

    python scripts/seed_variance.py
"""

from __future__ import annotations

import datetime as dt
import json
import sys
from pathlib import Path

import pandas as pd
import torch
from dotenv import load_dotenv

ROOT = Path(__file__).resolve().parents[1]
load_dotenv(ROOT / ".env")
sys.path.insert(0, str(ROOT / "src"))
from otoswitch import config as C  # noqa: E402
from otoswitch.metrics import log_ratio, norm, spearman  # noqa: E402
from otoswitch.predict import Predictor  # noqa: E402

sys.path.insert(0, str(ROOT / "scripts"))
from compare_headtohead import ag2_window_means, extra_windows  # noqa: E402
from eval_planb import predict  # noqa: E402
from train_planb import MATRIX, POPS, SmallCNN  # noqa: E402

TEST_CHROMS = ["chr6", "chr18"]


def load_model(path: Path, device: str) -> SmallCNN:
    ckpt = torch.load(path, map_location=device, weights_only=False)
    model = SmallCNN().to(device)
    model.load_state_dict(ckpt["state_dict"])
    return model


def main() -> int:
    device = "cuda" if torch.cuda.is_available() else "cpu"
    root = ROOT / "results" / "planb"
    models = {"20261122": root / "model_best.pt"}
    for d in sorted(root.glob("seed*")):
        models[d.name.replace("seed", "")] = d / "model_best.pt"
    print(f"{len(models)} fron: {', '.join(models)}\n")

    mat = pd.read_parquet(MATRIX)
    test = mat[(mat.split == "test") & (mat.chrom.isin(TEST_CHROMS))].reset_index(drop=True)
    test = test[(test.P1SC > 0) | (test.P1HC > 0)].reset_index(drop=True)
    meas_full = log_ratio(test.P1SC.to_numpy(), test.P1HC.to_numpy())

    # Samma fonstermangd som jamforelsen, med AG2-prediktioner ur cachen.
    predictor = Predictor()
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

    frames = []
    for _, chrom, st, en in base + extra_windows(base, sizes):
        sub = mat[(mat.chrom == chrom) & (mat.start >= st) & (mat.end <= en)
                  & (mat.split == "test")].copy()
        sub = sub[(sub.P1SC > 0) | (sub.P1HC > 0)]
        if len(sub) < 10:
            continue
        sub["ag2_sc"] = ag2_window_means(predictor.atac(C.CONDITIONS["SC"], chrom, st, en),
                                         st, sub)
        sub["ag2_hc"] = ag2_window_means(predictor.atac(C.CONDITIONS["HC"], chrom, st, en),
                                         st, sub)
        frames.append(sub)
    cmp_df = pd.concat(frames, ignore_index=True)
    meas_cmp = log_ratio(cmp_df.P1SC.to_numpy(), cmp_df.P1HC.to_numpy())
    rho_ag2 = spearman(log_ratio(cmp_df.ag2_sc.to_numpy(), cmp_df.ag2_hc.to_numpy()), meas_cmp)

    rows = []
    for seed, path in models.items():
        model = load_model(path, device)
        pf = predict(model, test, device)
        pc = predict(model, cmp_df, device)
        i_sc, i_hc = POPS.index("P1SC"), POPS.index("P1HC")
        rows.append({
            "seed": seed,
            "rho_full": spearman(log_ratio(pf[:, i_sc], pf[:, i_hc]), meas_full),
            "rho_naiv": spearman(norm(pf[:, i_sc] + pf[:, i_hc]), meas_full),
            "rho_cmp": spearman(log_ratio(pc[:, i_sc], pc[:, i_hc]), meas_cmp),
        })
        r = rows[-1]
        print(f"  fro {seed}: hela testet {r['rho_full']:+.4f} (naiv {r['rho_naiv']:+.4f})  "
              f"jamforelseregioner {r['rho_cmp']:+.4f}")

    df = pd.DataFrame(rows)
    df["delta_mot_ag2"] = df.rho_cmp - rho_ag2

    print(f"\n{'=' * 68}\nKORNINGSVARIANS over {len(df)} fron\n{'=' * 68}")
    summary = {}
    for col, label, crit in (("rho_full", "rho, hela testmangden", 0.35),
                             ("rho_cmp", "rho, jamforelseregioner", None),
                             ("delta_mot_ag2", "skillnad mot AG2", 0.0)):
        m, sd = df[col].mean(), df[col].std(ddof=1)
        summary[col] = {"mean": round(m, 4), "sd": round(sd, 4),
                        "min": round(df[col].min(), 4), "max": round(df[col].max(), 4)}
        extra = ""
        if crit is not None:
            extra = f"  (alla fron over {crit}: {'JA' if df[col].min() > crit else 'NEJ'})"
        print(f"  {label:26} {m:+.4f} +/- {sd:.4f}   "
              f"[{df[col].min():+.4f}, {df[col].max():+.4f}]{extra}")

    print(f"\n  AG2 pa samma regioner: {rho_ag2:+.4f} (oforandrad, ingen traning)")
    robust = bool(df.rho_full.min() > 0.35 and df.delta_mot_ag2.min() > 0)
    print(f"\n  Slutsatsen ar {'ROBUST' if robust else 'INTE ROBUST'} mot slumpfro.")

    out = {"test": "Korningsvarians over slumpfron",
           "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
           "genome_build": C.GENOME_BUILD,
           "n_seeds": len(df), "n_test_windows": int(len(test)),
           "n_comparison_windows": int(len(cmp_df)),
           "rho_ag2_same_regions": round(rho_ag2, 4),
           "per_seed": df.round(4).to_dict("records"),
           "summary": summary, "robust": robust}
    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    path = C.RESULTS / f"seed_variance_{stamp}.json"
    path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nSparat: {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
