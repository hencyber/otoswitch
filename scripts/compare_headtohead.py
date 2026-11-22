#!/usr/bin/env python3
"""Kriterium 3, som det faktiskt förregistrerades: Plan B mot AG2 PÅ SAMMA REGIONER.

eval_planb.py jämförde mot den hårdkodade siffran 0,2393 från Test 1. Men Test 1 mätte
på 128 bp-bins inom tolv fönster, medan Plan B mäter på 1000 bp-konsensusfönster över två
hela kromosomer. Olika regionmängd och olika upplösning — alltså inte "samma regioner".

Detta skript gör jämförelsen som planen krävde: identiska fönster, samma facit, samma mått.
Urvalet är de konsensusfönster på chr6 och chr18 som ligger inom de AG2-fönster vi redan
har cachade prediktioner för (Atoh1 och Pou4f3).

    python scripts/compare_headtohead.py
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
from eval_planb import predict  # noqa: E402
from train_planb import MATRIX, POPS, SmallCNN  # noqa: E402

TEST_CHROMS = ["chr6", "chr18"]

# Utokning av jamforelsen. Kriterium 3 ar OFORANDRAT - bara n vaxer. Fonstren valjs
# av ett fast fro innan nagot resultat setts, och enbart pa testkromosomerna. Fonster
# som overlappar Atoh1- eller Pou4f3-fonstret hoppas over.
N_EXTRA_WINDOWS = 20
EXTRA_SEED = C.RANDOM_SEED + 1


def extra_windows(existing: list[tuple], chrom_sizes: dict[str, int]) -> list[tuple]:
    rng = np.random.default_rng(EXTRA_SEED)
    half = C.WINDOW // 2
    out: list[tuple] = []
    tries = 0
    while len(out) < N_EXTRA_WINDOWS and tries < 500:
        tries += 1
        chrom = TEST_CHROMS[int(rng.integers(0, len(TEST_CHROMS)))]
        mid = int(rng.integers(half, chrom_sizes[chrom] - half))
        st, en = mid - half, mid + half
        clash = any(c == chrom and not (en <= s or st >= e)
                    for _, c, s, e in existing + [(None, c2, s2, e2)
                                                  for _, c2, s2, e2 in out])
        if not clash:
            out.append((f"extra{len(out)}", chrom, st, en))
    return out


def ag2_window_means(pred_bins: np.ndarray, win_start: int,
                     windows: pd.DataFrame) -> np.ndarray:
    """Medelvarde av AG2:s 128 bp-bins over varje konsensusfonster."""
    out = np.zeros(len(windows), dtype=float)
    for k, r in enumerate(windows.itertuples()):
        lo = (r.start - win_start) // C.BIN_SIZE
        hi = int(np.ceil((r.end - win_start) / C.BIN_SIZE))
        lo, hi = max(0, lo), min(len(pred_bins), hi)
        out[k] = pred_bins[lo:hi].mean() if hi > lo else 0.0
    return out


def main() -> int:
    device = "cuda" if torch.cuda.is_available() else "cpu"
    ckpt = torch.load(ROOT / "results" / "planb" / "model_best.pt",
                      map_location=device, weights_only=False)
    model = SmallCNN().to(device)
    model.load_state_dict(ckpt["state_dict"])

    predictor = Predictor()          # laser ur cachen, inga nya API-anrop
    mat = pd.read_parquet(MATRIX)

    # De AG2-fonster som ligger pa testkromosomerna.
    regions = json.loads((ROOT / "data" / "regions.json").read_text())["genes"]["mm10"]
    ag2_windows = []
    for gene in ("Atoh1", "Pou4f3"):
        g = regions[gene]
        mid = (g["start"] + g["end"]) // 2
        ag2_windows.append((gene, g["chrom"], mid - C.WINDOW // 2, mid + C.WINDOW // 2))

    sizes = {}
    for line in (ROOT / "data" / "raw" / "genome" / "mm10.chrom.sizes").read_text().splitlines():
        k, v = line.split("\t")
        sizes[k] = int(v)
    all_windows = ag2_windows + extra_windows(ag2_windows, sizes)
    print(f"{len(all_windows)} fonster ({len(ag2_windows)} genfonster + "
          f"{len(all_windows) - len(ag2_windows)} slumpade pa testkromosomerna)")

    frames = []
    for gene, chrom, st, en in all_windows:
        sub = mat[(mat.chrom == chrom) & (mat.start >= st) & (mat.end <= en)
                  & (mat.split == "test")].copy()
        sub = sub[(sub.P1SC > 0) | (sub.P1HC > 0)]
        if len(sub) < 10:
            continue
        sc = predictor.atac(C.CONDITIONS["SC"], chrom, st, en)
        hc = predictor.atac(C.CONDITIONS["HC"], chrom, st, en)
        sub["ag2_sc"] = ag2_window_means(sc, st, sub)
        sub["ag2_hc"] = ag2_window_means(hc, st, sub)
        sub["gene"] = gene
        frames.append(sub)
        print(f"  {gene:8} {chrom}:{st}-{en}  {len(sub)} konsensusfonster")

    df = pd.concat(frames, ignore_index=True)
    planb = predict(model, df, device)
    p = {pop: planb[:, i] for i, pop in enumerate(POPS)}

    meas = log_ratio(df.P1SC.to_numpy(), df.P1HC.to_numpy())
    d_planb = log_ratio(p["P1SC"], p["P1HC"])
    d_ag2 = log_ratio(df.ag2_sc.to_numpy(), df.ag2_hc.to_numpy())

    rng = np.random.default_rng(C.RANDOM_SEED)
    res = {}
    print(f"\n{'=' * 66}\nSAMMA REGIONER (n = {len(df)} fonster)\n{'=' * 66}")
    for name, x in (("Plan B", d_planb), ("AlphaGenome 2", d_ag2)):
        lo, hi = bootstrap_ci(x, meas, rng)
        res[name] = {"spearman_rho": round(spearman(x, meas), 4),
                     "ci95": [round(lo, 4), round(hi, 4)]}
        print(f"  {name:16} rho = {res[name]['spearman_rho']:+.4f}  [{lo:+.3f}, {hi:+.3f}]")

    # Parad bootstrap: samma omsamplade fonster for bada modellerna.
    diffs = []
    for _ in range(C.N_BOOTSTRAP):
        i = rng.integers(0, len(df), len(df))
        diffs.append(spearman(d_planb[i], meas[i]) - spearman(d_ag2[i], meas[i]))
    d_lo, d_hi = float(np.percentile(diffs, 2.5)), float(np.percentile(diffs, 97.5))
    delta = res["Plan B"]["spearman_rho"] - res["AlphaGenome 2"]["spearman_rho"]
    print(f"\n  skillnad (parad bootstrap) = {delta:+.4f}  CI [{d_lo:+.4f}, {d_hi:+.4f}]")

    passed = d_lo > 0
    print(f"\n  Kriterium 3 (samma regioner): {'PASS' if passed else 'FAIL'}")

    out = {"test": "Kriterium 3 - Plan B mot AG2 pa samma regioner",
           "prereg_commit": "008ab04",
           "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
           "genome_build": C.GENOME_BUILD,
           "n_windows": int(len(df)),
           "windows_per_gene": df.gene.value_counts().to_dict(),
           "results": res,
           "paired_delta": round(delta, 4), "paired_delta_ci95": [round(d_lo, 4), round(d_hi, 4)],
           "criterion_3_passed": bool(passed)}
    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    path = C.RESULTS / f"planb_headtohead_{stamp}.json"
    path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nSparat: {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
