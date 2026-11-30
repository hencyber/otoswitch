#!/usr/bin/env python3
"""Fungerar exklusivitetsklassificeraren pa 300 bp karnor? Diagnos, inget kriterium.

Torrkorningen av designref.py gav rho(300 bp-karna, fullangd) = 0,36 for
exklusivitetspoangen. For oraklet kravde inbaddningstestet rho >= 0,70 (kriterium I2).
Om samma krav gallde har vore D3 i designspecifikationen oanvandbar.

Men rho mot fullangd ar en PROXY. Den direkta fragan ar: diskriminerar klassificeraren
exklusiv fran promiskuos nar den bara ser 300 bp? Det gar att mata, pa exakt den
undanhallna testmangd klassificeraren utvarderades pa (AUROC 0,8614 vid 1 000 bp).

Att doma ut ett verktyg pa en proxy nar den direkta matningen finns vore samma fel som
regel 12 handlar om, bara med omvant tecken.

    python scripts/a3_vid_300bp.py [--dry-run]
"""

from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from pyfaidx import Fasta
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from exklusivitet import label_strong  # noqa: E402
from inbaddning import embed, neutral_flank  # noqa: E402
from train_planb import SmallCNN, one_hot  # noqa: E402

from otoswitch import config as C  # noqa: E402
from otoswitch.metrics import spearman  # noqa: E402

GENOME = ROOT / "data" / "raw" / "genome" / "mm10.fa"
MATRIX = ROOT / "data" / "processed" / "peak_matrix_v2.parquet"
EXCL_MODEL = ROOT / "results" / "exklusivitet" / "model_best.pt"
FULL, CORE = 1000, 300
N_BOOT = 1_000
STRATEGY = "fast_neutral"


def gc(seq: str) -> float:
    s = seq.upper()
    n = sum(s.count(b) for b in "ACGT")
    return float(sum(s.count(b) for b in "GC") / n) if n else float("nan")


def auroc_ci(y: np.ndarray, s: np.ndarray, rng: np.random.Generator,
             n_boot: int) -> tuple[float, float, float]:
    a = float(roc_auc_score(y, s))
    vals = []
    while len(vals) < n_boot:
        idx = rng.integers(0, len(y), len(y))
        if len(np.unique(y[idx])) < 2:
            continue
        vals.append(roc_auc_score(y[idx], s[idx]))
    return a, float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()
    n_boot = 50 if args.dry_run else N_BOOT
    rng = np.random.default_rng(C.RANDOM_SEED)
    device = "cuda" if torch.cuda.is_available() else "cpu"

    ck = torch.load(EXCL_MODEL, map_location=device, weights_only=False)
    model = SmallCNN(n_out=1).to(device)
    model.load_state_dict(ck["state_dict"])
    model.eval()

    def score(seqs: list[str]) -> np.ndarray:
        out = np.zeros(len(seqs), dtype=np.float32)
        with torch.no_grad():
            for i in range(0, len(seqs), 256):
                x = np.stack([one_hot(s) for s in seqs[i:i + 256]])
                out[i:i + x.shape[0]] = torch.sigmoid(
                    model(torch.from_numpy(x).to(device))).cpu().numpy().ravel()
        return out

    data, thr = label_strong(pd.read_parquet(MATRIX))
    te = data[data.split == "test"].reset_index(drop=True)
    if args.dry_run:
        te = te.iloc[:200].reset_index(drop=True)
    print(f"undanhallen testmangd: n={len(te)}  exklusiva {int(te.label.sum())} "
          f"({te.label.mean() * 100:.1f} %)   P1SC-troskel {thr:.3f}")

    fa = Fasta(str(GENOME), sequence_always_upper=True)
    flank = neutral_flank(fa, rng)
    print(f"fast neutral flank: {len(flank)} bp, GC {gc(flank):.3f}\n")

    fulls, cores, keep = [], [], []
    off = (FULL - CORE) // 2
    for r in te.itertuples():
        seq = str(fa[r.chrom][r.start:r.end])
        if len(seq) < FULL or seq.count("N") > FULL // 10:
            continue
        fulls.append(seq[:FULL])
        cores.append(embed(seq[off:off + CORE], STRATEGY, flank, rng))
        keep.append(r.Index)
    y = te.label.to_numpy(dtype=int)[keep]
    print(f"{len(fulls)} fonster efter N-filter")

    s_full, s_core = score(fulls), score(cores)
    gc_core = np.array([gc(f[off:off + CORE]) for f in fulls])

    rows = {}
    for name, s in (("fullangd_1000bp", s_full), ("karna_300bp", s_core),
                    ("kontroll_gc_karna", gc_core)):
        a, lo, hi = auroc_ci(y, s, rng, n_boot)
        rows[name] = {"auroc": a, "ci95": [lo, hi]}
        print(f"  {name:20} AUROC {a:.4f}  [{lo:.4f}, {hi:.4f}]")
    perm = y.copy()
    rng.shuffle(perm)
    rows["kontroll_permuterad"] = {"auroc": float(roc_auc_score(perm, s_core)),
                                   "ci95": None}
    print(f"  {'kontroll_permuterad':20} AUROC "
          f"{rows['kontroll_permuterad']['auroc']:.4f}")

    rho = spearman(s_core, s_full)
    print(f"\nrho(karna, fullangd) = {rho:.4f}   "
          f"(designref-torrkorningen gav 0,3608 pa 40 klass 2-toppar)")

    core_a = rows["karna_300bp"]
    full_a = rows["fullangd_1000bp"]
    gc_a = rows["kontroll_gc_karna"]
    usable = bool(core_a["ci95"][0] > max(0.60, gc_a["ci95"][1]))
    print(f"\nDiskriminerar karnan? undre CI {core_a['ci95'][0]:.4f} mot "
          f"max(0,60; GC:s ovre {gc_a['ci95'][1]:.4f}) -> "
          f"{'JA' if usable else 'NEJ'}")
    print(f"Forlust mot fullangd: {full_a['auroc'] - core_a['auroc']:+.4f}")

    out = {"test": "Exklusivitetsklassificeraren vid 300 bp (diagnos)",
           "ar_kriterium": False,
           "git_commit": subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                                        capture_output=True, text=True).stdout.strip(),
           "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
           "genome_build": C.GENOME_BUILD, "contains_alphagenome_output": False,
           "dry_run": bool(args.dry_run),
           "model_sha256": hashlib.sha256(EXCL_MODEL.read_bytes()).hexdigest(),
           "n_test": len(fulls), "n_exclusive": int(y.sum()),
           "strength_threshold": thr, "embedding": STRATEGY,
           "core_length": CORE, "n_bootstrap": n_boot,
           "arms": rows, "rho_core_vs_full": rho,
           "core_discriminates": usable, "random_seed": C.RANDOM_SEED}
    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    p = C.RESULTS / f"a3_vid_300bp_{stamp}.json"
    p.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nSparat: {p.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
