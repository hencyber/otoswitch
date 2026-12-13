#!/usr/bin/env python3
"""How much of the DR4 rank correlation is cohort size rather than biology?

Run because the DR4 foreground (25,023 regions) was compared against cohorts of 4,995
(zebrafish, regen_grammar) and 591 (MM_MPERSIST), and a rank correlation over per-motif
odds ratios gets more precise, hence higher, with more regions. Subsamples the same
foreground to those sizes and recomputes.

    .venv/bin/python -u scripts/kohortstorlekstest.py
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
from pyfaidx import Fasta
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

from dr4_grammatik import REGEN, bygg_kohorter, hamta_seqs  # noqa: E402
from regen_grammar import (  # noqa: E402
    SUPERSEDED_PWMS,
    fisher_enrichment_table,
    load_pwm_library,
    sample_gc_matched_background,
    scan_pwm_presence,
)

from otoswitch import jsonio  # noqa: E402

SEED = 42
MM10 = frozenset([f"chr{i}" for i in range(1, 20)] + ["chrX", "chrY"])
STORLEKAR = ((25023, 1), (4995, 3), (591, 3))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bara-tak", action="store_true",
                    help="only the method ceiling: the two cochlear cohorts against each "
                         "other, read from stored vectors, no scanning")
    args = ap.parse_args()
    pwms = load_pwm_library(ROOT / "data" / "motifs", ROOT / "data" / "motifs_mogen")
    keys = sorted(set(pwms) - SUPERSEDED_PWMS)
    regen = json.loads(REGEN.read_text())
    y = np.array([regen["pwm_enrichment_070"]["MM_KLASS2_vs_GC"][k]["log2_or_smooth"]
                  for k in keys])
    # Method ceiling: if two genuine cochlear supporting-cell cohorts do not agree with
    # each other above the threshold, the threshold measures the method, not the biology
    # (METHODOLOGY rule 16.2). Read from stored vectors, so this needs no scanning.
    tak: dict[str, float] = {}
    for frac in ("070", "080"):
        e = regen[f"pwm_enrichment_{frac}"]
        a = np.array([e["MM_KLASS2_vs_GC"][k]["log2_or_smooth"] for k in keys])
        b = np.array([e["MM_MPERSIST_vs_GC"][k]["log2_or_smooth"] for k in keys])
        r = spearmanr(a, b)
        tak[f"MM_KLASS2_vs_MM_MPERSIST_{frac}"] = float(r.statistic)
        tak[f"MM_KLASS2_vs_MM_MPERSIST_{frac}_p"] = float(r.pvalue)
        print(f"  metodtak vid 0.{frac[1:]}: rho={r.statistic:+.4f}  p={r.pvalue:.4f}")
    if args.bara_tak:
        stamp = dt.datetime.now(dt.UTC).strftime("%Y%m%d-%H%M%S")
        out = ROOT / "results" / f"metodtak_{stamp}.json"
        out.write_text(jsonio.dumps({
            "analysis": "metodtak",
            "question": ("do two genuine cochlear supporting-cell cohorts agree with each "
                         "other above the rho >= 0.40 the DR4 criterion demands"),
            "source": REGEN.name,
            "n_motifs": len(keys),
            "contains_alphagenome_output": False,
            "git_commit": subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                                         capture_output=True, text=True).stdout.strip(),
            "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
            "ceiling": tak,
        }))
        print(f"resultat: {out}")
        return 0

    fa = Fasta(str(ROOT / "data" / "raw" / "genome" / "mm10.fa"), sequence_always_upper=True)
    cs = {r.split("\t")[0]: int(r.split("\t")[1]) for r in
          (ROOT / "data" / "raw" / "genome" / "mm10.chrom.sizes").read_text().splitlines()
          if r.strip()}
    df = pd.read_parquet(ROOT / "data" / "processed" / "gse135406_mouse.parquet")
    dr1, _, alla = bygg_kohorter(df)
    print(f"DR1 totalt: {len(dr1)}   jamfors mot MM_KLASS2 vid 300 bp, 0.70 x max")

    ut: dict[str, dict] = {}
    for n, reps in STORLEKAR:
        rhos = []
        for i in range(reps):
            sub = dr1.sample(n, random_state=SEED + i) if n < len(dr1) else dr1
            seqs, fg = hamta_seqs(sub, fa, 300)
            bg = sample_gc_matched_background(fg, alla, fa, cs, MM10, width=300, seed=SEED + i)
            fp = scan_pwm_presence(seqs, pwms, 0.70, device="cpu")
            bp = scan_pwm_presence(list(bg.seq), pwms, 0.70, device="cpu")
            t = fisher_enrichment_table(fp, bp)
            x = np.array([t[k]["log2_or_smooth"] for k in keys])
            rhos.append(float(spearmanr(x, y).statistic))
        ut[str(n)] = {"n": n, "repeats": reps, "rho": rhos, "rho_mean": float(np.mean(rhos))}
        print(f"  n={n:6}: " + ", ".join(f"{r:+.4f}" for r in rhos)
              + (f"   medel {np.mean(rhos):+.4f}" if reps > 1 else ""), flush=True)

    stamp = dt.datetime.now(dt.UTC).strftime("%Y%m%d-%H%M%S")
    out = ROOT / "results" / f"kohortstorlekstest_{stamp}.json"
    out.write_text(jsonio.dumps({
        "analysis": "kohortstorlekstest",
        "question": ("how much of the DR4 rank correlation is cohort size rather than "
                     "biology"),
        "comparison": "DR1 vs MM_KLASS2, 300 bp cores, 0.70 x max",
        "genome_builds": {"mouse": "mm10/GRCm38"},
        "contains_alphagenome_output": False,
        "git_commit": subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                                     capture_output=True, text=True).stdout.strip(),
        "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
        "seed": SEED,
        "sizes": ut,
        "method_ceiling": tak,
    }))
    print(f"resultat: {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
