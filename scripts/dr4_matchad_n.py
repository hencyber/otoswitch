#!/usr/bin/env python3
"""DR4 margins recomputed at matched cohort size.

`scripts/dr4_grammatik.py` compared a 25,023-region foreground against a 3,980-region
control. A subsampling test then showed that cohort size dominates this statistic: the
same foreground gives rho +0.5752 at n=25,023, mean +0.4113 at n=4,995 and mean -0.0151
at n=591 against MM_KLASS2. The margin was therefore measured across a 6.3-fold size
difference on the axis that drives the number.

This recomputes every margin with the foreground subsampled to the control's size,
repeated with independent draws. METHODOLOGY rule 16.3.

    .venv/bin/python -u scripts/dr4_matchad_n.py --repeats 3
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

from otoswitch import jamfor, jsonio  # noqa: E402

SEED = 42
MM10 = frozenset([f"chr{i}" for i in range(1, 20)] + ["chrX", "chrY"])


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--repeats", type=int, default=3)
    args = ap.parse_args()

    pwms = load_pwm_library(ROOT / "data" / "motifs", ROOT / "data" / "motifs_mogen")
    keys = sorted(set(pwms) - SUPERSEDED_PWMS)
    regen = json.loads(REGEN.read_text())
    fa = Fasta(str(ROOT / "data" / "raw" / "genome" / "mm10.fa"), sequence_always_upper=True)
    cs = {r.split("\t")[0]: int(r.split("\t")[1]) for r in
          (ROOT / "data" / "raw" / "genome" / "mm10.chrom.sizes").read_text().splitlines()
          if r.strip()}

    df = pd.read_parquet(ROOT / "data" / "processed" / "gse135406_mouse.parquet")
    dr1, icke, alla = bygg_kohorter(df)
    n_match = len(icke)
    print(f"DR1 {len(dr1)} nedsamplas till kontrollens storlek {n_match}, "
          f"{args.repeats} oberoende drag")

    def enrich(frame: pd.DataFrame, bredd: int, frac: float, seed: int) -> np.ndarray:
        seqs, fg = hamta_seqs(frame, fa, bredd)
        bg = sample_gc_matched_background(fg, alla, fa, cs, MM10, width=bredd, seed=seed)
        fp = scan_pwm_presence(seqs, pwms, frac, device="cpu")
        bp = scan_pwm_presence(list(bg.seq), pwms, frac, device="cpu")
        t = fisher_enrichment_table(fp, bp)
        return np.array([t[k]["log2_or_smooth"] for k in keys])

    ut: dict[str, dict] = {}
    for bredd in (500, 300):
        for frac in (0.80, 0.70):
            f = int(frac * 100)
            ctrl_vec = enrich(icke, bredd, frac, SEED)
            fg_vecs = [enrich(dr1.sample(n_match, random_state=SEED + i), bredd, frac,
                              SEED + i) for i in range(args.repeats)]
            for koklea in ("MM_KLASS2", "MM_MPERSIST"):
                y = np.array([regen[f"pwm_enrichment_0{f}"][f"{koklea}_vs_GC"][k]
                              ["log2_or_smooth"] for k in keys])
                # Both arms now carry identical width, threshold and n.
                jamfor.kontrollera_lika(
                    {"name": f"DR1_{bredd}_sub", "width": bredd, "threshold": frac,
                     "n": n_match},
                    {"name": f"NONIND_{bredd}", "width": bredd, "threshold": frac,
                     "n": n_match},
                    krav=("width", "threshold", "n"),
                )
                r_ctrl = float(spearmanr(ctrl_vec, y).statistic)
                r_fg = [float(spearmanr(v, y).statistic) for v in fg_vecs]
                marg = float(np.mean(r_fg) - r_ctrl)
                nyckel = f"{bredd}bp_{f}_{koklea}"
                se = float(np.std(r_fg, ddof=1) / np.sqrt(len(r_fg))) if len(r_fg) > 1 \
                    else float("nan")
                ut[nyckel] = {"rho_dr1_subsampled": r_fg,
                              "rho_dr1_mean": float(np.mean(r_fg)),
                              "rho_dr1_se": se,
                              "rho_dr1_ci95": [float(np.mean(r_fg) - 1.96 * se),
                                               float(np.mean(r_fg) + 1.96 * se)],
                              "rho_nonind": r_ctrl, "margin_matched_n": marg,
                              "n_per_arm": n_match}
                print(f"  {nyckel:24} DR1={np.mean(r_fg):+.4f} "
                      f"({', '.join(f'{x:+.3f}' for x in r_fg)})  "
                      f"icke-ind={r_ctrl:+.4f}  marginal={marg:+.4f}", flush=True)

    neg = sum(1 for v in ut.values() if v["margin_matched_n"] < 0)
    print(f"\nnegativa marginaler vid matchad n: {neg} av {len(ut)}")

    stamp = dt.datetime.now(dt.UTC).strftime("%Y%m%d-%H%M%S")
    out = ROOT / "results" / f"dr4_matchad_n_{stamp}.json"
    out.write_text(jsonio.dumps({
        "analysis": "dr4_matchad_n",
        "prereg": "docs/skaderespons_glia_prereg.md",
        "genome_builds": {"mouse": "mm10/GRCm38"},
        "contains_alphagenome_output": False,
        "git_commit": subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                                     capture_output=True, text=True).stdout.strip(),
        "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
        "seed": SEED, "repeats": args.repeats, "n_per_arm": n_match,
        "margins": ut,
        "n_negative_margins": neg,
    }))
    print(f"resultat: {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
