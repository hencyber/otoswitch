#!/usr/bin/env python3
"""Bygg konsensustoppar och signalmatris ur GSE150010 — träningsdata för Plan B.

Inga AG2-data rör detta steg i något led (licenskrav, se NOTICE.md, och ett
vetenskapligt krav: att träna på modellen man ska jämföra mot är cirkulärt).

Uppdelningen är kromosomhållen enligt docs/planb_plan.md, commit 008ab04. Testmängden
(chr6, chr18) bär Atoh1 och Pou4f3 och får aldrig ses under träning.

    python scripts/build_peak_matrix.py
"""

from __future__ import annotations

import datetime as dt
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from otoswitch import config as C  # noqa: E402
from otoswitch.measured import _load  # noqa: E402

PEAK_WIDTH = 1000          # bp, centrerat på toppens summit
MIN_SIGNAL = 2.0           # minsta signalValue for att en topp ska bidra till konsensus
VAL_CHROMS = {"chr9", "chr13"}
TEST_CHROMS = {"chr6", "chr18"}


def summits(filename: str) -> pd.DataFrame:
    """Toppars summit-position. narrowPeak kolumn 10 ar offset fran start, -1 = saknas."""
    df = _load(filename)
    df = df[df.chrom.str.match(r"^chr([0-9]+|X)$")].copy()
    df = df[df.signalValue >= MIN_SIGNAL]
    offset = df.peak.where(df.peak >= 0, (df.end - df.start) // 2)
    df["summit"] = df.start + offset
    return df[["chrom", "summit", "signalValue"]]


def build_consensus() -> pd.DataFrame:
    """Slå ihop summits fran alla prover till icke-overlappande fonster."""
    frames = [summits(f) for files in C.MEASURED.values() for f in files]
    allp = pd.concat(frames, ignore_index=True).sort_values(["chrom", "summit"])

    rows = []
    half = PEAK_WIDTH // 2
    for chrom, grp in allp.groupby("chrom", sort=True):
        last_end = -1
        for s in grp.summit.values:
            start, end = int(s) - half, int(s) + half
            if start > last_end:          # ingen overlapp med foregaende fonster
                rows.append((chrom, start, end))
                last_end = end
    return pd.DataFrame(rows, columns=["chrom", "start", "end"])


def signal_matrix(consensus: pd.DataFrame) -> pd.DataFrame:
    """Max signalValue per konsensusfonster och population, replikatmedelvarde.

    Varje replikat normaliseras till medelvarde 1 over sina egna fonster innan
    medelvardesbildning - biblioteksstorleken skiljer 2.6x mellan prover (qc_peaks.csv).
    """
    out = consensus.copy()
    for pop, files in C.MEASURED.items():
        reps = []
        for fn in files:
            df = _load(fn)
            vals = np.zeros(len(consensus), dtype=float)
            for chrom, grp in consensus.groupby("chrom", sort=False):
                sub = df[df.chrom == chrom]
                if sub.empty:
                    continue
                idx = grp.index.to_numpy()
                starts, ends = grp.start.to_numpy(), grp.end.to_numpy()
                order = np.argsort(sub.start.values)
                ps, pe = sub.start.values[order], sub.end.values[order]
                sig = sub.signalValue.values[order]
                left = np.searchsorted(pe, starts, side="right")
                right = np.searchsorted(ps, ends, side="left")
                for k, (lo, hi) in enumerate(zip(left, right, strict=True)):
                    if hi > lo:
                        vals[idx[k]] = sig[lo:hi].max()
            m = vals.mean()
            reps.append(vals / m if m > 0 else vals)
        out[pop] = np.mean(reps, axis=0)
    return out


def main() -> int:
    print("Bygger konsensustoppar ...")
    consensus = build_consensus()
    print(f"  {len(consensus)} fonster a {PEAK_WIDTH} bp")

    print("Berakar signalmatris ...")
    mat = signal_matrix(consensus)

    mat["split"] = np.where(mat.chrom.isin(TEST_CHROMS), "test",
                    np.where(mat.chrom.isin(VAL_CHROMS), "val", "train"))

    print(f"\n{'del':8} {'n':>8}  andel")
    for split, grp in mat.groupby("split"):
        print(f"  {split:8} {len(grp):8}  {100*len(grp)/len(mat):5.1f} %")

    print("\nmedelsignal per population:")
    for pop in C.MEASURED:
        print(f"  {pop:8} {mat[pop].mean():.3f}  (andel > 0: {100*(mat[pop]>0).mean():.1f} %)")

    out = ROOT / "data" / "processed" / "peak_matrix.parquet"
    out.parent.mkdir(parents=True, exist_ok=True)
    mat.to_parquet(out, index=False)

    meta = {
        "generated_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
        "source": C.SERIES,
        "genome_build": C.GENOME_BUILD,
        "peak_width": PEAK_WIDTH,
        "min_signal": MIN_SIGNAL,
        "n_windows": int(len(mat)),
        "splits": {k: int(v) for k, v in mat.split.value_counts().items()},
        "val_chroms": sorted(VAL_CHROMS),
        "test_chroms": sorted(TEST_CHROMS),
        "contains_alphagenome_output": False,
        "prereg_commit": "008ab04",
    }
    (out.parent / "peak_matrix_meta.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(f"\nSparat: {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
