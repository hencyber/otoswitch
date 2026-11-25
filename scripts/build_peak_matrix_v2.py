#!/usr/bin/env python3
"""Bygg traningsmatris MED CNS-kanal. Sex populationer i stallet for fyra.

Forregistrering: docs/hjarnkanal_prereg.md, commit 2b4901f.

Skillnaden mot `build_peak_matrix.py` ar inte en extra kolumn utan en bredare
KONSENSUSMANGD: hjarntopparnas summits ingar, sa att modellen far se fonster som ar
oppna i hjarna och stangda i koklea. Att bara lagga en hjarnkolumn pa de kokleara
fonstren vore att lara modellen hjarnsignal betingat pa att regionen redan ar en
kokleatopp.

`config.MEASURED` och den gamla matrisen ror vi inte - alla tidigare rapporterade tal
ska forbli reproducerbara.

    python scripts/build_peak_matrix_v2.py
"""

from __future__ import annotations

import datetime as dt
import gzip
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from otoswitch import config as C  # noqa: E402

PREREG = "2b4901f"
PEAK_WIDTH = 1000
MIN_SIGNAL = 2.0
VAL_CHROMS = {"chr9", "chr13"}
TEST_CHROMS = {"chr6", "chr18"}
OUT = ROOT / "data" / "processed" / "peak_matrix_v2.parquet"

BRAIN_DIR = ROOT / "data" / "raw" / "ENCODE_brain_mm10"
BRAIN = {
    "BRAIN_P0_ATAC": ["ENCFF198WWJ.bed.gz", "ENCFF552XOK.bed.gz"],
    "BRAIN_P0_H3K27ac": ["ENCFF676TSV.bed.gz", "ENCFF792TCD.bed.gz"],
}
# Sex populationer: fyra kokleara (oforandrade) plus tva CNS
POPS_V2 = {**C.MEASURED, **BRAIN}


def read_peaks(pop: str, filename: str) -> pd.DataFrame:
    """Las toppar. GSE150010 ar narrowPeak (10 kol), ENCODE ar bed (7 kol).

    ENCODE:s filer saknar narrowPeaks summit-kolumn, sa mittpunkten anvands.
    """
    if pop.startswith("BRAIN"):
        with gzip.open(BRAIN_DIR / filename, "rt") as fh:
            df = pd.read_csv(fh, sep="\t", header=None, usecols=[0, 1, 2, 6],
                             names=["chrom", "start", "end", "signalValue"])
        df["peak"] = -1
    else:
        from otoswitch.measured import _load
        df = _load(filename)
    df = df[df.chrom.str.match(r"^chr([0-9]+|X)$")].copy()
    return df[df.signalValue >= MIN_SIGNAL]


def summits(pop: str, filename: str) -> pd.DataFrame:
    df = read_peaks(pop, filename)
    offset = df.peak.where(df.peak >= 0, (df.end - df.start) // 2)
    df = df.assign(summit=df.start + offset)
    return df[["chrom", "summit", "signalValue"]]


def build_consensus() -> pd.DataFrame:
    frames = [summits(pop, f) for pop, files in POPS_V2.items() for f in files]
    allp = pd.concat(frames, ignore_index=True).sort_values(["chrom", "summit"])
    rows = []
    half = PEAK_WIDTH // 2
    for chrom, grp in allp.groupby("chrom", sort=True):
        last_end = -1
        for s in grp.summit.values:
            a, b = int(s) - half, int(s) + half
            if a > last_end:
                rows.append((chrom, a, b))
                last_end = b
    return pd.DataFrame(rows, columns=["chrom", "start", "end"])


def signal_matrix(consensus: pd.DataFrame) -> pd.DataFrame:
    """Max signalValue per fonster och population, replikatmedelvarde.

    Varje replikat normaliseras till medelvarde 1 over sina egna fonster fore
    medelvardesbildning - samma regel som i v1.
    """
    out = consensus.copy()
    for pop, files in POPS_V2.items():
        reps = []
        for fn in files:
            df = read_peaks(pop, fn)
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
        print(f"  {pop:18} medel {out[pop].mean():.4f}  "
              f"andel > 0: {float((out[pop] > 0).mean()) * 100:5.1f} %")
    return out


def main() -> int:
    print(f"Forregistrering {PREREG}")
    print(f"populationer: {list(POPS_V2)}\n")
    print("bygger konsensus (hjarntoppar inkluderade) ...")
    cons = build_consensus()
    print(f"  {len(cons)} fonster a {PEAK_WIDTH} bp "
          f"(v1 hade 505 637 utan hjarna)\n")

    print("mater signal ...")
    mat = signal_matrix(cons)

    mat["split"] = np.where(mat.chrom.isin(TEST_CHROMS), "test",
                            np.where(mat.chrom.isin(VAL_CHROMS), "val", "train"))
    counts = mat.split.value_counts().to_dict()
    print(f"\nuppdelning: {counts}")
    assert not (set(mat[mat.split == "train"].chrom) & TEST_CHROMS), \
        "LACKAGE: testkromosom i traningsmangden"
    print("  lackagekontroll: chr6/chr18 finns inte i train")

    mat.to_parquet(OUT, index=False)
    meta = {"prereg_commit": PREREG,
            "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
            "genome_build": C.GENOME_BUILD, "populations": list(POPS_V2),
            "peak_width": PEAK_WIDTH, "min_signal": MIN_SIGNAL,
            "n_windows": len(mat), "split_counts": counts,
            "val_chroms": sorted(VAL_CHROMS), "test_chroms": sorted(TEST_CHROMS),
            "contains_alphagenome_output": False,
            "sha256": hashlib.sha256(OUT.read_bytes()).hexdigest(),
            "note": "v1-matrisen och config.MEASURED ar oforandrade."}
    (OUT.with_suffix(".meta.json")).write_text(json.dumps(meta, indent=2) + "\n")
    print(f"\nSparat: {OUT}\n       {OUT.with_suffix('.meta.json')}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
