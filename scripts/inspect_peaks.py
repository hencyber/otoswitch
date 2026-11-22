#!/usr/bin/env python3
"""Kvalitetskontroll av nedladdat ATAC-facit innan det används.

Detta är QC, inte analys: vi kontrollerar att filerna är vad de utger sig för att vara
(format, genombygge, replikatöverensstämmelse) och att den kända biologin syns i rådatan.
Går inte QC igenom är varje nedströms siffra meningslös.

Medvetet val: QC tittar på facit. Det är tillåtet och deklarerat. Regionmängderna A och B
i analysplanen är definierade oberoende av vad vi ser här, och inga trösklar ändras.

    python scripts/inspect_peaks.py
"""

from __future__ import annotations

import gzip
import json
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "GSE150010"

NARROWPEAK_COLS = ["chrom", "start", "end", "name", "score", "strand",
                   "signalValue", "pValue", "qValue", "peak"]


def load(path: Path) -> pd.DataFrame:
    with gzip.open(path, "rt") as fh:
        df = pd.read_csv(fh, sep="\t", header=None, names=NARROWPEAK_COLS)
    return df


def main() -> int:
    files = sorted(RAW.glob("*.narrowPeak.gz"))
    if not files:
        print("Ingen data. Kor scripts/download_data.py forst.")
        return 1

    regions = json.loads((ROOT / "data" / "regions.json").read_text())
    atoh1 = regions["genes"]["mm10"]["Atoh1"]
    win_start, win_end = atoh1["start"] - 500_000, atoh1["end"] + 500_000

    rows = []
    for path in files:
        df = load(path)
        pop = path.name.split("_")[1]
        rep = path.stem.split("_")[-1].replace(".narrowPeak", "")

        canonical = df.chrom.str.match(r"^chr([0-9]+|X|Y)$")
        near = df[(df.chrom == atoh1["chrom"]) & (df.end > win_start) & (df.start < win_end)]

        rows.append({
            "population": pop,
            "rep": rep,
            "n_peaks": len(df),
            "pct_canonical_chrom": round(100 * canonical.mean(), 1),
            "median_width": int((df.end - df.start).median()),
            "peaks_at_Atoh1_1Mb": len(near),
            "max_signal_at_Atoh1": round(near.signalValue.max(), 2) if len(near) else 0.0,
        })

    summary = pd.DataFrame(rows).sort_values(["population", "rep"])
    print(summary.to_string(index=False))

    print("\n--- Tolkning ---")
    print("chrom-prefix 'chr' + mm10-koordinater forvantas. Avviker det ar bygget fel.")

    # Antal toppar beror starkt pa sekvensdjup och peak-caller-kanslighet (har skiljer
    # totalerna 2.6x mellan prover). Raa antal far darfor aldrig jamforas direkt.
    summary["atoh1_per_100k_peaks"] = (
        summary.peaks_at_Atoh1_1Mb / summary.n_peaks * 1e5).round(2)

    per_pop = summary.groupby("population").atoh1_per_100k_peaks.mean()
    print(f"\nToppar inom 1 Mb kring Atoh1, per 100k toppar (djupnormaliserat):")
    for pop, val in per_pop.items():
        print(f"  {pop:8} {val:8.1f}")

    if {"P1SC", "P21cSC"} <= set(per_pop.index):
        p1, p21 = per_pop["P1SC"], per_pop["P21cSC"]
        print(f"\nKand biologi: enhancer decommissioning ska ge FARRE toppar vid P21 an P1.")
        print(f"  P1SC={p1:.1f}  P21cSC={p21:.1f}  ->", "stammer" if p21 < p1 else "STAMMER INTE")
        if p21 >= p1:
            print("  Undersok innan vidare analys: olika sekvensdjup, olika peak-caller-")
            print("  installningar eller fel fil kan ge detta. Anta inte att biologin ar fel.")

    out = ROOT / "results" / "tables" / "qc_peaks.csv"
    out.parent.mkdir(parents=True, exist_ok=True)
    summary.to_csv(out, index=False)
    print(f"\nSparat: {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
