#!/usr/bin/env python3
"""Ar topplistan 50 hypoteser eller en hypotes i 50 exemplar? Diagnos, inget kriterium.

Forregistreringarna sager "20-50 verifierbara hypoteser". Om den giriga sokningen
konvergerat till samma losning fran alla startpunkter ar listan EN hypotes, och antalet
rader sager ingenting. Det ar inte ett forregistrerat kriterium - det ar en kontroll av
om leveransen betyder vad den utger sig for att betyda.

Dessutom: har optimeraren bara staplat SOX-konsensus? Naturliga karnor har median noll
traffar. En kandidat med tio ar inte en enhancer, den ar en motivstapel.

    python scripts/topplista_diversitet.py results/ap3/topplista_<stamp>.csv
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from designref import CORES_OUT  # noqa: E402

from otoswitch import config as C  # noqa: E402


def identity(a: str, b: str) -> float:
    x, y = np.frombuffer(a.encode(), dtype="S1"), np.frombuffer(b.encode(), dtype="S1")
    n = min(x.size, y.size)
    return float(np.mean(x[:n] == y[:n]))


def main() -> int:
    path = Path(sys.argv[1]) if len(sys.argv) > 1 else sorted(
        [f for f in (ROOT / "results" / "ap3").glob("topplista_*.csv")
         if "gfi1" not in f.name])[-1]
    df = pd.read_csv(path)
    print(f"{path.name}: {len(df)} kandidater\n")

    seqs = df.seq.tolist()
    ids = [identity(seqs[i], seqs[j])
           for i in range(len(seqs)) for j in range(i + 1, len(seqs))]
    ids = np.array(ids)
    print("Parvis sekvensidentitet mellan kandidater")
    print(f"  median {np.median(ids):.4f}   p95 {np.percentile(ids, 95):.4f}   "
          f"max {ids.max():.4f}")
    print("  vantat vid oberoende 300 bp: 0.25")
    print(f"  par over 0,80 identitet: {int((ids > 0.80).sum())} av {ids.size}")

    print("\nSOX2-traffar per karna")
    nat = pd.read_parquet(CORES_OUT)
    print(f"  kandidater:  median {df.n_sox.median():.1f}  "
          f"max {int(df.n_sox.max())}  medel {df.n_sox.mean():.2f}")
    print(f"  naturliga:   median {nat.n_sox.median():.1f}  "
          f"max {int(nat.n_sox.max())}  medel {nat.n_sox.mean():.2f}")
    print(f"  naturliga med >=1: p95 {np.percentile(nat[nat.n_sox > 0].n_sox, 95):.1f}")

    print("\nSpridning i armarna (ar kandidaterna sarskiljbara alls?)")
    for col in ("a1", "a3", "a4", "a5", "dsox"):
        v = df[col].to_numpy()
        print(f"  {col:6} median {np.median(v):+8.4f}  sd {np.std(v, ddof=1):.4f}  "
              f"spann {v.max() - v.min():.4f}")

    unik = len({s for s in seqs})
    print(f"\nUnika sekvenser: {unik}/{len(seqs)}")
    print(f"Fro: {C.RANDOM_SEED}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
