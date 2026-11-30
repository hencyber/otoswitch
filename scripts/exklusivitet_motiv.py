#!/usr/bin/env python3
"""Vad skiljer exklusiva fran promiskuosa starka enhancers? Kriterium M1-M3.

Forregistrering: docs/exklusivitet_motiv_prereg.md, commit 9b15e63.

Allt mats pa de GC-MATCHADE paren ur 47199c7, sa att GC inte kan driva nagot utfall.
Parat permutationstest: varje par har samma GC-halt och samma styrkeklass, och bidrar
med en skillnad.

    python scripts/exklusivitet_motiv.py
"""

from __future__ import annotations

import datetime as dt
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from pyfaidx import Fasta

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from eval_planb import gc_content  # noqa: E402
from exklusivitet import label_strong  # noqa: E402
from gc_kontroll import GC_TOLERANCE  # noqa: E402
from maturity_axis_part1 import load_tss  # noqa: E402
from motivberoende import MOTIF, MOTIF_FRAC_OF_MAX, find_hits, pwm_logodds  # noqa: E402

from otoswitch import config as C  # noqa: E402

PREREG = "9b15e63"
MATRIX = ROOT / "data" / "processed" / "peak_matrix_v2.parquet"
GENOME = ROOT / "data" / "raw" / "genome" / "mm10.fa"
N_PERM = 1_000
P_MAX = 0.01

# (namn, forregistrerad riktning pa medianskillnaden exklusiv - promiskuos)
TESTS = [("M1_SOX2", "sox2", +1), ("M2_CpG", "cpg", -1), ("M3_TSS", "tss", +1)]


def cpg_ratio(seq: str) -> float:
    """CpG observerat/forvantat. Oberoende av GC-halt per konstruktion."""
    c, g = seq.count("C"), seq.count("G")
    if c == 0 or g == 0:
        return 0.0
    return float(seq.count("CG") * len(seq) / (c * g))


def paired_perm(d: np.ndarray, rng: np.random.Generator, direction: int,
                n: int = N_PERM) -> tuple[float, float]:
    """Permutationstest pa medianskillnaden: vilken i paret som raknas som exklusiv.

    Returnerar (observerad median, p i den forregistrerade riktningen).
    """
    obs = float(np.median(d))
    hits = 0
    for _ in range(n):
        flip = rng.choice([-1.0, 1.0], size=len(d))
        m = float(np.median(d * flip))
        if (m >= obs) if direction > 0 else (m <= obs):
            hits += 1
    return obs, (1 + hits) / (1 + n)


def main() -> int:
    rng = np.random.default_rng(C.RANDOM_SEED)
    print(f"Forregistrering {PREREG}\n")

    data, _thr = label_strong(pd.read_parquet(MATRIX))
    te = data[data.split == "test"].reset_index(drop=True)
    gc = gc_content(te)
    y = te.label.to_numpy()

    # ---- rekonstruera exakt samma GC-matchade par som i 47199c7 ----
    pos = np.flatnonzero(y == 1)
    neg_gc = {int(i): gc[i] for i in np.flatnonzero(y == 0)}
    used: set[int] = set()
    pairs = []
    for i in rng.permutation(pos):
        best, bestd = None, GC_TOLERANCE
        for j, g in neg_gc.items():
            if j in used:
                continue
            dd = abs(g - gc[i])
            if dd <= bestd:
                best, bestd = j, dd
                if dd == 0:
                    break
        if best is not None:
            used.add(best)
            pairs.append((int(i), int(best)))
    print(f"GC-matchade par: {len(pairs)} (47199c7 gav 680)")
    print(f"  max parskillnad i GC: {max(abs(gc[a] - gc[b]) for a, b in pairs):.5f}")

    # ---- matt per region ----
    fa = Fasta(str(GENOME), sequence_always_upper=True)
    lo = pwm_logodds(json.loads(MOTIF.read_text())["pfm"])
    thr_motif = MOTIF_FRAC_OF_MAX * float(lo.max(axis=0).sum())
    tss_all = load_tss()
    tss_sorted = {c: np.sort(np.array([t for _, t in v])) for c, v in tss_all.items()}

    def measure(idx: int) -> dict[str, float]:
        r = te.iloc[idx]
        seq = str(fa[r.chrom][r.start:r.end])
        t = tss_sorted.get(r.chrom)
        mid = (r.start + r.end) // 2
        if t is None or len(t) == 0:
            dist = np.nan
        else:
            k = int(np.clip(np.searchsorted(t, mid), 1, len(t) - 1))
            dist = float(min(abs(mid - t[k - 1]), abs(mid - t[k])))
        return {"sox2": float(len(find_hits(seq, lo, thr_motif))),
                "cpg": cpg_ratio(seq),
                "tss": float(np.log10(max(dist, 1.0)))}

    print("mater SOX2, CpG och TSS-avstand ...")
    rows = []
    for a, b in pairs:
        ea, pb = measure(a), measure(b)
        rows.append({f"e_{k}": v for k, v in ea.items()}
                    | {f"p_{k}": v for k, v in pb.items()})
    df = pd.DataFrame(rows)

    print(f"\n{'matt':10} {'exklusiva':>11} {'promiskuosa':>13} "
          f"{'medianskillnad':>15} {'p':>8}  riktning")
    res, crit = {}, {}
    for name, key, direction in TESTS:
        e, p = df[f"e_{key}"].to_numpy(), df[f"p_{key}"].to_numpy()
        d = e - p
        obs, pv = paired_perm(d, rng, direction)
        ok = bool((obs > 0 if direction > 0 else obs < 0) and pv < P_MAX)
        crit[name] = ok
        res[name] = {"median_exclusive": float(np.median(e)),
                     "median_promiscuous": float(np.median(p)),
                     "median_difference": obs, "p": pv,
                     "expected_direction": "+" if direction > 0 else "-",
                     "passed": ok}
        print(f"  {key:8} {np.median(e):11.4f} {np.median(p):13.4f} "
              f"{obs:+15.4f} {pv:8.4f}  {'+' if direction > 0 else '-'}"
              f"  {'PASS' if ok else 'FAIL'}")

    n_pass = sum(crit.values())
    print(f"\n{'-' * 72}\nForregistrerade kriterier (commit {PREREG}):")
    for k, v in crit.items():
        print(f"  {'PASS' if v else 'FAIL'}  {k}")
    verdict = ("SIGNALEN AR FORKLARLIG" if n_pass >= 2
               else "DELVIS FORKLARAD" if n_pass == 1 else "OFORKLARAD")
    print(f"\n  {n_pass}/3 passerar -> Utfall: {verdict}")

    out = {"test": "Vad skiljer exklusiva fran promiskuosa enhancers",
           "prereg_commit": PREREG,
           "git_commit": subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                                        capture_output=True, text=True).stdout.strip(),
           "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
           "genome_build": C.GENOME_BUILD, "contains_alphagenome_output": False,
           "n_pairs": len(pairs), "gc_tolerance": GC_TOLERANCE,
           "motif": "SOX2 MA0143.5", "n_permutations": N_PERM,
           "random_seed": C.RANDOM_SEED,
           "results": res, "n_passed": n_pass,
           "prereg_criteria": crit, "verdict": verdict}
    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    path = C.RESULTS / f"exklusivitet_motiv_{stamp}.json"
    path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nSparat: {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
