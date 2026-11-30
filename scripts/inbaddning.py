#!/usr/bin/env python3
"""Hur poangsatts en 200-350 bp designad sekvens? Kriterium I1-I3.

Forregistrering: docs/inbaddning_prereg.md, commit c78f196.

one_hot fyller alltid 1 000 bp med all-noll, samma kodning som N. En 300 bp-kandidat
poangsatts darfor som "300 bp sekvens foljt av 700 N", och Eh5 faller fran +3,448 till
+0,348. Utan en fungerande inbaddning ar varje AP3-poang meningslos.

    python scripts/inbaddning.py [--quick]
"""

from __future__ import annotations

import argparse
import datetime as dt
import gzip
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import torch
from pyfaidx import Fasta

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from motivberoende import dinuc_shuffle  # noqa: E402
from train_planb import POPS, SmallCNN, one_hot  # noqa: E402

from otoswitch import config as C  # noqa: E402
from otoswitch.metrics import spearman  # noqa: E402

PREREG = "c78f196"
GENOME = ROOT / "data" / "raw" / "genome" / "mm10.fa"
BED = ROOT / "data" / "processed" / "klass2_lika_toppar.bed"
FULL, CORE = 1000, 300
N_PEAKS = 400
N_BOOT = 1_000
I2_MIN_RHO = 0.70
I2_MIN_CI = 0.60
TEST_CHROMS = {"chr6", "chr18"}
EH = {"Eh5": ("chr6", 64_910_151, 64_911_247, +1),
      "Eh7": ("chr6", 64_917_064, 64_917_690, +1),
      "Eh1": ("chr6", 64_733_919, 64_735_537, -1),
      "Eh3": ("chr6", 64_822_805, 64_823_797, -1)}


def neutral_flank(fa: Fasta, rng: np.random.Generator) -> str:
    """Fast flank fran en region stangd i SAMTLIGA tolv GSE150010-matningar.

    Samma flank for alla kandidater, sa att poangen blir jamforbar mellan dem.
    """
    peaks: dict[str, list] = {}
    for d in ("GSE150010", "GSE150010_histones"):
        for p in sorted((ROOT / "data" / "raw" / d).glob("*.narrowPeak.gz")):
            with gzip.open(p, "rt") as fh:
                for ln in fh:
                    f = ln.split("\t")
                    if f[0] == "chr19":          # ej test-, val- eller Atoh1-kromosom
                        peaks.setdefault(f[0], []).append((int(f[1]), int(f[2])))
    iv = sorted(peaks.get("chr19", []))
    arr = np.array(iv) if iv else np.empty((0, 2))
    size = len(fa["chr19"])
    for _ in range(10_000):
        a = int(rng.integers(5_000_000, size - 5_000_000))
        b = a + FULL
        if arr.size and ((arr[:, 1] > a) & (arr[:, 0] < b)).any():
            continue
        seq = str(fa["chr19"][a:b])
        if seq.count("N") == 0:
            return seq
    raise RuntimeError("hittade ingen neutral flank")


def embed(core: str, strategy: str, flank: str, rng: np.random.Generator) -> str:
    """Satt karnan centrerad i FULL bp enligt strategin."""
    pad = FULL - len(core)
    left, right = pad // 2, pad - pad // 2
    if strategy == "nollutfyllnad":
        return core                                   # one_hot nollfyller resten
    if strategy == "blandad_flank":
        return dinuc_shuffle(core, rng)[:left] + core + dinuc_shuffle(core, rng)[:right] \
            if left and right else core
    if strategy == "upprepning":
        reps = (core * (FULL // len(core) + 2))
        return reps[:FULL]
    if strategy == "fast_neutral":
        return flank[:left] + core + flank[left:left + right]
    raise ValueError(strategy)


STRATEGIES = ["nollutfyllnad", "blandad_flank", "upprepning", "fast_neutral"]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    n_boot = 100 if args.quick else N_BOOT
    rng = np.random.default_rng(C.RANDOM_SEED)

    device = "cuda" if torch.cuda.is_available() else "cpu"
    ck = torch.load(ROOT / "results" / "planb" / "model_best.pt",
                    map_location=device, weights_only=False)
    model = SmallCNN().to(device)
    model.load_state_dict(ck["state_dict"])
    model.eval()
    i_sc, i_hc = POPS.index("P1SC"), POPS.index("P1HC")
    fa = Fasta(str(GENOME), sequence_always_upper=True)

    def score(seqs: list[str]) -> np.ndarray:
        out = np.zeros((len(seqs), len(POPS)), dtype=np.float32)
        with torch.no_grad():
            for i in range(0, len(seqs), 256):
                x = np.stack([one_hot(s) for s in seqs[i:i + 256]])
                out[i:i + x.shape[0]] = model(
                    torch.from_numpy(x).to(device)).cpu().numpy()
        p = np.expm1(np.clip(out, 0, None))
        return np.log2((p[:, i_sc] + 0.01) / (p[:, i_hc] + 0.01))

    print(f"Forregistrering {PREREG}")
    peaks = [(c, int(a), int(b)) for c, a, b in
             (ln.split("\t") for ln in BED.read_text().strip().split("\n"))
             if c in TEST_CHROMS]
    n = 80 if args.quick else N_PEAKS
    sel = [peaks[i] for i in rng.choice(len(peaks), min(n, len(peaks)), replace=False)]
    print(f"{len(sel)} starka toppar pa {sorted(TEST_CHROMS)}\n")

    print("hamtar fast neutral flank (chr19, stangd i alla matningar) ...")
    flank = neutral_flank(fa, rng)
    print(f"  {len(flank)} bp, GC {sum(flank.count(x) for x in 'GC') / len(flank):.3f}")

    fulls, cores = [], []
    for c, a, b in sel:
        mid = (a + b) // 2
        full = str(fa[c][mid - FULL // 2: mid + FULL // 2])
        if len(full) < FULL or full.count("N") > FULL // 10:
            continue
        fulls.append(full)
        off = (FULL - CORE) // 2
        cores.append(full[off:off + CORE])
    ref = score(fulls)
    print(f"\nreferens: {len(fulls)} toppar, median log2(SC/HC) {np.median(ref):+.3f}")

    print(f"\n{'strategi':18} {'Spearman':>9}   95 %-CI")
    res = {}
    for s in STRATEGIES:
        emb = [embed(c, s, flank, rng) for c in cores]
        sc = score(emb)
        rho = spearman(sc, ref)
        vals = []
        for _ in range(n_boot):
            idx = rng.integers(0, len(ref), len(ref))
            vals.append(spearman(sc[idx], ref[idx]))
        lo, hi = float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))
        res[s] = {"rho": rho, "ci95": [lo, hi],
                  "median_score": float(np.median(sc))}
        print(f"  {s:16} {rho:9.4f}   [{lo:.4f}, {hi:.4f}]  "
              f"median {np.median(sc):+.3f}")

    # ---- I1: ar nollutfyllnaden samre? ----
    zp = res["nollutfyllnad"]
    others = {k: v for k, v in res.items() if k != "nollutfyllnad"}
    i1 = bool(any(v["ci95"][0] > zp["ci95"][1] for v in others.values()))
    print(f"\nI1 nollutfyllnad samre an minst en annan (icke-overlappande CI): "
          f"{zp['rho']:.4f} mot bast {max(v['rho'] for v in others.values()):.4f}"
          f"  -> {'PASS' if i1 else 'FAIL'}")

    # ---- I2: valjs pa rho ENSAMT, enligt forregistreringen ----
    best = max(others, key=lambda k: others[k]["rho"])
    bv = others[best]
    i2 = bool(bv["rho"] >= I2_MIN_RHO and bv["ci95"][0] > I2_MIN_CI)
    print(f"I2 bast ({best}) >= {I2_MIN_RHO} med undre CI > {I2_MIN_CI}: "
          f"{bv['rho']:.4f} [{bv['ci95'][0]:.4f}, {bv['ci95'][1]:.4f}]"
          f"  -> {'PASS' if i2 else 'FAIL'}")

    # ---- I3: haller polariteten vid de kanoniska elementen? ----
    eh_seqs, eh_names = [], []
    for name, (c, a, b, _sign) in EH.items():
        mid = (a + b) // 2
        full = str(fa[c][mid - FULL // 2: mid + FULL // 2])
        off = (FULL - CORE) // 2
        eh_seqs.append(embed(full[off:off + CORE], best, flank, rng))
        eh_names.append(name)
    eh_sc = score(eh_seqs)
    print(f"\nI3 polaritet med {best}:")
    eh_rows = {}
    ok3 = True
    for name, v in zip(eh_names, eh_sc, strict=True):
        want = EH[name][3]
        good = (v > 0) if want > 0 else (v < 0)
        ok3 &= good
        eh_rows[name] = {"score": float(v), "expected_sign": want, "correct": bool(good)}
        print(f"  {name:5} klass {'2' if want > 0 else '1'}  {v:+8.3f}  "
              f"vantat {'+' if want > 0 else '-'}  {'OK' if good else 'FEL'}")
    i3 = bool(ok3)
    print(f"  I3 -> {'PASS' if i3 else 'FAIL'}")

    crit = {"I1_nollutfyllnad_duger_inte": i1, "I2_minst_en_anvandbar": i2,
            "I3_polariteten_haller": i3}
    print(f"\n{'-' * 70}\nForregistrerade kriterier (commit {PREREG}):")
    for k, v in crit.items():
        print(f"  {'PASS' if v else 'FAIL'}  {k}")
    verdict = ("POANGSATTNING LOST" if all(crit.values())
               else "DELVIS" if i2 else "NO-GO (omtraning vid 300 bp kravs)")
    print(f"\n  Vald strategi: {best}\n  Utfall: {verdict}")

    out = {"test": "Inbaddning av korta designade sekvenser", "prereg_commit": PREREG,
           "git_commit": subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                                        capture_output=True, text=True).stdout.strip(),
           "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
           "genome_build": C.GENOME_BUILD, "contains_alphagenome_output": False,
           "quick_mode": bool(args.quick),
           "full_length": FULL, "core_length": CORE, "n_peaks": len(fulls),
           "strategies": res, "chosen_strategy": best,
           "I3": eh_rows, "n_bootstrap": n_boot, "random_seed": C.RANDOM_SEED,
           "prereg_criteria": crit, "verdict": verdict}
    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    path = C.RESULTS / f"inbaddning_{stamp}.json"
    path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nSparat: {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
