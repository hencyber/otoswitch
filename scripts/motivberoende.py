#!/usr/bin/env python3
"""Hanger modellens SC-selektivitet pa SOX-motiv?

Forregistrering: docs/motivberoende_prereg.md, commit fa292ec.

Nollan ar det centrala: att forstora baser sanker nastan alltid en modells poang, sa
fragan ar om SOX-ablation sanker MER an att forstora lika manga baser nagon annanstans.
Delta-slump kors darfor 200 ganger per element och ger en fordelning att jamfora mot.

    python scripts/motivberoende.py [--quick]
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

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from train_planb import POPS, SmallCNN  # noqa: E402

from otoswitch import config as C  # noqa: E402

PREREG = "fa292ec"
GENOME = ROOT / "data" / "raw" / "genome" / "mm10.fa"
MOTIF = ROOT / "data" / "motifs" / "SOX2_MA0143.5.json"
WIDTH = 1000
N_RANDOM = 200
MOTIF_FRAC_OF_MAX = 0.80
PCT_THRESHOLD = 95.0

# Element med oberoende uppmatt polaritet (docs/motivberoende_prereg.md avsnitt 2)
ELEMENTS = {
    "Eh5": ("chr6", 64_910_151, 64_911_247, 2),
    "Eh7": ("chr6", 64_917_064, 64_917_690, 2),
    "Eh1": ("chr6", 64_733_919, 64_735_537, 1),
    "Eh3": ("chr6", 64_822_805, 64_823_797, 1),
}


def pwm_logodds(pfm: dict) -> np.ndarray:
    m = np.array([pfm[b] for b in "ACGT"], dtype=float)
    p = (m + 1.0) / (m.sum(axis=0) + 4.0)
    return np.log2(p / 0.25)


def find_hits(seq: str, lo: np.ndarray, thr: float) -> list[tuple[int, int]]:
    """Positioner (start, slut) dar SOX2 traffar, pa nagon av strangarna."""
    idx = {b: i for i, b in enumerate("ACGT")}
    w = lo.shape[1]
    rc = seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    hits = set()
    for strand, s in (("+", seq), ("-", rc)):
        for i in range(len(s) - w + 1):
            sub = s[i:i + w]
            if "N" in sub:
                continue
            if sum(lo[idx[c], j] for j, c in enumerate(sub)) >= thr:
                a = i if strand == "+" else len(seq) - i - w
                hits.add((a, a + w))
    return sorted(hits)


def dinuc_fill(n: int, rng: np.random.Generator, source: str) -> str:
    """Slumpsekvens med kallsekvensens dinukleotidfrekvens."""
    if len(source) < 2:
        return "".join(rng.choice(list("ACGT"), n))
    pairs: dict[str, list[str]] = {}
    for i in range(len(source) - 1):
        pairs.setdefault(source[i], []).append(source[i + 1])
    out = [source[int(rng.integers(len(source)))]]
    while len(out) < n:
        nxt = pairs.get(out[-1])
        out.append(nxt[int(rng.integers(len(nxt)))] if nxt
                   else str(rng.choice(list("ACGT"))))
    return "".join(out[:n])


def replace(seq: str, spans: list[tuple[int, int]], rng: np.random.Generator) -> str:
    s = list(seq)
    for a, b in spans:
        for k, ch in enumerate(dinuc_fill(b - a, rng, seq)):
            if a + k < len(s):
                s[a + k] = ch
    return "".join(s)


def dinuc_shuffle(seq: str, rng: np.random.Generator) -> str:
    return dinuc_fill(len(seq), rng, seq)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    n_rand = 20 if args.quick else N_RANDOM
    rng = np.random.default_rng(C.RANDOM_SEED)

    pfm = json.loads(MOTIF.read_text())["pfm"]
    lo = pwm_logodds(pfm)
    thr = MOTIF_FRAC_OF_MAX * float(lo.max(axis=0).sum())
    fa = Fasta(str(GENOME), sequence_always_upper=True)

    device = "cuda" if torch.cuda.is_available() else "cpu"
    ck_path = ROOT / "results" / "planb" / "model_best.pt"
    ck = torch.load(ck_path, map_location=device, weights_only=False)
    model = SmallCNN().to(device)
    model.load_state_dict(ck["state_dict"])
    i_sc, i_hc = POPS.index("P1SC"), POPS.index("P1HC")

    def selectivity(seqs: list[str]) -> np.ndarray:
        """log2(P1SC/P1HC) per sekvens. Raa kvot, ingen mangdnormalisering -
        vi jamfor en sekvens mot sig sjalv, inte regioner mot varandra."""
        df = pd.DataFrame({"chrom": ["x"] * len(seqs), "start": 0, "end": WIDTH})
        df.attrs["seqs"] = seqs
        out = np.zeros((len(seqs), len(POPS)), dtype=np.float32)
        model.eval()
        from train_planb import one_hot
        with torch.no_grad():
            for i in range(0, len(seqs), 128):
                chunk = seqs[i:i + 128]
                x = np.stack([one_hot(s) for s in chunk])
                out[i:i + len(chunk)] = model(
                    torch.from_numpy(x).to(device)).cpu().numpy()
        p = np.expm1(np.clip(out, 0, None))
        return np.log2((p[:, i_sc] + 0.01) / (p[:, i_hc] + 0.01))

    print(f"Forregistrering {PREREG}")
    print(f"modell pa {device}, SOX2 MA0143.5, troskel {thr:.2f} "
          f"({MOTIF_FRAC_OF_MAX:.0%} av max)\n")
    print(f"{'element':8} {'klass':6} {'SOX':>4} {'WT':>8} {'dSOX':>8} "
          f"{'dslump p50':>11} {'percentil':>10} {'blandad':>9}")

    rows = {}
    for name, (c, a, b, kl) in ELEMENTS.items():
        mid = (a + b) // 2
        s0, e0 = mid - WIDTH // 2, mid + WIDTH // 2
        wt = str(fa[c][s0:e0])
        hits = find_hits(wt, lo, thr)
        n_bases = sum(b2 - a2 for a2, b2 in hits)

        variants = [wt]
        variants.append(replace(wt, hits, rng) if hits else wt)
        # Delta-slump: lika manga baser, positioner utanfor SOX-traffarna
        occupied = {i for a2, b2 in hits for i in range(a2, b2)}
        free = [i for i in range(len(wt) - 1) if i not in occupied]
        for _ in range(n_rand):
            if not hits or len(free) < n_bases:
                variants.append(wt)
                continue
            picks = rng.choice(len(free), size=max(1, len(hits)), replace=False)
            spans = []
            w = lo.shape[1]
            for pi in picks:
                st = free[int(pi)]
                spans.append((st, min(st + w, len(wt))))
            variants.append(replace(wt, spans, rng))
        variants.append(dinuc_shuffle(wt, rng))

        vals = selectivity(variants)
        v_wt, v_sox, v_shuf = float(vals[0]), float(vals[1]), float(vals[-1])
        v_rand = vals[2:-1].astype(float)
        d_sox = v_wt - v_sox                       # positivt = sankning
        d_rand = v_wt - v_rand
        pct = float((d_rand < d_sox).mean() * 100)
        rows[name] = {"klass": kl, "n_sox_hits": len(hits), "n_bases": n_bases,
                      "wt": v_wt, "dsox": v_sox, "drop_sox": d_sox,
                      "drop_random_median": float(np.median(d_rand)),
                      "drop_random_p95": float(np.percentile(d_rand, 95)),
                      "percentile_vs_random": pct,
                      "shuffled": v_shuf, "drop_shuffled": v_wt - v_shuf}
        print(f"{name:8} {kl:6} {len(hits):4} {v_wt:8.3f} {v_sox:8.3f} "
              f"{np.median(d_rand):11.3f} {pct:9.1f}% {v_shuf:9.3f}")

    # ---- S1, S2, S3 ----
    k2 = ["Eh5", "Eh7"]
    k1 = ["Eh1", "Eh3"]
    s1 = bool(all(rows[n]["percentile_vs_random"] > PCT_THRESHOLD for n in k2))
    s2 = bool(max(rows[n]["percentile_vs_random"] for n in k1)
              < min(rows[n]["percentile_vs_random"] for n in k2))
    s3 = bool(all(rows[n]["drop_shuffled"] >= rows[n]["drop_sox"] for n in k2))

    print(f"\nS1 SOX-beroende vid klass 2 > {PCT_THRESHOLD}:e percentilen: "
          f"Eh5 {rows['Eh5']['percentile_vs_random']:.1f}%, "
          f"Eh7 {rows['Eh7']['percentile_vs_random']:.1f}%  -> {'PASS' if s1 else 'FAIL'}")
    print(f"S2 svagare vid klass 1: Eh1 {rows['Eh1']['percentile_vs_random']:.1f}%, "
          f"Eh3 {rows['Eh3']['percentile_vs_random']:.1f}%  -> {'PASS' if s2 else 'FAIL'}")
    print(f"S3 blandning >= dSOX vid klass 2: "
          f"Eh5 {rows['Eh5']['drop_shuffled']:.3f} mot {rows['Eh5']['drop_sox']:.3f}, "
          f"Eh7 {rows['Eh7']['drop_shuffled']:.3f} mot {rows['Eh7']['drop_sox']:.3f}"
          f"  -> {'PASS' if s3 else 'FAIL'}")

    crit = {"S1_sox_beroende_klass2": s1, "S2_polaritet": s2, "S3_golvet": s3}
    print(f"\n{'-' * 70}\nForregistrerade kriterier (commit {PREREG}):")
    for k, v in crit.items():
        print(f"  {'PASS' if v else 'FAIL'}  {k}")
    verdict = ("DESIGNREGELN HALLER" if all(crit.values())
               else "DELVIS" if s1 else "NO-GO FOR MOTIVBASERAD DESIGN (S1 faller)")
    print(f"\n  Utfall: {verdict}")

    out = {"test": "Motivberoende i modellens SC-selektivitet", "prereg_commit": PREREG,
           "git_commit": subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                                        capture_output=True, text=True).stdout.strip(),
           "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
           "genome_build": C.GENOME_BUILD, "contains_alphagenome_output": False,
           "quick_mode": bool(args.quick),
           "model_sha256": hashlib.sha256(ck_path.read_bytes()).hexdigest(),
           "motif": "SOX2 MA0143.5",
           "motif_sha256": hashlib.sha256(MOTIF.read_bytes()).hexdigest(),
           "motif_threshold_frac_of_max": MOTIF_FRAC_OF_MAX,
           "window_width": WIDTH, "n_random": n_rand,
           "percentile_threshold": PCT_THRESHOLD,
           "elements": rows, "random_seed": C.RANDOM_SEED,
           "prereg_criteria": crit, "verdict": verdict}
    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    path = C.RESULTS / f"motivberoende_{stamp}.json"
    path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nSparat: {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
