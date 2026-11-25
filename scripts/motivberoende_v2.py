#!/usr/bin/env python3
"""Motivberoende, amenderad enhet: hela mangden i stallet for fyra element.

Forregistrering: docs/motivberoende_prereg.md, tillagget i commit f293f60.

Originaldesignen (fyra enhancers) var inte utvarderingsbar: SOX2-traffarna var 1, 0, 0, 1
och man kan inte ablatera ett motiv som inte finns. Trosklarna ar oforandrade; bara
analysenheten ar bytt till ~2 000 ablaterbara toppar, med PARAD design dar varje topp
ar sin egen kontroll.

    python scripts/motivberoende_v2.py [--quick]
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
import torch
from pyfaidx import Fasta

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from motivberoende import (  # noqa: E402
    ELEMENTS,
    MOTIF,
    MOTIF_FRAC_OF_MAX,
    WIDTH,
    dinuc_shuffle,
    find_hits,
    pwm_logodds,
    replace,
)
from replikering_h3k4me1 import (  # noqa: E402
    P1HC_ATAC,
    P1SC_ATAC,
    RATIO_MIN,
    load_atac,
    peak_sig,
)
from train_planb import POPS, SmallCNN, one_hot  # noqa: E402

from otoswitch import config as C  # noqa: E402
from otoswitch.maturity import consensus_reproducible, log_change  # noqa: E402

PREREG = "f293f60"
GENOME = ROOT / "data" / "raw" / "genome" / "mm10.fa"
BED = ROOT / "data" / "processed" / "klass2_lika_toppar.bed"
N_BOOT = 1_000
CALIPER = 0.25


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    n_boot = 100 if args.quick else N_BOOT
    rng = np.random.default_rng(C.RANDOM_SEED)

    lo = pwm_logodds(json.loads(MOTIF.read_text())["pfm"])
    thr = MOTIF_FRAC_OF_MAX * float(lo.max(axis=0).sum())
    fa = Fasta(str(GENOME), sequence_always_upper=True)

    device = "cuda" if torch.cuda.is_available() else "cpu"
    ck_path = ROOT / "results" / "planb" / "model_best.pt"
    ck = torch.load(ck_path, map_location=device, weights_only=False)
    model = SmallCNN().to(device)
    model.load_state_dict(ck["state_dict"])
    model.eval()
    i_sc, i_hc = POPS.index("P1SC"), POPS.index("P1HC")

    def selectivity(seqs: list[str]) -> np.ndarray:
        out = np.zeros((len(seqs), len(POPS)), dtype=np.float32)
        with torch.no_grad():
            for i in range(0, len(seqs), 256):
                x = np.stack([one_hot(s) for s in seqs[i:i + 256]])
                out[i:i + x.shape[0]] = model(
                    torch.from_numpy(x).to(device)).cpu().numpy()
        p = np.expm1(np.clip(out, 0, None))
        return np.log2((p[:, i_sc] + 0.01) / (p[:, i_hc] + 0.01))

    # ---- mangd A: klass 2-lika; mangd B: matchad bakgrund ----
    peaks = [(c, int(a), int(b)) for c, a, b in
             (ln.split("\t") for ln in BED.read_text().strip().split("\n"))]
    print(f"Forregistrering {PREREG} (tillagg)\nklass 2-lika toppar: {len(peaks)}")

    sc = [load_atac(f) for f in P1SC_ATAC]
    hc = [load_atac(f) for f in P1HC_ATAC]
    allv = np.concatenate([arr[:, 2] / sc[0][1] for arr in sc[0][0].values()])
    floor = float(np.median(allv))
    k2set = set(peaks)

    def atac(c, a, b):
        return float(np.mean([peak_sig(sc[k][0], sc[k][1], c, a, b) for k in (0, 1)]))

    print("bygger kalibermatchad bakgrund ...")
    pool: dict[str, list] = {}
    for c, a, b in consensus_reproducible([sc[0][0], sc[1][0]]):
        if (c, a, b) in k2set:
            continue
        s = atac(c, a, b)
        if s < floor:
            continue
        h = float(np.mean([peak_sig(hc[k][0], hc[k][1], c, a, b) for k in (0, 1)]))
        if log_change(s, h, floor) >= RATIO_MIN:
            continue
        pool.setdefault(c, []).append((a, b, s))
    bg = []
    for c, a, b in peaks:
        t = atac(c, a, b)
        cand = [(s, e) for s, e, v in pool.get(c, [])
                if (1 - CALIPER) * t < v < (1 + CALIPER) * t]
        if cand:
            bg.append((c, *cand[int(rng.integers(len(cand)))]))
    print(f"  matchade: {len(bg)}")

    def paired_drops(regions, label):
        """Per topp: (d_sox, d_rand, d_shuffle). Bara toppar med >= 1 SOX2-traff."""
        seqs, meta = [], []
        for c, a, b in regions:
            mid = (a + b) // 2
            s0 = mid - WIDTH // 2
            wt = str(fa[c][s0:s0 + WIDTH])
            if len(wt) < WIDTH or wt.count("N") > WIDTH // 10:
                continue
            hits = find_hits(wt, lo, thr)
            if not hits:
                continue
            occupied = {i for a2, b2 in hits for i in range(a2, b2)}
            free = [i for i in range(WIDTH - lo.shape[1]) if i not in occupied]
            if len(free) < len(hits):
                continue
            picks = rng.choice(len(free), size=len(hits), replace=False)
            spans = [(free[int(p)], free[int(p)] + lo.shape[1]) for p in picks]
            seqs += [wt, replace(wt, hits, rng), replace(wt, spans, rng),
                     dinuc_shuffle(wt, rng)]
            meta.append((c, a, b, len(hits)))
        if not meta:
            return np.empty(0), np.empty(0), np.empty(0), meta
        print(f"  {label}: {len(meta)} ablaterbara toppar, "
              f"{len(seqs)} sekvenser ...")
        v = selectivity(seqs).reshape(-1, 4)
        return v[:, 0] - v[:, 1], v[:, 0] - v[:, 2], v[:, 0] - v[:, 3], meta

    regs_a = peaks[::8] if args.quick else peaks
    regs_b = bg[::8] if args.quick else bg
    a_sox, a_rand, a_shuf, meta_a = paired_drops(regs_a, "mangd A (klass 2)")
    b_sox, b_rand, _b_shuf, meta_b = paired_drops(regs_b, "mangd B (bakgrund)")

    def boot_median(x, n):
        return np.array([np.median(rng.choice(x, size=len(x), replace=True))
                         for _ in range(n)])

    da = a_sox - a_rand
    db = b_sox - b_rand
    med_a = float(np.median(da))
    ci_a = np.percentile(boot_median(da, n_boot), [2.5, 97.5])
    med_b = float(np.median(db)) if len(db) else float("nan")

    print(f"\n{'mangd':24} {'n':>6} {'d_sox':>8} {'d_rand':>8} "
          f"{'skillnad':>9}  95 %-CI")
    print(f"  {'A klass 2-lika':22} {len(da):6} {np.median(a_sox):8.4f} "
          f"{np.median(a_rand):8.4f} {med_a:9.4f}  "
          f"[{ci_a[0]:+.4f}, {ci_a[1]:+.4f}]")
    print(f"  {'B matchad bakgrund':22} {len(db):6} {np.median(b_sox):8.4f} "
          f"{np.median(b_rand):8.4f} {med_b:9.4f}")

    s1 = bool(med_a > 0 and ci_a[0] > 0)
    s2 = bool(med_a > med_b)
    s3 = bool(np.median(a_shuf) >= np.median(a_sox))
    print(f"\nS1' median(d_sox - d_rand) > 0 med CI som utesluter noll: "
          f"{med_a:+.4f} [{ci_a[0]:+.4f}, {ci_a[1]:+.4f}]  -> {'PASS' if s1 else 'FAIL'}")
    print(f"S2' storre i A an i B: {med_a:+.4f} mot {med_b:+.4f}"
          f"  -> {'PASS' if s2 else 'FAIL'}")
    print(f"S3' blandning >= dSOX i A: {np.median(a_shuf):+.4f} mot "
          f"{np.median(a_sox):+.4f}  -> {'PASS' if s3 else 'FAIL'}")

    # ---- de fyra elementen som ILLUSTRATION, inte test ----
    print("\nde fyra kanoniska elementen (illustration, inte kriterium):")
    illus = {}
    for name, (c, a, b, kl) in ELEMENTS.items():
        mid = (a + b) // 2
        wt = str(fa[c][mid - WIDTH // 2: mid + WIDTH // 2])
        hits = find_hits(wt, lo, thr)
        v = selectivity([wt, replace(wt, hits, rng) if hits else wt])
        illus[name] = {"klass": kl, "n_sox": len(hits), "wt": float(v[0]),
                       "dsox": float(v[1]), "drop": float(v[0] - v[1])}
        print(f"  {name:5} klass {kl}  SOX {len(hits)}  WT {v[0]:+.3f} -> "
              f"{v[1]:+.3f}  sankning {v[0] - v[1]:+.3f}")

    crit = {"S1_sox_beroende": s1, "S2_polaritet": s2, "S3_golvet": s3}
    print(f"\n{'-' * 70}\nAmenderade kriterier (tillagg i {PREREG}):")
    for k, v in crit.items():
        print(f"  {'PASS' if v else 'FAIL'}  {k}")
    verdict = ("DESIGNREGELN HALLER" if all(crit.values())
               else "DELVIS" if s1 else "NO-GO FOR MOTIVBASERAD DESIGN (S1 faller)")
    print(f"\n  Utfall: {verdict}")

    out = {"test": "Motivberoende, amenderad enhet", "prereg_commit": PREREG,
           "amends": "fa292ec (fyra element, ej utvarderingsbar)",
           "git_commit": subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                                        capture_output=True, text=True).stdout.strip(),
           "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
           "genome_build": C.GENOME_BUILD, "contains_alphagenome_output": False,
           "quick_mode": bool(args.quick),
           "model_sha256": hashlib.sha256(ck_path.read_bytes()).hexdigest(),
           "motif": "SOX2 MA0143.5",
           "motif_sha256": hashlib.sha256(MOTIF.read_bytes()).hexdigest(),
           "n_klass2_total": len(peaks), "n_ablatable_A": len(meta_a),
           "n_ablatable_B": len(meta_b),
           "A": {"median_d_sox": float(np.median(a_sox)),
                 "median_d_rand": float(np.median(a_rand)),
                 "median_difference": med_a, "ci95": [float(ci_a[0]), float(ci_a[1])],
                 "median_d_shuffle": float(np.median(a_shuf))},
           "B": {"median_d_sox": float(np.median(b_sox)) if len(b_sox) else None,
                 "median_d_rand": float(np.median(b_rand)) if len(b_rand) else None,
                 "median_difference": med_b},
           "canonical_elements_illustration": illus,
           "n_bootstrap": n_boot, "random_seed": C.RANDOM_SEED,
           "prereg_criteria": crit, "verdict": verdict}
    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    path = C.RESULTS / f"motivberoende_v2_{stamp}.json"
    path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nSparat: {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
