#!/usr/bin/env python3
"""Mat delta: modellens numeriska spridning per arm. Forregistrering: avsnitt 11.2.

Modellen ar deterministisk per enhet och batchindelning men inte oberoende av batchen -
cuDNN valjer algoritm efter tensorns form. D11 kraver darfor att ett troskelutfall bara
raknas nar vardet ligger minst delta fran troskeln.

delta mats pa de NATURLIGA referenskarnorna, aldrig pa kandidater, sa att det inte kan
valjas efter hur kandidaterna foll ut.

    python scripts/matprecision.py [--n 400]
"""

from __future__ import annotations

import argparse
import datetime as dt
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
from designref import MOTIF_FRAC_OF_MAX, SCAN_DEVICE  # noqa: E402
from inbaddning import embed, neutral_flank  # noqa: E402
from motivberoende import pwm_logodds, replace  # noqa: E402
from train_planb import POPS, SmallCNN  # noqa: E402

from otoswitch import config as C  # noqa: E402
from otoswitch import encoding, motifscan  # noqa: E402

PREREG = "c028822"
GENOME = ROOT / "data" / "raw" / "genome" / "mm10.fa"
BED = ROOT / "data" / "processed" / "klass2_lika_toppar.bed"
MODEL = ROOT / "results" / "planb" / "model_best.pt"
EXCL_MODEL = ROOT / "results" / "exklusivitet" / "model_best.pt"
MOTIF_DIR = ROOT / "data" / "motifs"

CORE, FULL = 300, 1000
N_ABL = 5
# Konfigurationer delta mats over. Den forsta ar den kanoniska (avsnitt 11.1).
CONFIGS = [("cuda", 512), ("cuda", 256), ("cuda", 64), ("cuda", 8),
           ("cpu", 512), ("cpu", 64)]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=400)
    ap.add_argument("--no-write-delta", action="store_true",
                    help="mat utan att skriva om data/processed/delta.json")
    args = ap.parse_args()
    rng = np.random.default_rng(C.RANDOM_SEED)

    fa = Fasta(str(GENOME), sequence_always_upper=True)
    flank = neutral_flank(fa, np.random.default_rng(C.RANDOM_SEED))
    rows = [ln.split("\t") for ln in BED.read_text().strip().split("\n")]
    pick = rng.choice(len(rows), min(args.n, len(rows)), replace=False)
    cores, off = [], (FULL - CORE) // 2
    for i in sorted(pick):
        c, a, b = rows[i][0], int(rows[i][1]), int(rows[i][2])
        mid = (a + b) // 2
        full = str(fa[c][mid - FULL // 2: mid + FULL // 2])
        if len(full) == FULL and full.count("N") <= FULL // 10:
            cores.append(full[off:off + CORE])
    print(f"Forregistrering {PREREG}")
    print(f"{len(cores)} NATURLIGA klass 2-karnor (aldrig kandidater)\n")

    emb = [embed(c, "fast_neutral", flank, rng) for c in cores]
    sox = json.loads((MOTIF_DIR / "SOX2_MA0143.5.json").read_text())["pfm"]
    lo = pwm_logodds(sox)
    thr = MOTIF_FRAC_OF_MAX * float(lo.max(axis=0).sum())
    hl = motifscan.scan(cores, lo, thr, SCAN_DEVICE)
    i_sc, i_hc, i_u = POPS.index("P1SC"), POPS.index("P1HC"), POPS.index("P21uSC")

    def measure(device: str, batch: int) -> dict[str, np.ndarray]:
        ck = torch.load(MODEL, map_location=device, weights_only=False)
        m = SmallCNN().to(device)
        m.load_state_dict(ck["state_dict"])
        m.eval()
        eck = torch.load(EXCL_MODEL, map_location=device, weights_only=False)
        x2 = SmallCNN(n_out=1).to(device)
        x2.load_state_dict(eck["state_dict"])
        x2.eval()

        def fwd(seqs: list[str]) -> tuple[np.ndarray, np.ndarray]:
            o = np.zeros((len(seqs), len(POPS)), dtype=np.float32)
            o3 = np.zeros(len(seqs), dtype=np.float32)
            with torch.no_grad():
                for i in range(0, len(seqs), batch):
                    t = torch.from_numpy(
                        encoding.one_hot_batch(seqs[i:i + batch])).to(device)
                    o[i:i + t.shape[0]] = m(t).cpu().numpy()
                    o3[i:i + t.shape[0]] = torch.sigmoid(x2(t)).cpu().numpy().ravel()
            return o, o3

        o, a3 = fwd(emb)
        p = np.expm1(np.clip(o, 0, None))
        a1 = np.log2((p[:, i_sc] + 0.01) / (p[:, i_hc] + 0.01))
        # dSOX med sekvenssadd utfyllnad - samma definition som avsnitt 11.3
        draws = []
        for d in range(N_ABL):
            abl = []
            for s, h in zip(cores, hl, strict=True):
                r = np.random.default_rng(
                    [int.from_bytes(s.encode()[:8], "big"), d])
                abl.append(embed(replace(s, h, r) if h else s,
                                 "fast_neutral", flank, r))
            oa, _ = fwd(abl)
            pa = np.expm1(np.clip(oa, 0, None))
            draws.append(np.log2((pa[:, i_sc] + 0.01) / (pa[:, i_hc] + 0.01)))
        return {"a1": a1, "a3": a3, "a5": p[:, i_u],
                "dsox": a1 - np.mean(np.stack(draws), axis=0)}

    res = {}
    for dev, bs in CONFIGS:
        if dev == "cuda" and not torch.cuda.is_available():
            continue
        res[f"{dev}/{bs}"] = measure(dev, bs)
        print(f"  matt: {dev} batch {bs}")

    print(f"\n{'arm':8} {'median':>11} {'p95':>11} {'p99':>11} {'MAX':>11}")
    delta, spreads = {}, {}
    for arm in ("a1", "a3", "a5", "dsox"):
        v = np.stack([res[k][arm] for k in res])
        spread = v.max(axis=0) - v.min(axis=0)
        spreads[arm] = spread
        delta[arm] = float(spread.max())
        print(f"  {arm:6} {np.median(spread):11.3e} "
              f"{np.percentile(spread, 95):11.3e} "
              f"{np.percentile(spread, 99):11.3e} {spread.max():11.3e}")

    # Vaxer delta med urvalsstorleken? Ett MAX gor det per konstruktion, och darfor
    # underskattar ett delta matt pa 400 karnor maxet over en storre mangd. Matt genom
    # att dra delmangder ur den fulla matningen - inga nya modellanrop.
    print(f"\n{'arm':8} {'delta(n=400) median':>21} {'p95':>11} "
          f"{'delta(full)':>12} {'kvot p95':>9}")
    growth = {}
    rs = np.random.default_rng(C.RANDOM_SEED)
    for arm, spread in spreads.items():
        if spread.size <= 400:
            continue
        sub = [float(spread[rs.choice(spread.size, 400, replace=False)].max())
               for _ in range(500)]
        growth[arm] = {"sub400_median": float(np.median(sub)),
                       "sub400_p95": float(np.percentile(sub, 95)),
                       "full": delta[arm],
                       "ratio_full_over_sub400_p95": delta[arm] / float(
                           np.percentile(sub, 95))}
        g = growth[arm]
        print(f"  {arm:6} {g['sub400_median']:21.3e} {g['sub400_p95']:11.3e} "
              f"{g['full']:12.3e} {g['ratio_full_over_sub400_p95']:8.2f}x")

    out = {"test": "Modellens numeriska spridning (delta for D11)",
           "prereg_commit": PREREG,
           "git_commit": subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                                        capture_output=True, text=True).stdout.strip(),
           "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
           "genome_build": C.GENOME_BUILD, "contains_alphagenome_output": False,
           "measured_on": "naturliga klass 2-karnor", "n_cores": len(cores),
           "configs": [f"{d}/{b}" for d, b in CONFIGS], "n_abl_draws": N_ABL,
           "delta": delta, "delta_sample_growth": growth,
           "spread_percentiles": {a: {"median": float(np.median(v)),
                                      "p95": float(np.percentile(v, 95)),
                                      "p99": float(np.percentile(v, 99)),
                                      "max": float(v.max())}
                                  for a, v in spreads.items()},
           "random_seed": C.RANDOM_SEED}
    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    p = C.RESULTS / f"matprecision_{stamp}.json"
    p.write_text(json.dumps(out, indent=2) + "\n")
    if not args.no_write_delta:
        (ROOT / "data" / "processed" / "delta.json").write_text(
            json.dumps(out, indent=2) + "\n")
    print(f"\nSparat: {p.relative_to(ROOT)}"
          + ("" if args.no_write_delta
             else " och data/processed/delta.json"))
    if args.no_write_delta:
        print("  (--no-write-delta: data/processed/delta.json ar OROR)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
