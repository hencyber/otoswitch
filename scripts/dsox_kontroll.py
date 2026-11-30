#!/usr/bin/env python3
"""Ar kandidaternas dSOX ett SOX-beroende, eller bara fler ablerade baser? Diagnos.

Kandidaterna bar 5 SOX-saten i median; naturliga klass 2-karnor har max 3. Att ablera
5 saten andrar 35 bp, att ablera 1 andrar 7. dSOX ar darfor INTE jamforbart mellan dem -
och D2':s troskel ar hamtad ur de naturligas fordelning.

motivberoende.py hade redan losningen: en delta-slump-arm som andrar lika manga baser pa
positioner UTANFOR traffarna. Jag utelamnade den i generatorn. Detta skript provar
kandidaterna mot den kontroll de borde ha hatt fran borjan.

    python scripts/dsox_kontroll.py [topplista.csv]
"""

from __future__ import annotations

import datetime as dt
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
from designref import CORES_OUT, MOTIF_FRAC_OF_MAX  # noqa: E402
from designref import OUT as REF_JSON  # noqa: E402
from inbaddning import embed, neutral_flank  # noqa: E402
from motivberoende import dinuc_fill, find_hits, pwm_logodds, replace  # noqa: E402
from train_planb import POPS, SmallCNN, one_hot  # noqa: E402

from otoswitch import config as C  # noqa: E402

GENOME = ROOT / "data" / "raw" / "genome" / "mm10.fa"
MODEL = ROOT / "results" / "planb" / "model_best.pt"
MOTIF = ROOT / "data" / "motifs" / "SOX2_MA0143.5.json"
N_DRAW = 5
N_NAT = 150        # naturliga karnor med >=1 sate, som jamforelse


def main() -> int:
    path = Path(sys.argv[1]) if len(sys.argv) > 1 else sorted(
        [f for f in (ROOT / "results" / "ap3").glob("topplista_*.csv")
         if "gfi1" not in f.name])[-1]
    df = pd.read_csv(path)
    rng = np.random.default_rng(C.RANDOM_SEED)
    device = "cuda" if torch.cuda.is_available() else "cpu"

    ck = torch.load(MODEL, map_location=device, weights_only=False)
    model = SmallCNN().to(device)
    model.load_state_dict(ck["state_dict"])
    model.eval()
    i_sc, i_hc = POPS.index("P1SC"), POPS.index("P1HC")
    fa = Fasta(str(GENOME), sequence_always_upper=True)
    flank = neutral_flank(fa, np.random.default_rng(C.RANDOM_SEED))
    ref = json.loads(REF_JSON.read_text())
    assert np.isclose(ref["embedding"]["flank_gc"],
                      sum(flank.count(b) for b in "GC") / len(flank))

    def a1(cores: list[str]) -> np.ndarray:
        emb = [embed(c, "fast_neutral", flank, rng) for c in cores]
        out = np.zeros((len(emb), len(POPS)), dtype=np.float32)
        with torch.no_grad():
            for i in range(0, len(emb), 512):
                x = np.stack([one_hot(s) for s in emb[i:i + 512]])
                out[i:i + x.shape[0]] = model(
                    torch.from_numpy(x).to(device)).cpu().numpy()
        p = np.expm1(np.clip(out, 0, None))
        return np.log2((p[:, i_sc] + 0.01) / (p[:, i_hc] + 0.01))

    lo = pwm_logodds(json.loads(MOTIF.read_text())["pfm"])
    thr = MOTIF_FRAC_OF_MAX * float(lo.max(axis=0).sum())

    def deltas(cores: list[str], label: str) -> dict:
        """dSOX och delta-slump med LIKA MANGA baser, utanfor traffarna."""
        hl = [find_hits(s, lo, thr) for s in cores]
        base = a1(cores)
        rng_a = np.random.default_rng(C.RANDOM_SEED + 1)
        d_sox, d_rand = [], []
        for _ in range(N_DRAW):
            d_sox.append(a1([replace(s, h, rng_a) if h else s
                             for s, h in zip(cores, hl, strict=True)]))
            rand_seqs = []
            for s, h in zip(cores, hl, strict=True):
                nb = sum(b - a for a, b in h)
                occupied = {i for a, b in h for i in range(a, b)}
                free = [i for i in range(len(s)) if i not in occupied]
                if not nb or len(free) < nb:
                    rand_seqs.append(s)
                    continue
                pos = sorted(rng_a.choice(free, nb, replace=False))
                fill = dinuc_fill(nb, rng_a, s)
                t = list(s)
                for k, i in enumerate(pos):
                    t[i] = fill[k]
                rand_seqs.append("".join(t))
            d_rand.append(a1(rand_seqs))
        ds = base - np.mean(np.stack(d_sox), axis=0)
        dr = base - np.mean(np.stack(d_rand), axis=0)
        n_hit = np.array([len(h) for h in hl])
        nb = np.array([sum(b - a for a, b in h) for h in hl])
        print(f"\n{label}  (n={len(cores)})")
        print(f"  saten per karna:   median {np.median(n_hit):.1f}  "
              f"max {n_hit.max()}   ablerade baser: median {np.median(nb):.0f}")
        print(f"  dSOX:              median {np.median(ds):+.4f}")
        print(f"  delta-slump:       median {np.median(dr):+.4f}  "
              f"<- lika manga baser, utanfor saten")
        print(f"  SKILLNAD:          median {np.median(ds - dr):+.4f}")
        return {"n": len(cores), "sites_median": float(np.median(n_hit)),
                "sites_max": int(n_hit.max()), "bases_median": float(np.median(nb)),
                "dsox_median": float(np.median(ds)),
                "drand_median": float(np.median(dr)),
                "difference_median": float(np.median(ds - dr))}

    cand = deltas(df.seq.tolist(), "KANDIDATER")

    nat = pd.read_parquet(CORES_OUT)
    nat = nat[nat.held_out & (nat.n_sox >= 1)]
    pick = rng.choice(len(nat), min(N_NAT, len(nat)), replace=False)
    cores, off = [], (1000 - 300) // 2
    for r in nat.iloc[pick].itertuples():
        mid = (r.start + r.end) // 2
        full = str(fa[r.chrom][mid - 500: mid + 500])
        if len(full) == 1000 and full.count("N") <= 100:
            cores.append(full[off:off + 300])
    natd = deltas(cores, "NATURLIGA med >=1 sate")

    print(f"\n{'-' * 72}")
    print(f"Kandidaternas dSOX ar {cand['dsox_median'] / natd['dsox_median']:.1f}x "
          f"de naturligas, men de ablerar "
          f"{cand['bases_median'] / natd['bases_median']:.1f}x fler baser.")
    print("Skillnaden mot delta-slump ar det jamforbara talet:")
    print(f"  kandidater {cand['difference_median']:+.4f}   "
          f"naturliga {natd['difference_median']:+.4f}")

    out = {"test": "dSOX med delta-slump-kontroll (diagnos)", "ar_kriterium": False,
           "git_commit": subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                                        capture_output=True, text=True).stdout.strip(),
           "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
           "genome_build": C.GENOME_BUILD, "contains_alphagenome_output": False,
           "source": path.name, "n_draws": N_DRAW,
           "candidates": cand, "natural": natd, "random_seed": C.RANDOM_SEED}
    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    (C.RESULTS / f"dsox_kontroll_{stamp}.json").write_text(
        json.dumps(out, indent=2) + "\n")
    print(f"\nSparat: results/dsox_kontroll_{stamp}.json")
    return 0


if __name__ == "__main__":
    sys.exit(main())
