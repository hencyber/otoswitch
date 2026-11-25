#!/usr/bin/env python3
"""Ar exklusivitetssignalen mer an GC-halt? Kriterium G1-G3.

Forregistrering: docs/gc_kontroll_prereg.md, commit 47199c7.

Modellen tranas INTE om. Samma klassificerare utvarderas pa en GC-matchad delmangd dar
GC bar noll information per konstruktion. Faller G2 ska exklusivitetsresultatet dras
tillbaka.

    python scripts/gc_kontroll.py
"""

from __future__ import annotations

import datetime as dt
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from eval_planb import gc_content  # noqa: E402
from exklusivitet import EH, label_strong, predict_scores  # noqa: E402
from train_planb import SmallCNN  # noqa: E402

from otoswitch import config as C  # noqa: E402

PREREG = "47199c7"
MATRIX = ROOT / "data" / "processed" / "peak_matrix_v2.parquet"
CKPT = ROOT / "results" / "exklusivitet" / "model_best.pt"
GC_TOLERANCE = 0.005          # matchning, +/- 0,5 procentenheter
G1_RANGE = (0.45, 0.55)
G2_MIN_AUROC = 0.65
G2_MIN_CI_LOWER = 0.55
G3_GC_WINDOW = 0.02
N_BOOT = 1_000


def auroc_ci(y, s, rng, n=N_BOOT):
    a = float(roc_auc_score(y, s))
    vals = []
    for _ in range(n):
        idx = rng.integers(0, len(y), len(y))
        if len(np.unique(y[idx])) > 1:
            vals.append(roc_auc_score(y[idx], s[idx]))
    return a, float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))


def main() -> int:
    rng = np.random.default_rng(C.RANDOM_SEED)
    device = "cuda" if torch.cuda.is_available() else "cpu"
    ck = torch.load(CKPT, map_location=device, weights_only=False)
    model = SmallCNN(n_out=1).to(device)
    model.load_state_dict(ck["state_dict"])
    print(f"Forregistrering {PREREG}")
    print(f"modell fran epok {ck.get('epoch', '?')}, ej omtranad\n")

    data, thr = label_strong(pd.read_parquet(MATRIX))
    te = data[data.split == "test"].reset_index(drop=True)
    gc = gc_content(te)
    score = predict_scores(model, te, device)
    y = te.label.to_numpy()
    print(f"testmangd: {len(te)} starka toppar, {int(y.sum())} exklusiva "
          f"({y.mean() * 100:.1f} %)")

    a_all, lo_all, hi_all = auroc_ci(y, score, rng)
    g_all, glo, ghi = auroc_ci(y, gc, rng)
    print(f"  omatchat: sekvens {a_all:.4f} [{lo_all:.4f}, {hi_all:.4f}], "
          f"GC {g_all:.4f} [{glo:.4f}, {ghi:.4f}]")

    # ---------------- GC-matchad parning ----------------
    pos = np.flatnonzero(y == 1)
    neg = list(np.flatnonzero(y == 0))
    neg_gc = {i: gc[i] for i in neg}
    used: set[int] = set()
    pairs = []
    for i in rng.permutation(pos):
        best, bestd = None, GC_TOLERANCE
        for j, g in neg_gc.items():
            if j in used:
                continue
            d = abs(g - gc[i])
            if d <= bestd:
                best, bestd = j, d
                if d == 0:
                    break
        if best is not None:
            used.add(best)
            pairs.append((int(i), int(best)))
    idx = np.array([k for p in pairs for k in p])
    ym, sm, gm = y[idx], score[idx], gc[idx]
    print(f"\nGC-matchade par: {len(pairs)}  (av {len(pos)} exklusiva)")
    print(f"  GC-halt: exklusiva median {np.median(gm[ym == 1]):.4f}, "
          f"promiskuosa {np.median(gm[ym == 0]):.4f}, "
          f"max parskillnad {max(abs(gc[a] - gc[b]) for a, b in pairs):.5f}")

    # ---------------- G1: fungerade matchningen? ----------------
    g_m, g_lo, g_hi = auroc_ci(ym, gm, rng)
    g1 = bool(G1_RANGE[0] <= g_m <= G1_RANGE[1])
    print(f"\nG1 GC:s AUROC i matchad mangd i {G1_RANGE}: "
          f"{g_m:.4f} [{g_lo:.4f}, {g_hi:.4f}]  -> {'PASS' if g1 else 'FAIL'}")

    # ---------------- G2: overlever sekvenssignalen? ----------------
    s_m, s_lo, s_hi = auroc_ci(ym, sm, rng)
    g2 = bool(g1 and s_m >= G2_MIN_AUROC and s_lo > G2_MIN_CI_LOWER)
    print(f"G2 sekvens >= {G2_MIN_AUROC} med undre CI > {G2_MIN_CI_LOWER}: "
          f"{s_m:.4f} [{s_lo:.4f}, {s_hi:.4f}]  -> {'PASS' if g2 else 'FAIL'}")
    print(f"   (omatchat var {a_all:.4f}; forlust {a_all - s_m:+.4f})")

    # ---------------- G3: haller de kanoniska elementen? ----------------
    df_eh = pd.DataFrame([{"chrom": c, "start": (a + b) // 2 - 500,
                           "end": (a + b) // 2 + 500} for c, a, b in EH.values()])
    s_eh = predict_scores(model, df_eh, device)
    gc_eh = gc_content(df_eh)
    print(f"\nG3 bland toppar med GC inom +/-{G3_GC_WINDOW} av respektive element:")
    g3_rows = {}
    for (name, _), sc_, g_ in zip(EH.items(), s_eh, gc_eh, strict=True):
        near = np.abs(gc - g_) <= G3_GC_WINDOW
        med = float(np.median(score[near]))
        pct = float((score[near] < sc_).mean() * 100)
        g3_rows[name] = {"score": float(sc_), "gc": float(g_),
                         "n_similar": int(near.sum()), "median_similar": med,
                         "percentile": pct, "over_median": bool(sc_ > med)}
        print(f"  {name}: GC {g_:.4f}, poang {sc_:.4f} mot median {med:.4f} "
              f"bland {int(near.sum())} GC-lika  -> percentil {pct:5.1f}")
    g3 = bool(all(r["over_median"] for r in g3_rows.values()))
    print(f"  G3 -> {'PASS' if g3 else 'FAIL'}")

    crit = {"G1_matchningen_fungerar": g1, "G2_signalen_overlever": g2,
            "G3_kanoniska_haller": g3}
    print(f"\n{'-' * 70}\nForregistrerade kriterier (commit {PREREG}):")
    for k, v in crit.items():
        print(f"  {'PASS' if v else 'FAIL'}  {k}")
    if not g1:
        verdict = "EJ TOLKBART (G1 faller)"
    elif not g2:
        verdict = "DRAS TILLBAKA (signalen var GC i forkladnad)"
    elif all(crit.values()):
        verdict = "SIGNALEN AR MER AN GC"
    else:
        verdict = "DELVIS"
    print(f"\n  Utfall: {verdict}")

    out = {"test": "GC-kontroll av exklusivitetssignalen", "prereg_commit": PREREG,
           "git_commit": subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                                        capture_output=True, text=True).stdout.strip(),
           "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
           "genome_build": C.GENOME_BUILD, "contains_alphagenome_output": False,
           "model_sha256": hashlib.sha256(CKPT.read_bytes()).hexdigest(),
           "model_retrained": False, "strength_threshold": thr,
           "gc_tolerance": GC_TOLERANCE, "n_test": int(len(te)),
           "n_pairs": len(pairs),
           "unmatched": {"sequence": [a_all, lo_all, hi_all],
                         "gc": [g_all, glo, ghi]},
           "matched": {"sequence": [s_m, s_lo, s_hi], "gc": [g_m, g_lo, g_hi]},
           "auroc_loss_from_matching": a_all - s_m,
           "G3": g3_rows, "n_bootstrap": N_BOOT, "random_seed": C.RANDOM_SEED,
           "prereg_criteria": crit, "verdict": verdict}
    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    path = C.RESULTS / f"gc_kontroll_{stamp}.json"
    path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nSparat: {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
