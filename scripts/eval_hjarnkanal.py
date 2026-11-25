#!/usr/bin/env python3
"""Utvardera sexkanalsmodellen: C1, C2, C3.

Forregistrering: docs/hjarnkanal_prereg.md, commit 2b4901f.

C2 kors pa V1-MATRISENS regionmangd, inte v2:s. Referensvardet 0,4255 kommer darifran,
och byter man bade modell och regioner mater man tva saker samtidigt.

    python scripts/eval_hjarnkanal.py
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

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from compare_headtohead import extra_windows  # noqa: E402
from eval_planb import gc_content  # noqa: E402
from train_planb_v2 import POPS, SmallCNN  # noqa: E402

from otoswitch import config as C  # noqa: E402
from otoswitch.metrics import bootstrap_ci, log_ratio, norm, spearman  # noqa: E402

PREREG = "2b4901f"
MATRIX_V1 = ROOT / "data" / "processed" / "peak_matrix.parquet"
MATRIX_V2 = ROOT / "data" / "processed" / "peak_matrix_v2.parquet"
CKPT = ROOT / "results" / "planb_v2" / "model_best.pt"
C2_REFERENCE_CI = (0.3839, 0.4664)
C3_PERCENTILE = 25.0
EH = {"Eh5": ("chr6", 64_910_151, 64_911_247, 2),
      "Eh7": ("chr6", 64_917_064, 64_917_690, 2),
      "Eh1": ("chr6", 64_733_919, 64_735_537, 1),
      "Eh3": ("chr6", 64_822_805, 64_823_797, 1)}


def predict6(model, df: pd.DataFrame, device: str, batch: int = 256) -> np.ndarray:
    """Som eval_planb.predict men med SEX utgangar.

    Den delade `predict` dimensionerar utdata efter v1:s fyra kanaler och ror vi inte -
    flera tidigare skript beror pa den.
    """
    from pyfaidx import Fasta
    from train_planb import one_hot
    fa = Fasta(str(ROOT / "data" / "raw" / "genome" / "mm10.fa"),
               sequence_always_upper=True)
    out = np.zeros((len(df), len(POPS)), dtype=np.float32)
    model.eval()
    with torch.no_grad():
        for i in range(0, len(df), batch):
            chunk = df.iloc[i:i + batch]
            x = np.stack([one_hot(str(fa[r.chrom][r.start:r.end]))
                          for r in chunk.itertuples()])
            out[i:i + len(chunk)] = model(torch.from_numpy(x).to(device)).cpu().numpy()
    return np.expm1(np.clip(out, 0, None))


def main() -> int:
    rng = np.random.default_rng(C.RANDOM_SEED)
    device = "cuda" if torch.cuda.is_available() else "cpu"
    ck = torch.load(CKPT, map_location=device, weights_only=False)
    model = SmallCNN(n_out=len(POPS)).to(device)
    model.load_state_dict(ck["state_dict"])
    i_brain = POPS.index("BRAIN_P0_ATAC")
    i_sc, i_hc = POPS.index("P1SC"), POPS.index("P1HC")
    print(f"Forregistrering {PREREG}\nmodell: {len(POPS)} kanaler pa {device}")
    print(f"kanaler: {POPS}\n")

    # ---------------- C1: fungerar hjarnkanalen? ----------------
    v2 = pd.read_parquet(MATRIX_V2)
    test = v2[v2.split == "test"].reset_index(drop=True)
    print(f"C1 pa undanhallna chr6/chr18: {len(test)} fonster")
    p_test = predict6(model, test, device)
    pred_brain = p_test[:, i_brain]
    meas_brain = test.BRAIN_P0_ATAC.to_numpy()
    keep = (meas_brain > 0) | (pred_brain > 0)
    gc = gc_content(test)

    arms = {
        "hjarnkanalen": pred_brain[keep],
        "kontroll_naiv": norm(p_test[:, i_sc] + p_test[:, i_hc])[keep],
        "kontroll_gc": gc[keep],
    }
    y = meas_brain[keep]
    res_c1, ci_c1 = {}, {}
    for name, x in arms.items():
        res_c1[name] = spearman(x, y)
        ci_c1[name] = bootstrap_ci(x, y, rng)
    perm = y.copy()
    rng.shuffle(perm)
    res_c1["kontroll_permutation"] = spearman(arms["hjarnkanalen"], perm)

    print(f"  {'arm':24} {'rho':>8}   95 %-CI")
    for name in arms:
        lo, hi = ci_c1[name]
        print(f"  {name:24} {res_c1[name]:+8.4f}   [{lo:+.4f}, {hi:+.4f}]")
    print(f"  {'kontroll_permutation':24} {res_c1['kontroll_permutation']:+8.4f}")

    main_lo = ci_c1["hjarnkanalen"][0]
    c1 = bool(all(main_lo > max(abs(ci_c1[k][0]), abs(ci_c1[k][1]))
                  for k in ("kontroll_naiv", "kontroll_gc"))
              and main_lo > abs(res_c1["kontroll_permutation"]))
    print(f"  C1 -> {'PASS' if c1 else 'FAIL'}")

    # ---------------- C2: ingen degradering ----------------
    print("\nC2 pa v1-matrisens referensmangd ...")
    v1 = pd.read_parquet(MATRIX_V1)
    regions = json.loads((ROOT / "data" / "regions.json").read_text())["genes"]["mm10"]
    win = []
    for gene in ("Atoh1", "Pou4f3"):
        g = regions[gene]
        mid = (g["start"] + g["end"]) // 2
        win.append((gene, g["chrom"], mid - C.WINDOW // 2, mid + C.WINDOW // 2))
    sizes = {}
    for line in (ROOT / "data" / "raw" / "genome"
                 / "mm10.chrom.sizes").read_text().splitlines():
        k, v = line.split("\t")
        sizes[k] = int(v)
    win += extra_windows(win, sizes)

    frames = []
    for _gene, chrom, st, en in win:
        sub = v1[(v1.chrom == chrom) & (v1.start >= st) & (v1.end <= en)
                 & (v1.split == "test")].copy()
        sub = sub[(sub.P1SC > 0) | (sub.P1HC > 0)]
        if len(sub) >= 10:
            frames.append(sub)
    ref = pd.concat(frames, ignore_index=True)
    p_ref = predict6(model, ref, device)
    rho_c2 = spearman(log_ratio(p_ref[:, i_sc], p_ref[:, i_hc]),
                      log_ratio(ref.P1SC.to_numpy(), ref.P1HC.to_numpy()))
    lo2, hi2 = bootstrap_ci(log_ratio(p_ref[:, i_sc], p_ref[:, i_hc]),
                            log_ratio(ref.P1SC.to_numpy(), ref.P1HC.to_numpy()), rng)
    c2 = bool(C2_REFERENCE_CI[0] <= rho_c2 <= C2_REFERENCE_CI[1])
    print(f"  {len(ref)} fonster (referensen hade 1 809)")
    print(f"  rho = {rho_c2:+.4f} [{lo2:+.4f}, {hi2:+.4f}]  "
          f"krav {C2_REFERENCE_CI}  -> {'PASS' if c2 else 'FAIL'}")

    # ---------------- C3: kontrollvardet aterskapas ----------------
    print("\nC3 vid enhancerna ...")
    thr = float(np.percentile(pred_brain, C3_PERCENTILE))
    df_eh = pd.DataFrame([{"chrom": c, "start": (a + b) // 2 - 500,
                           "end": (a + b) // 2 + 500} for c, a, b, _ in EH.values()])
    p_eh = predict6(model, df_eh, device)
    print(f"  25:e percentilen av predikterad hjarn-ATAC i testmangden: {thr:.4f}")
    print(f"  {'element':8} {'klass':6} {'hjarna':>9} {'P1SC':>9} "
          f"{'log2 SC/hjarna':>15} {'under p25':>10}")
    c3_rows = {}
    for (name, (_c, _a, _b, kl)), row in zip(EH.items(), p_eh, strict=True):
        br, sc_ = float(row[i_brain]), float(row[i_sc])
        l2 = float(np.log2((sc_ + 0.01) / (br + 0.01)))
        under = bool(br < thr)
        c3_rows[name] = {"klass": kl, "brain": br, "p1sc": sc_,
                         "log2_sc_over_brain": l2, "under_p25": under}
        print(f"  {name:8} {kl:6} {br:9.4f} {sc_:9.4f} {l2:15.3f} "
              f"{'JA' if under else 'nej':>10}")
    c3 = bool(all(c3_rows[n]["under_p25"] and c3_rows[n]["log2_sc_over_brain"] > 0
                  for n in ("Eh5", "Eh7")))
    print(f"  C3 -> {'PASS' if c3 else 'FAIL'}")

    crit = {"C1_hjarnkanalen_fungerar": c1, "C2_ingen_degradering": c2,
            "C3_kontrollvardet": c3}
    print(f"\n{'-' * 70}\nForregistrerade kriterier (commit {PREREG}):")
    for k, v in crit.items():
        print(f"  {'PASS' if v else 'FAIL'}  {k}")
    if all(crit.values()):
        verdict = "CNS-GRINDEN PASSERAD"
    elif c1 and c3:
        verdict = "DELVIS (CNS fungerar men celltypsaxeln degraderad)"
    else:
        verdict = "NO-GO (CNS kan inte forutsagas)"
    print(f"\n  Utfall: {verdict}")

    out = {"test": "Sexkanalsmodell med CNS", "prereg_commit": PREREG,
           "git_commit": subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                                        capture_output=True, text=True).stdout.strip(),
           "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
           "genome_build": C.GENOME_BUILD, "contains_alphagenome_output": False,
           "populations": POPS,
           "model_sha256": hashlib.sha256(CKPT.read_bytes()).hexdigest(),
           "n_test_windows": int(len(test)), "n_c1_used": int(keep.sum()),
           "C1": {"rho": res_c1, "ci95": {k: [round(v[0], 4), round(v[1], 4)]
                                          for k, v in ci_c1.items()}},
           "C2": {"n_windows": int(len(ref)), "rho": rho_c2,
                  "ci95": [lo2, hi2], "reference_ci": list(C2_REFERENCE_CI)},
           "C3": {"p25_threshold": thr, "elements": c3_rows},
           "random_seed": C.RANDOM_SEED,
           "prereg_criteria": crit, "verdict": verdict}
    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    path = C.RESULTS / f"hjarnkanal_{stamp}.json"
    path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nSparat: {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
