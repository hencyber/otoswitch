#!/usr/bin/env python3
"""Plan B: EN utvärdering på testkromosomerna chr6 och chr18.

Kriterier: docs/planb_plan.md, commit 008ab04. Körs en gång, på en färdig modell som
valts på valideringskromosomerna. Inga trösklar ändras efter utfall.

Operationalisering av kontrollarmen "fel celltyp": AG2 jämfördes mot lever/hjärna, men
Plan B-modellen kan bara de fyra inneröronpopulationerna. Den används därför på en kontrast
som INTE är stödjecell-mot-hårcell, nämligen P21cSC mot P21uSC (koklea mot utrikel vid
samma ålder). Fångar modellen bara "öppet kromatin" ska den kontrasten korrelera lika bra
med SC/HC-facit som huvudsignalen gör.

    python scripts/eval_planb.py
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
from otoswitch import config as C  # noqa: E402
from otoswitch.metrics import bootstrap_ci, log_ratio, norm, spearman  # noqa: E402

sys.path.insert(0, str(ROOT / "scripts"))
from train_planb import GENOME, MATRIX, POPS, SmallCNN, one_hot  # noqa: E402

TEST_CHROMS = ["chr6", "chr18"]
PREREG = "008ab04"
AG2_REFERENCE_RHO = 0.2393   # Test 1, korrigerat fonster


def git_commit() -> str:
    try:
        return subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT,
                              capture_output=True, text=True, check=True).stdout.strip()
    except Exception:
        return "unknown"


def predict(model, df: pd.DataFrame, device: str, batch: int = 256) -> np.ndarray:
    fa = Fasta(str(GENOME), sequence_always_upper=True)
    out = np.zeros((len(df), len(POPS)), dtype=np.float32)
    model.eval()
    with torch.no_grad():
        for i in range(0, len(df), batch):
            chunk = df.iloc[i:i + batch]
            x = np.stack([one_hot(str(fa[r.chrom][r.start:r.end]))
                          for r in chunk.itertuples()])
            out[i:i + len(chunk)] = model(torch.from_numpy(x).to(device)).cpu().numpy()
    return np.expm1(np.clip(out, 0, None))     # tillbaka fran log1p-rymden


def gc_content(df: pd.DataFrame) -> np.ndarray:
    fa = Fasta(str(GENOME), sequence_always_upper=True)
    return np.array([
        (lambda s: (s.count("G") + s.count("C")) / max(len(s), 1))(
            str(fa[r.chrom][r.start:r.end])) for r in df.itertuples()])


def main() -> int:
    ckpt_path = ROOT / "results" / "planb" / "model_best.pt"
    if not ckpt_path.exists():
        print("Ingen tranad modell. Kor scripts/train_planb.py forst.")
        return 1

    device = "cuda" if torch.cuda.is_available() else "cpu"
    ckpt = torch.load(ckpt_path, map_location=device, weights_only=False)
    model = SmallCNN().to(device)
    model.load_state_dict(ckpt["state_dict"])
    print(f"modell laddad (val_loss {ckpt['val_loss']:.4f}) pa {device}")

    mat = pd.read_parquet(MATRIX)
    test = mat[(mat.split == "test") & (mat.chrom.isin(TEST_CHROMS))].reset_index(drop=True)

    # Inklusionsregel som i Test 1: minst en av de jamforda populationerna har signal.
    keep = (test.P1SC > 0) | (test.P1HC > 0)
    test = test[keep].reset_index(drop=True)
    print(f"testfonster med signal: {len(test)}  ({', '.join(TEST_CHROMS)})")

    pred = predict(model, test, device)
    p = {pop: pred[:, i] for i, pop in enumerate(POPS)}

    meas = log_ratio(test.P1SC.to_numpy(), test.P1HC.to_numpy())
    rng = np.random.default_rng(C.RANDOM_SEED)

    arms = {
        "huvudsignal_SC_vs_HC": log_ratio(p["P1SC"], p["P1HC"]),
        "kontroll_naiv_medelaktivitet": norm(p["P1SC"] + p["P1HC"]),
        "kontroll_fel_kontrast_P21c_vs_P21u": log_ratio(p["P21cSC"], p["P21uSC"]),
        "kontroll_sekvens_GC": gc_content(test),
    }

    res = {}
    print(f"\n{'=' * 70}\nPLAN B - UTVARDERING (n = {len(test)} fonster)\n{'=' * 70}")
    for name, x in arms.items():
        lo, hi = bootstrap_ci(x, meas, rng)
        res[name] = {"spearman_rho": round(spearman(x, meas), 4),
                     "ci95": [round(lo, 4), round(hi, 4)]}
        print(f"  {name:38} rho = {res[name]['spearman_rho']:+.4f}  "
              f"[{lo:+.3f}, {hi:+.3f}]")

    perm = meas.copy()
    rng.shuffle(perm)
    res["kontroll_permuterade_etiketter"] = {
        "spearman_rho": round(spearman(arms["huvudsignal_SC_vs_HC"], perm), 4), "ci95": None}
    print(f"  {'kontroll_permuterade_etiketter':38} "
          f"rho = {res['kontroll_permuterade_etiketter']['spearman_rho']:+.4f}")

    main_r = res["huvudsignal_SC_vs_HC"]
    controls = [v for k, v in res.items() if k.startswith("kontroll")]
    crit = {
        "1_rho_minst_0.35": main_r["spearman_rho"] >= 0.35,
        "2_slar_alla_kontrollarmar": all(
            main_r["ci95"][0] > (abs(c["spearman_rho"]) if c["ci95"] is None
                                 else max(abs(c["ci95"][0]), abs(c["ci95"][1])))
            for c in controls),
        # Kriterium 3 kan INTE avgoras har. Forregistreringen kraver jamforelse
        # "pa samma regioner", och 0.2393 kom fran 128 bp-bins i tolv fonster medan
        # detta ar 1000 bp-konsensusfonster over tva kromosomer. Se
        # scripts/compare_headtohead.py, som gor jamforelsen som planen kraver.
        "3_slar_AG2_samma_regioner": None,
    }
    print(f"\n{'-' * 70}\nForregistrerade kriterier (commit {PREREG}):")
    for k, v in crit.items():
        print(f"  {'EJ AVGJORT' if v is None else 'PASS' if v else 'FAIL'}  {k}")
    decided = {k: v for k, v in crit.items() if v is not None}
    verdict = ("DELVIS - kriterium 3 avgors i compare_headtohead.py"
               if all(decided.values()) else "MISSLYCKAD")
    print(f"\n  Plan B: {verdict}")

    out = {"test": "Plan B - utvardering pa chr6/chr18",
           "prereg_commit": PREREG,
           "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
           "git_commit": git_commit(),
           "genome_build": C.GENOME_BUILD,
           "contains_alphagenome_output": False,
           "ag2_reference_rho": AG2_REFERENCE_RHO,
           "model_val_loss": ckpt["val_loss"],
           "test_chroms": TEST_CHROMS,
           "n_windows": int(len(test)),
           "results": res, "prereg_criteria": crit, "verdict": verdict}
    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    path = C.RESULTS / f"planb_eval_{stamp}.json"
    path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nSparat: {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
