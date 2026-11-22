#!/usr/bin/env python3
"""Test 4: ar AlphaGenome 2 battre vid regulatoriska element?

Kriterier och konfundkontroll ligger forregistrerade i
docs/ap1_test4_preregistrering.md, commit 577d6f8. Inget har justerats efter utfall.

Aterandvander AG2-cachen fran Test 1 - inga nya API-anrop behovs.

    python scripts/run_test4.py
"""

from __future__ import annotations

import datetime as dt
import json
import sys
from pathlib import Path

import numpy as np
import requests
from dotenv import load_dotenv

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
load_dotenv(ROOT / ".env")

from otoswitch import config as C  # noqa: E402
from otoswitch.measured import population_signal  # noqa: E402
from otoswitch.metrics import bootstrap_ci, log_ratio, norm, spearman  # noqa: E402
from otoswitch.predict import Predictor  # noqa: E402

sys.path.insert(0, str(ROOT / "scripts"))
from run_test1 import build_windows, enhancer_mask, git_commit  # noqa: E402

UCSC = "https://api.genome.ucsc.edu/getData/track"
ENHANCER_LABELS = {"enhD", "enhP"}
PROMOTER_LABELS = {"prom", "K4m3"}
MIN_BINS = 100  # forregistrerat minimikrav i enhancergruppen


def ccre_masks(chrom: str, start: int, end: int) -> dict[str, np.ndarray]:
    """Bins som overlappar ENCODE cCREs, uppdelat pa typ."""
    n_bins = (end - start) // C.BIN_SIZE
    out = {k: np.zeros(n_bins, dtype=bool) for k in ("any", "enhancer", "promoter")}
    r = requests.get(UCSC, params={"genome": C.GENOME_BUILD, "track": "encodeCcreCombined",
                                   "chrom": chrom, "start": start, "end": end}, timeout=120)
    r.raise_for_status()
    for row in r.json().get("encodeCcreCombined", []):
        lo = max(0, (row["chromStart"] - start) // C.BIN_SIZE)
        hi = min(n_bins, int(np.ceil((row["chromEnd"] - start) / C.BIN_SIZE)))
        if hi <= lo:
            continue
        out["any"][lo:hi] = True
        label = row.get("ucscLabel")
        if label in ENHANCER_LABELS:
            out["enhancer"][lo:hi] = True
        elif label in PROMOTER_LABELS:
            out["promoter"][lo:hi] = True
    return out


def arm(pred: np.ndarray, meas: np.ndarray, mask: np.ndarray,
        rng: np.random.Generator) -> dict | None:
    if mask.sum() < 20:
        return None
    lo, hi = bootstrap_ci(pred[mask], meas[mask], rng)
    return {"rho": round(spearman(pred[mask], meas[mask]), 4),
            "ci95": [round(lo, 4), round(hi, 4)], "n_bins": int(mask.sum())}


def main() -> int:
    predictor = Predictor()
    rng = np.random.default_rng(C.RANDOM_SEED)
    windows = build_windows(dry_run=False)

    cols: dict[str, list] = {k: [] for k in
                             ["pred_sc", "pred_hc", "pred_liver", "pred_brain",
                              "meas_sc", "meas_hc", "m_any", "m_enh", "m_prom", "m_pnas"]}

    for w in windows:
        ch, st, en = w["chrom"], w["start"], w["end"]
        print(f"  {w['label']:16} ...", end=" ", flush=True)
        p = {n: predictor.atac(c, ch, st, en) for n, c in C.CONDITIONS.items()}
        m_sc = population_signal("P1SC", ch, st, en)
        m_hc = population_signal("P1HC", ch, st, en)
        keep = (m_sc > C.MIN_MEASURED_SIGNAL) | (m_hc > C.MIN_MEASURED_SIGNAL)
        if keep.sum() < 20:
            print("hoppas (for fa bins)")
            continue
        cc = ccre_masks(ch, st, en)
        print(f"{keep.sum()} bins, {cc['any'][keep].sum()} i cCRE")

        for key, arr in [("pred_sc", p["SC"]), ("pred_hc", p["HC"]),
                         ("pred_liver", p["LIVER"]), ("pred_brain", p["BRAIN"]),
                         ("meas_sc", m_sc), ("meas_hc", m_hc),
                         ("m_any", cc["any"]), ("m_enh", cc["enhancer"]),
                         ("m_prom", cc["promoter"]),
                         ("m_pnas", enhancer_mask(ch, st, en).astype(bool))]:
            cols[key].append(arr[keep])

    d = {k: np.concatenate(v) for k, v in cols.items()}
    main_sig = log_ratio(d["pred_sc"], d["pred_hc"])
    naive = norm(d["pred_sc"] + d["pred_hc"])
    wrong = log_ratio(d["pred_liver"], d["pred_brain"])
    meas = log_ratio(d["meas_sc"], d["meas_hc"])

    groups = {"cCRE (alla)": d["m_any"], "cCRE enhancer": d["m_enh"],
              "cCRE promotor": d["m_prom"], "ovriga bins": ~d["m_any"],
              "PNAS-enhancers": d["m_pnas"]}

    res: dict = {}
    print(f"\n{'=' * 78}\nTEST 4  (n = {len(meas)} bins totalt)\n{'=' * 78}")
    print(f"{'grupp':18} {'n':>6}  {'huvudsignal':>22}  {'naiv':>16}  {'fel celltyp':>10}")
    for name, m in groups.items():
        a_main, a_naive, a_wrong = (arm(x, meas, m, rng) for x in (main_sig, naive, wrong))
        if a_main is None:
            print(f"  {name:18} {int(m.sum()):6}  for fa bins")
            continue
        res[name] = {"huvudsignal": a_main, "naiv": a_naive, "fel_celltyp": a_wrong}
        ci = f"[{a_main['ci95'][0]:+.3f},{a_main['ci95'][1]:+.3f}]"
        print(f"  {name:18} {a_main['n_bins']:6}  {a_main['rho']:+7.4f} {ci:>14}  "
              f"{a_naive['rho']:+8.4f}  {a_wrong['rho']:+10.4f}")

    enh, other = res.get("cCRE enhancer"), res.get("ovriga bins")
    crit = {}
    if enh and other:
        d_rho = []
        for _ in range(C.N_BOOTSTRAP):
            i = rng.integers(0, int(d["m_enh"].sum()), int(d["m_enh"].sum()))
            j = rng.integers(0, int((~d["m_any"]).sum()), int((~d["m_any"]).sum()))
            d_rho.append(spearman(main_sig[d["m_enh"]][i], meas[d["m_enh"]][i])
                         - spearman(main_sig[~d["m_any"]][j], meas[~d["m_any"]][j]))
        d_lo, d_hi = float(np.nanpercentile(d_rho, 2.5)), float(np.nanpercentile(d_rho, 97.5))
        crit = {
            "1_rho_enhancer_minst_0.40": enh["huvudsignal"]["rho"] >= 0.40,
            "2_delta_rho_positiv_ci_utesluter_noll": d_lo > 0,
            "3_slar_naiv_pa_samma_bins": (
                enh["huvudsignal"]["ci95"][0] > enh["naiv"]["ci95"][1]),
            "4_fel_celltyp_stiger_mindre": (
                abs(enh["fel_celltyp"]["rho"]) < abs(enh["huvudsignal"]["rho"]) / 2),
            "n_minst_100": enh["huvudsignal"]["n_bins"] >= MIN_BINS,
        }
        print(f"\n  delta-rho (enhancer - ovriga) = "
              f"{enh['huvudsignal']['rho'] - other['huvudsignal']['rho']:+.4f}  "
              f"CI [{d_lo:+.4f}, {d_hi:+.4f}]")
        print(f"\n{'-' * 78}\nForregistrerade kriterier (commit 577d6f8):")
        for k, v in crit.items():
            print(f"  {'PASS' if v else 'FAIL'}  {k}")

    verdict = ("BEKRAFTAD" if crit and all(crit.values())
               else "EJ BEKRAFTAD" if crit else "EJ GENOMFORBAR")
    print(f"\n  Test 4: {verdict}")

    out = {"test": "AP1 Test 4 - regulatoriska element",
           "prereg_commit": "577d6f8",
           "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
           "git_commit": git_commit(),
           "alphagenome_version": predictor.model_version,
           "genome_build": C.GENOME_BUILD,
           "imputation_modes": sorted(predictor.imputation_modes),
           "ccre_track": "encodeCcreCombined",
           "n_api_calls_this_run": predictor.n_api_calls,
           "groups": res, "prereg_criteria": crit, "verdict": verdict}
    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    path = C.RESULTS / f"ap1_test4_{stamp}.json"
    path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nSparat: {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
