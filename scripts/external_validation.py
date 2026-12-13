#!/usr/bin/env python3
"""Extern validering mot GSE157398 — annat labb, annan metod, samma genombygge.

Förregistrering: docs/extern_validering_preregistrering.md, commit 4a7f2ba.
Ingen omträning, ingen finjustering. Analysen körs en gång.

Valideringssteget måste passera innan huvudanalysen körs. Faller det rapporteras att
extern validering inte kunde genomföras med denna metod — inte ett negativt resultat
om modellen.

    python scripts/external_validation.py
"""

from __future__ import annotations

import datetime as dt
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from scipy import sparse
from scipy.io import mmread

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from otoswitch import config as C  # noqa: E402
from otoswitch.metrics import bootstrap_ci, log_ratio, norm, spearman  # noqa: E402

sys.path.insert(0, str(ROOT / "scripts"))
from eval_planb import gc_content, predict  # noqa: E402
from train_planb import POPS, SmallCNN  # noqa: E402

EXT = ROOT / "data" / "raw" / "GSE157398"
PREREG = "4a7f2ba"

SPLIT_HC = ["Atoh1", "Pou4f3"]       # delar cellerna
SPLIT_SC = ["Sox2", "Fgfr3"]
VALID_HC = ["Myo6", "Myo7a"]         # validerar delningen, anvands ej for att dela
VALID_SC = ["Lfng", "Hes5"]
TSS_PAD = 5_000                      # fonster kring TSS for markorpoang
EXCLUDE_PAD = 50_000                 # uteslutningszon kring delningsmarkorer
PEAK_WIDTH = 1000                    # modellens indatabredd
RHO_THRESHOLD = 0.25


def tss_mask(peaks: pd.DataFrame, genes: list[str], regions: dict, pad: int) -> np.ndarray:
    """Toppar inom +/-pad fran TSS for nagon av generna. TSS beror pa strand."""
    m = np.zeros(len(peaks), dtype=bool)
    for g in genes:
        r = regions[g]
        lo, hi = r["tss"] - pad, r["tss"] + pad
        m |= (peaks.chrom.values == r["chrom"]) & (peaks.end.values > lo) \
             & (peaks.start.values < hi)
    return m


def main() -> int:
    regions = json.loads((ROOT / "data" / "regions.json").read_text())["genes"]["mm10"]

    peaks = pd.read_csv(EXT / "peaks.bed", sep="\t", header=None,
                        names=["chrom", "start", "end"])
    print(f"laser matris ... ({len(peaks)} toppar)")
    mat = sparse.csr_matrix(mmread(EXT / "matrix.mtx"))
    print(f"matris: {mat.shape[0]} toppar x {mat.shape[1]} celler")
    assert mat.shape[0] == len(peaks), "matris och peaks.bed stammer inte overens"

    per_cell = np.asarray(mat.sum(axis=0)).ravel().astype(float)

    def score(genes: list[str]) -> np.ndarray:
        m = tss_mask(peaks, genes, regions, TSS_PAD)
        raw = np.asarray(mat[m].sum(axis=0)).ravel().astype(float)
        return raw / np.maximum(per_cell, 1)      # djupnormaliserat per cell

    diff = score(SPLIT_HC) - score(SPLIT_SC)
    order = np.argsort(diff)
    third = len(order) // 3
    sc_cells, hc_cells = order[:third], order[-third:]
    print(f"\ndelning: {len(sc_cells)} SC-celler, {len(hc_cells)} HC-celler, "
          f"{len(order) - 2 * third} kastade (mittersta tredjedelen)")

    # ---- VALIDERINGSSTEG ----
    print(f"\n{'=' * 64}\nVALIDERING pa oberoende markorer\n{'=' * 64}")
    checks, ok = {}, True
    for label, genes, expect in (("HC-markorer (Myo6, Myo7a)", VALID_HC, "hc"),
                                 ("SC-markorer (Lfng, Hes5)", VALID_SC, "sc")):
        s = score(genes)
        hc_m, sc_m = float(s[hc_cells].mean()), float(s[sc_cells].mean())
        passed = (hc_m > sc_m) if expect == "hc" else (sc_m > hc_m)
        ok &= passed
        checks[label] = {"hc_group": round(hc_m, 6), "sc_group": round(sc_m, 6),
                         "expected_higher_in": expect, "passed": bool(passed)}
        print(f"  {label:28} HC {hc_m:.5f}  SC {sc_m:.5f}  "
              f"{'PASS' if passed else 'FAIL'}")

    if not ok:
        print("\n  Valideringssteget FALLER. Celltypningen ar inte tillforlitlig.")
        print("  Huvudanalysen kors INTE. Detta ar ett misslyckat verktyg,")
        print("  inte ett negativt resultat om modellen.")
        (C.RESULTS / "external_validation_FAILED.json").write_text(json.dumps(
            {"prereg_commit": PREREG, "cell_typing_validation": checks,
             "main_analysis_run": False}, indent=2) + "\n")
        return 1
    print("\n  Valideringssteget passerar. Huvudanalysen kors.")

    # ---- HUVUDANALYS ----
    excl = tss_mask(peaks, SPLIT_HC + SPLIT_SC, regions, EXCLUDE_PAD)
    pseudo_sc = np.asarray(mat[:, sc_cells].sum(axis=1)).ravel().astype(float)
    pseudo_hc = np.asarray(mat[:, hc_cells].sum(axis=1)).ravel().astype(float)
    keep = (~excl) & ((pseudo_sc > 0) | (pseudo_hc > 0)) \
        & peaks.chrom.str.match(r"^chr([0-9]+|X)$").values
    print(f"\ntoppar: {len(peaks)} totalt, {excl.sum()} uteslutna (cirkularitet), "
          f"{keep.sum()} kvar")

    sel = peaks[keep].copy().reset_index(drop=True)
    centre = (sel.start + sel.end) // 2
    sel["start"], sel["end"] = centre - PEAK_WIDTH // 2, centre + PEAK_WIDTH // 2
    meas = log_ratio(pseudo_sc[keep], pseudo_hc[keep])

    device = "cuda" if torch.cuda.is_available() else "cpu"
    root = ROOT / "results" / "planb"
    models = {"20261122": root / "model_best.pt"}
    for d in sorted(root.glob("seed*")):
        models[d.name.replace("seed", "")] = d / "model_best.pt"

    gc = gc_content(sel)
    rng = np.random.default_rng(C.RANDOM_SEED)
    rows, arms_all = [], {}
    for seed, path in models.items():
        ck = torch.load(path, map_location=device, weights_only=False)
        model = SmallCNN().to(device)
        model.load_state_dict(ck["state_dict"])
        p = predict(model, sel, device)
        i_sc, i_hc = POPS.index("P1SC"), POPS.index("P1HC")
        arms = {
            "huvudsignal": log_ratio(p[:, i_sc], p[:, i_hc]),
            "kontroll_naiv": norm(p[:, i_sc] + p[:, i_hc]),
            "kontroll_fel_kontrast": log_ratio(p[:, POPS.index("P21cSC")],
                                               p[:, POPS.index("P21uSC")]),
            "kontroll_gc": gc,
        }
        arms_all[seed] = {k: spearman(v, meas) for k, v in arms.items()}
        rows.append({"seed": seed, **arms_all[seed]})
        print(f"  fro {seed}: huvudsignal {arms_all[seed]['huvudsignal']:+.4f}")
        if seed == list(models)[0]:
            ci = {k: bootstrap_ci(v, meas, rng) for k, v in arms.items()}

    df = pd.DataFrame(rows)
    perm = meas.copy()
    rng.shuffle(perm)
    rho_perm = spearman(arms["huvudsignal"], perm)

    print(f"\n{'=' * 64}\nEXTERN VALIDERING (n = {len(sel)} toppar)\n{'=' * 64}")
    print(f"{'arm':26} {'medel':>9} {'sd':>8}   CI (fro 1)")
    for k in ("huvudsignal", "kontroll_naiv", "kontroll_fel_kontrast", "kontroll_gc"):
        lo, hi = ci[k]
        print(f"  {k:24} {df[k].mean():+9.4f} {df[k].std(ddof=1):8.4f}   "
              f"[{lo:+.3f}, {hi:+.3f}]")
    print(f"  {'kontroll_permutation':24} {rho_perm:+9.4f}")

    main_lo = ci["huvudsignal"][0]
    crit = {
        "1_celltypning_validerad": True,
        "2_rho_minst_0.25": bool(df.huvudsignal.mean() >= RHO_THRESHOLD),
        "3_slar_alla_kontroller": bool(all(
            main_lo > max(abs(ci[k][0]), abs(ci[k][1]))
            for k in ("kontroll_naiv", "kontroll_fel_kontrast", "kontroll_gc"))
            and main_lo > abs(rho_perm)),
        "4_alla_fron_positiva": bool(df.huvudsignal.min() > 0),
    }
    print(f"\n{'-' * 64}\nForregistrerade kriterier (commit {PREREG}):")
    for k, v in crit.items():
        print(f"  {'PASS' if v else 'FAIL'}  {k}")
    verdict = "GODKAND" if all(crit.values()) else "EJ GODKAND"
    print(f"\n  Extern validering: {verdict}")

    out = {"test": "Extern validering GSE157398", "prereg_commit": PREREG,
           "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
           "genome_build": C.GENOME_BUILD, "contains_alphagenome_output": False,
           "source_lab": "Waldhaus/Wang (annan an traningsdatan: Segil)",
           "n_cells": {"SC": int(len(sc_cells)), "HC": int(len(hc_cells))},
           "n_peaks_total": int(len(peaks)),
           "n_peaks_analysed": int(len(sel)),
           "n_peaks_excluded_circularity": int(excl.sum()),
           # All three filters, so the stored record reconciles without reading the code.
           "n_peaks_excluded_non_canonical": int(
               (~peaks.chrom.str.match(r"^chr([0-9]+|X)$")).sum()),
           "n_peaks_excluded_no_signal": int(
               ((pseudo_sc <= 0) & (pseudo_hc <= 0)).sum()),
           "cell_typing_validation": checks,
           "per_seed": df.round(4).to_dict("records"),
           "ci_seed1": {k: [round(v[0], 4), round(v[1], 4)] for k, v in ci.items()},
           "rho_permutation": round(rho_perm, 4),
           "prereg_criteria": crit, "verdict": verdict}
    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    path = C.RESULTS / f"external_validation_{stamp}.json"
    path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nSparat: {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
