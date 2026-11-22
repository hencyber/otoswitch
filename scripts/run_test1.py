#!/usr/bin/env python3
"""AP1 Test 1: skiljer AlphaGenome 2 stödjecell från hårcell i koklean?

Primärmått (förregistrerat i docs/ap1_analysplan.md):
    Spearman rho mellan predikterad log2(SC/HC) och uppmätt log2(P1SC/P1HC) per bin.

Kontrollarmar körs på exakt samma bins och mått. Inget resultat rapporteras utan dem.

    python scripts/run_test1.py --dry-run     # ett fönster, 4 API-anrop
    python scripts/run_test1.py               # full körning
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import subprocess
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
from otoswitch.metrics import (  # noqa: E402
    beats_control,
    bootstrap_ci,
    log_ratio,
    norm,
    spearman,
)
from otoswitch.predict import Predictor  # noqa: E402

UCSC = "https://api.genome.ucsc.edu"


def enhancer_mask(chrom: str, start: int, end: int) -> np.ndarray:
    """Bins som overlappar nagon kartlagd mus-enhancer ur PNAS 2024 (mm10)."""
    n_bins = (end - start) // C.BIN_SIZE
    mask = np.zeros(n_bins, dtype=float)
    path = ROOT / "data" / "enhancers.json"
    if not path.exists():
        return mask
    for e in json.loads(path.read_text())["enhancers"]:
        if e["species"] != "mouse" or e["chrom"] != chrom:
            continue
        if e["end"] <= start or e["start"] >= end:
            continue
        lo = max(0, (e["start"] - start) // C.BIN_SIZE)
        hi = min(n_bins, int(np.ceil((e["end"] - start) / C.BIN_SIZE)))
        mask[lo:hi] = 1.0
    return mask


def git_commit() -> str:
    try:
        return subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT,
                              capture_output=True, text=True, check=True).stdout.strip()
    except Exception:
        return "unknown"


def chrom_sizes() -> dict[str, int]:
    r = requests.get(f"{UCSC}/list/chromosomes", params={"genome": C.GENOME_BUILD}, timeout=60)
    r.raise_for_status()
    return {k: v for k, v in r.json()["chromosomes"].items()
            if "_" not in k and k not in ("chrM",)}


def gc_per_bin(chrom: str, start: int, end: int) -> np.ndarray:
    """GC-halt per bin. Sekvensbaslinjen - fångar trivial nukleotidstatistik."""
    r = requests.get(f"{UCSC}/getData/sequence",
                     params={"genome": C.GENOME_BUILD, "chrom": chrom,
                             "start": start, "end": end}, timeout=120)
    r.raise_for_status()
    seq = np.frombuffer(r.json()["dna"].upper().encode(), dtype="S1")
    n_bins = (end - start) // C.BIN_SIZE
    seq = seq[: n_bins * C.BIN_SIZE].reshape(n_bins, C.BIN_SIZE)
    return np.isin(seq, [b"G", b"C"]).mean(axis=1)


def build_windows(dry_run: bool) -> list[dict]:
    regions = json.loads((ROOT / "data" / "regions.json").read_text())["genes"][C.GENOME_BUILD]
    half = C.WINDOW // 2
    windows = []

    for gene in C.GENES_B:
        g = regions[gene]
        mid = (g["start"] + g["end"]) // 2
        windows.append({"label": f"gene:{gene}", "set": "B",
                        "chrom": g["chrom"], "start": mid - half, "end": mid + half})
    if dry_run:
        return windows[:1]

    # Regionmängd A: slumpade fönster, fast frö, utan hänsyn till facit.
    rng = np.random.default_rng(C.RANDOM_SEED)
    sizes = chrom_sizes()
    names = sorted(sizes)
    margin = C.RANDOM_MARGIN
    for i in range(8):
        chrom = names[rng.integers(0, len(names))]
        start = int(rng.integers(margin, sizes[chrom] - margin))
        windows.append({"label": f"random:{i}", "set": "A",
                        "chrom": chrom, "start": start - half, "end": start + half})
    return windows


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    predictor = Predictor()
    rng = np.random.default_rng(C.RANDOM_SEED)
    windows = build_windows(args.dry_run)
    print(f"{len(windows)} fönster x {len(C.CONDITIONS)} conditions "
          f"= upp till {len(windows) * len(C.CONDITIONS)} API-anrop (cache räknas av)\n")

    cols: dict[str, list[np.ndarray]] = {k: [] for k in
                                         ["pred_sc", "pred_hc", "pred_liver", "pred_brain",
                                          "meas_sc", "meas_hc", "gc", "enh_mask"]}
    per_window = []

    for w in windows:
        ch, st, en = w["chrom"], w["start"], w["end"]
        print(f"  {w['label']:16} {ch}:{st}-{en} ...", end=" ", flush=True)

        p = {name: predictor.atac(curie, ch, st, en) for name, curie in C.CONDITIONS.items()}
        m_sc = population_signal("P1SC", ch, st, en)
        m_hc = population_signal("P1HC", ch, st, en)
        gc = gc_per_bin(ch, st, en)

        keep = (m_sc > C.MIN_MEASURED_SIGNAL) | (m_hc > C.MIN_MEASURED_SIGNAL)
        enh_mask = enhancer_mask(ch, st, en)
        print(f"{keep.sum()}/{len(keep)} bins med signal")
        if keep.sum() < 20:
            per_window.append({**w, "n_bins": int(keep.sum()), "skipped": True})
            continue

        for key, arr in [("pred_sc", p["SC"]), ("pred_hc", p["HC"]),
                         ("pred_liver", p["LIVER"]), ("pred_brain", p["BRAIN"]),
                         ("meas_sc", m_sc), ("meas_hc", m_hc), ("gc", gc),
                         ("enh_mask", enh_mask)]:
            cols[key].append(arr[keep])

        d_pred = log_ratio(p["SC"][keep], p["HC"][keep])
        d_meas = log_ratio(m_sc[keep], m_hc[keep])
        per_window.append({**w, "n_bins": int(keep.sum()), "skipped": False,
                           "rho": spearman(d_pred, d_meas)})

    data = {k: np.concatenate(v) for k, v in cols.items() if v}
    if not data:
        print("Inga bins passerade inklusionsregeln.")
        return 1

    n = len(data["meas_sc"])
    d_meas = log_ratio(data["meas_sc"], data["meas_hc"])

    arms = {
        "huvudsignal_SC_vs_HC": log_ratio(data["pred_sc"], data["pred_hc"]),
        "kontroll_fel_celltyp_lever_vs_hjarna": log_ratio(data["pred_liver"], data["pred_brain"]),
        "kontroll_naiv_medelaktivitet": norm(data["pred_sc"] + data["pred_hc"]),
        "kontroll_sekvens_GC": data["gc"],
    }

    results = {}
    for name, pred in arms.items():
        rho = spearman(pred, d_meas)
        lo, hi = bootstrap_ci(pred, d_meas, rng)
        results[name] = {"spearman_rho": round(rho, 4),
                         "ci95": [round(lo, 4), round(hi, 4)]}

    # EFTERHANDSANALYS (ej forregistrerad): hur ser signalen ut just vid de nio
    # kartlagda Atoh1-enhancerna? Redovisas separat och far inte paverka Go/No-Go.
    if "enh_mask" in data and data["enh_mask"].any():
        em = data["enh_mask"].astype(bool)
        n_enh = int(em.sum())
        if n_enh >= 20:
            results["efterhand_vid_enhancers"] = {
                "spearman_rho": round(spearman(arms["huvudsignal_SC_vs_HC"][em], d_meas[em]), 4),
                "ci95": [round(v, 4) for v in bootstrap_ci(
                    arms["huvudsignal_SC_vs_HC"][em], d_meas[em], rng)],
                "n_bins": n_enh,
                "forregistrerad": False,
            }

    perm = d_meas.copy()
    rng.shuffle(perm)
    rho_perm = spearman(arms["huvudsignal_SC_vs_HC"], perm)
    results["kontroll_permuterade_etiketter"] = {"spearman_rho": round(rho_perm, 4),
                                                 "ci95": None}

    print(f"\n{'=' * 72}\nTEST 1  (n = {n} bins)\n{'=' * 72}")
    for name, r in results.items():
        ci = f"[{r['ci95'][0]:+.3f}, {r['ci95'][1]:+.3f}]" if r["ci95"] else "(ingen CI)"
        print(f"  {name:42} rho = {r['spearman_rho']:+.4f}  {ci}")

    main_r = results["huvudsignal_SC_vs_HC"]
    controls = [r for k, r in results.items() if k.startswith("kontroll")]
    passes = {
        "rho_minst_0.30": main_r["spearman_rho"] >= 0.30,
        "ci_utesluter_noll": main_r["ci95"][0] > 0,
        "slar_alla_kontroller": all(
            beats_control(tuple(main_r["ci95"]),
                          tuple(c["ci95"]) if c["ci95"] else None,
                          c["spearman_rho"])
            for c in controls),
    }
    print(f"\n{'-' * 72}\nFörregistrerade kriterier:")
    for k, v in passes.items():
        print(f"  {'PASS' if v else 'FAIL'}  {k}")
    verdict = "GO" if all(passes.values()) else "NO-GO"
    print(f"\n  Test 1: {verdict}")

    out = {
        "test": "AP1 Test 1 - SC vs HC",
        "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
        "git_commit": git_commit(),
        "alphagenome_version": predictor.model_version,
        "genome_build": C.GENOME_BUILD,
        "imputation_modes": sorted(predictor.imputation_modes),
        "conditions": C.CONDITIONS,
        "bin_size": C.BIN_SIZE,
        "n_bins_analysed": n,
        "n_api_calls_this_run": predictor.n_api_calls,
        "dry_run": args.dry_run,
        "windows": per_window,
        "results": results,
        "prereg_criteria": passes,
        "verdict": verdict,
    }
    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    path = C.RESULTS / f"ap1_test1_{stamp}.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nSparat: {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
