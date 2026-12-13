#!/usr/bin/env python3
"""Store the data-gate and amendment figures quoted in docs/skaderespons_glia_prereg.md.

Section 1's library depths and replicate concordances, and the counts in amendments 10 and
11, were measured in ad-hoc commands and never stored, so the pre-registration quoted figures
no reader could check. Same defect as elsewhere: computed, printed, not kept.

    .venv/bin/python -u scripts/skaderespons_datagrind.py
"""

from __future__ import annotations

import datetime as dt
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

from skaderespons_glia import (  # noqa: E402
    CTRL,
    DR1_LOG2FC,
    LD_TP,
    LDP00,
    MM10_CHROMS,
    NMDA_TP,
    induktion,
    normalisera,
)

from otoswitch import jsonio  # noqa: E402

PQ = ROOT / "data" / "processed" / "gse135406_mouse.parquet"


def main() -> int:
    df = pd.read_parquet(PQ)
    prov = [c for c in df.columns if c.startswith("mmATAC")]
    d = df[df.chrom.isin(MM10_CHROMS)].reset_index(drop=True)
    M = d[prov].to_numpy(np.float64)
    L = normalisera(M)
    kol = {p: i for i, p in enumerate(prov)}
    kand = (d.peak_type != "promoter").to_numpy()

    # Section 1 describes the deposit, so depth and concordance are measured on all
    # 119,718 peaks, not the canonical-filtered subset the criteria use. Filtering first
    # gives 0.92-6.24 M and r from 0.4983, against the 0.96-6.34 and 0.510 recorded.
    M_alla = df[prov].to_numpy(np.float64)
    L_alla = normalisera(M_alla)
    djup = {p: float(M_alla[:, kol[p]].sum() / 1e6) for p in prov}
    par = [CTRL] + list(NMDA_TP.values()) + [LDP00] + list(LD_TP.values())
    konkordans = {
        f"{a}|{b}": float(np.corrcoef(L_alla[:, kol[a]], L_alla[:, kol[b]])[0, 1])
        for a, b in par
    }

    ctrl_idx = [kol[p] for p in CTRL]
    ctrl_cpm = (M[:, ctrl_idx] / M[:, ctrl_idx].sum(axis=0)[None, :] * 1e6).mean(axis=1)
    poolad, repro, _ = induktion(L, kol, NMDA_TP, DR1_LOG2FC)
    inducerad = (poolad >= DR1_LOG2FC) & repro
    dr1 = inducerad & (ctrl_cpm < float(np.median(ctrl_cpm[kand]))) & kand
    icke = kand & ~inducerad
    tot_ctrl = M[:, ctrl_idx].sum(axis=1)

    tackning = {str(n): int((dr1 & (tot_ctrl >= n)).sum()) for n in (10, 20, 30, 60)}
    tak = int(tot_ctrl[kand & (ctrl_cpm < float(np.median(ctrl_cpm[kand])))].max())

    kant = np.percentile(ctrl_cpm[dr1], [0, 20, 40, 60, 80, 100])
    kvintiler = []
    for i in range(5):
        inom = (ctrl_cpm >= kant[i]) & ((ctrl_cpm < kant[i + 1]) if i < 4
                                        else (ctrl_cpm <= kant[i + 1]))
        kvintiler.append({"n_dr1": int((dr1 & inom).sum()),
                          "n_non_induced": int((icke & inom).sum())})

    print(f"  biblioteksdjup (M): {min(djup.values()):.2f} - {max(djup.values()):.2f}")
    print(f"  replikatkonkordans: {min(konkordans.values()):.4f} - "
          f"{max(konkordans.values()):.4f}")
    print(f"  DR1 kvar vid tackningskrav: {tackning}")
    print(f"  tak pa kontrolltackning under medianen: {tak} las")
    print("  kvintiler (DR1 / icke-inducerade): "
          + ", ".join(f"{q['n_dr1']}/{q['n_non_induced']}" for q in kvintiler))
    # Three figures the pre-registration states; refuse to write if any moved.
    if tak != 28:
        raise SystemExit(f"taket ar {tak}, forregistreringen anger 28")
    if round(min(djup.values()), 2) != 0.96 or round(max(djup.values()), 2) != 6.34:
        raise SystemExit(f"djupspannet stammer inte: {min(djup.values()):.2f}-"
                         f"{max(djup.values()):.2f}, vantade 0.96-6.34")
    if round(min(konkordans.values()), 3) != 0.510:
        raise SystemExit(f"lagsta konkordansen ar {min(konkordans.values()):.4f}, "
                         f"forregistreringen anger 0.510")

    stamp = dt.datetime.now(dt.UTC).strftime("%Y%m%d-%H%M%S")
    out = ROOT / "results" / f"skaderespons_datagrind_{stamp}.json"
    out.write_text(jsonio.dumps({
        "analysis": "skaderespons_datagrind",
        "purpose": ("store the data-gate and amendment figures quoted in the "
                    "pre-registration; they were measured ad hoc and never kept"),
        "prereg": "docs/skaderespons_glia_prereg.md",
        "genome_builds": {"mouse": "mm10/GRCm38"},
        "contains_alphagenome_output": False,
        "git_commit": subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                                     capture_output=True, text=True).stdout.strip(),
        "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
        "measured_on": "all 119,718 deposited peaks (section 1 describes the deposit)",
        "library_depth_millions": djup,
        "depth_ratio_max_over_min": max(djup.values()) / min(djup.values()),
        "replicate_concordance": konkordans,
        "dr1_surviving_coverage_threshold": tackning,
        "max_control_reads_below_median": tak,
        "baseline_quintiles": kvintiler,
    }))
    print(f"\nresultat: {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
