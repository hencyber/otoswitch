#!/usr/bin/env python3
"""Post hoc-diagnos av O1:s fall. Skriven EFTER utfallet och markerad som sadan.

`O1` foll i MOTSATT riktning: pa GSE157398 (annat labb) ger `A_deras` `+0,4697` mot
`B_vart`:s `+0,4472`, parad skillnad `-0,0226` [-0,0331; -0,0125], och frointervallen
overlappar inte. Samtidigt passerade `O3`: pa de undanhallna kromosomerna slar `B` `A`
mot BADA facit (`+0,0193` mot deras, `+0,0451` mot vart).

Battre inom datamangden, samre over labbgransen. Det ar signaturen for att `B` lart sig
nagot datamangdsspecifikt - och forregistreringens felscenario namngav just det:

    "om dess bakgrundssignal lar modellen generell tillganglighet som inte overfor
     till ett annat labbs celltypning"

Testet: var ligger `B`:s underskott? Om det ar koncentrerat dar generell tillganglighet
dominerar - promotorer och GC-rika regioner - stods forklaringen. Ar det jamnt utspritt
ar den inte stodd, och fallet har en annan orsak som da ar okand.

Tva armar, inget kriterium, ingen troskel.

    .venv/bin/python -u scripts/omtraning_diagnos.py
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
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from eval_planb import gc_content, predict  # noqa: E402
from omtraning_eval import ARMAR, FRON, extern_facit, ladda  # noqa: E402
from radata_diagnos import avstand_till_tss  # noqa: E402
from train_planb import POPS  # noqa: E402

from otoswitch import config as C  # noqa: E402
from otoswitch.metrics import log_ratio  # noqa: E402
from otoswitch.spearman_torch import bootstrap_diff, valj_enhet  # noqa: E402

UNDANHALLNA = ["chr3", "chr16"]
PROMOTOR = 2000
DISTAL = 10_000


def git_commit() -> str:
    return subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                          capture_output=True, text=True).stdout.strip()


def main() -> int:
    device = "cuda" if torch.cuda.is_available() else "cpu"
    enhet = valj_enhet()
    rng = np.random.default_rng(C.RANDOM_SEED)

    print("=== GSE157398 ===")
    ext_sel, ext_facit, _ = extern_facit()
    pa = ext_sel.chrom.isin(UNDANHALLNA).to_numpy()
    sel = ext_sel[pa].reset_index(drop=True)
    facit = ext_facit[pa]
    print(f"  toppar pa {'+'.join(UNDANHALLNA)}: {len(sel)}")

    gc = gc_content(sel)
    print("  beraknar avstand till TSS ...", flush=True)
    avst = avstand_till_tss(sel)

    ens = {}
    for arm in ARMAR:
        hs = []
        for fro in FRON:
            mod = ladda(arm, fro, device)
            p = predict(mod, sel, device)
            hs.append(log_ratio(p[:, POPS.index("P1SC")], p[:, POPS.index("P1HC")]))
        ens[arm] = np.mean(hs, axis=0)

    rap = {"test": "Post hoc-diagnos av O1:s fall", "post_hoc": True,
           "kriterium": False, "git_commit": git_commit(),
           "genome_build": C.GENOME_BUILD, "contains_alphagenome_output": False,
           "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
           "n_toppar": int(len(sel)), "skikt": {}}

    def skikt(namn: str, mask: np.ndarray) -> None:
        if mask.sum() < 200:
            print(f"  {namn:34} n {mask.sum()} - for fa")
            return
        ra = float(stats.spearmanr(ens["A_deras"][mask], facit[mask]).statistic)
        rb = float(stats.spearmanr(ens["B_vart"][mask], facit[mask]).statistic)
        d = bootstrap_diff(facit[mask], ens["B_vart"][mask], ens["A_deras"][mask],
                           rng, 400, enhet=enhet)
        lo, hi = (float(x) for x in np.nanpercentile(d, [2.5, 97.5]))
        rap["skikt"][namn] = {"n": int(mask.sum()), "A_deras": round(ra, 4),
                              "B_vart": round(rb, 4),
                              "B_minus_A": round(float(np.nanmean(d)), 4),
                              "ci": [round(lo, 4), round(hi, 4)]}
        print(f"  {namn:34} n {mask.sum():>5}  A {ra:+.4f}  B {rb:+.4f}  "
              f"B-A {np.nanmean(d):+.4f} [{lo:+.4f}, {hi:+.4f}]")

    print("\n=== Var ligger B:s underskott? (negativt = B samre) ===")
    skikt("alla toppar", np.ones(len(sel), dtype=bool))
    skikt("promotornara (<= 2 kb)", avst <= PROMOTOR)
    skikt("distala (> 10 kb)", avst > DISTAL)
    q = np.percentile(gc, [33, 67])
    skikt("GC lag (nedre tredjedel)", gc <= q[0])
    skikt("GC hog (ovre tredjedel)", gc >= q[1])
    skikt("svag kontrast (|facit| < median)",
          np.abs(facit) < np.median(np.abs(facit)))
    skikt("stark kontrast (|facit| >= median)",
          np.abs(facit) >= np.median(np.abs(facit)))

    # Bar B:s prediktion mer generell tillganglighet? Jamfor hur starkt varje arms
    # huvudsignal korrelerar med GC och med promotornarhet - rena proxyer for
    # "oppet i alla celltyper".
    print("\n=== Bar B:s prediktion mer generell tillganglighet? ===")
    naraprox = -avst.astype(float)      # hogre = narmare TSS
    for arm in ARMAR:
        rg = float(stats.spearmanr(ens[arm], gc).statistic)
        rt = float(stats.spearmanr(ens[arm], naraprox).statistic)
        rap.setdefault("generell_tillganglighet", {})[arm] = {
            "rho_mot_GC": round(rg, 4), "rho_mot_TSS_narhet": round(rt, 4)}
        print(f"  {arm:9} rho(huvudsignal, GC) {rg:+.4f}   "
              f"rho(huvudsignal, TSS-narhet) {rt:+.4f}")

    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    sti = C.RESULTS / f"omtraning_diagnos_{stamp}.json"
    sti.write_text(json.dumps(rap, indent=2) + "\n")
    print(f"\nSparat: {sti}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
