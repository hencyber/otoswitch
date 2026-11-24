#!/usr/bin/env python3
"""Regel 12-kontroll av del 1:s negativa utfall: ar K2:s FAIL verkligt?

INTE ett forregistrerat kriterium. Detta ar en efterkontroll med ett enda syfte: avgora
om K2 foll pa biologin eller pa min egen bakgrundskonstruktion.

Problemet: K2 matchar bakgrund pa DECIL av P1SC-niva. Bada malregionerna ligger i oversta
decilen, som ar bred (0,10-2,49). Den matchade bakgrunden fick darfor median-P1SC 0,40-0,49
mot malens 2,53-2,90 - alltsa 5-6x svagare regioner. Pa svag signal ar log2-kvoter
instabila (pseudocount 0,01 gor att 0,10 -> 0,001 ger log2 = +3,4), sa bakgrundens
nedgangar kan vara uppblasta av precis den instabilitet matchningen skulle forhindra.

Detta prov anvander KALIBERmatchning i stallet: P1SC inom +/-25 % av malet.

Asymmetrin ar avgorande och avsiktlig: utfallet far bara STARKA ett FAIL, aldrig vanda
det till PASS. Skulle kalibermatchningen visa malet over 95:e percentilen ar slutsatsen
"K2 inte utvarderingsbart som forregistrerat, kraver ny forregistrering" - inte "K2
passerar". Annars vore detta efterhandsraddning, vilket regel 4 finns for att stoppa.

    python scripts/maturity_part1_regel12.py
"""

from __future__ import annotations

import datetime as dt
import json
import subprocess
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from maturity_axis_part1 import RAW, background_pool, load_tss  # noqa: E402

from otoswitch import config as C  # noqa: E402
from otoswitch.maturity import log_change, region_score  # noqa: E402

CALIPER = 0.25          # P1SC inom +/-25 % av malet
BIG_POOL = 120_000
N_DRAW = 200
PREREG_THRESHOLD = 95.0


def main() -> int:
    tss_by_chrom = load_tss()
    tss_sorted = {c: np.sort(np.array([t for _, t in v])) for c, v in tss_by_chrom.items()}
    chrom_sizes = {c: int(max(t for _, t in v)) for c, v in tss_by_chrom.items()}
    enh = [r for r in json.loads((ROOT / "data" / "enhancers.json").read_text())["enhancers"]
           if r["genome_build"] == "mm10" and r.get("enhancer_class") == 2]
    rng = np.random.default_rng(C.RANDOM_SEED)

    print("Regel 12-kontroll: kalibermatchad bakgrund (P1SC +/-25 %)\n")
    rows = []
    for r in enh:
        chrom, length = r["chrom"], r["end"] - r["start"]
        p1 = region_score(RAW, "P1SC", chrom, r["start"], r["end"])
        obs = log_change(p1, region_score(RAW, "P21cSC", chrom, r["start"], r["end"]))
        pool = background_pool(chrom, length, chrom_sizes[chrom], tss_sorted[chrom],
                               rng, BIG_POOL)
        sel = np.flatnonzero((pool["p1sc"] > (1 - CALIPER) * p1)
                             & (pool["p1sc"] < (1 + CALIPER) * p1))
        if len(sel) < 20:
            print(f"{r['id']}: bara {len(sel)} kandidater - for fa, ej bedombart")
            rows.append({"id": r["id"], "evaluable": False, "n_candidates": int(len(sel))})
            continue
        pick = rng.choice(sel, size=min(N_DRAW, len(sel)), replace=False)
        bl = np.array([
            log_change(float(pool["p1sc"][i]),
                       region_score(RAW, "P21cSC", chrom,
                                    int(pool["start"][i]), int(pool["end"][i])))
            for i in pick])
        pct = float((bl < obs).mean() * 100)
        rows.append({"id": r["id"], "evaluable": True,
                     "target_p1sc": p1, "observed_log2_P1_P21c": obs,
                     "n_candidates": int(len(sel)), "n_drawn": int(len(pick)),
                     "background_p1sc_median": float(np.median(pool["p1sc"][pick])),
                     "background_median": float(np.median(bl)),
                     "background_p95": float(np.percentile(bl, 95)),
                     "percentile": pct})
        print(f"{r['id']}: mal P1SC {p1:.4f}, observerat {obs:+.3f}")
        print(f"  bakgrund n={len(sel)} kandidater, P1SC-median "
              f"{np.median(pool['p1sc'][pick]):.4f} (mal {p1:.4f}) - nu verkligt matchad")
        print(f"  bakgrundens log2(P1/P21c): median {np.median(bl):+.3f}, "
              f"p95 {np.percentile(bl, 95):+.3f}")
        print(f"  malets percentil: {pct:.1f}  (forregistrerat krav > {PREREG_THRESHOLD})\n")

    ev = [r for r in rows if r.get("evaluable")]
    still_fails = all(r["percentile"] <= PREREG_THRESHOLD for r in ev) if ev else None
    print("-" * 70)
    if still_fails:
        print("K2:s FAIL star. Bada malregionerna ligger under 95:e percentilen aven med\n"
              "korrekt kalibermatchad bakgrund. Decilmatchningens brist var verklig men\n"
              "andrade inte utfallet - det negativa resultatet ar verifierat.")
    else:
        print("K2 ar INTE utvarderingsbart som forregistrerat: med korrekt matchning\n"
              "hamnar minst en malregion over troskeln. Detta ar inte ett PASS - det\n"
              "kraver en ny forregistrering med kalibermatchning fran borjan.")

    out = {"test": "Regel 12-kontroll av mognadsaxeln del 1",
           "is_preregistered_criterion": False,
           "purpose": "avgora om K2:s FAIL beror pa biologi eller pa bakgrundskonstruktionen",
           "may_only_strengthen_a_fail": True,
           "git_commit": subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                                        capture_output=True, text=True).stdout.strip(),
           "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
           "genome_build": C.GENOME_BUILD, "mark": "H3K4me1",
           "caliper": CALIPER, "pool": BIG_POOL, "random_seed": C.RANDOM_SEED,
           "regions": rows, "k2_fail_confirmed": still_fails}
    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    path = C.RESULTS / f"maturity_part1_regel12_{stamp}.json"
    path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nSparat: {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
