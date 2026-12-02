#!/usr/bin/env python3
"""Hade de fallna kriterierna i orakel_300 nagon chans att avgoras?

Ingen ny korning, ingen modell, ingen GPU: ren aritmetik pa tal som redan ar
inskrivna i results/orakel_300_eval_20261202-150245.json. Fragan ar inte om O1 Arm B
och O3 foll - det gjorde de - utan om utfallet bar information. Ett kriterium vars
upplosning ar grovre an effekten det ska upptacka faller oavsett hur modellen ar.

Projektregel 13: en troskel behover en marginal storre an matprecisionen. Den regeln
har hittills tillampats i efterhand. Detta ar samma rakning gjord framifran.

    python scripts/avgorbarhet.py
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
from otoswitch import config as C  # noqa: E402

KALLA = C.RESULTS / "orakel_300_eval_20261202-150245.json"
Z = 1.959963984540054          # tvasidig 95 %
Z_POWER = 0.8416212335729143   # ensidig 80 % styrka


def halvbredd(ci: list[float]) -> float:
    return (ci[1] - ci[0]) / 2.0


def hanley_mcneil(auc: float, n_pos: int, n_neg: int) -> float:
    """Standardfel for AUROC (Hanley & McNeil 1982, exponentiell approximation)."""
    q1 = auc / (2.0 - auc)
    q2 = 2.0 * auc**2 / (1.0 + auc)
    var = (auc * (1 - auc) + (n_pos - 1) * (q1 - auc**2)
           + (n_neg - 1) * (q2 - auc**2)) / (n_pos * n_neg)
    return float(np.sqrt(var))


def main() -> int:
    d = json.loads(KALLA.read_text())
    o1 = d["ensemble"]["O1_K_HC_REPRO"]
    print(f"Kalla: {KALLA.name}\n")

    # ---- O1 Arm B: hur stor effekt kravdes for att utesluta noll?
    print("O1 Arm B - parad skillnad modell minus naiv")
    arms = {}
    for namn in ("arm_A", "arm_B_300", "arm_B_300_raw_diag"):
        a = o1[namn]
        pd_ = a["paired_diff"]["modell_minus_kontroll_naiv"]
        hb = halvbredd(pd_["ci95"])
        arms[namn] = {"n": a["n"], "diff": pd_["diff"], "halvbredd": hb,
                      "se": hb / Z, "utesluter_noll": pd_["utesluter_noll_positivt"]}
        print(f"  {namn:20} n {a['n']:5d}  effekt {pd_['diff']:+.4f}  "
              f"halvbredd {hb:.4f}  utesluter noll: "
              f"{'ja' if pd_['utesluter_noll_positivt'] else 'NEJ'}")

    # Skalar precisionen som 1/sqrt(n)? Prova den uppmatta Arm B mot Arm B_raw.
    ref = arms["arm_B_300_raw_diag"]
    mal = arms["arm_B_300"]
    forutsagd = ref["halvbredd"] * np.sqrt(ref["n"] / mal["n"])
    print("\n  Kontroll av 1/sqrt(n)-skalning (inget antagande - provas mot utfallet):")
    print(f"    fran n={ref['n']} till n={mal['n']}: forutsagd halvbredd "
          f"{forutsagd:.4f}, uppmatt {mal['halvbredd']:.4f}  "
          f"(kvot {mal['halvbredd'] / forutsagd:.3f})")

    kravd = Z * mal["se"]
    print(f"\n  Vid n = {mal['n']} kravdes en effekt pa minst {kravd:+.4f} for att "
          f"utesluta noll.")
    print(f"  Uppmatt effekt i Arm A (toppankrat): {arms['arm_A']['diff']:+.4f}")
    # Punkt 6 (slumpregioner_resultat.md): marginalen mot naiv HALVERAS utanfor toppar
    # (+0,0884 toppankrat mot +0,0461 slumpat). Det ar projektets egen uppmatta
    # degradering, inte en gissning, och ger den effekt Arm B faktiskt skulle leta efter.
    degradering = 0.0461 / 0.0884
    vantad = arms["arm_A"]["diff"] * degradering
    print(f"  Vantad effekt i Arm B enligt punkt 6:s uppmatta degradering "
          f"({degradering:.3f}x): {vantad:+.4f}")
    print(f"  -> kravet var {kravd / vantad:.2f}x den vantade effekten")

    se_per_sqrt = ref["se"] * np.sqrt(ref["n"])
    n80 = (se_per_sqrt * (Z + Z_POWER) / vantad) ** 2
    andel_repro = mal["n"] / d["n_random_arm_b"]
    print(f"\n  For 80 % styrka vid effekt {vantad:+.4f} kravs n = {n80:.0f} "
          f"reproducerbara fonster.")
    print(f"  Korningen fick {mal['n']} av {d['n_random_arm_b']} slumpfonster "
          f"({andel_repro:.2%}), vilket motsvarar {n80 / andel_repro:,.0f} "
          f"slumpfonster att dra.".replace(",", " "))

    # ---- O3: AUROC pa 46 positiva
    print("\nO3 - AUROC, upplosning vid de faktiska mangdstorlekarna")
    meta = d["o3_sets_meta"]
    o3 = d["ensemble"]["O3_SLUMP_OCH_PERSIST"]
    rader = [("vs_K_slump_300", 0.85, meta["m_persist_n"], meta["k_slump_n"]),
             ("vs_K_blandad_300", 0.80, meta["m_persist_n"], meta["k_blandad_n"]),
             ("vs_M_TRANSIENT_TEST", 0.65, meta["m_persist_n"], meta["m_transient_n"]),
             ("vs_BRAIN_open", 0.70, meta["m_persist_n"], meta["brain_open_n"])]
    o3_ut = []
    for namn, krav, npos, nneg in rader:
        auc = o3.get(namn, {}).get("auroc") if isinstance(o3.get(namn), dict) else o3.get(namn)
        if auc is None:
            continue
        se = hanley_mcneil(float(auc), npos, nneg)
        avstand = (krav - float(auc)) / se
        o3_ut.append({"test": namn, "auroc": float(auc), "krav": krav,
                      "n_pos": npos, "n_neg": nneg, "se": round(se, 4),
                      "standardfel_till_krav": round(avstand, 2)})
        print(f"  {namn:22} AUROC {float(auc):.4f}  krav {krav:.2f}  "
              f"n {npos}/{nneg}  SE {se:.4f}  "
              f"avstand till krav {avstand:+.2f} SE  "
              f"95 %-CI [{float(auc) - Z * se:.3f}; {min(float(auc) + Z * se, 1):.3f}]")

    ut = {"test": "Avgorbarhet hos de fallna kriterierna i orakel_300",
          "kalla": KALLA.name,
          "git_commit": subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                                       capture_output=True, text=True).stdout.strip(),
          "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
          "genome_build": C.GENOME_BUILD, "contains_alphagenome_output": False,
          "ingen_ny_modellkorning": True,
          "O1_arm_B": {"n": mal["n"], "effekt": mal["diff"],
                       "halvbredd": round(mal["halvbredd"], 4),
                       "kravd_effekt_for_att_utesluta_noll": round(kravd, 4),
                       "vantad_effekt_enligt_punkt6": round(vantad, 4),
                       "krav_delat_med_vantat": round(kravd / vantad, 2),
                       "n_for_80_procent_styrka": int(round(n80)),
                       "slumpfonster_som_kravs": int(round(n80 / andel_repro)),
                       "sqrt_n_skalning_kvot": round(mal["halvbredd"] / forutsagd, 3)},
          "O3": o3_ut}
    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    p = C.RESULTS / f"avgorbarhet_{stamp}.json"
    p.write_text(json.dumps(ut, indent=2) + "\n")
    print(f"\nSparat: {p.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
