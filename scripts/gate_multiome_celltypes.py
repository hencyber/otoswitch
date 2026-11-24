#!/usr/bin/env python3
"""Grind: gar stodjeceller att identifiera i GSE224563:s multiome vid P1, P8 och P70?

INTE en forregistrerad matning. Detta avgor bara om fragmentfilerna (~5 GB) ar varda
att hamta. Gar stodjeceller inte att identifiera vid P70 finns ingen mognadsaxel att
mata dar, och nedladdningen vore bortkastad (regel 10).

Drivs av GENUTTRYCK, inte tillganglighet. Det ar lardomen fran klustringen:
tillganglighet vid stodjecellsgener diskriminerar inte celltyp i denna vavnad, eftersom
harceller nyligen harstammar fran stodjecellsliknande foregangare - tillganglighet
stangs langsammare an uttryck upphor. Harcellssidan bar separationen (Ocm 47,3x).

    python scripts/gate_multiome_celltypes.py
"""

from __future__ import annotations

import datetime as dt
import json
import subprocess
import sys
import warnings
from pathlib import Path

import numpy as np
import scanpy as sc

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from otoswitch import config as C  # noqa: E402

DATA = ROOT / "data" / "raw" / "GSE224563_multiome"
MIN_CELLS = 50          # minsta antal for att en celltyp ska anses identifierbar
MIN_RATIO = 3.0         # minsta anrikning mot ovriga celler

PANEL = {
    # Harcellssidan bar separationen - terminala markorer forst
    "harcell": ["Ocm", "Slc26a5", "Otof", "Myo15", "Myo6", "Myo7a", "Pou4f3", "Atoh1"],
    "stodjecell": ["Sox2", "Hes5", "Lfng", "Prox1", "Fgfr3", "Sox10", "Cdkn1b"],
    "mesenkym": ["Pou3f4", "Tbx18"],
    "schwann": ["Fabp7", "Mpz"],
}


def main() -> int:
    manifest = json.loads((DATA / "MANIFEST.json").read_text())
    print("Grind: celltypsidentifierbarhet i GSE224563 multiome (genuttryck)\n")
    report = {}

    for key, rec in sorted(manifest.items(), key=lambda kv: kv[1]["stage"]):
        stage = rec["stage"]
        print(f"{'=' * 70}\n{stage}  ({rec['bytes'] / 1048576:.1f} MB)\n{'=' * 70}")
        ad = sc.read_10x_h5(DATA / key, gex_only=False)
        ad.var_names_make_unique()
        mods = sorted(set(ad.var.get("feature_types", []).tolist())) \
            if "feature_types" in ad.var else ["?"]
        print(f"  modaliteter: {mods}")
        print(f"  {ad.n_obs} celler x {ad.n_vars} features")

        gex = ad[:, ad.var.feature_types == "Gene Expression"].copy() \
            if "feature_types" in ad.var else ad
        print(f"  genuttryck: {gex.n_vars} gener")

        sc.pp.normalize_total(gex, target_sum=1e4)
        sc.pp.log1p(gex)
        sc.pp.pca(gex, n_comps=30)
        sc.pp.neighbors(gex, n_neighbors=15, random_state=C.RANDOM_SEED)
        sc.tl.leiden(gex, resolution=0.5, random_state=C.RANDOM_SEED,
                     flavor="igraph", n_iterations=2, directed=False)
        labels = gex.obs["leiden"].astype(str).to_numpy()
        print(f"  {len(set(labels))} kluster")

        present = {k: [g for g in v if g in gex.var_names] for k, v in PANEL.items()}
        missing = {k: [g for g in v if g not in gex.var_names] for k, v in PANEL.items()}
        for k, v in missing.items():
            if v:
                print(f"  saknade {k}-gener: {v}")

        scores = {}
        for k, genes in present.items():
            if not genes:
                continue
            x = gex[:, genes].X
            x = x.toarray() if hasattr(x, "toarray") else np.asarray(x)
            scores[k] = x.mean(axis=1)

        rows = []
        for cl in sorted(set(labels), key=lambda s: int(s)):
            m = labels == cl
            vals = {k: float(v[m].mean()) for k, v in scores.items()}
            best = max(vals, key=vals.get)
            # ~m kan vara tom om klustringen ger ett enda kluster. Da ar en kvot mot
            # "ovriga celler" inte definierad, och float('nan') skulle tysta bli FAIL -
            # ett falskt negativt av precis den sort regel 12 finns for. Vi markerar
            # det i stallet explicit.
            others = v_rest if (v_rest := (~m)).any() else None
            rest = ({k: float(v[others].mean()) for k, v in scores.items()}
                    if others is not None else None)
            ratio = (vals[best] / max(rest[best], 1e-9)) if rest is not None else None
            rows.append({"kluster": cl, "n": int(m.sum()), "annotering": best,
                         "poang": round(vals[best], 4),
                         "ratio_mot_ovriga": (round(ratio, 2)
                                              if ratio is not None else None), **
                         {k: round(v, 4) for k, v in vals.items()}})

        hdr = " ".join(f"{k[:9]:>9}" for k in scores)
        print(f"\n  {'kl':>3} {'n':>6} {hdr}  annotering  kvot")
        for r in rows:
            vals = " ".join(f"{r[k]:9.4f}" for k in scores)
            kv = r["ratio_mot_ovriga"]
            print(f"  {r['kluster']:>3} {r['n']:6} {vals}  {r['annotering']:11} "
                  + (f"{kv:5.2f}" if kv is not None else "  n/a"))

        def best_of(kind: str, rows: list = rows) -> dict | None:
            cand = [r for r in rows if r["annotering"] == kind]
            return max(cand, key=lambda r: r["poang"]) if cand else None

        hc, scl = best_of("harcell"), best_of("stodjecell")

        def identifiable(r: dict | None) -> bool:
            """Ett oberakneligt varde far inte tyst bli ett nej - det ar inte samma sak."""
            return bool(r and r["ratio_mot_ovriga"] is not None
                        and r["n"] >= MIN_CELLS
                        and r["ratio_mot_ovriga"] >= MIN_RATIO)

        def describe(r: dict | None) -> str:
            if r is None:
                return "INGET"
            kv = r["ratio_mot_ovriga"]
            kvt = f"{kv:.2f}x" if kv is not None else "kvot ej berakningsbar"
            return f"{r['kluster']} ({r['n']} celler, {kvt})"

        ok_sc, ok_hc = identifiable(scl), identifiable(hc)
        print(f"\n  stodjecellskluster: {describe(scl)}"
              f"  -> {'OK' if ok_sc else 'EJ'}")
        print(f"  harcellskluster:    {describe(hc)}"
              f"  -> {'OK' if ok_hc else 'EJ'}")

        report[stage] = {"n_cells": int(ad.n_obs), "n_features": int(ad.n_vars),
                         "modalities": mods, "n_genes": int(gex.n_vars),
                         "n_clusters": len(set(labels)), "clusters": rows,
                         "sc_cluster": scl, "hc_cluster": hc,
                         "sc_identifiable": ok_sc, "hc_identifiable": ok_hc,
                         "missing_genes": {k: v for k, v in missing.items() if v}}
        print()

    print(f"{'=' * 70}\nGRIND\n{'=' * 70}")
    print(f"Krav: >= {MIN_CELLS} celler och >= {MIN_RATIO}x anrikning mot ovriga celler.\n")
    print(f"  {'stadium':10} {'stodjecell':>12} {'harcell':>10}")
    for stage, r in report.items():
        print(f"  {stage:10} {'OK' if r['sc_identifiable'] else 'EJ':>12} "
              f"{'OK' if r['hc_identifiable'] else 'EJ':>10}")

    p70 = [s for s in report if s.startswith("P70")]
    gate = all(report[s]["sc_identifiable"] for s in p70) if p70 else False
    print(f"\n  Fragmentfilerna ({'~5 GB'}) ar "
          f"{'VARDA att hamta' if gate else 'INTE motiverade'}: stodjeceller "
          f"{'gar' if gate else 'gar INTE'} att identifiera vid P70.")

    out = {"test": "Grind: celltypsidentifierbarhet i GSE224563 multiome",
           "is_preregistered": False,
           "purpose": "avgora om fragmentfilerna (~5 GB) ar varda att hamta",
           "driven_by": "genuttryck (ej tillganglighet) - se klustring_resultat_v2.md",
           "git_commit": subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                                        capture_output=True, text=True).stdout.strip(),
           "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
           "genome_build": C.GENOME_BUILD, "min_cells": MIN_CELLS,
           "min_ratio": MIN_RATIO, "panel": PANEL, "random_seed": C.RANDOM_SEED,
           "per_stage": report, "gate_passed": gate}
    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    path = C.RESULTS / f"gate_multiome_{stamp}.json"
    path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nSparat: {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
