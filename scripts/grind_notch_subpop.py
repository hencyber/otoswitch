#!/usr/bin/env python3
"""Grind N1/N2: bar GSE310785 fragan? Forregistrering: docs/notch_subpop_prereg.md (9eca0ee).

Tva lardomar fran den forra multiome-grinden (GSE224563, 2026-11-24) ar inbyggda:

  1. Markorerna far INTE vara Notch-mal. Detta ar ett Notch-hamningsexperiment, sa Hes5,
     Hes1, Hey1, Heyl och Lfng undertrycks av behandlingen per konstruktion. Att anvanda
     dem som stodjecellsmarkorer skulle fa CompE-armens stodjeceller att forsvinna som
     artefakt. Projektet har redan gatt pa det med Hes5 vid P70.
  2. Annotering sker pa ABSOLUTA nivaer, inte anrikningskvoter mot ovriga celler. Forra
     gangen blev kvoten meningslos nar alla kluster fick samma etikett.

    .venv/bin/python -u scripts/grind_notch_subpop.py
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
from scipy import stats

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from otoswitch import config as C  # noqa: E402

PREREG = "9eca0ee"
DATA = ROOT / "data" / "raw" / "GSE310785"
N1_MIN_SC = 500           # per behandlingsarm, replikat poolade
N2_MIN_TDC = 100          # konverterande celler i CompE-armen
N2_ALFA = 0.01

# Inga kanoniska Notch-mal bland stodjecellsmarkorerna (forregistreringen avsnitt 2).
PANEL = {
    "stodjecell": ["Sox2", "Sox9", "Slc1a3"],
    "harcell": ["Atoh1", "Pou4f3", "Myo7a", "Myo6"],
    "schwann": ["Mpz"],
    "mesenkym": ["Col1a1"],
}
KONVERTERING = ["Atoh1", "Pou4f3"]


def git_commit() -> str:
    return subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                          capture_output=True, text=True).stdout.strip()


def analysera(path: Path) -> dict:
    ad = sc.read_10x_h5(path, gex_only=False)
    ad.var_names_make_unique()
    gex = ad[:, ad.var.feature_types == "Gene Expression"].copy()
    n_peaks = int((ad.var.feature_types == "Peaks").sum())
    sc.pp.normalize_total(gex, target_sum=1e4)
    sc.pp.log1p(gex)
    sc.pp.pca(gex, n_comps=30)
    sc.pp.neighbors(gex, n_neighbors=15, random_state=C.RANDOM_SEED)
    sc.tl.leiden(gex, resolution=0.5, random_state=C.RANDOM_SEED,
                 flavor="igraph", n_iterations=2, directed=False)
    labels = gex.obs["leiden"].astype(str).to_numpy()

    def medel(gener: list[str]) -> np.ndarray:
        g = [x for x in gener if x in gex.var_names]
        if not g:
            return np.zeros(gex.n_obs)
        x = gex[:, g].X
        return np.asarray(x.toarray() if hasattr(x, "toarray") else x).mean(axis=1)

    poang = {k: medel(v) for k, v in PANEL.items()}
    saknade = {k: [g for g in v if g not in gex.var_names] for k, v in PANEL.items()}

    kluster = []
    etikett = np.empty(len(labels), dtype=object)
    for cl in sorted(set(labels), key=int):
        m = labels == cl
        niva = {k: float(v[m].mean()) for k, v in poang.items()}
        typ = max(niva, key=niva.get)       # ABSOLUT niva, ingen kvot
        etikett[m] = typ
        kluster.append({"kluster": cl, "n": int(m.sum()), "typ": typ,
                        "nivaer": {k: round(v, 4) for k, v in niva.items()}})

    # Konverterande celler: stodjecellsidentitet OCH pasalaget harcellsprogram
    konv = np.ones(gex.n_obs, dtype=bool)
    for g in KONVERTERING:
        if g in gex.var_names:
            x = gex[:, g].X
            konv &= np.asarray(x.toarray() if hasattr(x, "toarray") else x).ravel() > 0
        else:
            konv[:] = False
    sc_mask = etikett == "stodjecell"
    return {"n_celler": int(gex.n_obs), "n_gener": int(gex.n_vars), "n_toppar": n_peaks,
            "n_kluster": len(kluster), "kluster": kluster,
            "saknade_markorer": {k: v for k, v in saknade.items() if v},
            "n_stodjecell": int(sc_mask.sum()),
            "n_konverterande": int((sc_mask & konv).sum()),
            "antal_per_typ": {k: int((etikett == k).sum()) for k in PANEL}}


def main() -> int:
    manifest = json.loads((DATA / "MANIFEST.json").read_text())
    print(f"Forregistrering {PREREG}   genombygge {C.GENOME_BUILD}")
    print("Markorer valda sa att inga ar Notch-mal (avsnitt 2 i forregistreringen)\n")

    per_prov = {}
    for key, rec in sorted(manifest.items()):
        arm = "CompE" if "CompE" in key else "DMSO"
        rep = rec["replicate"]
        namn = f"{arm}_rep{rep}"
        print(f"{namn} ...", flush=True)
        r = analysera(DATA / key)
        r["arm"] = arm
        per_prov[namn] = r
        print(f"  {r['n_celler']} celler, {r['n_toppar']} toppar, "
              f"{r['n_kluster']} kluster")
        print(f"  {r['antal_per_typ']}")
        print(f"  stodjeceller {r['n_stodjecell']}, konverterande "
              f"{r['n_konverterande']}")
        if r["saknade_markorer"]:
            print(f"  SAKNADE markorer: {r['saknade_markorer']}")

    arm_sc = {a: sum(v["n_stodjecell"] for v in per_prov.values() if v["arm"] == a)
              for a in ("CompE", "DMSO")}
    arm_konv = {a: sum(v["n_konverterande"] for v in per_prov.values() if v["arm"] == a)
                for a in ("CompE", "DMSO")}

    print(f"\n{'=' * 64}")
    for a in ("CompE", "DMSO"):
        andel = arm_konv[a] / max(arm_sc[a], 1)
        print(f"  {a:6} stodjeceller {arm_sc[a]:6d}   konverterande {arm_konv[a]:5d} "
              f"({andel:.2%})")

    tab = [[arm_konv["CompE"], arm_sc["CompE"] - arm_konv["CompE"]],
           [arm_konv["DMSO"], arm_sc["DMSO"] - arm_konv["DMSO"]]]
    odds, p = stats.fisher_exact(tab, alternative="greater")
    n1 = bool(min(arm_sc.values()) >= N1_MIN_SC)
    n2 = bool(p < N2_ALFA and arm_konv["CompE"] >= N2_MIN_TDC)
    print(f"\n  Fisher CompE mot DMSO: OR = {odds:.2f}, p = {p:.3e}")
    print(f"\n  {'PASS' if n1 else 'FAIL'}  N1 minst {N1_MIN_SC} stodjeceller per arm")
    print(f"  {'PASS' if n2 else 'FAIL'}  N2 konvertering anrikad i CompE "
          f"(p < {N2_ALFA}) och minst {N2_MIN_TDC} celler")
    utfall = ("GO - datan bar fragan" if (n1 and n2)
              else "FALLER - datan bar inte fragan")
    print(f"\n  Utfall: {utfall}")

    ut = {"test": "Grind N1/N2 for GSE310785", "prereg_commit": PREREG,
          "git_commit": git_commit(),
          "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
          "genome_build": C.GENOME_BUILD, "contains_alphagenome_output": False,
          "panel": PANEL, "konverteringsmarkorer": KONVERTERING,
          "per_prov": per_prov, "per_arm_stodjeceller": arm_sc,
          "per_arm_konverterande": arm_konv,
          "fisher": {"odds": float(odds), "p": float(p), "tabell": tab},
          "prereg_criteria": {"N1_tillrackligt_med_stodjeceller": n1,
                              "N2_konverterande_subpopulation": n2},
          "verdict": utfall, "random_seed": C.RANDOM_SEED}
    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    p_ut = C.RESULTS / f"grind_notch_subpop_{stamp}.json"
    p_ut.write_text(json.dumps(ut, indent=2) + "\n")
    print(f"\nSparat: {p_ut.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
