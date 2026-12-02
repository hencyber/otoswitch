#!/usr/bin/env python3
"""Varfor nar O3:s K_slump-separation inte 0,85? Kapacitet eller generalisering?

DIAGNOS, inte kriterium. Ingen trosket provas, inget utfall andras, ingen
forregistrering kravs: `orakel_300` star kvar som NO-GO. Syftet ar att veta VAD som
ska atgardas innan nagot forregistreras - att forregistrera en atgard utan att kanna
mekanismen vore att gissa.

Samma mangdkonstruktion som O3 (`select_m_persist_test` + GC-matchad `match_by_gc`),
men speglad pa TRAIN och VAL. Tre punkter ger svaret:

  train  modellen har sett dessa fonster  -> tak for arkitektur och signal
  val    osedda, men ingick aldrig i grinden
  test   0,7474, det uppmatta utfallet (chr6/chr18)

Ligger alla tre nara varandra ar det ett signal-/kapacitetstak, och mer regularisering
hjalper inte. Ar train mycket hogre ar det overanpassning, och da ar atgarden en annan.

chr6 och chr18 ror vi inte: testsiffran lases ur den redan sparade resultatfilen.

    .venv/bin/python -u scripts/diagnos_kslump.py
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
sys.path.insert(0, str(ROOT / "scripts"))

from build_matrix_300 import GENOME, POPS_6  # noqa: E402
from eval_orakel_300 import (  # noqa: E402
    GC_CALIPER,
    N_SLUMP_MULT,
    SEEDS,
    TSS_DIST_MIN,
    auroc_from_scores,
    gc_content_seqs,
    load_models,
    load_tss_by_chrom,
    match_by_gc,
    nearest_tss_edge_dist,
    predict_raw_log1p,
    select_m_persist_test,
)
from train_orakel_300 import MATRIX  # noqa: E402

from otoswitch import config as C  # noqa: E402

TESTKALLA = C.RESULTS / "orakel_300_eval_20261202-150245.json"


def main() -> int:
    if not torch.cuda.is_available():
        print("AVBRYTER: ensemblen ar tranad och utvarderad pa cuda (regel 14.4).")
        return 1
    device = "cuda"
    models = load_models(SEEDS, device)
    fa = Fasta(str(GENOME), sequence_always_upper=True)
    tss_by_chrom = load_tss_by_chrom()
    i_p21c = POPS_6.index("P21cSC")
    mat = pd.read_parquet(MATRIX)

    def seqs_for(df: pd.DataFrame) -> list[str]:
        return [str(fa[r.chrom][int(r.start): int(r.end)]).upper()
                for r in df.itertuples(index=False)]

    ut = {}
    for split in ("train", "val"):
        rng = np.random.default_rng(C.RANDOM_SEED)   # samma fro som O3
        alla = mat[mat.split == split].reset_index(drop=True)
        cons = alla[~alla.is_closed_neg].copy().reset_index(drop=True)
        neg = alla[alla.is_closed_neg].copy().reset_index(drop=True)

        s = seqs_for(cons)
        cons["gc"] = gc_content_seqs(s)
        cons["has_n"] = [x.count("N") > 0 for x in s]
        cons["tss_edge_dist"] = nearest_tss_edge_dist(cons, tss_by_chrom)
        distal = cons[(cons.tss_edge_dist > TSS_DIST_MIN) & (~cons.has_n)].reset_index(drop=True)

        persist, tier = select_m_persist_test(distal)
        p_seqs = seqs_for(persist)
        p_gc = persist["gc"].to_numpy(dtype=float)

        neg["tss_edge_dist"] = nearest_tss_edge_dist(neg, tss_by_chrom)
        d_neg = neg[neg.tss_edge_dist > TSS_DIST_MIN].reset_index(drop=True)
        n_seqs = seqs_for(d_neg)
        d_neg["gc"] = gc_content_seqs(n_seqs)
        slump = match_by_gc(p_gc, d_neg, d_neg["gc"].to_numpy(), GC_CALIPER,
                            rng, ratio=N_SLUMP_MULT)
        if len(slump) < len(persist):
            slump = match_by_gc(p_gc, d_neg, d_neg["gc"].to_numpy(), GC_CALIPER,
                                rng, ratio=1)
        s_seqs = seqs_for(slump)

        pp = predict_raw_log1p(models, p_seqs, device)
        ps = predict_raw_log1p(models, s_seqs, device)
        ens_p = np.mean([pp[k][:, i_p21c] for k in pp], axis=0)
        ens_s = np.mean([ps[k][:, i_p21c] for k in ps], axis=0)

        auroc = auroc_from_scores(ens_p, ens_s)
        per_fro = {str(k): round(auroc_from_scores(pp[k][:, i_p21c], ps[k][:, i_p21c]), 4)
                   for k in pp}
        # Kontroll 1: GC ensamt. Mangderna ar GC-matchade, sa detta ska ligga vid 0,5.
        auroc_gc = auroc_from_scores(p_gc, slump["gc"].to_numpy(dtype=float))
        # Kontroll 2: det UPPMATTA P21cSC. Nara 1,0 per konstruktion - visar bara att
        # mangderna ar de avsedda, inte att modellen kan nagot.
        auroc_uppmatt = auroc_from_scores(persist["P21cSC"].to_numpy(),
                                          slump["P21cSC"].to_numpy())
        ut[split] = {"n_persist": len(persist), "n_slump": len(slump), "tier": tier,
                     "auroc_ensemble": round(auroc, 4), "auroc_per_fro": per_fro,
                     "kontroll_auroc_gc": round(auroc_gc, 4),
                     "kontroll_auroc_uppmatt_P21cSC": round(auroc_uppmatt, 4),
                     "median_pred_persist": round(float(np.median(ens_p)), 4),
                     "median_pred_slump": round(float(np.median(ens_s)), 4)}
        r = ut[split]
        print(f"{split:5}  n {r['n_persist']:4d}/{r['n_slump']:5d}  "
              f"AUROC {r['auroc_ensemble']:.4f}  per fro {list(per_fro.values())}  "
              f"GC-kontroll {r['kontroll_auroc_gc']:.4f}  "
              f"uppmatt {r['kontroll_auroc_uppmatt_P21cSC']:.4f}")

    d = json.loads(TESTKALLA.read_text())
    o3 = d["ensemble"]["O3_SLUMP_OCH_PERSIST"]["vs_K_slump_300"]
    test_auroc = float(o3["auroc"] if isinstance(o3, dict) else o3)
    print(f"test   (ur {TESTKALLA.name}, chr6/chr18 rors inte)      "
          f"AUROC {test_auroc:.4f}")

    spann = max(ut["train"]["auroc_ensemble"], ut["val"]["auroc_ensemble"],
                test_auroc) - min(ut["train"]["auroc_ensemble"],
                                  ut["val"]["auroc_ensemble"], test_auroc)
    print(f"\n  spann train/val/test: {spann:.4f}")
    print("  tolkning: litet spann -> signal-/kapacitetstak (regularisering hjalper inte);"
          "\n            train mycket hogre -> overanpassning")

    out = {"test": "Diagnos: ar K_slump-separationen ett tak eller overanpassning?",
           "ar_diagnos_inte_kriterium": True,
           "git_commit": subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                                        capture_output=True, text=True).stdout.strip(),
           "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
           "genome_build": C.GENOME_BUILD, "contains_alphagenome_output": False,
           "device": device, "seeds": SEEDS,
           "test_auroc_ur_resultatfil": test_auroc, "test_kalla": TESTKALLA.name,
           "splits": ut, "spann": round(float(spann), 4)}
    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    p = C.RESULTS / f"diagnos_kslump_{stamp}.json"
    p.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nSparat: {p.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
