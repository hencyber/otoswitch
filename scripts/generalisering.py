#!/usr/bin/env python3
"""Haller finjusteringens vinst mot ANDRA negativa klasser an den tranades mot?

Forregistrering: docs/generalisering_prereg.md (commit 7328a9a).

A  = fryst fortranad ensemble
A' = samma vikter, finjusterade pa M_PERSIST mot K_slump (och INGET annat)

Bada poangsatter sedan samma 530 positiva mot fyra negativa klasser, varav tre aldrig
ingatt i nagon traning. chr6/chr18 rors inte - hela poangen ar att svara pa fragan utan
att spendera testmangden.

    .venv/bin/python -u scripts/generalisering.py --dry-run
    .venv/bin/python -u scripts/generalisering.py
"""

from __future__ import annotations

import argparse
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
    SEEDS,
    TSS_DIST_MIN,
    auroc_from_scores,
    dinuc_shuffle_exact,
    gc_content_seqs,
    load_models,
    load_tss_by_chrom,
    nearest_tss_edge_dist,
    predict_raw_log1p,
    select_m_transient_test,
)
from klassificerare import BATCH, bygg_mangder, folds_per_kromosom, one_hot_t  # noqa: E402
from mal_vs_komposition import N_FOLDS, finjustera, ladda_fortranad  # noqa: E402
from train_orakel_300 import MATRIX, compute_train_channel_weights  # noqa: E402

from otoswitch import config as C  # noqa: E402

PREREG = "7328a9a"
N_BOOT = 2000
G1_MARGINAL = 0.0365          # forregistrerat: halften av +0,0729
REF_VINST = 0.0729            # mal_vs_komposition: 0,8548 - 0,7819
REF_TOLERANS = 0.01           # kontroll av aterskapandet


def git_commit() -> str:
    return subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                          capture_output=True, text=True).stdout.strip()


def parad_vinst(pos_a: np.ndarray, neg_a: np.ndarray, pos_b: np.ndarray,
                neg_b: np.ndarray, rng: np.random.Generator) -> dict:
    """95 %-CI for AUROC(a) - AUROC(b), stratifierad omdragning, samma index for bada."""
    d = np.empty(N_BOOT)
    for i in range(N_BOOT):
        ip = rng.integers(0, len(pos_a), len(pos_a))
        ineg = rng.integers(0, len(neg_a), len(neg_a))
        d[i] = (auroc_from_scores(pos_a[ip], neg_a[ineg])
                - auroc_from_scores(pos_b[ip], neg_b[ineg]))
    return {"auroc_aprim": round(auroc_from_scores(pos_a, neg_a), 4),
            "auroc_a": round(auroc_from_scores(pos_b, neg_b), 4),
            "vinst": round(float(auroc_from_scores(pos_a, neg_a)
                                 - auroc_from_scores(pos_b, neg_b)), 4),
            "ci95": [round(float(np.percentile(d, 2.5)), 4),
                     round(float(np.percentile(d, 97.5)), 4)],
            "korrelation_armar": round(float(np.corrcoef(
                np.r_[pos_a, neg_a], np.r_[pos_b, neg_b])[0, 1]), 4)}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()
    if not torch.cuda.is_available():
        print("AVBRYTER: fortraningen gjordes pa cuda (regel 14.4).")
        return 1
    device = "cuda"
    fa = Fasta(str(GENOME), sequence_always_upper=True)
    tss_by_chrom = load_tss_by_chrom()
    i_p21c = POPS_6.index("P21cSC")
    print(f"Forregistrering {PREREG}   genombygge {C.GENOME_BUILD}   enhet {device}")

    def seqs_for(df: pd.DataFrame) -> list[str]:
        return [str(fa[r.chrom][int(r.start): int(r.end)]).upper()
                for r in df.itertuples(index=False)]

    # Samma mangder och folds som mal_vs_komposition
    persist, slump = bygg_mangder("train", fa, tss_by_chrom,
                                  np.random.default_rng(C.RANDOM_SEED))
    tilldelning = folds_per_kromosom(persist.chrom, N_FOLDS)
    p_seqs, s_seqs = seqs_for(persist), seqs_for(slump)

    # Negativa klasser som ALDRIG ingar i finjusteringen
    mat = pd.read_parquet(MATRIX)
    tr_all = mat[mat.split == "train"].reset_index(drop=True)
    cons = tr_all[~tr_all.is_closed_neg].copy().reset_index(drop=True)
    cs = seqs_for(cons)
    cons["gc"] = gc_content_seqs(cs)
    cons["has_n"] = [x.count("N") > 0 for x in cs]
    cons["tss_edge_dist"] = nearest_tss_edge_dist(cons, tss_by_chrom)
    distal = cons[(cons.tss_edge_dist > TSS_DIST_MIN) & (~cons.has_n)].reset_index(drop=True)
    transient, tier = select_m_transient_test(
        distal, persist["gc"].to_numpy(dtype=float), np.random.default_rng(C.RANDOM_SEED))
    brain = cons[cons.BRAIN_P0_ATAC_valid & (cons.BRAIN_P0_ATAC > 2.0)].reset_index(drop=True)
    dr = np.random.default_rng(C.RANDOM_SEED)
    blandad_seqs = [dinuc_shuffle_exact(s, dr) for s in p_seqs for _ in range(5)]
    blandad_fold = np.repeat([tilldelning.get(str(c), 0) for c in persist.chrom], 5)

    klasser = {
        "K_slump": (s_seqs, np.array([tilldelning.get(str(c), 0) for c in slump.chrom]), True),
        "M_TRANSIENT": (seqs_for(transient),
                        np.array([tilldelning.get(str(c), 0) for c in transient.chrom]), False),
        "K_blandad": (blandad_seqs, blandad_fold, False),
        "BRAIN_open": (seqs_for(brain),
                       np.array([tilldelning.get(str(c), 0) for c in brain.chrom]), False),
    }
    p_fold = np.array([tilldelning.get(str(c), 0) for c in persist.chrom])
    print(f"positiva: {len(p_seqs)}   M_TRANSIENT-niva: {tier}")
    for namn, (sq, fl, sedd) in klasser.items():
        print(f"  {namn:14} n {len(sq):6d}  fold-fordelning "
              f"{[int((fl == f).sum()) for f in range(N_FOLDS)]}  "
              f"{'SEDD i finjustering' if sedd else 'osedd'}")
    if args.dry_run:
        print("\n--dry-run: mangder och folds byggda. Ingen traning.")
        return 0

    rader = pd.concat([persist, slump], ignore_index=True)
    fit_seqs = p_seqs + s_seqs
    fit_fold = np.r_[p_fold, klasser["K_slump"][1]]
    mal6 = rader[POPS_6].to_numpy(dtype=np.float32)
    gilt6 = rader[[f"{p}_valid" for p in POPS_6]].to_numpy(dtype=bool)
    tr_mat = mat[mat.split == "train"]
    w_pos, w_neg = compute_train_channel_weights(
        tr_mat[POPS_6].to_numpy(dtype=np.float32),
        tr_mat[[f"{p}_valid" for p in POPS_6]].to_numpy(dtype=bool))

    def poang_p21c(m, seqs: list[str]) -> np.ndarray:
        ut = np.zeros(len(seqs), dtype=np.float32)
        with torch.no_grad():
            for i in range(0, len(seqs), BATCH):
                o = m(one_hot_t(seqs[i:i + BATCH], device)).cpu().numpy()
                ut[i:i + BATCH] = o[:, i_p21c]
        return ut

    oof_pos = np.zeros(len(p_seqs))
    oof_neg = {k: np.zeros(len(v[0])) for k, v in klasser.items()}
    for f in range(N_FOLDS):
        tr = fit_fold != f
        xs_tr = [fit_seqs[i] for i in np.flatnonzero(tr)]
        print(f"\nfold {f}: finjusterar pa {tr.sum()} fonster (M_PERSIST mot K_slump) ...",
              flush=True)
        seed_pos, seed_neg = [], {k: [] for k in klasser}
        for fro in SEEDS:
            m = ladda_fortranad(fro, len(POPS_6), device)
            m = finjustera(m, xs_tr, mal6[tr], gilt6[tr], binart=False, device=device,
                           fro=fro, w_pos=w_pos, w_neg=w_neg)
            seed_pos.append(poang_p21c(m, [p_seqs[i] for i in np.flatnonzero(p_fold == f)]))
            for namn, (sq, fl, _) in klasser.items():
                idx = np.flatnonzero(fl == f)
                seed_neg[namn].append(poang_p21c(m, [sq[i] for i in idx]))
        oof_pos[p_fold == f] = np.mean(seed_pos, axis=0)
        for namn, (_, fl, _) in klasser.items():
            oof_neg[namn][fl == f] = np.mean(seed_neg[namn], axis=0)

    # Arm A: fryst ensemble
    models = load_models(SEEDS, device)
    a_pos = np.mean([v[:, i_p21c] for v in predict_raw_log1p(models, p_seqs, device).values()],
                    axis=0)
    a_neg = {namn: np.mean([v[:, i_p21c] for v in
                            predict_raw_log1p(models, sq, device).values()], axis=0)
             for namn, (sq, _, _) in klasser.items()}

    res = {}
    print(f"\n{'=' * 78}")
    print(f"{'negativ klass':14} {'sedd':>6} {'A fryst':>9} {'A-prim':>9} "
          f"{'vinst':>9} {'95 %-CI':>22} {'r':>6}")
    for namn, (_, _, sedd) in klasser.items():
        r = parad_vinst(oof_pos, oof_neg[namn], a_pos, a_neg[namn],
                        np.random.default_rng(C.RANDOM_SEED))
        r["sedd_i_finjustering"] = sedd
        res[namn] = r
        print(f"  {namn:14} {'ja' if sedd else 'nej':>4} {r['auroc_a']:9.4f} "
              f"{r['auroc_aprim']:9.4f} {r['vinst']:+9.4f} "
              f"[{r['ci95'][0]:+.4f}; {r['ci95'][1]:+.4f}]  {r['korrelation_armar']:6.3f}")

    ref = res["K_slump"]["vinst"]
    ref_ok = abs(ref - REF_VINST) <= REF_TOLERANS
    print(f"\nkontroll av aterskapandet: vinst mot K_slump {ref:+.4f} mot vantat "
          f"{REF_VINST:+.4f} (tolerans {REF_TOLERANS}) -> "
          f"{'OK' if ref_ok else 'TRASIGT - inget annat galler'}")

    g1 = bool(res["M_TRANSIENT"]["ci95"][0] > 0
              and res["M_TRANSIENT"]["vinst"] >= G1_MARGINAL)
    g2 = bool(res["BRAIN_open"]["ci95"][0] > 0)
    print(f"\n  {'PASS' if g1 else 'FAIL'}  G1 vinst mot M_TRANSIENT >= {G1_MARGINAL} "
          f"och CI utesluter noll")
    print(f"  {'PASS' if g2 else 'FAIL'}  G2 vinst mot BRAIN_open utesluter noll positivt")
    print(f"  (G3 deskriptivt: vinst mot K_blandad {res['K_blandad']['vinst']:+.4f} "
          f"[{res['K_blandad']['ci95'][0]:+.4f}; {res['K_blandad']['ci95'][1]:+.4f}])")

    if not g1:
        slutsats = ("Finjusteringen ar kontrastspecifik - en oppenhetsdetektor. "
                    "Testmangden ska inte spenderas pa den.")
    elif not g2:
        slutsats = ("Vinsten ar reell mot mognadsforvaxlingen men kopt pa "
                    "CNS-exklusivitetens bekostnad.")
    else:
        slutsats = ("Finjusteringen generaliserar over negativa klasser. Forst nu ar en "
                    "forregistrerad provning pa chr6/chr18 motiverad.")
    print(f"\n  Slutsats enligt forregistreringens avsnitt 5: {slutsats}")

    ut = {"test": "Generaliserar finjusteringens vinst till osedda negativa klasser?",
          "prereg_commit": PREREG, "git_commit": git_commit(),
          "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
          "genome_build": C.GENOME_BUILD, "contains_alphagenome_output": False,
          "device": device, "seeds": SEEDS, "n_folds": N_FOLDS, "n_bootstrap": N_BOOT,
          "n_positiva": len(p_seqs), "m_transient_tier": tier,
          "n_per_klass": {k: len(v[0]) for k, v in klasser.items()},
          "aterskapande_kontroll": {"vinst_K_slump": ref, "vantat": REF_VINST,
                                    "tolerans": REF_TOLERANS, "ok": ref_ok},
          "resultat": res,
          "prereg_criteria": {"G1_haller_mot_M_TRANSIENT": g1,
                              "G2_cns_exklusivitet_inte_samre": g2},
          "slutsats": slutsats, "random_seed": C.RANDOM_SEED}
    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    p = C.RESULTS / f"generalisering_{stamp}.json"
    p.write_text(json.dumps(ut, indent=2) + "\n")
    print(f"\nSparat: {p.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
