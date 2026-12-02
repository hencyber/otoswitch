#!/usr/bin/env python3
"""Ar K_slump-taket malvariabeln eller sekvensen? Forregistrering: docs/klassificerare_prereg.md.

Samma arkitektur som orakel_300 (SmallCNN300), samma sekvenser, samma mangder. Enda
skillnaden ar utgangen och forlusten: en kanal med BCEWithLogitsLoss pa exakt den
diskriminering O3 mater, i stallet for sexkanalig regression pa log1p-signal.

Kromosomhallna folds inom train. chr6/chr18 rors inte. chr9/chr13 (val) rapporteras som
bekraftelse utan pass/fail - forregistreringen avsnitt 3 visar att val inte kan avgora
fragan (minsta upptackbara skillnad +0,100).

Forstarkning: omvand komplementstrang (RC_PROB), som bevarar etiketten. Dinukleotid-
blandning anvands INTE som forstarkning har - den skulle vanda etiketten pa en positiv
sekvens. Den ingar i stallet som kontrollarm.

    .venv/bin/python -u scripts/klassificerare.py --dry-run
    .venv/bin/python -u scripts/klassificerare.py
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
from torch import nn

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
    dinuc_shuffle_exact,
    gc_content_seqs,
    load_models,
    load_tss_by_chrom,
    match_by_gc,
    nearest_tss_edge_dist,
    predict_raw_log1p,
    select_m_persist_test,
)
from train_orakel_300 import MATRIX, RC_PROB, SEQ_LEN, SmallCNN300  # noqa: E402

from otoswitch import config as C  # noqa: E402
from otoswitch import encoding  # noqa: E402

PREREG = "1d5aea5"
N_FOLDS = 4
EPOCHS = 15
BATCH = 256
LR = 1e-3
WEIGHT_DECAY = 1e-2
N_BOOT = 2000
K1_MARGINAL = 0.05      # forregistrerat
K2_AUROC = 0.85         # forregistrerat
K2_UNDRE = 0.82         # forregistrerat
Z = 1.959963984540054


def git_commit() -> str:
    return subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                          capture_output=True, text=True).stdout.strip()


def bygg_mangder(split: str, fa: Fasta, tss_by_chrom: dict,
                 rng: np.random.Generator) -> tuple[pd.DataFrame, pd.DataFrame]:
    """O3:s mangdkonstruktion, speglad pa valfri split."""
    mat = pd.read_parquet(MATRIX)
    alla = mat[mat.split == split].reset_index(drop=True)
    cons = alla[~alla.is_closed_neg].copy().reset_index(drop=True)
    neg = alla[alla.is_closed_neg].copy().reset_index(drop=True)

    def seqs_for(df: pd.DataFrame) -> list[str]:
        return [str(fa[r.chrom][int(r.start): int(r.end)]).upper()
                for r in df.itertuples(index=False)]

    s = seqs_for(cons)
    cons["gc"] = gc_content_seqs(s)
    cons["has_n"] = [x.count("N") > 0 for x in s]
    cons["tss_edge_dist"] = nearest_tss_edge_dist(cons, tss_by_chrom)
    distal = cons[(cons.tss_edge_dist > TSS_DIST_MIN) & (~cons.has_n)].reset_index(drop=True)
    persist, _ = select_m_persist_test(distal)

    neg["tss_edge_dist"] = nearest_tss_edge_dist(neg, tss_by_chrom)
    d_neg = neg[neg.tss_edge_dist > TSS_DIST_MIN].reset_index(drop=True)
    d_neg["gc"] = gc_content_seqs(seqs_for(d_neg))
    slump = match_by_gc(persist["gc"].to_numpy(dtype=float), d_neg,
                        d_neg["gc"].to_numpy(), GC_CALIPER, rng, ratio=N_SLUMP_MULT)
    if len(slump) < len(persist):
        slump = match_by_gc(persist["gc"].to_numpy(dtype=float), d_neg,
                            d_neg["gc"].to_numpy(), GC_CALIPER, rng, ratio=1)
    return persist, slump


def folds_per_kromosom(positiva: pd.Series, n_folds: int) -> dict[str, int]:
    """Girig balansering: flest positiva forst, till den fold som har minst.

    Deterministiskt, inget fro - samma indelning varje korning.
    """
    antal = positiva.value_counts().sort_values(ascending=False)
    last = [0] * n_folds
    ut: dict[str, int] = {}
    for chrom, n in antal.items():
        i = int(np.argmin(last))
        ut[str(chrom)] = i
        last[i] += int(n)
    return ut


def one_hot_t(seqs: list[str], device: str) -> torch.Tensor:
    return torch.from_numpy(encoding.one_hot_batch(seqs, seq_len=SEQ_LEN)).to(device)


def rc_batch(x: torch.Tensor) -> torch.Tensor:
    """Omvand komplementstrang: vand baspar-axeln och positionsaxeln."""
    return torch.flip(x, dims=[1, 2])


def trana_fold(xs: list[str], y: np.ndarray, device: str, fro: int) -> SmallCNN300:
    torch.manual_seed(fro)
    model = SmallCNN300(n_out=1).to(device)
    pos_w = torch.tensor([(y == 0).sum() / max((y == 1).sum(), 1)],
                         dtype=torch.float32, device=device)
    krit = nn.BCEWithLogitsLoss(pos_weight=pos_w)
    opt = torch.optim.AdamW(model.parameters(), lr=LR, weight_decay=WEIGHT_DECAY)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=EPOCHS)
    yt = torch.from_numpy(y.astype(np.float32)).to(device)
    g = torch.Generator(device="cpu").manual_seed(fro)
    model.train()
    for _ in range(EPOCHS):
        perm = torch.randperm(len(xs), generator=g).numpy()
        for i in range(0, len(perm), BATCH):
            idx = perm[i:i + BATCH]
            xb = one_hot_t([xs[j] for j in idx], device)
            flip = torch.rand(len(idx), generator=g) < RC_PROB
            if flip.any():
                xb[flip.to(device)] = rc_batch(xb[flip.to(device)])
            opt.zero_grad()
            loss = krit(model(xb).squeeze(1), yt[idx])
            loss.backward()
            opt.step()
        sched.step()
    model.eval()
    return model


def poangsatt(model: SmallCNN300, xs: list[str], device: str) -> np.ndarray:
    ut = np.zeros(len(xs), dtype=np.float32)
    with torch.no_grad():
        for i in range(0, len(xs), BATCH):
            ut[i:i + BATCH] = model(one_hot_t(xs[i:i + BATCH], device)).squeeze(1).cpu().numpy()
    return ut


def parad_auroc_ci(pos_a: np.ndarray, neg_a: np.ndarray,
                   pos_b: np.ndarray, neg_b: np.ndarray,
                   rng: np.random.Generator) -> tuple[float, float, float]:
    """95 %-CI for AUROC(a) - AUROC(b), stratifierad omdragning, SAMMA index for bada."""
    d = np.empty(N_BOOT)
    for i in range(N_BOOT):
        ip = rng.integers(0, len(pos_a), len(pos_a))
        ineg = rng.integers(0, len(neg_a), len(neg_a))
        d[i] = (auroc_from_scores(pos_a[ip], neg_a[ineg])
                - auroc_from_scores(pos_b[ip], neg_b[ineg]))
    obs = auroc_from_scores(pos_a, neg_a) - auroc_from_scores(pos_b, neg_b)
    return float(np.percentile(d, 2.5)), float(np.percentile(d, 97.5)), float(obs)


def auroc_ci(pos: np.ndarray, neg: np.ndarray,
             rng: np.random.Generator) -> tuple[float, float]:
    v = np.empty(N_BOOT)
    for i in range(N_BOOT):
        v[i] = auroc_from_scores(pos[rng.integers(0, len(pos), len(pos))],
                                 neg[rng.integers(0, len(neg), len(neg))])
    return float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true",
                    help="bygg mangder och kontrollera filer, trana inte")
    args = ap.parse_args()

    if not torch.cuda.is_available():
        print("AVBRYTER: ensemblen ar tranad och utvarderad pa cuda (regel 14.4).")
        return 1
    device = "cuda"
    fa = Fasta(str(GENOME), sequence_always_upper=True)
    tss_by_chrom = load_tss_by_chrom()
    i_p21c = POPS_6.index("P21cSC")

    print(f"Forregistrering {PREREG}   genombygge {C.GENOME_BUILD}   enhet {device}")
    persist, slump = bygg_mangder("train", fa, tss_by_chrom,
                                  np.random.default_rng(C.RANDOM_SEED))
    print(f"train: {len(persist)} positiva, {len(slump)} GC-matchade negativa")

    tilldelning = folds_per_kromosom(persist.chrom, N_FOLDS)
    print("foldindelning (kromosom -> fold):")
    for f in range(N_FOLDS):
        kr = sorted(k for k, v in tilldelning.items() if v == f)
        npos = int((persist.chrom.map(tilldelning) == f).sum())
        print(f"  fold {f}: {npos:4d} positiva   {' '.join(kr)}")

    if args.dry_run:
        print("\n--dry-run: mangder byggda, ingen traning.")
        return 0

    def seqs_for(df: pd.DataFrame) -> list[str]:
        return [str(fa[r.chrom][int(r.start): int(r.end)]).upper()
                for r in df.itertuples(index=False)]

    p_seqs, s_seqs = seqs_for(persist), seqs_for(slump)
    alla_seqs = p_seqs + s_seqs
    y = np.concatenate([np.ones(len(p_seqs)), np.zeros(len(s_seqs))])
    chrom = np.concatenate([persist.chrom.to_numpy(), slump.chrom.to_numpy()])
    fold = np.array([tilldelning.get(str(c), 0) for c in chrom])

    oof = np.full(len(alla_seqs), np.nan, dtype=np.float32)
    for f in range(N_FOLDS):
        tr = fold != f
        te = ~tr
        print(f"\nfold {f}: tranar pa {tr.sum()} fonster, poangsatter {te.sum()} ...",
              flush=True)
        m = trana_fold([alla_seqs[i] for i in np.flatnonzero(tr)], y[tr], device,
                       fro=C.RANDOM_SEED + f)
        oof[te] = poangsatt(m, [alla_seqs[i] for i in np.flatnonzero(te)], device)
    assert not np.isnan(oof).any(), "out-of-fold-poang saknas for nagot fonster"

    pos_k, neg_k = oof[y == 1], oof[y == 0]
    auroc_k = auroc_from_scores(pos_k, neg_k)

    # Jamforelsearm: ensemblens pred_P21cSC pa SAMMA fonster
    models = load_models(SEEDS, device)
    pp = predict_raw_log1p(models, p_seqs, device)
    ps = predict_raw_log1p(models, s_seqs, device)
    pos_e = np.mean([pp[k][:, i_p21c] for k in pp], axis=0)
    neg_e = np.mean([ps[k][:, i_p21c] for k in ps], axis=0)
    auroc_e = auroc_from_scores(pos_e, neg_e)

    lo_d, hi_d, diff = parad_auroc_ci(pos_k, neg_k, pos_e, neg_e,
                                      np.random.default_rng(C.RANDOM_SEED))
    lo_k, hi_k = auroc_ci(pos_k, neg_k, np.random.default_rng(C.RANDOM_SEED))

    print(f"\n{'=' * 68}")
    print(f"  klassificerare (out-of-fold)  AUROC {auroc_k:.4f}  "
          f"[{lo_k:.4f}; {hi_k:.4f}]")
    print(f"  ensemble pred_P21cSC          AUROC {auroc_e:.4f}")
    print(f"  parad skillnad                {diff:+.4f}  [{lo_d:+.4f}; {hi_d:+.4f}]")

    # Kontrollarmar
    print("\nkontrollarmar (samma out-of-fold-mangd):")
    gc_auroc = auroc_from_scores(persist["gc"].to_numpy(dtype=float),
                                 slump["gc"].to_numpy(dtype=float))
    perm = oof.copy()
    np.random.default_rng(C.RANDOM_SEED).shuffle(perm)
    perm_auroc = auroc_from_scores(perm[y == 1], perm[y == 0])
    dr = np.random.default_rng(C.RANDOM_SEED)
    m_sist = trana_fold([alla_seqs[i] for i in np.flatnonzero(fold != 0)],
                        y[fold != 0], device, fro=C.RANDOM_SEED)
    bl_pos = poangsatt(m_sist, [dinuc_shuffle_exact(s, dr) for s in p_seqs], device)
    bl_neg = poangsatt(m_sist, [dinuc_shuffle_exact(s, dr) for s in s_seqs], device)
    bl_auroc = auroc_from_scores(bl_pos, bl_neg)
    print(f"  GC ensamt                     AUROC {gc_auroc:.4f}  (ska ligga vid 0,50)")
    print(f"  permuterade etiketter         AUROC {perm_auroc:.4f}  (ska ligga vid 0,50)")
    print(f"  dinukleotidblandad sekvens    AUROC {bl_auroc:.4f}  (ska falla mot 0,50)")

    # val: bekraftelse, inget pass/fail (forregistreringen avsnitt 3)
    v_persist, v_slump = bygg_mangder("val", fa, tss_by_chrom,
                                      np.random.default_rng(C.RANDOM_SEED))
    vp, vs = seqs_for(v_persist), seqs_for(v_slump)
    m_full = trana_fold(alla_seqs, y, device, fro=C.RANDOM_SEED)
    val_auroc = auroc_from_scores(poangsatt(m_full, vp, device),
                                  poangsatt(m_full, vs, device))
    print(f"\nval (bekraftelse, ej kriterium): n {len(vp)}/{len(vs)}  "
          f"AUROC {val_auroc:.4f}")

    k1 = bool(lo_d > 0 and diff >= K1_MARGINAL)
    k2 = bool(auroc_k >= K2_AUROC and lo_k > K2_UNDRE)
    print(f"\n{'-' * 68}")
    print(f"  {'PASS' if k1 else 'FAIL'}  K1 parad forbattring >= {K1_MARGINAL} "
          f"och CI utesluter noll")
    print(f"  {'PASS' if k2 else 'FAIL'}  K2 AUROC >= {K2_AUROC} och undre CI > {K2_UNDRE}")
    if k1 and k2:
        slutsats = "Malvariabeln var hindret"
    elif k1:
        slutsats = "Malvariabeln ar en flaskhals men inte den enda"
    else:
        slutsats = "Ingen forbattring: talar for att 300 bp sekvens inte bar distinktionen"
    print(f"\n  Slutsats enligt forregistreringens avsnitt 5: {slutsats}")

    ut = {"test": "Klassificerare mot sexkanalig regression pa O3:s diskriminering",
          "prereg_commit": PREREG, "git_commit": git_commit(),
          "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
          "genome_build": C.GENOME_BUILD, "contains_alphagenome_output": False,
          "device": device, "n_folds": N_FOLDS, "epochs": EPOCHS, "lr": LR,
          "weight_decay": WEIGHT_DECAY, "n_bootstrap": N_BOOT,
          "n_positiva": int(len(p_seqs)), "n_negativa": int(len(s_seqs)),
          "foldindelning": tilldelning,
          "auroc_klassificerare_oof": round(auroc_k, 4), "ci95": [round(lo_k, 4),
                                                                  round(hi_k, 4)],
          "auroc_ensemble": round(auroc_e, 4),
          "parad_skillnad": round(diff, 4), "parad_ci95": [round(lo_d, 4), round(hi_d, 4)],
          "kontroll_gc": round(gc_auroc, 4), "kontroll_permuterad": round(perm_auroc, 4),
          "kontroll_dinukleotidblandad": round(bl_auroc, 4),
          "val_bekraftelse": {"n_pos": len(vp), "n_neg": len(vs),
                              "auroc": round(val_auroc, 4), "ar_kriterium": False},
          "prereg_criteria": {"K1_parad_forbattring": k1, "K2_absolut_niva": k2},
          "slutsats": slutsats, "random_seed": C.RANDOM_SEED}
    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    p = C.RESULTS / f"klassificerare_{stamp}.json"
    p.write_text(json.dumps(ut, indent=2) + "\n")
    print(f"\nSparat: {p.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
