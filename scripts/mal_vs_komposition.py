#!/usr/bin/env python3
"""Var malet flaskhalsen - och slar den djupa modellen k-mer-komposition alls?

Forregistrering: docs/mal_vs_komposition_prereg.md (commit d9a6a82).

Fem armar pa SAMMA out-of-fold-fonster (O3:s mangder pa train, 4 kromosomhallna folds):

  A   fryst fortranad ensemble, pred_P21cSC
  A'  samma vikter, finjusterade pa uppgiftsfonstren med SEXKANALIG REGRESSION
  B   samma vikter, finjusterade pa samma fonster med BINART mal
  C   logistisk regression pa 2080 kanoniska 6-merer
  D   fran grunden (redan kord 2026-12-02: AUROC 0.6947)

A' mot B skiljer sig i exakt en sak: malet. Samma fortraning, samma fonster, samma antal
steg, samma inlarningstakt, samma forstarkning, samma folds, samma fron, samma enhet.
Det ar hela poangen - forra korningen foll pa att armarna skilde sig i traningsbudget.

chr6/chr18 rors inte.

    .venv/bin/python -u scripts/mal_vs_komposition.py --dry-run
    .venv/bin/python -u scripts/mal_vs_komposition.py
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
    SEEDS,
    auroc_from_scores,
    dinuc_shuffle_exact,
    load_models,
    load_tss_by_chrom,
    predict_raw_log1p,
)
from klassificerare import (  # noqa: E402
    BATCH,
    EPOCHS,
    LR,
    N_BOOT,
    WEIGHT_DECAY,
    auroc_ci,
    bygg_mangder,
    folds_per_kromosom,
    one_hot_t,
    parad_auroc_ci,
    poangsatt,
    rc_batch,
)
from train_orakel_300 import (  # noqa: E402
    MATRIX,
    RC_PROB,
    SmallCNN300,
    compute_train_channel_weights,
    masked_balanced_contrast_loss,
)

from otoswitch import config as C  # noqa: E402
from otoswitch import kmers  # noqa: E402
from otoswitch.logreg import decision, fit  # noqa: E402

PREREG = "d9a6a82"
N_FOLDS = 4
K = 6
C_GRID = (0.01, 0.1, 1.0, 10.0)      # forregistrerat rutnat
INNER_FOLDS = 3
T1_MARGINAL = 0.05                   # forregistrerat
T2_MARGINAL = 0.05                   # forregistrerat
D_AUROC_TIDIGARE = 0.6947            # results/klassificerare_20261202-161342.json


def git_commit() -> str:
    return subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                          capture_output=True, text=True).stdout.strip()


def utan_huvud(sd: dict) -> dict:
    """Ta bort huvudets vikter. strict=False racker INTE - det tolererar saknade
    nycklar men inte formfel, och ett 6-utgangshuvud passar inte i ett med 1."""
    return {k: v for k, v in sd.items() if not k.startswith("head.")}


def ladda_fortranad(fro: int, n_out: int, device: str) -> SmallCNN300:
    """Fortranade vikter. n_out=1 byter huvudet; kroppen ar identisk."""
    ck = torch.load(ROOT / "results" / "orakel_300" / f"seed{fro}" / "model_best.pt",
                    map_location=device, weights_only=False)
    sd = ck["state_dict"] if "state_dict" in ck else ck
    m = SmallCNN300(n_out=n_out).to(device)
    if n_out == len(POPS_6):
        m.load_state_dict(sd, strict=True)
    else:
        saknade, ovantade = m.load_state_dict(utan_huvud(sd), strict=False)
        # Kroppen MASTE vara komplett - annars ar fortraningen inte overford,
        # och A' mot B skiljer sig i mer an malet.
        assert all(k.startswith("head.") for k in saknade), saknade
        assert not ovantade, ovantade
    m.train()
    return m


def finjustera(m: SmallCNN300, xs: list[str], mal: np.ndarray, giltig: np.ndarray | None,
               binart: bool, device: str, fro: int,
               w_pos: np.ndarray | None = None,
               w_neg: np.ndarray | None = None) -> SmallCNN300:
    """Samma slinga for bada armarna. Enda skillnaden ar forlusten."""
    torch.manual_seed(fro)
    opt = torch.optim.AdamW(m.parameters(), lr=LR, weight_decay=WEIGHT_DECAY)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=EPOCHS)
    yt = torch.from_numpy(mal.astype(np.float32)).to(device)
    vt = None if giltig is None else torch.from_numpy(giltig).to(device)
    wp = None if w_pos is None else torch.from_numpy(w_pos).to(device)
    wn = None if w_neg is None else torch.from_numpy(w_neg).to(device)
    krit = None
    if binart:
        pw = torch.tensor([(mal == 0).sum() / max((mal == 1).sum(), 1)],
                          dtype=torch.float32, device=device)
        krit = nn.BCEWithLogitsLoss(pos_weight=pw)
    g = torch.Generator(device="cpu").manual_seed(fro)
    m.train()
    for _ in range(EPOCHS):
        perm = torch.randperm(len(xs), generator=g).numpy()
        for i in range(0, len(perm), BATCH):
            idx = perm[i:i + BATCH]
            xb = one_hot_t([xs[j] for j in idx], device)
            flip = torch.rand(len(idx), generator=g) < RC_PROB
            if flip.any():
                xb[flip.to(device)] = rc_batch(xb[flip.to(device)])
            opt.zero_grad()
            pred = m(xb)
            if binart:
                forlust = krit(pred.squeeze(1), yt[idx])
            else:
                forlust = masked_balanced_contrast_loss(pred, yt[idx], vt[idx], wp, wn)
            forlust.backward()
            opt.step()
        sched.step()
    m.eval()
    return m


def kmer_arm(xtr: np.ndarray, ytr: np.ndarray, xte: np.ndarray,
             rng: np.random.Generator) -> np.ndarray:
    """Standardisering och val av straffstyrka sker ENBART pa foldens traningsdel."""
    mu, sd = xtr.mean(axis=0), xtr.std(axis=0)
    sd[sd == 0] = 1.0
    ztr, zte = (xtr - mu) / sd, (xte - mu) / sd
    inner = rng.permutation(len(ztr)) % INNER_FOLDS
    poang = {}
    for c in C_GRID:
        v = []
        for f in range(INNER_FOLDS):
            tr, te = inner != f, inner == f
            if len(np.unique(ytr[te])) < 2:
                continue
            w, b = fit(ztr[tr], ytr[tr], c=c)
            s = decision(ztr[te], w, b)
            v.append(auroc_from_scores(s[ytr[te] == 1], s[ytr[te] == 0]))
        poang[c] = float(np.mean(v)) if v else 0.5
    basta = max(poang, key=poang.get)
    w, b = fit(ztr, ytr, c=basta)
    return decision(zte, w, b), basta, poang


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
    persist, slump = bygg_mangder("train", fa, tss_by_chrom,
                                  np.random.default_rng(C.RANDOM_SEED))
    tilldelning = folds_per_kromosom(persist.chrom, N_FOLDS)

    def seqs_for(df: pd.DataFrame) -> list[str]:
        return [str(fa[r.chrom][int(r.start): int(r.end)]).upper()
                for r in df.itertuples(index=False)]

    p_seqs, s_seqs = seqs_for(persist), seqs_for(slump)
    alla = p_seqs + s_seqs
    y = np.concatenate([np.ones(len(p_seqs)), np.zeros(len(s_seqs))])
    rader = pd.concat([persist, slump], ignore_index=True)
    fold = np.array([tilldelning.get(str(c), 0) for c in rader.chrom])
    mal6 = rader[POPS_6].to_numpy(dtype=np.float32)
    giltig6 = rader[[f"{p}_valid" for p in POPS_6]].to_numpy(dtype=bool)
    print(f"train: {len(p_seqs)} positiva, {len(s_seqs)} negativa, "
          f"{N_FOLDS} folds {[int((fold[y == 1] == f).sum()) for f in range(N_FOLDS)]}")

    mat = pd.read_parquet(MATRIX)
    tr_mat = mat[mat.split == "train"]
    w_pos, w_neg = compute_train_channel_weights(
        tr_mat[POPS_6].to_numpy(dtype=np.float32),
        tr_mat[[f"{p}_valid" for p in POPS_6]].to_numpy(dtype=bool))
    xk = kmers.counts(alla, K)
    xk = np.log1p(xk)
    print(f"k-mer-sardrag: {xk.shape[1]} kanoniska {K}-merer")
    if args.dry_run:
        print("\n--dry-run: mangder, folds och sardrag byggda. Ingen traning.")
        return 0

    oof = {"A_prim": np.zeros(len(alla)), "B": np.zeros(len(alla)),
           "C_kmer": np.zeros(len(alla))}
    val_c = []
    for f in range(N_FOLDS):
        tr, te = fold != f, fold == f
        xs_tr = [alla[i] for i in np.flatnonzero(tr)]
        xs_te = [alla[i] for i in np.flatnonzero(te)]
        print(f"\nfold {f}: tranar {tr.sum()}, poangsatter {te.sum()}", flush=True)

        ap_seeds, b_seeds = [], []
        for fro in SEEDS:
            m = ladda_fortranad(fro, len(POPS_6), device)
            m = finjustera(m, xs_tr, mal6[tr], giltig6[tr], binart=False,
                           device=device, fro=fro, w_pos=w_pos, w_neg=w_neg)
            with torch.no_grad():
                ut = np.zeros((len(xs_te), len(POPS_6)), dtype=np.float32)
                for i in range(0, len(xs_te), BATCH):
                    ut[i:i + BATCH] = m(one_hot_t(xs_te[i:i + BATCH], device)).cpu().numpy()
            ap_seeds.append(ut[:, i_p21c])

            mb = ladda_fortranad(fro, 1, device)
            mb = finjustera(mb, xs_tr, y[tr], None, binart=True, device=device, fro=fro)
            b_seeds.append(poangsatt(mb, xs_te, device))
        oof["A_prim"][te] = np.mean(ap_seeds, axis=0)
        oof["B"][te] = np.mean(b_seeds, axis=0)

        s, basta, poang = kmer_arm(xk[tr], y[tr], xk[te],
                                   np.random.default_rng(C.RANDOM_SEED + f))
        oof["C_kmer"][te] = s
        val_c.append({"fold": f, "vald_C": basta,
                      "inre_auroc": {str(k): round(v, 4) for k, v in poang.items()}})
        print(f"  k-mer: vald C = {basta}  inre AUROC "
              f"{ {k: round(v, 3) for k, v in poang.items()} }")

    models = load_models(SEEDS, device)
    pp = predict_raw_log1p(models, p_seqs, device)
    ps = predict_raw_log1p(models, s_seqs, device)
    oof["A_fryst"] = np.concatenate([np.mean([pp[k][:, i_p21c] for k in pp], axis=0),
                                     np.mean([ps[k][:, i_p21c] for k in ps], axis=0)])

    boot = np.random.default_rng(C.RANDOM_SEED)
    res = {}
    print(f"\n{'=' * 70}")
    for namn in ("A_fryst", "A_prim", "B", "C_kmer"):
        v = oof[namn]
        a = auroc_from_scores(v[y == 1], v[y == 0])
        lo, hi = auroc_ci(v[y == 1], v[y == 0], np.random.default_rng(C.RANDOM_SEED))
        res[namn] = {"auroc": round(a, 4), "ci95": [round(lo, 4), round(hi, 4)]}
        print(f"  {namn:10} AUROC {a:.4f}  [{lo:.4f}; {hi:.4f}]")
    print(f"  {'D_tidigare':10} AUROC {D_AUROC_TIDIGARE:.4f}  (fran grunden, 2026-12-02)")

    lo1, hi1, d1 = parad_auroc_ci(oof["B"][y == 1], oof["B"][y == 0],
                                  oof["A_prim"][y == 1], oof["A_prim"][y == 0], boot)
    t1 = bool(lo1 > 0 and d1 >= T1_MARGINAL)
    print(f"\n  T1  B - A'  {d1:+.4f}  [{lo1:+.4f}; {hi1:+.4f}]  "
          f"-> {'PASS' if t1 else 'FAIL'}")

    djupa = {k: res[k]["auroc"] for k in ("A_fryst", "A_prim", "B")}
    basta_djup = max(djupa, key=djupa.get)
    lo2, hi2, d2 = parad_auroc_ci(oof[basta_djup][y == 1], oof[basta_djup][y == 0],
                                  oof["C_kmer"][y == 1], oof["C_kmer"][y == 0],
                                  np.random.default_rng(C.RANDOM_SEED))
    t2 = bool(lo2 > 0 and d2 >= T2_MARGINAL)
    print(f"  T2  {basta_djup} - C_kmer  {d2:+.4f}  [{lo2:+.4f}; {hi2:+.4f}]  "
          f"-> {'PASS' if t2 else 'FAIL'}")

    gc_auroc = auroc_from_scores(persist["gc"].to_numpy(dtype=float),
                                 slump["gc"].to_numpy(dtype=float))
    perm = oof[basta_djup].copy()
    np.random.default_rng(C.RANDOM_SEED).shuffle(perm)
    dr = np.random.default_rng(C.RANDOM_SEED)
    bl = kmers.counts([dinuc_shuffle_exact(s, dr) for s in alla], K)
    bl_s, _, _ = kmer_arm(xk[fold != 0], y[fold != 0], np.log1p(bl[fold == 0]),
                          np.random.default_rng(C.RANDOM_SEED))
    print(f"\nkontroller: GC {gc_auroc:.4f}  permuterad "
          f"{auroc_from_scores(perm[y == 1], perm[y == 0]):.4f}  "
          f"k-mer pa dinukleotidblandad "
          f"{auroc_from_scores(bl_s[y[fold == 0] == 1], bl_s[y[fold == 0] == 0]):.4f}")

    slutsatser = {
        (True, True): "Malet var flaskhalsen och djup modellering tillfor nagot",
        (False, True): ("Malet var inte flaskhalsen, men sekvensen bar mer "
                        "an sammansattning"),
        (True, False): "Motsagelsefullt - bada ligger sannolikt nara k-mer-taket",
        (False, False): ("Taket ar uppgiften, inte modellen: 300 bp bar inte "
                         "mer an k-mer"),
    }
    slutsats = slutsatser[(t1, t2)]
    print(f"\n  Slutsats enligt forregistreringens avsnitt 5: {slutsats}")

    ut_json = {"test": "Malet mot kompositionen (T1, T2)", "prereg_commit": PREREG,
               "git_commit": git_commit(),
               "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
               "genome_build": C.GENOME_BUILD, "contains_alphagenome_output": False,
               "device": device, "seeds": SEEDS, "n_folds": N_FOLDS, "k": K,
               "n_kmer_sardrag": int(xk.shape[1]), "n_bootstrap": N_BOOT,
               "n_positiva": int((y == 1).sum()), "n_negativa": int((y == 0).sum()),
               "armar": res, "D_tidigare_auroc": D_AUROC_TIDIGARE,
               "kmer_val_per_fold": val_c, "basta_djupa_arm": basta_djup,
               "T1_B_minus_Aprim": {"diff": round(d1, 4), "ci95": [round(lo1, 4),
                                                                   round(hi1, 4)]},
               "T2_djup_minus_kmer": {"diff": round(d2, 4), "ci95": [round(lo2, 4),
                                                                     round(hi2, 4)]},
               "kontroll_gc": round(gc_auroc, 4),
               "prereg_criteria": {"T1_malet_var_flaskhalsen": t1,
                                   "T2_djupt_slar_kmer": t2},
               "slutsats": slutsats, "random_seed": C.RANDOM_SEED}
    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    p = C.RESULTS / f"mal_vs_komposition_{stamp}.json"
    p.write_text(json.dumps(ut_json, indent=2) + "\n")
    print(f"\nSparat: {p.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
