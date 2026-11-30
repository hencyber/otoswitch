#!/usr/bin/env python3
"""Gar vavnadsexklusivitet att forutsaga ur sekvens? Kriterium E1-E3.

Forregistrering: docs/exklusivitet_prereg.md, commit afa5d9f.

Fragan ar CNS-certifieringsproblemet korrekt formulerat. Tidigare fragade vi modellen
nagot den aldrig tranats pa. Har stalls det direkt, med STYRKAN bortkontrollerad genom
att bada klasser kraver samma P1SC-niva - det ar exakt den forvaxling som fallde C3.

    python scripts/exklusivitet.py [--epochs N]
"""

from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from pyfaidx import Fasta
from sklearn.metrics import precision_recall_curve, roc_auc_score
from torch import nn
from torch.utils.data import DataLoader, Dataset

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from eval_planb import gc_content  # noqa: E402
from train_planb import SmallCNN, one_hot  # noqa: E402

from otoswitch import config as C  # noqa: E402
from otoswitch.metrics import spearman  # noqa: E402

PREREG = "afa5d9f"
MATRIX = ROOT / "data" / "processed" / "peak_matrix_v2.parquet"
GENOME = ROOT / "data" / "raw" / "genome" / "mm10.fa"
OUT_DIR = ROOT / "results" / "exklusivitet"
STRENGTH_PCT = 95.0
E1_MIN_AUROC = 0.65
E3_MAX_RHO = 0.30
N_BOOT = 1_000
EH = {"Eh5": ("chr6", 64_910_151, 64_911_247),
      "Eh7": ("chr6", 64_917_064, 64_917_690)}


class SeqSet(Dataset):
    def __init__(self, df: pd.DataFrame) -> None:
        self.df = df.reset_index(drop=True)
        self.y = df.label.to_numpy(dtype=np.float32)
        self._fa: Fasta | None = None

    def __len__(self) -> int:
        return len(self.df)

    def __getitem__(self, i: int):
        if self._fa is None:
            self._fa = Fasta(str(GENOME), sequence_always_upper=True)
        r = self.df.iloc[i]
        x = one_hot(str(self._fa[r.chrom][r.start:r.end]))
        if np.random.rand() < 0.5:
            x = x[::-1, ::-1].copy()
        return torch.from_numpy(x), torch.tensor([self.y[i]])


def label_strong(mat: pd.DataFrame) -> pd.DataFrame:
    """Starka kokleara toppar, markta exklusiva (1) eller promiskuosa (0).

    Bada klasser kraver samma P1SC-styrka, sa styrkan ar bortkontrollerad i urvalet.
    Fonster med ATAC = 0 men H3K27ac > 0 ar varken-eller och utesluts - det stod i
    forregistreringen.
    """
    thr = float(np.percentile(mat.P1SC, STRENGTH_PCT))
    s = mat[mat.P1SC > thr].copy()
    excl = (s.BRAIN_P0_ATAC == 0) & (s.BRAIN_P0_H3K27ac == 0)
    prom = s.BRAIN_P0_ATAC > 0
    s = s[excl | prom].copy()
    s["label"] = excl[excl | prom].astype(np.float32).to_numpy()
    return s, thr


def predict_scores(model, df: pd.DataFrame, device: str, batch: int = 256) -> np.ndarray:
    fa = Fasta(str(GENOME), sequence_always_upper=True)
    out = np.zeros(len(df), dtype=np.float32)
    model.eval()
    with torch.no_grad():
        for i in range(0, len(df), batch):
            chunk = df.iloc[i:i + batch]
            x = np.stack([one_hot(str(fa[r.chrom][r.start:r.end]))
                          for r in chunk.itertuples()])
            out[i:i + len(chunk)] = torch.sigmoid(
                model(torch.from_numpy(x).to(device))).cpu().numpy().ravel()
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--epochs", type=int, default=12)
    ap.add_argument("--batch-size", type=int, default=128)
    ap.add_argument("--lr", type=float, default=1e-3)
    args = ap.parse_args()
    torch.manual_seed(C.RANDOM_SEED)
    np.random.seed(C.RANDOM_SEED)
    rng = np.random.default_rng(C.RANDOM_SEED)
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    mat = pd.read_parquet(MATRIX)
    data, thr = label_strong(mat)
    print(f"Forregistrering {PREREG}")
    print(f"P1SC-troskel (p{STRENGTH_PCT:.0f}) = {thr:.3f}\n")
    for sp in ("train", "val", "test"):
        d = data[data.split == sp]
        print(f"  {sp:6} n={len(d):6}  exklusiva {int(d.label.sum()):5}  "
              f"andel {d.label.mean() * 100:5.1f} %")

    device = "cuda" if torch.cuda.is_available() else "cpu"
    tr, va, te = (data[data.split == s] for s in ("train", "val", "test"))
    loaders = {k: DataLoader(SeqSet(d), batch_size=args.batch_size,
                             shuffle=(k == "train"), num_workers=6,
                             pin_memory=(device == "cuda"), persistent_workers=True)
               for k, d in (("train", tr), ("val", va))}

    model = SmallCNN(n_out=1).to(device)
    # pos_weight = negativa/positiva. Standardval for klassobalans, inte justerat.
    pw = torch.tensor([(len(tr) - tr.label.sum()) / max(tr.label.sum(), 1)],
                      device=device)
    loss_fn = nn.BCEWithLogitsLoss(pos_weight=pw)
    opt = torch.optim.AdamW(model.parameters(), lr=args.lr, weight_decay=1e-2)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=args.epochs)
    print(f"\nmodell: {sum(p.numel() for p in model.parameters()) / 1e6:.2f} M "
          f"parametrar pa {device}, pos_weight {float(pw):.2f}")

    best, hist = float("inf"), []
    for ep in range(1, args.epochs + 1):
        for phase in ("train", "val"):
            train = phase == "train"
            model.train(train)
            tot = n = 0
            for x, y in loaders[phase]:
                x, y = x.to(device, non_blocking=True), y.to(device, non_blocking=True)
                with torch.set_grad_enabled(train):
                    out = model(x)
                    loss = loss_fn(out, y)
                if train:
                    opt.zero_grad(set_to_none=True)
                    loss.backward()
                    opt.step()
                tot += float(loss) * len(x)
                n += len(x)
            if phase == "train":
                tr_loss = tot / n
            else:
                va_loss = tot / n
        sched.step()
        hist.append({"epoch": ep, "train_loss": round(tr_loss, 5),
                     "val_loss": round(va_loss, 5)})
        mark = ""
        if va_loss < best:
            best, mark = va_loss, "  <- sparad"
            torch.save({"state_dict": model.state_dict(), "epoch": ep,
                        "prereg_commit": PREREG}, OUT_DIR / "model_best.pt")
        print(f"  epok {ep:2}/{args.epochs}  train {tr_loss:.4f}  val {va_loss:.4f}{mark}")

    ck = torch.load(OUT_DIR / "model_best.pt", map_location=device, weights_only=False)
    model.load_state_dict(ck["state_dict"])

    # ---------------- utvardering pa testmangden ----------------
    y = te.label.to_numpy()
    score_seq = predict_scores(model, te, device)
    score_gc = gc_content(te)
    score_strength = te.P1SC.to_numpy()
    perm = score_seq.copy()
    rng.shuffle(perm)

    def auroc_ci(s):
        a = float(roc_auc_score(y, s))
        vals = []
        for _ in range(N_BOOT):
            idx = rng.integers(0, len(y), len(y))
            if len(np.unique(y[idx])) > 1:
                vals.append(roc_auc_score(y[idx], s[idx]))
        return a, float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))

    arms = {"sekvens": score_seq, "GC-halt": score_gc,
            "P1SC-styrka": score_strength, "permuterad": perm}
    print(f"\n{'arm':16} {'AUROC':>8}   95 %-CI")
    res = {}
    for name, s in arms.items():
        a, lo, hi = auroc_ci(s)
        res[name] = {"auroc": a, "ci95": [lo, hi]}
        print(f"  {name:14} {a:8.4f}   [{lo:.4f}, {hi:.4f}]")

    # Styrka forutsager PROMISKUITET, sa dess AUROC for exklusivitet ligger under 0,5.
    # Jamforelsen gors darfor pa informationsinnehall: avstand fran 0,5.
    def info(name):
        return abs(res[name]["auroc"] - 0.5)

    seq_lo, seq_hi = res["sekvens"]["ci95"]
    e1 = bool(res["sekvens"]["auroc"] >= E1_MIN_AUROC
              and seq_lo > 0.5 + info("GC-halt")
              and seq_lo > 0.5 + info("P1SC-styrka"))
    print(f"\nE1 AUROC >= {E1_MIN_AUROC} och CI skilt fran GC och styrka: "
          f"{res['sekvens']['auroc']:.4f}, undre {seq_lo:.4f} mot "
          f"GC {0.5 + info('GC-halt'):.4f} och styrka "
          f"{0.5 + info('P1SC-styrka'):.4f}  -> {'PASS' if e1 else 'FAIL'}")

    # ---------------- E2: Eh5 och Eh7 ----------------
    df_eh = pd.DataFrame([{"chrom": c, "start": (a + b) // 2 - 500,
                           "end": (a + b) // 2 + 500} for c, a, b in EH.values()])
    s_eh = predict_scores(model, df_eh, device)
    med = float(np.median(score_seq))
    eh_rows = {n: {"score": float(v), "percentile": float((score_seq < v).mean() * 100),
                   "over_median": bool(v > med)}
               for n, v in zip(EH, s_eh, strict=True)}
    print(f"\nE2 median i testmangden {med:.4f}")
    for n, r in eh_rows.items():
        print(f"  {n}: poang {r['score']:.4f}  percentil {r['percentile']:5.1f}  "
              f"{'over' if r['over_median'] else 'UNDER'} medianen")
    e2 = bool(all(r["over_median"] for r in eh_rows.values()))
    print(f"  E2 -> {'PASS' if e2 else 'FAIL'}")

    # ---------------- E3: styrkan bortkontrollerad ----------------
    rho_strength = spearman(score_seq, score_strength)
    e3 = bool(abs(rho_strength) < E3_MAX_RHO)
    print(f"\nE3 |Spearman(poang, P1SC)| < {E3_MAX_RHO}: {rho_strength:+.4f}"
          f"  -> {'PASS' if e3 else 'FAIL'}")

    prec, rec, _ = precision_recall_curve(y, score_seq)
    p_at_50 = float(prec[np.argmin(np.abs(rec - 0.5))])
    print(f"\n(precision vid 50 % recall: {p_at_50:.3f}; "
          f"basandel exklusiva {y.mean():.3f})")

    crit = {"E1_sekvensen_bar_signalen": e1, "E2_Eh5_Eh7_klassas_ratt": e2,
            "E3_styrkan_bortkontrollerad": e3}
    print(f"\n{'-' * 70}\nForregistrerade kriterier (commit {PREREG}):")
    for k, v in crit.items():
        print(f"  {'PASS' if v else 'FAIL'}  {k}")
    verdict = ("EXKLUSIVITET AR FORUTSAGBAR" if all(crit.values())
               else "DELVIS" if e1 else "NO-GO (E1 faller)")
    print(f"\n  Utfall: {verdict}")

    out = {"test": "Vavnadsexklusivitet ur sekvens", "prereg_commit": PREREG,
           "git_commit": subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                                        capture_output=True, text=True).stdout.strip(),
           "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
           "genome_build": C.GENOME_BUILD, "contains_alphagenome_output": False,
           "strength_percentile": STRENGTH_PCT, "strength_threshold": thr,
           "n": {s: int((data.split == s).sum()) for s in ("train", "val", "test")},
           "n_exclusive": {s: int(data[data.split == s].label.sum())
                           for s in ("train", "val", "test")},
           "pos_weight": float(pw), "epochs": args.epochs,
           "best_val_loss": best, "history": hist,
           "model_sha256": hashlib.sha256(
               (OUT_DIR / "model_best.pt").read_bytes()).hexdigest(),
           "arms": res, "E2": eh_rows, "E2_median": med,
           "E3_rho_strength": rho_strength,
           "precision_at_50_recall": p_at_50, "base_rate": float(y.mean()),
           "n_bootstrap": N_BOOT, "random_seed": C.RANDOM_SEED,
           "prereg_criteria": crit, "verdict": verdict}
    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    path = C.RESULTS / f"exklusivitet_{stamp}.json"
    path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nSparat: {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
