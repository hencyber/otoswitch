#!/usr/bin/env python3
"""Plan B: träna en liten sekvensmodell på innerörats egen ATAC-seq.

Modellen ser enbart DNA-sekvens och förutsäger tillgänglighet i fyra populationer
(P1SC, P1HC, P21cSC, P21uSC). Ingen AlphaGenome-output rör träningen — licenskrav
(NOTICE.md) och ett vetenskapligt krav: att träna på modellen man jämför mot är cirkulärt.

Uppdelning och kriterier: docs/planb_plan.md, commit 008ab04.
Testkromosomerna chr6 och chr18 (Atoh1, Pou4f3) rörs INTE här — bara träning och validering.

    python scripts/train_planb_v2.py --epochs 1 --limit 20000   # snabbtest
    python scripts/train_planb_v2.py
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from pyfaidx import Fasta
from torch import nn

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from otoswitch import config as C  # noqa: E402

GENOME = ROOT / "data" / "raw" / "genome" / "mm10.fa"
MATRIX = ROOT / "data" / "processed" / "peak_matrix_v2.parquet"
# Sex populationer. Lases ur matrisen sa att config.MEASURED kan lamnas orord -
# den gamla modellen och alla tidigare rapporterade tal ska forbli reproducerbara.
POPS = ["P1SC", "P1HC", "P21cSC", "P21uSC", "BRAIN_P0_ATAC", "BRAIN_P0_H3K27ac"]
PREREG_V2 = "2b4901f"
SEQ_LEN = 1000
BASES = {"A": 0, "C": 1, "G": 2, "T": 3}


def one_hot(seq: str) -> np.ndarray:
    arr = np.zeros((4, SEQ_LEN), dtype=np.float32)
    for i, ch in enumerate(seq.upper()[:SEQ_LEN]):
        j = BASES.get(ch)
        if j is not None:
            arr[j, i] = 1.0          # N och andra tecken blir all-noll, inte en gissad bas
    return arr


class PeakData(torch.utils.data.Dataset):
    def __init__(self, df: pd.DataFrame, fasta_path: Path):
        self.df = df.reset_index(drop=True)
        self.path = fasta_path
        self._fa: Fasta | None = None
        self.y = np.log1p(self.df[POPS].to_numpy(dtype=np.float32))

    def __len__(self) -> int:
        return len(self.df)

    def __getitem__(self, i: int):
        if self._fa is None:                     # oppnas per arbetsprocess
            self._fa = Fasta(str(self.path), sequence_always_upper=True)
        r = self.df.iloc[i]
        seq = str(self._fa[r.chrom][r.start:r.end])
        x = one_hot(seq)
        if np.random.rand() < 0.5:               # omvand komplement-augmentering
            x = x[::-1, ::-1].copy()
        return torch.from_numpy(x), torch.from_numpy(self.y[i])


class SmallCNN(nn.Module):
    """Liten dilaterad CNN. Hallen avsiktligt liten: 450k traningsfonster och 8 GB VRAM."""

    def __init__(self, n_out: int = len(POPS)) -> None:
        super().__init__()
        def block(cin, cout, k, d=1, pool=2):
            layers = [nn.Conv1d(cin, cout, k, padding=d * (k // 2), dilation=d),
                      nn.BatchNorm1d(cout), nn.GELU()]
            if pool:
                layers.append(nn.MaxPool1d(pool))
            return nn.Sequential(*layers)

        self.body = nn.Sequential(
            block(4, 128, 15), block(128, 128, 5), block(128, 192, 5),
            block(192, 192, 5, d=2), block(192, 256, 5, d=4),
            block(256, 256, 5, d=8, pool=0),
        )
        self.head = nn.Sequential(nn.AdaptiveAvgPool1d(1), nn.Flatten(),
                                  nn.Dropout(0.2), nn.Linear(256, n_out))

    def forward(self, x):
        return self.head(self.body(x))


def run_epoch(model, loader, loss_fn, device, opt=None) -> float:
    train = opt is not None
    model.train(train)
    total, n = 0.0, 0
    with torch.set_grad_enabled(train):
        for x, y in loader:
            x, y = x.to(device, non_blocking=True), y.to(device, non_blocking=True)
            pred = model(x)
            loss = loss_fn(pred, y)
            if train:
                opt.zero_grad(set_to_none=True)
                loss.backward()
                nn.utils.clip_grad_norm_(model.parameters(), 1.0)
                opt.step()
            total += loss.item() * len(x)
            n += len(x)
    return total / max(n, 1)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--epochs", type=int, default=12)
    ap.add_argument("--batch-size", type=int, default=128)
    ap.add_argument("--lr", type=float, default=1e-3)
    ap.add_argument("--limit", type=int, default=0, help="begransa antal fonster (snabbtest)")
    ap.add_argument("--seed", type=int, default=C.RANDOM_SEED,
                    help="slumpfro. Flera fron kravs for att uppskatta korningsvarians.")
    args = ap.parse_args()

    if not GENOME.exists():
        print(f"Saknas: {GENOME}\nPacka upp mm10.fa.gz forst.")
        return 1

    torch.manual_seed(args.seed)
    np.random.seed(args.seed)

    mat = pd.read_parquet(MATRIX)
    train_df = mat[mat.split == "train"]
    val_df = mat[mat.split == "val"]
    if args.limit:
        train_df, val_df = train_df.head(args.limit), val_df.head(args.limit // 5)

    # Sakerhetssparr: testkromosomerna far inte na traningen.
    leaked = set(train_df.chrom) | set(val_df.chrom)
    assert not (leaked & {"chr6", "chr18"}), "TESTKROMOSOM I TRANINGSDATA - avbryter"
    print(f"train {len(train_df)} | val {len(val_df)} | test rors inte har")

    device = "cuda" if torch.cuda.is_available() else "cpu"
    loaders = {
        k: torch.utils.data.DataLoader(
            PeakData(df, GENOME), batch_size=args.batch_size, shuffle=(k == "train"),
            num_workers=6, pin_memory=(device == "cuda"), persistent_workers=True,
            drop_last=(k == "train"))
        for k, df in (("train", train_df), ("val", val_df))
    }

    model = SmallCNN().to(device)
    n_par = sum(p.numel() for p in model.parameters())
    print(f"modell: {n_par/1e6:.2f} M parametrar pa {device}")

    opt = torch.optim.AdamW(model.parameters(), lr=args.lr, weight_decay=1e-2)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=args.epochs)
    loss_fn = nn.MSELoss()

    out_dir = (ROOT / "results" / "planb_v2" if args.seed == C.RANDOM_SEED
               else ROOT / "results" / "planb_v2" / f"seed{args.seed}")
    out_dir.mkdir(parents=True, exist_ok=True)
    best, history = float("inf"), []

    for ep in range(1, args.epochs + 1):
        tr = run_epoch(model, loaders["train"], loss_fn, device, opt)
        va = run_epoch(model, loaders["val"], loss_fn, device)
        sched.step()
        flag = ""
        if va < best:
            best = va
            torch.save({"state_dict": model.state_dict(), "pops": POPS,
                        "seq_len": SEQ_LEN, "val_loss": va},
                       out_dir / "model_best.pt")
            flag = "  <- sparad"
        history.append({"epoch": ep, "train_loss": round(tr, 5), "val_loss": round(va, 5)})
        print(f"  epok {ep:2}/{args.epochs}  train {tr:.4f}  val {va:.4f}{flag}")

    (out_dir / "training_history.json").write_text(json.dumps({
        "prereg_commit": "008ab04",
        "seed": args.seed,
        "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
        "genome_build": C.GENOME_BUILD,
        "populations": POPS,
        "n_train": int(len(train_df)), "n_val": int(len(val_df)),
        "n_parameters": int(n_par),
        "contains_alphagenome_output": False,
        "best_val_loss": round(best, 5),
        "history": history,
    }, indent=2) + "\n")
    print(f"\nBasta valideringsforlust: {best:.4f}\nSparat i {out_dir}")
    print("Testmangden (chr6, chr18) ar fortfarande orord.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
