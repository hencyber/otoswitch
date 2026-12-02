#!/usr/bin/env python3
"""Träna inhemskt 300 bp replikatrent orakel (SmallCNN300) på GPU.

Förregistrering: docs/orakel_300_prereg.md (commit b1a71a1).
Genombygge: mm10 (GRCm38).
Dataläckagespärr: testkromosomerna chr6 och chr18 rörs ALDRIG här.

    .venv/bin/python scripts/train_orakel_300.py --dry-run
    .venv/bin/python -u scripts/train_orakel_300.py --seed 20261122
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch
import torch.nn.functional as F  # noqa: N812
from pyfaidx import Fasta
from torch import nn

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from otoswitch import config as C  # noqa: E402
from otoswitch import encoding  # noqa: E402

PREREG = "b1a71a1"
SEQ_LEN = 300
POPS_6 = ["P1SC", "P1HC", "P21cSC", "P21uSC", "BRAIN_P0_ATAC", "BRAIN_P0_H3K27ac"]
CONTRAST_PAIRS = [
    ("P21cSC", "P1HC"),
    ("P21cSC", "P21uSC"),
    ("P1SC", "P1HC"),
    ("P21cSC", "BRAIN_P0_ATAC"),
]
CONTRAST_PAIR_IDX = [(POPS_6.index(a), POPS_6.index(b)) for a, b in CONTRAST_PAIRS]
CONTRAST_WEIGHT = 0.25
RC_PROB = 0.50
DINUC_PROB = 0.15

GENOME = ROOT / "data" / "raw" / "genome" / "mm10.fa"
MATRIX = ROOT / "data" / "processed" / "matrix_300_repro.parquet"


class SmallCNN300(nn.Module):
    """300 bp-anpassad dilaterad CNN med avg+max-poolat huvud över 6 kanaler."""

    def __init__(self, n_out: int = len(POPS_6)) -> None:
        super().__init__()

        def block(cin: int, cout: int, k: int, d: int = 1, pool: int = 2) -> nn.Sequential:
            layers: list[nn.Module] = [
                nn.Conv1d(cin, cout, k, padding=d * (k // 2), dilation=d),
                nn.BatchNorm1d(cout),
                nn.GELU(),
            ]
            if pool:
                layers.append(nn.MaxPool1d(pool))
            return nn.Sequential(*layers)

        # 300 -> 150 -> 75 -> 37 (tre poolningssteg), sedan d=1,2,4 utan poolning
        self.body = nn.Sequential(
            block(4, 128, 15, d=1, pool=2),
            block(128, 128, 5, d=1, pool=2),
            block(128, 128, 5, d=1, pool=2),
            block(128, 192, 5, d=1, pool=0),
            block(192, 256, 5, d=2, pool=0),
            block(256, 256, 5, d=4, pool=0),
        )
        self.avg_pool = nn.AdaptiveAvgPool1d(1)
        self.max_pool = nn.AdaptiveMaxPool1d(1)
        self.head = nn.Sequential(
            nn.Dropout(0.2),
            nn.Linear(512, n_out),
        )

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        h = self.body(x)
        pooled = torch.cat(
            [self.avg_pool(h).flatten(1), self.max_pool(h).flatten(1)],
            dim=1,
        )
        return self.head(pooled)


def compute_train_channel_weights(
    y_train: np.ndarray, valid_train: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Beräkna invers-prevalensvikter (kanal + pos/noll) ENBART över split == 'train'."""
    n_tot = float(len(y_train))
    n_ch = y_train.shape[1]
    w_pos = np.ones(n_ch, dtype=np.float32)
    w_neg = np.ones(n_ch, dtype=np.float32)
    for c in range(n_ch):
        v = valid_train[:, c]
        n_pos = float(np.sum((y_train[:, c] > 0.0) & v))
        n_neg = float(np.sum((y_train[:, c] == 0.0) & v))
        w_pos[c] = n_tot / (2.0 * max(n_pos, 1.0))
        w_neg[c] = n_tot / (2.0 * max(n_neg, 1.0))
    return w_pos, w_neg


def masked_balanced_contrast_loss(
    pred: torch.Tensor,
    y: torch.Tensor,
    valid: torch.Tensor,
    w_pos: torch.Tensor,
    w_neg: torch.Tensor,
    pair_idx: list[tuple[int, int]] = CONTRAST_PAIR_IDX,
    contrast_weight: float = CONTRAST_WEIGHT,
) -> torch.Tensor:
    """Maskerad invers-prevalensbalanserad MSE + 0.25 * parvis kontrast-MSE på giltiga par."""
    is_pos = y > 0.0
    w = torch.where(is_pos, w_pos.unsqueeze(0), w_neg.unsqueeze(0))
    vw = valid.to(pred.dtype) * w
    loss_mse = (vw * (pred - y) ** 2).sum() / vw.sum().clamp_min(1e-8)

    contrast_losses = []
    for a, b in pair_idx:
        vp = (valid[:, a] & valid[:, b]).to(pred.dtype)
        denom = vp.sum()
        if denom > 0:
            diff_err = ((pred[:, a] - pred[:, b]) - (y[:, a] - y[:, b])) ** 2
            contrast_losses.append((vp * diff_err).sum() / denom)
    if contrast_losses:
        loss_contrast = torch.stack(contrast_losses).mean()
        return loss_mse + contrast_weight * loss_contrast
    return loss_mse


def dinuc_shuffle_one_hot_batch(x_sub: torch.Tensor) -> torch.Tensor:
    """Vektoriserad dinukleotidbevarande omsampling för one-hot-batch (M, 4, L) på enhet."""
    m, _, seq_len = x_sub.shape
    if m == 0:
        return x_sub
    device = x_sub.device
    has_base = x_sub.sum(dim=1) > 0.0  # (M, L)
    idx = x_sub.argmax(dim=1)  # (M, L)
    pair_valid = (has_base[:, :-1] & has_base[:, 1:]).to(torch.float32)
    pair = idx[:, :-1] * 4 + idx[:, 1:]  # (M, L-1)
    counts = torch.zeros((m, 16), device=device, dtype=torch.float32)
    counts.scatter_add_(1, pair, pair_valid)
    probs = counts.view(m, 4, 4) + 1e-6
    probs = probs / probs.sum(dim=-1, keepdim=True)
    cdf = probs.cumsum(dim=-1)  # (M, 4, 4)

    out_idx = torch.empty((m, seq_len), device=device, dtype=torch.long)
    out_idx[:, 0] = idx[:, 0]
    row_idx = torch.arange(m, device=device)
    rands = torch.rand((m, seq_len - 1), device=device)
    for pos in range(1, seq_len):
        p_row = cdf[row_idx, out_idx[:, pos - 1], :3]  # (M, 3)
        out_idx[:, pos] = (rands[:, pos - 1 : pos] >= p_row).sum(dim=-1)

    return F.one_hot(out_idx, num_classes=4).permute(0, 2, 1).to(torch.float32)


def augment_batch(
    x: torch.Tensor,
    y: torch.Tensor,
    valid: torch.Tensor,
    rc_prob: float = RC_PROB,
    dinuc_prob: float = DINUC_PROB,
) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
    """Online RC (50 %) + dinukleotidblandning av öppna fönster (15 %) med mål y=0, valid=True."""
    bsz = x.shape[0]
    device = x.device
    x = x.clone()
    y = y.clone()
    valid = valid.clone()

    if rc_prob > 0.0:
        rc_mask = torch.rand(bsz, device=device) < rc_prob
        if rc_mask.any():
            x[rc_mask] = x[rc_mask].flip(dims=(1, 2))

    if dinuc_prob > 0.0:
        is_open = (y > 0.0).any(dim=1)
        shuf_mask = is_open & (torch.rand(bsz, device=device) < dinuc_prob)
        if shuf_mask.any():
            x[shuf_mask] = dinuc_shuffle_one_hot_batch(x[shuf_mask])
            y[shuf_mask] = 0.0
            valid[shuf_mask] = True

    return x, y, valid


def encode_split_to_ram(
    df: pd.DataFrame, fasta_path: Path
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Pre-koda sekvenser till uint8 (N, 4, 300) i RAM med otoswitch.encoding.one_hot_batch."""
    fa = Fasta(str(fasta_path), sequence_always_upper=True)
    seqs = [str(fa[r.chrom][int(r.start) : int(r.end)]) for r in df.itertuples(index=False)]
    x_u8 = encoding.one_hot_batch(seqs, seq_len=SEQ_LEN).astype(np.uint8)
    y = np.log1p(df[POPS_6].to_numpy(dtype=np.float32))
    valid = df[[f"{p}_valid" for p in POPS_6]].to_numpy(dtype=bool)
    return x_u8, y, valid


def run_epoch_tensors(
    model: nn.Module,
    x_ram: torch.Tensor,
    y_ram: torch.Tensor,
    v_ram: torch.Tensor,
    w_pos: torch.Tensor,
    w_neg: torch.Tensor,
    batch_size: int,
    device: str,
    opt: torch.optim.Optimizer | None = None,
    rng: torch.Generator | None = None,
) -> float:
    """Kör en epok direkt från pre-kodade RAM-tensorer till GPU."""
    is_train = opt is not None
    model.train(is_train)
    n = x_ram.shape[0]
    if is_train:
        perm = torch.randperm(n, generator=rng)
    else:
        perm = torch.arange(n)

    total_loss = 0.0
    n_seen = 0
    with torch.set_grad_enabled(is_train):
        for i in range(0, n, batch_size):
            idx = perm[i : i + batch_size]
            if is_train and len(idx) < 2:
                continue  # BatchNorm kräver batch >= 2
            xb = x_ram[idx].to(device, non_blocking=True).float()
            yb = y_ram[idx].to(device, non_blocking=True)
            vb = v_ram[idx].to(device, non_blocking=True)
            if is_train:
                xb, yb, vb = augment_batch(xb, yb, vb)
            pred = model(xb)
            loss = masked_balanced_contrast_loss(pred, yb, vb, w_pos, w_neg)
            if is_train:
                opt.zero_grad(set_to_none=True)
                loss.backward()
                nn.utils.clip_grad_norm_(model.parameters(), 1.0)
                opt.step()
            bsz = xb.shape[0]
            total_loss += float(loss.item()) * bsz
            n_seen += bsz
    return total_loss / max(n_seen, 1)


def run_dry_run() -> int:
    print("TORRKÖRNING train_orakel_300: verifierar filer, CUDA, maskering och arkitektur ...")
    for p in (GENOME,):
        if not p.exists():
            print(f"SAKNAS: {p}")
            return 1
    if not torch.cuda.is_available():
        print("FEL: torch.cuda.is_available() är False — avbryter per krav.")
        return 1

    device = "cuda"
    model = SmallCNN300().to(device)
    n_par = sum(p.numel() for p in model.parameters())
    print(f"  SmallCNN300 på {device} ({torch.cuda.get_device_name(0)}): {n_par:,} parametrar")

    # Syntetisk batch + verifiering av maskerad förlust och augmentering
    torch.manual_seed(C.RANDOM_SEED)
    x = torch.zeros((8, 4, SEQ_LEN), device=device)
    bases = torch.randint(0, 4, (8, SEQ_LEN), device=device)
    x.scatter_(1, bases.unsqueeze(1), 1.0)
    y = torch.rand((8, len(POPS_6)), device=device)
    v = torch.ones((8, len(POPS_6)), dtype=torch.bool, device=device)
    v[0, 2] = False  # Enreplikat maskas bort

    w_pos = torch.ones(len(POPS_6), device=device) * 2.0
    w_neg = torch.ones(len(POPS_6), device=device) * 0.8
    xa, ya, va = augment_batch(x, y, v, rc_prob=0.5, dinuc_prob=0.5)
    pred = model(xa)
    assert pred.shape == (8, len(POPS_6))
    loss = masked_balanced_contrast_loss(pred, ya, va, w_pos, w_neg)
    loss.backward()
    assert torch.isfinite(loss), "Icke-ändlig förlust!"
    print(f"  Syntetisk forward+backward OK (loss={float(loss.detach()):.4f}).")
    if MATRIX.exists():
        mat = pd.read_parquet(MATRIX)
        assert not (set(mat.loc[mat.split != "test", "chrom"]) & {"chr6", "chr18"})
        print(f"  Matris verifierad: {len(mat):,} rader.")
    else:
        print("  Notis: matrix_300_repro.parquet är ännu inte byggd (väntar till steg 3).")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=20261122)
    ap.add_argument("--epochs", type=int, default=15)
    ap.add_argument("--batch-size", type=int, default=256)
    ap.add_argument("--lr", type=float, default=1e-3)
    ap.add_argument("--weight-decay", type=float, default=1e-2)
    ap.add_argument("--limit", type=int, default=0, help="Begränsa rader för snabbtest")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    if args.dry_run:
        return run_dry_run()

    if not torch.cuda.is_available():
        print("KRITISKT FEL: torch.cuda.is_available() är False.")
        return 1
    assert MATRIX.exists(), f"Saknas: {MATRIX}. Kör build_matrix_300.py först."
    assert GENOME.exists(), f"Saknas: {GENOME}."

    torch.manual_seed(args.seed)
    torch.cuda.manual_seed_all(args.seed)
    np.random.seed(args.seed)

    mat = pd.read_parquet(MATRIX)
    train_df = mat[mat.split == "train"].reset_index(drop=True)
    val_df = mat[mat.split == "val"].reset_index(drop=True)
    if args.limit:
        train_df = train_df.head(args.limit).reset_index(drop=True)
        val_df = val_df.head(max(args.limit // 5, 64)).reset_index(drop=True)

    # Hård läckagespärr: chr6/chr18 får ALDRIG röra träning eller val
    assert (set(train_df.chrom) | set(val_df.chrom)).isdisjoint({"chr6", "chr18"}), (
        "LÄCKAGE: chr6/chr18 i train/val!"
    )
    assert set(train_df.chrom).isdisjoint({"chr9", "chr13", "chr6", "chr18"}), (
        "LÄCKAGE: val/test-kromosom i train!"
    )

    print(
        f"Seed {args.seed} | train={len(train_df):,} | val={len(val_df):,} | "
        "test (chr6, chr18) RÖRS INTE"
    )
    t_enc = time.perf_counter()
    x_tr_u8, y_tr_np, v_tr_np = encode_split_to_ram(train_df, GENOME)
    x_va_u8, y_va_np, v_va_np = encode_split_to_ram(val_df, GENOME)
    enc_sec = time.perf_counter() - t_enc
    print(f"Pre-kodat train+val i RAM på {enc_sec:.2f} s")

    w_pos_np, w_neg_np = compute_train_channel_weights(y_tr_np, v_tr_np)
    for p, wp, wn in zip(POPS_6, w_pos_np, w_neg_np, strict=True):
        print(f"  vikt {p:18}  w_pos={wp:.3f}  w_neg={wn:.3f}")

    device = "cuda"
    x_tr = torch.from_numpy(x_tr_u8)
    y_tr = torch.from_numpy(y_tr_np)
    v_tr = torch.from_numpy(v_tr_np)
    x_va = torch.from_numpy(x_va_u8)
    y_va = torch.from_numpy(y_va_np)
    v_va = torch.from_numpy(v_va_np)

    w_pos = torch.from_numpy(w_pos_np).to(device)
    w_neg = torch.from_numpy(w_neg_np).to(device)

    model = SmallCNN300().to(device)
    n_par = sum(p.numel() for p in model.parameters())
    print(f"SmallCNN300: {n_par:,} parametrar på {device} ({torch.cuda.get_device_name(0)})")

    opt = torch.optim.AdamW(model.parameters(), lr=args.lr, weight_decay=args.weight_decay)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=args.epochs)
    gen = torch.Generator().manual_seed(args.seed)

    out_dir = ROOT / "results" / "orakel_300" / f"seed{args.seed}"
    out_dir.mkdir(parents=True, exist_ok=True)
    best_val = float("inf")
    best_epoch = 0
    history: list[dict] = []
    t_total = time.perf_counter()

    for ep in range(1, args.epochs + 1):
        t0 = time.perf_counter()
        tr_loss = run_epoch_tensors(
            model, x_tr, y_tr, v_tr, w_pos, w_neg, args.batch_size, device, opt=opt, rng=gen
        )
        va_loss = run_epoch_tensors(
            model, x_va, y_va, v_va, w_pos, w_neg, args.batch_size, device, opt=None
        )
        torch.cuda.synchronize()
        ep_sec = time.perf_counter() - t0
        sched.step()
        flag = ""
        if va_loss < best_val:
            best_val = va_loss
            best_epoch = ep
            torch.save(
                {
                    "state_dict": model.state_dict(),
                    "pops": POPS_6,
                    "seq_len": SEQ_LEN,
                    "val_loss": float(va_loss),
                    "best_epoch": ep,
                    "seed": args.seed,
                    "prereg_commit": PREREG,
                    "genome_build": C.GENOME_BUILD,
                    "w_pos_train": w_pos_np.tolist(),
                    "w_neg_train": w_neg_np.tolist(),
                },
                out_dir / "model_best.pt",
            )
            flag = "  <- sparad"
        history.append(
            {
                "epoch": ep,
                "train_loss": round(tr_loss, 5),
                "val_loss": round(va_loss, 5),
                "epoch_seconds": round(ep_sec, 3),
            }
        )
        print(
            f"  epok {ep:2}/{args.epochs}  train {tr_loss:.4f}  val {va_loss:.4f}  "
            f"tid {ep_sec:.2f}s{flag}"
        )

    total_sec = time.perf_counter() - t_total
    hist_out = {
        "prereg_commit": PREREG,
        "seed": args.seed,
        "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
        "genome_build": C.GENOME_BUILD,
        "contains_alphagenome_output": False,
        "device": device,
        "gpu_name": torch.cuda.get_device_name(0),
        "populations": POPS_6,
        "seq_len": SEQ_LEN,
        "n_train": int(len(train_df)),
        "n_val": int(len(val_df)),
        "n_parameters": int(n_par),
        "epochs": args.epochs,
        "batch_size": args.batch_size,
        "lr": args.lr,
        "weight_decay": args.weight_decay,
        "encode_seconds": round(enc_sec, 3),
        "total_train_seconds": round(total_sec, 3),
        "mean_epoch_seconds": round(total_sec / max(args.epochs, 1), 3),
        "channel_weights_train_only": {
            p: {"w_pos": round(float(wp), 5), "w_neg": round(float(wn), 5)}
            for p, wp, wn in zip(POPS_6, w_pos_np, w_neg_np, strict=True)
        },
        "best_epoch": best_epoch,
        "best_val_loss": round(best_val, 5),
        "history": history,
    }
    (out_dir / "training_history.json").write_text(json.dumps(hist_out, indent=2) + "\n")
    print(f"\nBästa val_loss={best_val:.4f} (epok {best_epoch}) på {total_sec:.1f}s -> {out_dir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
