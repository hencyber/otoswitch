#!/usr/bin/env python3
"""Utvärdering av 300 bp replikatrent ensemble-orakel (Stage-Gate O1-O4) på chr6 och chr18.

Förregistrering: docs/orakel_300_prereg.md (commit b1a71a1).
Genombygge: mm10 (GRCm38).

    .venv/bin/python scripts/eval_orakel_300.py --dry-run
    .venv/bin/python -u scripts/eval_orakel_300.py
"""

from __future__ import annotations

import argparse
import bisect
import datetime as dt
import gzip
import json
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig
import torch
from pyfaidx import Fasta

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

from build_matrix_300 import (  # noqa: E402
    GENOME,
    MIN_SIGNAL,
    PEAK_WIDTH,
    POP_FILES,
    POPS_6,
    max_signal_per_window,
    read_peak_file,
)
from train_orakel_300 import MATRIX, SEQ_LEN, SmallCNN300  # noqa: E402

from otoswitch import config as C  # noqa: E402
from otoswitch import encoding  # noqa: E402
from otoswitch.metrics import log_ratio, norm, spearman  # noqa: E402

PREREG = "b1a71a1"
SEEDS = [20261122, 20261123, 20261124]
TEST_CHROMS = ("chr6", "chr18")
N_RANDOM = 20_000
N_BOOT = 2000
BATCH_SIZE = 256
TSS_DIST_MIN = 2_000
GC_CALIPER = 0.02
N_SLUMP_MULT = 5
N_SHUF_MULT = 5

REFSEQ = ROOT / "data" / "raw" / "ucsc_mm10" / "ncbiRefSeqCurated.txt.gz"
EXT_RAW = ROOT / "data" / "raw" / "GSE224563"
META_PATH = ROOT / "data" / "processed" / "matrix_300_repro.meta.json"

EXT_BW_SC: dict[str, list[str]] = {
    "P21_SC": [
        "GSM7026030_P21_SC_H3K4me1_CutnTag_rep1.bw",
        "GSM7026031_P21_SC_H3K4me1_CutnTag_rep2.bw",
    ],
    "P1_SC": [
        "GSM7026018_P1_SC_H3K4me1_CutnTag_rep1.bw",
        "GSM7026019_P1_SC_H3K4me1_CutnTag_rep2.bw",
    ],
}


def git_commit() -> str:
    try:
        return subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=ROOT,
            capture_output=True,
            text=True,
            check=True,
        ).stdout.strip()
    except Exception:
        return "unknown"


def model_ckpt_path(seed: int) -> Path:
    return ROOT / "results" / "orakel_300" / f"seed{seed}" / "model_best.pt"


def load_models(seeds: list[int], device: str) -> dict[int, SmallCNN300]:
    models: dict[int, SmallCNN300] = {}
    for s in seeds:
        p = model_ckpt_path(s)
        assert p.exists(), f"Saknad modellvikt: {p}"
        ckpt = torch.load(p, map_location=device, weights_only=False)
        assert list(ckpt["pops"]) == POPS_6, f"Oväntade kanaler i {p}: {ckpt['pops']}"
        assert int(ckpt["seq_len"]) == SEQ_LEN, f"Oväntad seq_len i {p}: {ckpt['seq_len']}"
        m = SmallCNN300(n_out=len(POPS_6)).to(device)
        m.load_state_dict(ckpt["state_dict"])
        m.eval()
        models[s] = m
    return models


def predict_raw_log1p(
    models: dict[int, SmallCNN300],
    seqs: list[str],
    device: str,
    batch_size: int = BATCH_SIZE,
) -> dict[int, np.ndarray]:
    """Deterministisk log1p-prediktion per frö för en lista 300 bp-sekvenser."""
    n = len(seqs)
    out = {s: np.zeros((n, len(POPS_6)), dtype=np.float32) for s in models}
    if n == 0:
        return out
    with torch.no_grad():
        for i in range(0, n, batch_size):
            xb = torch.from_numpy(
                encoding.one_hot_batch(seqs[i : i + batch_size], seq_len=SEQ_LEN)
            ).to(device)
            for s, m in models.items():
                out[s][i : i + xb.shape[0]] = m(xb).cpu().numpy()
    return out


def to_expm1_preds(raw_by_seed: dict[int, np.ndarray]) -> tuple[np.ndarray, dict[int, np.ndarray]]:
    """Beräkna 3-frö-ensemble (medel i log1p sedan expm1(clip>=0)) samt per-frö-prediktioner."""
    stack = np.stack([raw_by_seed[s] for s in sorted(raw_by_seed)], axis=0)
    ens_raw = np.mean(stack, axis=0)
    ens_pred = np.expm1(np.clip(ens_raw, 0.0, None))
    seed_preds = {s: np.expm1(np.clip(arr, 0.0, None)) for s, arr in raw_by_seed.items()}
    return ens_pred, seed_preds


def gc_content_seqs(seqs: list[str]) -> np.ndarray:
    """Andel G+C av kända A/C/G/T-baser per sekvens."""
    out = np.empty(len(seqs), dtype=float)
    for k, seq in enumerate(seqs):
        s = seq.upper()
        n = s.count("A") + s.count("C") + s.count("G") + s.count("T")
        out[k] = (s.count("G") + s.count("C")) / n if n > 0 else np.nan
    return out


def dinuc_shuffle_exact(seq: str, rng: np.random.Generator) -> str:
    """Altschul-Erickson exakt dinukleotidblandning (bevarar exakta dinukleotidtal och GC)."""
    s = seq.upper()
    if len(s) < 3:
        return s
    # Fallback till övergångssampling om icke-ACGT förekommer
    if any(ch not in "ACGT" for ch in s):
        from motivberoende import dinuc_shuffle
        return dinuc_shuffle(s, rng)

    # Euler-graf med garanterat sammanhängande sista-kant-träd (Altschul-Erickson)
    for _ in range(50):
        adj: dict[str, list[str]] = {b: [] for b in "ACGT"}
        for i in range(len(s) - 1):
            adj[s[i]].append(s[i + 1])

        # Välj en slumpmässig sista utkant för varje nod (utom slutnoden s[-1]) som bildar
        # ett riktat spännträd mot s[-1]
        last_char = s[-1]
        nodes_present = [b for b in "ACGT" if adj[b] and b != last_char]
        last_edge: dict[str, str] = {}
        for b in nodes_present:
            last_edge[b] = str(adj[b][int(rng.integers(len(adj[b])))])

        # Kontrollera att last_edge bildar en rotad skog mot last_char (inga cykler)
        ok = True
        for b in nodes_present:
            cur = b
            seen = set()
            while cur != last_char:
                if cur in seen or cur not in last_edge:
                    ok = False
                    break
                seen.add(cur)
                cur = last_edge[cur]
            if not ok:
                break
        if not ok:
            continue

        # Blanda övriga utkanter per nod, lägg last_edge sist
        rem: dict[str, list[str]] = {}
        for b in "ACGT":
            edges = list(adj[b])
            if b in last_edge:
                edges.remove(last_edge[b])
                rng.shuffle(edges)
                edges.append(last_edge[b])
            else:
                rng.shuffle(edges)
            rem[b] = edges

        # Bygg sekvensen från s[0]
        out = [s[0]]
        cur = s[0]
        while rem[cur]:
            nxt = rem[cur].pop(0)
            out.append(nxt)
            cur = nxt
        if len(out) == len(s):
            return "".join(out)

    # Extremt sällsynt fallback om grafen inte konvergerade på 50 försök
    from motivberoende import dinuc_shuffle
    return dinuc_shuffle(s, rng)


def load_tss_by_chrom() -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """Ladda {chrom: (sorted_tss_pos, gene_names)} ur ncbiRefSeqCurated.txt.gz."""
    by_chrom: dict[str, list[tuple[int, str]]] = {}
    with gzip.open(REFSEQ, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            chrom, strand, tx_s, tx_e, name2 = f[2], f[3], int(f[4]), int(f[5]), f[12]
            if "_" in chrom:
                continue
            tss = tx_s if strand == "+" else tx_e
            by_chrom.setdefault(chrom, []).append((tss, name2))
    out: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    for c, pairs in by_chrom.items():
        pairs.sort(key=lambda x: x[0])
        out[c] = (
            np.array([p[0] for p in pairs], dtype=np.int64),
            np.array([p[1] for p in pairs], dtype=object),
        )
    return out


def nearest_tss_edge_dist(
    df: pd.DataFrame, tss_by_chrom: dict[str, tuple[np.ndarray, np.ndarray]]
) -> np.ndarray:
    """Närmaste TSS-avstånd (bp) till intervallet [start, end); 0 om TSS ligger inuti."""
    n = len(df)
    edge_dist = np.full(n, np.iinfo(np.int64).max, dtype=np.int64)
    starts = df["start"].to_numpy(dtype=np.int64)
    ends = df["end"].to_numpy(dtype=np.int64)
    for chrom, idx in df.groupby("chrom", sort=False).groups.items():
        loc_idx = df.index.get_indexer(np.asarray(list(idx), dtype=np.int64))
        t_pair = tss_by_chrom.get(str(chrom))
        if t_pair is None or len(t_pair[0]) == 0:
            continue
        t_pos = t_pair[0]
        s = starts[loc_idx]
        e = ends[loc_idx]
        k_s = np.searchsorted(t_pos, s, side="left")
        k_e = np.searchsorted(t_pos, e, side="right")
        inside = k_e > k_s
        left_j = np.clip(k_s - 1, 0, len(t_pos) - 1)
        right_j = np.clip(k_e, 0, len(t_pos) - 1)
        dl = np.where(k_s > 0, s - t_pos[left_j], np.iinfo(np.int64).max)
        dr = np.where(k_e < len(t_pos), t_pos[right_j] - e, np.iinfo(np.int64).max)
        ed = np.where(inside, 0, np.minimum(dl, dr))
        edge_dist[loc_idx] = ed
    return edge_dist


def match_by_gc(
    target_gc: np.ndarray,
    pool_df: pd.DataFrame,
    pool_gc: np.ndarray,
    caliper: float,
    rng: np.random.Generator,
    ratio: int = 1,
) -> pd.DataFrame:
    """k:1 GC-matchning utan återläggning inom +/- caliper."""
    used = np.zeros(len(pool_df), dtype=bool)
    picked_idx: list[int] = []
    for _ in range(ratio):
        order = rng.permutation(len(target_gc))
        for ti in order:
            tg = target_gc[ti]
            cand = np.flatnonzero(~used & (np.abs(pool_gc - tg) <= caliper))
            if len(cand) == 0:
                continue
            diffs = np.abs(pool_gc[cand] - tg)
            best = int(cand[int(np.argmin(diffs))])
            used[best] = True
            picked_idx.append(best)
    return pool_df.iloc[picked_idx].copy().reset_index(drop=True)


def auroc_from_scores(pos_scores: np.ndarray, neg_scores: np.ndarray) -> float:
    """Exakt AUROC via genomsnittsrankning (ekvivalent med Mann-Whitney U / roc_auc_score)."""
    pos = np.asarray(pos_scores, dtype=float)
    neg = np.asarray(neg_scores, dtype=float)
    n_p, n_n = len(pos), len(neg)
    if n_p == 0 or n_n == 0:
        return float("nan")
    from scipy.stats import rankdata

    combined = np.concatenate([pos, neg])
    ranks = rankdata(combined, method="average")
    u = float(ranks[:n_p].sum() - n_p * (n_p + 1) / 2.0)
    return u / float(n_p * n_n)


def bootstrap_auroc(
    pos_scores: np.ndarray,
    neg_scores: np.ndarray,
    rng: np.random.Generator,
    n_boot: int = N_BOOT,
) -> dict:
    """Stratifierad bootstrap för AUROC (95 %-CI)."""
    pos = np.asarray(pos_scores, dtype=float)
    neg = np.asarray(neg_scores, dtype=float)
    obs = auroc_from_scores(pos, neg)
    n_p, n_n = len(pos), len(neg)
    vals = np.empty(n_boot, dtype=float)
    for b in range(n_boot):
        ip = rng.integers(0, n_p, n_p)
        ineg = rng.integers(0, n_n, n_n)
        vals[b] = auroc_from_scores(pos[ip], neg[ineg])
    return {
        "auroc": round(obs, 4),
        "ci95": [
            round(float(np.nanpercentile(vals, 2.5)), 4),
            round(float(np.nanpercentile(vals, 97.5)), 4),
        ],
        "n_pos": int(n_p),
        "n_neg": int(n_n),
    }


def paired_bootstrap(
    arms: dict[str, np.ndarray],
    meas: np.ndarray,
    rng: np.random.Generator,
    n_boot: int = N_BOOT,
    ref_arm: str = "modell",
) -> dict:
    """Spearman rho med 95 %-CI samt parad bootstrap-skillnad mot kontrollarmar."""
    n = len(meas)
    meas_arr = np.asarray(meas, dtype=float)
    arrays = {k: np.asarray(v, dtype=float) for k, v in arms.items()}

    boot_rhos: dict[str, np.ndarray] = {k: np.empty(n_boot, dtype=float) for k in arrays}
    for b in range(n_boot):
        idx = rng.integers(0, n, n)
        m_sub = meas_arr[idx]
        for k, arr in arrays.items():
            boot_rhos[k][b] = spearman(arr[idx], m_sub)

    obs_rhos = {k: spearman(arr, meas_arr) for k, arr in arrays.items()}
    arm_stats = {}
    for k in arrays:
        lo = float(np.nanpercentile(boot_rhos[k], 2.5))
        hi = float(np.nanpercentile(boot_rhos[k], 97.5))
        arm_stats[k] = {"rho": round(obs_rhos[k], 4), "ci95": [round(lo, 4), round(hi, 4)]}

    paired_diffs = {}
    ref_boot = boot_rhos[ref_arm]
    ref_obs = obs_rhos[ref_arm]
    for k in arrays:
        if k == ref_arm:
            continue
        diffs = ref_boot - boot_rhos[k]
        d_lo = float(np.nanpercentile(diffs, 2.5))
        d_hi = float(np.nanpercentile(diffs, 97.5))
        d_obs = float(ref_obs - obs_rhos[k])
        paired_diffs[f"{ref_arm}_minus_{k}"] = {
            "diff": round(d_obs, 4),
            "ci95": [round(d_lo, 4), round(d_hi, 4)],
            "utesluter_noll_positivt": bool(d_obs > 0.0 and d_lo > 0.0),
        }

    perm = meas_arr.copy()
    rng.shuffle(perm)
    arm_stats["kontroll_permuterad"] = {
        "rho": round(spearman(arrays[ref_arm], perm), 4),
        "ci95": None,
    }
    return {"n": int(n), "arms": arm_stats, "paired_diff": paired_diffs}


def bigwig_window_means(bw_paths: list[Path], win: pd.DataFrame) -> np.ndarray:
    """Genomnormaliserat medelvärde per fönster ur bigWig-replikat (sumData / nBasesCovered)."""
    if win.empty:
        return np.zeros(0, dtype=float)
    rep_vals = []
    for path in bw_paths:
        vals = np.zeros(len(win), dtype=float)
        with pyBigWig.open(str(path)) as bw:
            hdr = bw.header()
            n_cov = max(int(hdr.get("nBasesCovered", 0)), 1)
            sum_data = float(hdr.get("sumData", 0.0))
            scale = sum_data / n_cov if sum_data > 0 else 1.0
            chroms = bw.chroms()
            for idx, r in enumerate(win.itertuples(index=False)):
                c = r.chrom
                if c not in chroms:
                    continue
                hi = min(int(r.end), chroms[c])
                lo = max(0, int(r.start))
                if hi <= lo:
                    continue
                v = bw.stats(c, lo, hi, type="mean")[0]
                if v is not None:
                    vals[idx] = float(v) / scale
        rep_vals.append(vals)
    return np.mean(rep_vals, axis=0)


def sample_random_300(
    fa: Fasta,
    chroms: tuple[str, ...],
    n_target: int,
    rng: np.random.Generator,
    width: int = PEAK_WIDTH,
    margin: int = 3_000_000,
) -> pd.DataFrame:
    """Sampla inbördes icke-överlappande 300 bp-fönster utan N på testkromosomerna."""
    rows: list[tuple[str, int, int]] = []
    starts_by_c: dict[str, list[int]] = {c: [] for c in chroms}
    tries = 0
    max_tries = n_target * 50
    while len(rows) < n_target and tries < max_tries:
        tries += 1
        c = chroms[int(rng.integers(len(chroms)))]
        sz = len(fa[c])
        s = int(rng.integers(margin, sz - margin - width))
        e = s + width
        sl = starts_by_c[c]
        pos = bisect.bisect_left(sl, s)
        if pos > 0 and sl[pos - 1] + width > s:
            continue
        if pos < len(sl) and sl[pos] < e:
            continue
        seq = str(fa[c][s:e]).upper()
        if len(seq) != width or "N" in seq:
            continue
        sl.insert(pos, s)
        rows.append((c, s, e))
    return pd.DataFrame(rows, columns=["chrom", "start", "end"])


def score_windows_repro_with_constants(
    peaks_by_pop: dict[str, list[list[pd.DataFrame] | pd.DataFrame]],
    norm_consts: dict[str, list[float]],
    win: pd.DataFrame,
) -> pd.DataFrame:
    """Skora godtyckliga fönster med train-konsensuskonstanter och replikatmaskning."""
    out = win.copy().reset_index(drop=True)
    for pop, reps in peaks_by_pop.items():
        raw_sigs = [max_signal_per_window(df, out) for df in reps]
        scaled = [rs / m if m > 0 else rs for rs, m in zip(raw_sigs, norm_consts[pop], strict=True)]
        has1 = raw_sigs[0] > 0.0
        has2 = raw_sigs[1] > 0.0
        both = has1 & has2
        neither = (~has1) & (~has2)
        mean_scaled = 0.5 * (scaled[0] + scaled[1])
        out[f"{pop}_raw"] = mean_scaled.astype(np.float32)
        out[pop] = np.where(both, mean_scaled, 0.0).astype(np.float32)
        out[f"{pop}_valid"] = both | neither
    return out


def eval_contrast_arms(
    label: str,
    pred: np.ndarray,
    meas_vec: np.ndarray,
    gc_vec: np.ndarray,
    pop1: str,
    pop2: str,
    wrong_pop1: str,
    wrong_pop2: str,
    rng: np.random.Generator,
    n_boot: int = N_BOOT,
    use_fixed_pseudo: bool = False,
) -> dict:
    """Utvärdera en kontrast med fem kontrollarmar via parad bootstrap."""
    p = {pop: pred[:, i] for i, pop in enumerate(POPS_6)}
    if use_fixed_pseudo:
        model_score = np.log2((p[pop1] + 0.01) / (p[pop2] + 0.01))
    else:
        model_score = log_ratio(p[pop1], p[pop2])
    arms = {
        "modell": model_score,
        "kontroll_naiv": norm(p[pop1] + p[pop2]),
        "kontroll_gc": gc_vec,
        "kontroll_fel_kontrast": log_ratio(p[wrong_pop1], p[wrong_pop2]),
        "kontroll_neonatal": log_ratio(p["P1SC"], p["P1HC"]),
    }
    res = paired_bootstrap(arms, meas_vec, rng=rng, n_boot=n_boot, ref_arm="modell")
    res["contrast"] = label
    return res


def evaluate_predictor(
    pred_fn_data: dict[str, np.ndarray],
    data_bundles: dict,
    rng_seed: int = C.RANDOM_SEED,
    n_boot: int = N_BOOT,
) -> dict:
    """Kör hela O1-O4 + T0_300 för en prediktor (antingen ensemble eller enskilt frö)."""
    rng = np.random.default_rng(rng_seed)
    i_p1sc = POPS_6.index("P1SC")
    i_p1hc = POPS_6.index("P1HC")
    i_p21c = POPS_6.index("P21cSC")
    i_brain = POPS_6.index("BRAIN_P0_ATAC")

    # T0_300 diagnos (rå och repro)
    t0_raw_df = data_bundles["t0_raw_df"]
    p_t0_raw = pred_fn_data["t0_raw"]
    rho_t0_raw = spearman(
        log_ratio(p_t0_raw[:, i_p1sc], p_t0_raw[:, i_p1hc]),
        log_ratio(t0_raw_df.P1SC_raw.to_numpy(), t0_raw_df.P1HC_raw.to_numpy()),
    )
    t0_repro_df = data_bundles["t0_repro_df"]
    p_t0_repro = pred_fn_data["t0_repro"]
    rho_t0_repro = spearman(
        log_ratio(p_t0_repro[:, i_p1sc], p_t0_repro[:, i_p1hc]),
        log_ratio(t0_repro_df.P1SC.to_numpy(), t0_repro_df.P1HC.to_numpy()),
    )

    # O1 Arm A (repro)
    o1_a_df = data_bundles["o1_a_df"]
    res_o1_a = eval_contrast_arms(
        "O1_K_HC_REPRO_Arm_A",
        pred_fn_data["o1_a"],
        log_ratio(o1_a_df.P21cSC.to_numpy(), o1_a_df.P1HC.to_numpy()),
        data_bundles["o1_a_gc"],
        pop1="P21cSC",
        pop2="P1HC",
        wrong_pop1="P21uSC",
        wrong_pop2="P1HC",
        rng=rng,
        n_boot=n_boot,
    )

    # O1 Arm B_300 (repro) + Arm B_300_raw (diagnos)
    o1_b_df = data_bundles["o1_b_df"]
    res_o1_b = eval_contrast_arms(
        "O1_K_HC_REPRO_Arm_B_300",
        pred_fn_data["o1_b"],
        log_ratio(o1_b_df.P21cSC.to_numpy(), o1_b_df.P1HC.to_numpy()),
        data_bundles["o1_b_gc"],
        pop1="P21cSC",
        pop2="P1HC",
        wrong_pop1="P21uSC",
        wrong_pop2="P1HC",
        rng=rng,
        n_boot=n_boot,
    )
    o1_b_raw_df = data_bundles["o1_b_raw_df"]
    res_o1_b_raw = eval_contrast_arms(
        "O1_K_HC_Arm_B_300_raw_diag",
        pred_fn_data["o1_b_raw"],
        log_ratio(o1_b_raw_df.P21cSC_raw.to_numpy(), o1_b_raw_df.P1HC_raw.to_numpy()),
        data_bundles["o1_b_raw_gc"],
        pop1="P21cSC",
        pop2="P1HC",
        wrong_pop1="P21uSC",
        wrong_pop2="P1HC",
        rng=rng,
        n_boot=n_boot,
    )

    # O2 K_UTR (repro) + Arm B_300 diagnos
    o2_a_df = data_bundles["o2_a_df"]
    res_o2_a = eval_contrast_arms(
        "O2_K_UTR_Arm_A",
        pred_fn_data["o2_a"],
        log_ratio(o2_a_df.P21cSC.to_numpy(), o2_a_df.P21uSC.to_numpy()),
        data_bundles["o2_a_gc"],
        pop1="P21cSC",
        pop2="P21uSC",
        wrong_pop1="P21uSC",
        wrong_pop2="P21cSC",
        rng=rng,
        n_boot=n_boot,
    )

    # O3_SLUMP_OCH_PERSIST
    p_persist = pred_fn_data["m_persist"]
    p_slump = pred_fn_data["k_slump"]
    p_shuf = pred_fn_data["k_blandad"]
    p_trans = pred_fn_data["m_transient"]
    p_brain = pred_fn_data["brain_open"]

    s_persist_p21 = p_persist[:, i_p21c]
    s_slump_p21 = p_slump[:, i_p21c]
    s_shuf_p21 = p_shuf[:, i_p21c]

    o3_1 = bootstrap_auroc(s_persist_p21, s_slump_p21, rng=rng, n_boot=n_boot)
    med_p = float(np.median(s_persist_p21))
    med_s = float(np.median(s_slump_p21))
    med_ratio = med_p / med_s if med_s > 0 else (float("inf") if med_p > 0 else 0.0)
    o3_1["median_persist"] = round(med_p, 5)
    o3_1["median_slump"] = round(med_s, 5)
    o3_1["median_ratio"] = round(med_ratio, 4)

    o3_2 = bootstrap_auroc(s_persist_p21, s_shuf_p21, rng=rng, n_boot=n_boot)
    o3_2["median_blandad"] = round(float(np.median(s_shuf_p21)), 5)

    score_persist_vs_p1 = np.log2((p_persist[:, i_p21c] + 0.01) / (p_persist[:, i_p1sc] + 0.01))
    score_trans_vs_p1 = np.log2((p_trans[:, i_p21c] + 0.01) / (p_trans[:, i_p1sc] + 0.01))
    o3_3 = bootstrap_auroc(score_persist_vs_p1, score_trans_vs_p1, rng=rng, n_boot=n_boot)

    score_persist_vs_brain = np.log2((p_persist[:, i_p21c] + 0.01) / (p_persist[:, i_brain] + 0.01))
    score_brain_vs_brain = np.log2((p_brain[:, i_p21c] + 0.01) / (p_brain[:, i_brain] + 0.01))
    o3_4 = bootstrap_auroc(score_persist_vs_brain, score_brain_vs_brain, rng=rng, n_boot=n_boot)

    # O4_EXT_MOGNAD
    res_o4 = eval_contrast_arms(
        "O4_EXT_MOGNAD",
        pred_fn_data["o4"],
        data_bundles["o4_bw_ratio"],
        data_bundles["o4_gc"],
        pop1="P21cSC",
        pop2="P1SC",
        wrong_pop1="P21uSC",
        wrong_pop2="P1SC",
        rng=rng,
        n_boot=n_boot,
        use_fixed_pseudo=True,
    )

    # Kriterieutvärdering
    o1_pass = bool(
        res_o1_a["arms"]["modell"]["rho"] >= 0.35
        and res_o1_a["paired_diff"]["modell_minus_kontroll_naiv"]["utesluter_noll_positivt"]
        and res_o1_a["paired_diff"]["modell_minus_kontroll_gc"]["utesluter_noll_positivt"]
        and res_o1_a["paired_diff"]["modell_minus_kontroll_fel_kontrast"]["utesluter_noll_positivt"]
        and res_o1_a["paired_diff"]["modell_minus_kontroll_neonatal"]["utesluter_noll_positivt"]
        and res_o1_b["paired_diff"]["modell_minus_kontroll_naiv"]["utesluter_noll_positivt"]
        and res_o1_b["paired_diff"]["modell_minus_kontroll_neonatal"]["utesluter_noll_positivt"]
    )
    o2_pass = bool(
        res_o2_a["arms"]["modell"]["rho"] >= 0.25
        and res_o2_a["paired_diff"]["modell_minus_kontroll_naiv"]["utesluter_noll_positivt"]
        and res_o2_a["paired_diff"]["modell_minus_kontroll_gc"]["utesluter_noll_positivt"]
        and res_o2_a["paired_diff"]["modell_minus_kontroll_fel_kontrast"]["utesluter_noll_positivt"]
        and res_o2_a["paired_diff"]["modell_minus_kontroll_neonatal"]["utesluter_noll_positivt"]
    )
    o3_pass = bool(
        o3_1["auroc"] >= 0.85
        and med_ratio > 2.0
        and o3_2["auroc"] >= 0.80
        and o3_3["auroc"] >= 0.65
        and o3_3["ci95"][0] > 0.55
        and o3_4["auroc"] >= 0.70
    )
    o4_pass = bool(
        res_o4["arms"]["modell"]["rho"] >= 0.15
        and res_o4["paired_diff"]["modell_minus_kontroll_naiv"]["utesluter_noll_positivt"]
        and res_o4["paired_diff"]["modell_minus_kontroll_gc"]["utesluter_noll_positivt"]
        and res_o4["paired_diff"]["modell_minus_kontroll_neonatal"]["utesluter_noll_positivt"]
    )

    same_sign = bool(
        res_o1_a["arms"]["modell"]["rho"] > 0.0
        and res_o1_a["paired_diff"]["modell_minus_kontroll_naiv"]["diff"] > 0.0
        and res_o1_a["paired_diff"]["modell_minus_kontroll_gc"]["diff"] > 0.0
        and res_o1_a["paired_diff"]["modell_minus_kontroll_fel_kontrast"]["diff"] > 0.0
        and res_o1_a["paired_diff"]["modell_minus_kontroll_neonatal"]["diff"] > 0.0
        and res_o1_b["paired_diff"]["modell_minus_kontroll_naiv"]["diff"] > 0.0
        and res_o1_b["paired_diff"]["modell_minus_kontroll_neonatal"]["diff"] > 0.0
        and res_o2_a["arms"]["modell"]["rho"] > 0.0
        and res_o2_a["paired_diff"]["modell_minus_kontroll_naiv"]["diff"] > 0.0
        and res_o2_a["paired_diff"]["modell_minus_kontroll_gc"]["diff"] > 0.0
        and res_o2_a["paired_diff"]["modell_minus_kontroll_fel_kontrast"]["diff"] > 0.0
        and res_o2_a["paired_diff"]["modell_minus_kontroll_neonatal"]["diff"] > 0.0
        and o3_1["auroc"] > 0.50
        and med_ratio > 1.0
        and o3_2["auroc"] > 0.50
        and o3_3["auroc"] > 0.50
        and o3_4["auroc"] > 0.50
        and res_o4["arms"]["modell"]["rho"] > 0.0
        and res_o4["paired_diff"]["modell_minus_kontroll_naiv"]["diff"] > 0.0
        and res_o4["paired_diff"]["modell_minus_kontroll_gc"]["diff"] > 0.0
        and res_o4["paired_diff"]["modell_minus_kontroll_neonatal"]["diff"] > 0.0
    )

    return {
        "T0_300_diagnos": {
            "n_raw": int(len(t0_raw_df)),
            "rho_raw": round(rho_t0_raw, 4),
            "n_repro": int(len(t0_repro_df)),
            "rho_repro": round(rho_t0_repro, 4),
        },
        "O1_K_HC_REPRO": {
            "arm_A": res_o1_a,
            "arm_B_300": res_o1_b,
            "arm_B_300_raw_diag": res_o1_b_raw,
            "pass": o1_pass,
        },
        "O2_K_UTR": {"arm_A": res_o2_a, "pass": o2_pass},
        "O3_SLUMP_OCH_PERSIST": {
            "vs_K_slump_300": o3_1,
            "vs_K_blandad_300": o3_2,
            "vs_M_TRANSIENT_TEST": o3_3,
            "vs_BRAIN_open": o3_4,
            "pass": o3_pass,
        },
        "O4_EXT_MOGNAD": {**res_o4, "pass": o4_pass},
        "criteria": {
            "O1_K_HC_REPRO": o1_pass,
            "O2_K_UTR": o2_pass,
            "O3_SLUMP_OCH_PERSIST": o3_pass,
            "O4_EXT_MOGNAD": o4_pass,
        },
        "same_sign": same_sign,
    }


def select_m_persist_test(distal_cons: pd.DataFrame) -> tuple[pd.DataFrame, str]:
    """Välj distala M_PERSIST_TEST på chr6/chr18 med förregistrerad fallback."""
    base_excl = (
        distal_cons["P21cSC_valid"]
        & (distal_cons["P1HC_raw"] == 0.0)
        & (distal_cons["BRAIN_P0_ATAC_raw"] == 0.0)
        & (distal_cons["BRAIN_P0_H3K27ac_raw"] == 0.0)
    )
    tier1 = distal_cons[
        base_excl & (distal_cons["P21cSC"] > 2.0) & (distal_cons["P21uSC_raw"] < 0.5)
    ]
    if len(tier1) >= 25:
        return tier1.reset_index(drop=True), "primar_P21cSC_gt_2.0"

    tier2 = distal_cons[
        base_excl & (distal_cons["P21cSC"] > 0.0) & (distal_cons["P21uSC_raw"] < 0.5)
    ]
    tier2 = tier2.sort_values("P21cSC", ascending=False).head(50)
    if len(tier2) >= 25:
        return tier2.reset_index(drop=True), "fallback_top50_P21uSC_lt_0.5"

    tier3 = distal_cons[
        base_excl
        & (distal_cons["P21cSC"] > 0.0)
        & (distal_cons["P21uSC_raw"] < distal_cons["P21cSC"])
    ]
    tier3 = tier3.sort_values("P21cSC", ascending=False).head(50)
    return tier3.reset_index(drop=True), "fallback_top50_P21uSC_lt_P21cSC"


def select_m_transient_test(
    distal_cons: pd.DataFrame, target_gc: np.ndarray, rng: np.random.Generator
) -> tuple[pd.DataFrame, str]:
    """Välj GC-matchad M_TRANSIENT_TEST på chr6/chr18 med förregistrerad fallback."""
    tier1 = distal_cons[
        distal_cons["P1SC_valid"]
        & (distal_cons["P1SC"] > 2.0)
        & (distal_cons["P1HC_raw"] == 0.0)
        & (distal_cons["P21cSC_raw"] < 0.2)
    ].reset_index(drop=True)
    matched1 = match_by_gc(target_gc, tier1, tier1["gc"].to_numpy(), GC_CALIPER, rng, ratio=1)
    if len(matched1) >= 25 or len(matched1) >= len(target_gc):
        return matched1, "primar_P1SC_gt_2.0"

    tier2 = distal_cons[
        distal_cons["P1SC_valid"]
        & (distal_cons["P1SC"] > 1.0)
        & (distal_cons["P1HC_raw"] == 0.0)
        & (distal_cons["P21cSC_raw"] < 0.5)
    ].sort_values("P1SC", ascending=False).head(max(len(target_gc) * 4, 200)).reset_index(drop=True)
    matched2 = match_by_gc(target_gc, tier2, tier2["gc"].to_numpy(), GC_CALIPER, rng, ratio=1)
    return matched2, "fallback_P1SC_gt_1.0"


def run_dry_run() -> int:
    print("TORRKÖRNING eval_orakel_300: verifierar filer, CUDA och syntetiska moduler ...")
    if not torch.cuda.is_available():
        print("FEL: torch.cuda.is_available() är False.")
        return 1
    req = [GENOME, REFSEQ]
    req.extend(EXT_RAW / fn for files in EXT_BW_SC.values() for fn in files)
    req.extend(p for files in POP_FILES.values() for p, _ in files)
    missing = [p for p in req if not p.exists()]
    if missing:
        for p in missing:
            print(f"SAKNAS: {p}")
        return 1
    print(f"  Verifierade {len(req)} indatafiler.")

    # Syntetisk Altschul-Erickson dinukleotidblandning
    rng = np.random.default_rng(C.RANDOM_SEED)
    s_orig = "".join(rng.choice(list("ACGT"), 300))
    s_shuf = dinuc_shuffle_exact(s_orig, rng)
    assert len(s_shuf) == 300
    assert s_shuf[0] == s_orig[0] and s_shuf[-1] == s_orig[-1]
    from collections import Counter
    d_orig = Counter(s_orig[i : i + 2] for i in range(len(s_orig) - 1))
    d_shuf = Counter(s_shuf[i : i + 2] for i in range(len(s_shuf) - 1))
    assert d_orig == d_shuf, "Exakt dinukleotidblandning bevarade inte dinukleotidtalen!"
    assert s_shuf != s_orig

    # Syntetisk AUROC + parad bootstrap + bigWig
    pos = np.array([3.0, 4.0, 5.0, 6.0, 7.0])
    neg = np.array([0.1, 0.2, 0.3, 0.4, 3.5])
    au = bootstrap_auroc(pos, neg, rng, n_boot=200)
    assert abs(au["auroc"] - 0.96) < 1e-6, f"Oväntad AUROC: {au}"

    with tempfile.TemporaryDirectory() as td:
        bw_p = Path(td) / "syn.bw"
        with pyBigWig.open(str(bw_p), "w") as bw:
            bw.addHeader([("chr1", 5000)])
            bw.addEntries(["chr1", "chr1"], [0, 1000], ends=[1000, 2000], values=[2.0, 6.0])
        w_df = pd.DataFrame({"chrom": ["chr1", "chr1"], "start": [0, 1000], "end": [1000, 2000]})
        cov = bigwig_window_means([bw_p], w_df)
        assert np.allclose(cov, [0.5, 1.5])

    ckpts_exist = all(model_ckpt_path(s).exists() for s in SEEDS)
    if ckpts_exist and MATRIX.exists() and META_PATH.exists():
        models = load_models(SEEDS, "cuda")
        raw = predict_raw_log1p(models, [s_orig, s_shuf], "cuda", batch_size=2)
        ens, _ = to_expm1_preds(raw)
        assert ens.shape == (2, len(POPS_6))
        print(f"  Alla 3 modeller laddade och körda på CUDA (ensemble-shape={ens.shape}).")
    else:
        print("  Notis: matris eller tränade modellvikter saknas ännu (körs i steg 3).")
    print("Dry-run OK.")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()
    if args.dry_run:
        return run_dry_run()

    if not torch.cuda.is_available():
        print("KRITISKT FEL: torch.cuda.is_available() är False.")
        return 1
    device = "cuda"
    assert MATRIX.exists() and META_PATH.exists(), "matrix_300_repro saknas!"

    meta = json.loads(META_PATH.read_text())
    norm_consts = meta["norm_constants_train_only"]
    models = load_models(SEEDS, device)
    print(f"Förregistrering {PREREG} | genombygge {C.GENOME_BUILD} | 3 frön på {device}")

    mat = pd.read_parquet(MATRIX)
    test_all = mat[(mat.split == "test") & (mat.chrom.isin(TEST_CHROMS))].reset_index(drop=True)
    test_cons = test_all[~test_all.is_closed_neg].copy().reset_index(drop=True)
    test_neg = test_all[test_all.is_closed_neg].copy().reset_index(drop=True)
    print(
        f"Test (chr6/chr18): {len(test_cons):,} konsensusfönster, "
        f"{len(test_neg):,} stängda negativ"
    )

    fa = Fasta(str(GENOME), sequence_always_upper=True)
    rng = np.random.default_rng(C.RANDOM_SEED)

    def fetch_seqs(df: pd.DataFrame) -> list[str]:
        return [
            str(fa[r.chrom][int(r.start) : int(r.end)]).upper()
            for r in df.itertuples(index=False)
        ]

    # 1. Konsensus-testfönster
    test_cons_seqs = fetch_seqs(test_cons)
    test_cons["gc"] = gc_content_seqs(test_cons_seqs)
    test_cons["has_n"] = [s.count("N") > 0 for s in test_cons_seqs]
    tss_by_chrom = load_tss_by_chrom()
    test_cons["tss_edge_dist"] = nearest_tss_edge_dist(test_cons, tss_by_chrom)

    t0_raw_mask = ((test_cons.P1SC_raw > 0) | (test_cons.P1HC_raw > 0)).to_numpy()
    t0_repro_mask = (
        ((test_cons.P1SC > 0) | (test_cons.P1HC > 0)) & test_cons.P1SC_valid & test_cons.P1HC_valid
    ).to_numpy()
    o1_a_mask = (
        ((test_cons.P21cSC > 0) | (test_cons.P1HC > 0))
        & test_cons.P21cSC_valid
        & test_cons.P1HC_valid
    ).to_numpy()
    o2_a_mask = (
        ((test_cons.P21cSC > 0) | (test_cons.P21uSC > 0))
        & test_cons.P21cSC_valid
        & test_cons.P21uSC_valid
    ).to_numpy()
    o4_mask = (
        ((test_cons.P21cSC > 0) | (test_cons.P1SC > 0))
        & test_cons.P21cSC_valid
        & test_cons.P1SC_valid
    ).to_numpy()

    # 2. Arm B_300: 20 000 slumpfönster på chr6/chr18
    print("Samplar 20 000 slumpfönster på chr6/chr18 (Arm B_300) ...")
    rnd_df = sample_random_300(fa, TEST_CHROMS, N_RANDOM, rng)
    peaks_by_pop = {
        pop: [read_peak_file(p, fmt, MIN_SIGNAL) for p, fmt in POP_FILES[pop]]
        for pop in POPS_6
    }
    rnd_scored = score_windows_repro_with_constants(peaks_by_pop, norm_consts, rnd_df)
    rnd_seqs = fetch_seqs(rnd_scored)
    rnd_gc = gc_content_seqs(rnd_seqs)
    o1_b_mask = (
        ((rnd_scored.P21cSC > 0) | (rnd_scored.P1HC > 0))
        & rnd_scored.P21cSC_valid
        & rnd_scored.P1HC_valid
    ).to_numpy()
    o1_b_raw_mask = ((rnd_scored.P21cSC_raw > 0) | (rnd_scored.P1HC_raw > 0)).to_numpy()

    # 3. O3-mängder: distala M_PERSIST_TEST, K_slump_300, K_blandad_300, M_TRANSIENT, BRAIN_open
    distal_cons = (
        test_cons[(test_cons.tss_edge_dist > TSS_DIST_MIN) & (~test_cons.has_n)]
        .copy()
        .reset_index(drop=True)
    )
    m_persist_df, persist_tier = select_m_persist_test(distal_cons)
    m_persist_seqs = fetch_seqs(m_persist_df)
    m_persist_gc = m_persist_df["gc"].to_numpy(dtype=float)

    test_neg["tss_edge_dist"] = nearest_tss_edge_dist(test_neg, tss_by_chrom)
    distal_neg = test_neg[test_neg.tss_edge_dist > TSS_DIST_MIN].copy().reset_index(drop=True)
    distal_neg_seqs = fetch_seqs(distal_neg)
    distal_neg["gc"] = gc_content_seqs(distal_neg_seqs)
    k_slump_df = match_by_gc(
        m_persist_gc,
        distal_neg,
        distal_neg["gc"].to_numpy(),
        GC_CALIPER,
        rng,
        ratio=N_SLUMP_MULT,
    )
    slump_ratio_used = N_SLUMP_MULT
    if len(k_slump_df) < len(m_persist_df):
        k_slump_df = match_by_gc(
            m_persist_gc,
            distal_neg,
            distal_neg["gc"].to_numpy(),
            GC_CALIPER,
            rng,
            ratio=1,
        )
        slump_ratio_used = 1
    k_slump_seqs = fetch_seqs(k_slump_df)

    k_blandad_seqs = [
        dinuc_shuffle_exact(seq, rng)
        for seq in m_persist_seqs
        for _ in range(N_SHUF_MULT)
    ]

    m_transient_df, transient_tier = select_m_transient_test(distal_cons, m_persist_gc, rng)
    m_transient_seqs = fetch_seqs(m_transient_df)

    brain_open_df = (
        test_cons[test_cons.BRAIN_P0_ATAC_valid & (test_cons.BRAIN_P0_ATAC > 2.0)]
        .copy()
        .reset_index(drop=True)
    )
    brain_open_seqs = fetch_seqs(brain_open_df)
    print(
        f"O3 mängder: M_PERSIST={len(m_persist_df)} ({persist_tier}), "
        f"K_slump_300={len(k_slump_df)} ({slump_ratio_used}:1), "
        f"K_blandad_300={len(k_blandad_seqs)}, "
        f"M_TRANSIENT={len(m_transient_df)} ({transient_tier}), "
        f"BRAIN_open={len(brain_open_df)}"
    )

    # 4. O4: GSE224563 H3K4me1 bigWig ±500 bp kring fönstermitten
    o4_df = test_cons[o4_mask].copy().reset_index(drop=True)
    o4_mids = (
        o4_df["start"].to_numpy(dtype=np.int64) + o4_df["end"].to_numpy(dtype=np.int64)
    ) // 2
    o4_bw_win = pd.DataFrame(
        {"chrom": o4_df["chrom"].to_numpy(), "start": o4_mids - 500, "end": o4_mids + 500}
    )
    print(
        f"Läser GSE224563 H3K4me1 bigWig (±500 bp) över {len(o4_bw_win):,} "
        "reproducerbara SC-fönster ..."
    )
    bw_p21 = bigwig_window_means([EXT_RAW / fn for fn in EXT_BW_SC["P21_SC"]], o4_bw_win)
    bw_p1 = bigwig_window_means([EXT_RAW / fn for fn in EXT_BW_SC["P1_SC"]], o4_bw_win)
    o4_bw_ratio = np.log2((bw_p21 + 0.05) / (bw_p1 + 0.05))

    # 5. Kör modellinferens en gång per sekvensmängd
    print("Kör deterministisk 3-frö-inferens på CUDA ...")
    raw_cons = predict_raw_log1p(models, test_cons_seqs, device)
    raw_rnd = predict_raw_log1p(models, rnd_seqs, device)
    raw_persist = predict_raw_log1p(models, m_persist_seqs, device)
    raw_slump = predict_raw_log1p(models, k_slump_seqs, device)
    raw_shuf = predict_raw_log1p(models, k_blandad_seqs, device)
    raw_trans = predict_raw_log1p(models, m_transient_seqs, device)
    raw_brain = predict_raw_log1p(models, brain_open_seqs, device)

    ens_cons, seeds_cons = to_expm1_preds(raw_cons)
    ens_rnd, seeds_rnd = to_expm1_preds(raw_rnd)
    ens_persist, seeds_persist = to_expm1_preds(raw_persist)
    ens_slump, seeds_slump = to_expm1_preds(raw_slump)
    ens_shuf, seeds_shuf = to_expm1_preds(raw_shuf)
    ens_trans, seeds_trans = to_expm1_preds(raw_trans)
    ens_brain, seeds_brain = to_expm1_preds(raw_brain)

    data_bundles = {
        "t0_raw_df": test_cons[t0_raw_mask].reset_index(drop=True),
        "t0_repro_df": test_cons[t0_repro_mask].reset_index(drop=True),
        "o1_a_df": test_cons[o1_a_mask].reset_index(drop=True),
        "o1_a_gc": test_cons.loc[o1_a_mask, "gc"].to_numpy(dtype=float),
        "o1_b_df": rnd_scored[o1_b_mask].reset_index(drop=True),
        "o1_b_gc": rnd_gc[o1_b_mask],
        "o1_b_raw_df": rnd_scored[o1_b_raw_mask].reset_index(drop=True),
        "o1_b_raw_gc": rnd_gc[o1_b_raw_mask],
        "o2_a_df": test_cons[o2_a_mask].reset_index(drop=True),
        "o2_a_gc": test_cons.loc[o2_a_mask, "gc"].to_numpy(dtype=float),
        "o4_bw_ratio": o4_bw_ratio,
        "o4_gc": o4_df["gc"].to_numpy(dtype=float),
    }

    def slice_pred(
        p_cons: np.ndarray,
        p_rnd: np.ndarray,
        p_p: np.ndarray,
        p_s: np.ndarray,
        p_sh: np.ndarray,
        p_t: np.ndarray,
        p_br: np.ndarray,
    ) -> dict[str, np.ndarray]:
        return {
            "t0_raw": p_cons[t0_raw_mask],
            "t0_repro": p_cons[t0_repro_mask],
            "o1_a": p_cons[o1_a_mask],
            "o1_b": p_rnd[o1_b_mask],
            "o1_b_raw": p_rnd[o1_b_raw_mask],
            "o2_a": p_cons[o2_a_mask],
            "o4": p_cons[o4_mask],
            "m_persist": p_p,
            "k_slump": p_s,
            "k_blandad": p_sh,
            "m_transient": p_t,
            "brain_open": p_br,
        }

    print("Utvärderar 3-frö-ensemblen och alla 3 enskilda frön (N_boot=2000) ...")
    ens_res = evaluate_predictor(
        slice_pred(ens_cons, ens_rnd, ens_persist, ens_slump, ens_shuf, ens_trans, ens_brain),
        data_bundles,
        rng_seed=C.RANDOM_SEED,
        n_boot=N_BOOT,
    )
    per_seed_res = {}
    for s in SEEDS:
        per_seed_res[str(s)] = evaluate_predictor(
            slice_pred(
                seeds_cons[s],
                seeds_rnd[s],
                seeds_persist[s],
                seeds_slump[s],
                seeds_shuf[s],
                seeds_trans[s],
                seeds_brain[s],
            ),
            data_bundles,
            rng_seed=C.RANDOM_SEED,
            n_boot=N_BOOT,
        )

    all_seeds_same_sign = all(per_seed_res[str(s)]["same_sign"] for s in SEEDS)
    ens_all_pass = all(ens_res["criteria"].values())
    verdict = "GO" if (ens_all_pass and all_seeds_same_sign) else "NO-GO"

    print(f"\n{'=' * 72}\nSTAGE-GATE O1-O4 (Ensemble, prereg {PREREG}):")
    for k, v in ens_res["criteria"].items():
        print(f"  {'PASS' if v else 'FAIL'}  {k}")
    print(f"  Samma tecken på alla 3 frön: {'JA' if all_seeds_same_sign else 'NEJ'}")
    print(f"  SAMLAT BESLUT: {verdict}\n{'=' * 72}")

    out_payload = {
        "test": "Inhemskt 300 bp replikatrent ensemble-orakel (O1-O4)",
        "prereg_commit": PREREG,
        "git_commit": git_commit(),
        "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
        "genome_build": C.GENOME_BUILD,
        "contains_alphagenome_output": False,
        "device": device,
        "seeds": SEEDS,
        "n_bootstrap": N_BOOT,
        "n_random_arm_b": N_RANDOM,
        "norm_constants_train_only": norm_consts,
        "o3_sets_meta": {
            "m_persist_n": int(len(m_persist_df)),
            "m_persist_tier": persist_tier,
            "k_slump_n": int(len(k_slump_df)),
            "k_slump_ratio": slump_ratio_used,
            "k_blandad_n": int(len(k_blandad_seqs)),
            "m_transient_n": int(len(m_transient_df)),
            "m_transient_tier": transient_tier,
            "brain_open_n": int(len(brain_open_df)),
        },
        "ensemble": ens_res,
        "per_seed": per_seed_res,
        "all_seeds_same_sign": all_seeds_same_sign,
        "verdict": verdict,
    }
    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    out_path = C.RESULTS / f"orakel_300_eval_{stamp}.json"
    out_path.write_text(json.dumps(out_payload, indent=2) + "\n")
    print(f"Sparat: {out_path.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
