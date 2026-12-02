#!/usr/bin/env python3
"""Utvardering av moget kromatinorakel (Plan B, P21cSC) pa undanhallna chr6 och chr18.

Forregistrering: docs/mogen_orakel_prereg.md (commit fc7884d).
Utvarderar om results/planb/model_best.pt kan forutsaga kromatinselektivitet for
mogna kokleara stadjeceller (P21cSC) i tva kontraster (K_HC och K_UTR), i bade
toppankrad Arm A och slumpad Arm B (normaliserad over konsensusfonstren), samt
extern radatavalidering pa H3K4me1 bigWig (M_EXT).

    python scripts/eval_mogen_orakel.py --dry-run
    python -u scripts/eval_mogen_orakel.py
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

from train_planb import GENOME, MATRIX, POPS, SmallCNN  # noqa: E402
from train_planb import one_hot as train_one_hot  # noqa: E402

from otoswitch import config as C  # noqa: E402
from otoswitch import encoding  # noqa: E402
from otoswitch.metrics import log_ratio, norm, spearman  # noqa: E402

PREREG = "fc7884d"
MODEL = ROOT / "results" / "planb" / "model_best.pt"
ATAC_RAW = ROOT / "data" / "raw" / "GSE150010"
EXT_RAW = ROOT / "data" / "raw" / "GSE224563"

EXT_BW: dict[str, list[str]] = {
    "P21SC": [
        "GSM7026030_P21_SC_H3K4me1_CutnTag_rep1.bw",
        "GSM7026031_P21_SC_H3K4me1_CutnTag_rep2.bw",
    ],
    "P1HC": [
        "GSM7026016_P1_HC_H3K4me1_CutnTag_rep1.bw",
        "GSM7026017_P1_HC_H3K4me1_CutnTag_rep2.bw",
    ],
}

TEST_CHROMS = ("chr6", "chr18")
WIDTH = 1000
N_RANDOM = 20_000
N_BOOT = 2000
BATCH_SIZE = 256
RHO_T0_PUBLICERAT = 0.4084
RHO_T0_TOLERANS = 0.002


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


def read_narrowpeak(path: Path) -> pd.DataFrame:
    with gzip.open(path, "rt") as fh:
        df = pd.read_csv(
            fh,
            sep="\t",
            header=None,
            names=[
                "chrom", "start", "end", "name", "score",
                "strand", "signalValue", "p", "q", "peak",
            ],
        )
    return df[["chrom", "start", "end", "signalValue"]]


def max_signal(peaks: pd.DataFrame, win: pd.DataFrame) -> np.ndarray:
    """Max signalValue per fonster med exakt intervalloverlapp."""
    vals = np.zeros(len(win), dtype=float)
    if peaks.empty or win.empty:
        return vals
    for chrom, grp in win.groupby("chrom", sort=False):
        sub = peaks[peaks.chrom == chrom]
        if sub.empty:
            continue
        order = np.argsort(sub.start.to_numpy())
        ps = sub.start.to_numpy()[order]
        pe = sub.end.to_numpy()[order]
        sig = sub.signalValue.to_numpy(dtype=float)[order]
        max_w = int(np.max(pe - ps))
        starts = grp.start.to_numpy()
        ends = grp.end.to_numpy()
        lo_arr = np.searchsorted(ps, starts - max_w, side="left")
        hi_arr = np.searchsorted(ps, ends, side="left")
        idx = grp.index.to_numpy()
        for k, (s, lo, hi) in enumerate(zip(starts, lo_arr, hi_arr, strict=True)):
            if hi > lo:
                mask = pe[lo:hi] > s
                if mask.any():
                    vals[idx[k]] = float(sig[lo:hi][mask].max())
    return vals


def consensus_norm_constants(
    peaks_by_pop: dict[str, list[pd.DataFrame]],
    consensus: pd.DataFrame,
) -> dict[str, list[float]]:
    """Berakna normaliseringskonstanter over KONSENSUSFONSTREN (aldrig slumpfonster)."""
    consts: dict[str, list[float]] = {}
    for pop, reps in peaks_by_pop.items():
        consts[pop] = [float(max_signal(df, consensus).mean()) for df in reps]
    return consts


def score_windows_with_constants(
    peaks_by_pop: dict[str, list[pd.DataFrame]],
    norm_consts: dict[str, list[float]],
    win: pd.DataFrame,
) -> dict[str, np.ndarray]:
    """Skora fonster med i forvag beraknade konsensuskonstanter."""
    out: dict[str, np.ndarray] = {}
    for pop, reps in peaks_by_pop.items():
        scaled = []
        for df, m in zip(reps, norm_consts[pop], strict=True):
            v = max_signal(df, win)
            scaled.append(v / m if m > 0 else v)
        out[pop] = np.mean(scaled, axis=0)
    return out


def bigwig_window_means(bw_paths: list[Path], win: pd.DataFrame) -> np.ndarray:
    """Genomnormaliserat medelvarde per fonster ur en lista bigWig-replikat."""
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
            for idx, r in enumerate(win.itertuples()):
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


def sample_random_windows(
    fa: Fasta,
    chroms: tuple[str, ...],
    width: int,
    n_target: int,
    rng: np.random.Generator,
    margin: int = 3_000_000,
) -> pd.DataFrame:
    """Slumpa n_target inbordes icke-overlappande fonster utan N-block."""
    rows = []
    starts_by_c: dict[str, list[int]] = {c: [] for c in chroms}
    tries = 0
    max_tries = n_target * 50
    while len(rows) < n_target and tries < max_tries:
        tries += 1
        c = chroms[int(rng.integers(len(chroms)))]
        size = len(fa[c])
        s = int(rng.integers(margin, size - margin - width))
        e = s + width
        sl = starts_by_c[c]
        pos = bisect.bisect_left(sl, s)
        if pos > 0 and sl[pos - 1] + width > s:
            continue
        if pos < len(sl) and sl[pos] < e:
            continue
        seq = str(fa[c][s:e])
        if seq.count("N") > width // 10:
            continue
        sl.insert(pos, s)
        rows.append({"chrom": c, "start": s, "end": e})
    return pd.DataFrame(rows)


def predict_planb(
    model: torch.nn.Module,
    fa: Fasta,
    win: pd.DataFrame,
    device: str,
    batch: int = BATCH_SIZE,
) -> np.ndarray:
    """Prediktera pa eval_planb.predict-skala: expm1(clip(out, 0, None))."""
    seqs = [str(fa[r.chrom][r.start:r.end]) for r in win.itertuples()]
    out = np.zeros((len(seqs), len(POPS)), dtype=np.float32)
    model.eval()
    with torch.no_grad():
        for i in range(0, len(seqs), batch):
            x = encoding.one_hot_batch(seqs[i:i + batch])
            out[i:i + x.shape[0]] = model(torch.from_numpy(x).to(device)).cpu().numpy()
    return np.expm1(np.clip(out, 0, None))


def gc_content_acgt(fa: Fasta, win: pd.DataFrame) -> np.ndarray:
    """Andel G+C av kanda A/C/G/T-baser per fonster."""
    out = np.empty(len(win), dtype=float)
    for k, r in enumerate(win.itertuples()):
        s = str(fa[r.chrom][r.start:r.end]).upper()
        n = s.count("A") + s.count("C") + s.count("G") + s.count("T")
        out[k] = (s.count("G") + s.count("C")) / n if n > 0 else np.nan
    return out


def paired_bootstrap(
    arms: dict[str, np.ndarray],
    meas: np.ndarray,
    rng: np.random.Generator,
    n_boot: int = N_BOOT,
    ref_arm: str = "modell",
) -> dict:
    """Berakna Spearman rho med 95 %-KI samt parad bootstrap-skillnad mot kontrollarmar."""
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
    return {"arms": arm_stats, "paired_diff": paired_diffs}


def eval_contrast(
    label: str,
    win: pd.DataFrame,
    pred_mat: np.ndarray,
    meas_vec: np.ndarray,
    fa: Fasta,
    pop1: str,
    pop2: str,
    wrong_pop1: str,
    wrong_pop2: str,
    rng: np.random.Generator,
    n_boot: int,
) -> dict:
    """Utvardera en kontrast med alla fem kontrollarmar via parad bootstrap."""
    p = {pop: pred_mat[:, i] for i, pop in enumerate(POPS)}
    arms = {
        "modell": log_ratio(p[pop1], p[pop2]),
        "kontroll_naiv": norm(p[pop1] + p[pop2]),
        "kontroll_neonatal": log_ratio(p["P1SC"], p["P1HC"]),
        "kontroll_fel_kontrast": log_ratio(p[wrong_pop1], p[wrong_pop2]),
        "kontroll_gc": gc_content_acgt(fa, win),
    }
    res = paired_bootstrap(arms, meas_vec, rng=rng, n_boot=n_boot, ref_arm="modell")
    res["n"] = int(len(win))
    res["contrast"] = label
    return res


def run_dry_run() -> int:
    """Verifiera alla filvagar och kor syntetiska enhetstester utan att rora testdata."""
    required = [MODEL, MATRIX, GENOME]
    required.extend(ATAC_RAW / fn for files in C.MEASURED.values() for fn in files)
    required.extend(EXT_RAW / fn for files in EXT_BW.values() for fn in files)

    missing = [p for p in required if not p.exists()]
    if missing:
        for p in missing:
            print(f"SAKNAS: {p}")
        return 1
    print(f"Alla {len(required)} indatafiler verifierade pa disk.")

    # 1. Bit-identisk one-hot
    seqs = ["ACGTNACGT" * 111 + "A", "ggggccccaaaannn" + "T" * 985]
    batch = encoding.one_hot_batch(seqs)
    for k, s in enumerate(seqs):
        assert np.array_equal(batch[k], train_one_hot(s)), "one_hot_batch avviker"

    # 2. Syntetisk konsensusnormalisering (aldrig over slumpfonstren)
    cons = pd.DataFrame({"chrom": ["chr1", "chr1"], "start": [0, 1000], "end": [1000, 2000]})
    rnd = pd.DataFrame({"chrom": ["chr1", "chr1"], "start": [5000, 6000], "end": [6000, 7000]})
    p_df = pd.DataFrame({
        "chrom": ["chr1", "chr1", "chr1"],
        "start": [100, 1100, 5100],
        "end": [300, 1300, 5300],
        "signalValue": [10.0, 30.0, 40.0],
    })
    consts = consensus_norm_constants({"P1": [p_df]}, cons)
    assert np.isclose(consts["P1"][0], 20.0), f"vantade 20.0, fick {consts}"
    scored = score_windows_with_constants({"P1": [p_df]}, consts, rnd)
    assert np.allclose(scored["P1"], [2.0, 0.0]), f"felaktig skalning: {scored}"

    # 3. Syntetisk parad bootstrap
    rng = np.random.default_rng(C.RANDOM_SEED)
    meas = np.linspace(0.0, 10.0, 200)
    arms = {
        "modell": meas + rng.normal(0, 0.1, 200),
        "kontroll_naiv": rng.normal(0, 1.0, 200),
    }
    pb = paired_bootstrap(arms, meas, rng, n_boot=200)
    assert pb["paired_diff"]["modell_minus_kontroll_naiv"]["utesluter_noll_positivt"]

    # 4. Syntetisk bigWig-tackning
    with tempfile.TemporaryDirectory() as td:
        bw_p = Path(td) / "syn.bw"
        with pyBigWig.open(str(bw_p), "w") as bw:
            bw.addHeader([("chr1", 5000)])
            bw.addEntries(["chr1", "chr1"], [0, 1000], ends=[1000, 2000], values=[2.0, 6.0])
        w_df = pd.DataFrame({"chrom": ["chr1", "chr1"], "start": [0, 1000], "end": [1000, 2000]})
        cov = bigwig_window_means([bw_p], w_df)
        assert np.allclose(cov, [0.5, 1.5]), f"vantade [0.5, 1.5], fick {cov}"

    print("Dry-run OK: alla filvagar och syntetiska kontroller passerade.")
    return 0


def _print_contrast_summary(title: str, res: dict) -> None:
    print(f"\n--- {title} (n = {res['n']:,}) ---")
    for name, st in res["arms"].items():
        ci = f"[{st['ci95'][0]:+.4f}, {st['ci95'][1]:+.4f}]" if st["ci95"] else "—"
        print(f"  {name:24} rho = {st['rho']:+.4f}  {ci}")
    for dname, dst in res["paired_diff"].items():
        flag = "JA" if dst["utesluter_noll_positivt"] else "NEJ"
        print(
            f"  parad {dname:30} {dst['diff']:+.4f} "
            f"[{dst['ci95'][0]:+.4f}, {dst['ci95'][1]:+.4f}]  >0: {flag}"
        )


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()
    if args.dry_run:
        return run_dry_run()

    device = C.CANONICAL_DEVICE
    if device == "cuda" and not torch.cuda.is_available():
        print("AVBRYTER: kanonisk enhet ar cuda men cuda saknas.")
        return 1

    print(f"Forregistrering {PREREG}   genombygge {C.GENOME_BUILD}   enhet {device}")
    ckpt = torch.load(MODEL, map_location=device, weights_only=False)
    assert list(ckpt["pops"]) == POPS, f"Ovantade kanaler i modell: {ckpt['pops']}"
    model = SmallCNN().to(device)
    model.load_state_dict(ckpt["state_dict"])
    model.eval()
    print(f"Modell laddad (val_loss {ckpt['val_loss']:.4f}, kanaler {POPS})")

    mat = pd.read_parquet(MATRIX)
    test_all = mat[(mat.split == "test") & (mat.chrom.isin(TEST_CHROMS))].reset_index(drop=True)
    consensus = mat[["chrom", "start", "end"]].reset_index(drop=True)
    print(f"Konsensusfonster totalt: {len(consensus):,} | test (chr6/chr18): {len(test_all):,}")

    fa = Fasta(str(GENOME), sequence_always_upper=True)
    rng = np.random.default_rng(C.RANDOM_SEED)

    # ---- M0: Reproduktionssparr pa T0 ----
    t0 = test_all[(test_all.P1SC > 0) | (test_all.P1HC > 0)].reset_index(drop=True)
    pred_t0 = predict_planb(model, fa, t0, device)
    i_p1sc, i_p1hc = POPS.index("P1SC"), POPS.index("P1HC")
    rho_t0 = spearman(
        log_ratio(pred_t0[:, i_p1sc], pred_t0[:, i_p1hc]),
        log_ratio(t0.P1SC.to_numpy(), t0.P1HC.to_numpy()),
    )
    m0_pass = abs(rho_t0 - RHO_T0_PUBLICERAT) <= RHO_T0_TOLERANS
    print(
        f"\nM0 reproduktion pa T0 (n = {len(t0):,}): rho = {rho_t0:+.4f} "
        f"(mal {RHO_T0_PUBLICERAT:+.4f} +/- {RHO_T0_TOLERANS:.3f}) -> "
        f"{'PASS' if m0_pass else 'FAIL'}"
    )

    # ---- Arm A: toppankrade testfonster i peak_matrix.parquet ----
    arm_a_hc = test_all[(test_all.P21cSC > 0) | (test_all.P1HC > 0)].reset_index(drop=True)
    pred_a_hc = predict_planb(model, fa, arm_a_hc, device)
    res_a_hc = eval_contrast(
        "K_HC_Arm_A",
        arm_a_hc,
        pred_a_hc,
        log_ratio(arm_a_hc.P21cSC.to_numpy(), arm_a_hc.P1HC.to_numpy()),
        fa,
        pop1="P21cSC",
        pop2="P1HC",
        wrong_pop1="P21uSC",
        wrong_pop2="P1HC",
        rng=rng,
        n_boot=N_BOOT,
    )
    _print_contrast_summary("K_HC Arm A (toppankrad)", res_a_hc)

    arm_a_utr = test_all[(test_all.P21cSC > 0) | (test_all.P21uSC > 0)].reset_index(drop=True)
    pred_a_utr = predict_planb(model, fa, arm_a_utr, device)
    res_a_utr = eval_contrast(
        "K_UTR_Arm_A",
        arm_a_utr,
        pred_a_utr,
        log_ratio(arm_a_utr.P21cSC.to_numpy(), arm_a_utr.P21uSC.to_numpy()),
        fa,
        pop1="P21cSC",
        pop2="P21uSC",
        wrong_pop1="P21uSC",
        wrong_pop2="P21cSC",
        rng=rng,
        n_boot=N_BOOT,
    )
    _print_contrast_summary("K_UTR Arm A (toppankrad)", res_a_utr)

    # ---- Arm B: 20 000 slumpade fonster, normaliserade over KONSENSUSFONSTREN ----
    print("\nBeraknar konsensusnormalisering over peak_matrix.parquet ...")
    peaks_by_pop = {
        pop: [read_narrowpeak(ATAC_RAW / fn) for fn in C.MEASURED[pop]]
        for pop in POPS
    }
    norm_consts = consensus_norm_constants(peaks_by_pop, consensus)
    for pop, vals in norm_consts.items():
        print(f"  {pop:8} konsensusmedel = {[round(v, 4) for v in vals]}")

    rnd = sample_random_windows(fa, TEST_CHROMS, WIDTH, N_RANDOM, rng)
    print(f"Slumpade fonster genererade: {len(rnd):,} (utan N-block, chr6/chr18)")
    rnd_scores = score_windows_with_constants(peaks_by_pop, norm_consts, rnd)
    for pop in POPS:
        rnd[pop] = rnd_scores[pop]

    arm_b_hc = rnd[(rnd.P21cSC > 0) | (rnd.P1HC > 0)].reset_index(drop=True)
    frac_zero_hc = 1.0 - len(arm_b_hc) / len(rnd)
    pred_b_hc = predict_planb(model, fa, arm_b_hc, device)
    res_b_hc = eval_contrast(
        "K_HC_Arm_B",
        arm_b_hc,
        pred_b_hc,
        log_ratio(arm_b_hc.P21cSC.to_numpy(), arm_b_hc.P1HC.to_numpy()),
        fa,
        pop1="P21cSC",
        pop2="P1HC",
        wrong_pop1="P21uSC",
        wrong_pop2="P1HC",
        rng=rng,
        n_boot=N_BOOT,
    )
    res_b_hc["frac_zero_both_pops"] = round(frac_zero_hc, 4)
    _print_contrast_summary(
        f"K_HC Arm B (slumpad med signal, nollandel {frac_zero_hc * 100:.1f} %)",
        res_b_hc,
    )

    arm_b_utr = rnd[(rnd.P21cSC > 0) | (rnd.P21uSC > 0)].reset_index(drop=True)
    frac_zero_utr = 1.0 - len(arm_b_utr) / len(rnd)
    pred_b_utr = predict_planb(model, fa, arm_b_utr, device)
    res_b_utr = eval_contrast(
        "K_UTR_Arm_B",
        arm_b_utr,
        pred_b_utr,
        log_ratio(arm_b_utr.P21cSC.to_numpy(), arm_b_utr.P21uSC.to_numpy()),
        fa,
        pop1="P21cSC",
        pop2="P21uSC",
        wrong_pop1="P21uSC",
        wrong_pop2="P21cSC",
        rng=rng,
        n_boot=N_BOOT,
    )
    res_b_utr["frac_zero_both_pops"] = round(frac_zero_utr, 4)
    _print_contrast_summary(
        f"K_UTR Arm B (slumpad med signal, nollandel {frac_zero_utr * 100:.1f} %)",
        res_b_utr,
    )

    # ---- M_EXT: Extern radatavalidering pa GSE224563 H3K4me1 bigWig ----
    print("\nLaser GSE224563 H3K4me1 bigWig-tackning pa slumpbakgrund och testfonster ...")
    p21_bw_paths = [EXT_RAW / fn for fn in EXT_BW["P21SC"]]
    p1hc_bw_paths = [EXT_RAW / fn for fn in EXT_BW["P1HC"]]

    bg_p21 = bigwig_window_means(p21_bw_paths, rnd)
    bg_p1hc = bigwig_window_means(p1hc_bw_paths, rnd)
    bg_med_p21 = float(np.median(bg_p21))
    bg_med_p1hc = float(np.median(bg_p1hc))
    print(f"  bakgrundsmedian (20k slump): P21_SC={bg_med_p21:.4f}, P1_HC={bg_med_p1hc:.4f}")

    test_bw_p21 = bigwig_window_means(p21_bw_paths, test_all)
    test_bw_p1hc = bigwig_window_means(p1hc_bw_paths, test_all)
    keep_ext = (test_bw_p21 > bg_med_p21) | (test_bw_p1hc > bg_med_p1hc)
    m_ext_win = test_all[keep_ext].reset_index(drop=True)
    pred_ext = predict_planb(model, fa, m_ext_win, device)
    res_ext = eval_contrast(
        "M_EXT_GSE224563_H3K4me1",
        m_ext_win,
        pred_ext,
        log_ratio(test_bw_p21[keep_ext], test_bw_p1hc[keep_ext]),
        fa,
        pop1="P21cSC",
        pop2="P1HC",
        wrong_pop1="P21uSC",
        wrong_pop2="P1HC",
        rng=rng,
        n_boot=N_BOOT,
    )
    res_ext["bg_median"] = {"P21_SC": round(bg_med_p21, 5), "P1_HC": round(bg_med_p1hc, 5)}
    _print_contrast_summary("M_EXT (GSE224563 H3K4me1 bigWig > bakgrundsmedian)", res_ext)

    # ---- Go/No-Go-kriterier ----
    m1_hc_pass = bool(
        res_a_hc["arms"]["modell"]["rho"] >= 0.30
        and res_a_hc["paired_diff"]["modell_minus_kontroll_naiv"]["utesluter_noll_positivt"]
        and res_b_hc["paired_diff"]["modell_minus_kontroll_naiv"]["utesluter_noll_positivt"]
    )
    m2_neonatal_pass = bool(
        res_a_hc["paired_diff"]["modell_minus_kontroll_neonatal"]["utesluter_noll_positivt"]
        or res_a_utr["paired_diff"]["modell_minus_kontroll_neonatal"]["utesluter_noll_positivt"]
    )
    m3_utr_pass = bool(
        res_a_utr["arms"]["modell"]["rho"] >= 0.20
        and res_a_utr["paired_diff"]["modell_minus_kontroll_naiv"]["utesluter_noll_positivt"]
        and res_a_utr["paired_diff"]["modell_minus_kontroll_neonatal"]["utesluter_noll_positivt"]
    )
    m4_ext_pass = bool(
        res_ext["arms"]["modell"]["rho"] > 0.15
        and res_ext["paired_diff"]["modell_minus_kontroll_naiv"]["utesluter_noll_positivt"]
        and res_ext["paired_diff"]["modell_minus_kontroll_gc"]["utesluter_noll_positivt"]
    )

    primary_pass = m0_pass and m1_hc_pass and m2_neonatal_pass and m3_utr_pass
    verdict = "GO" if primary_pass else "NO-GO"

    crit = {
        "M0_reproduktion_T0": m0_pass,
        "M1_HC_arm_A_och_B": m1_hc_pass,
        "M2_NEONATAL_SEP": m2_neonatal_pass,
        "M3_UTR_organ_specificitet": m3_utr_pass,
        "M4_EXT_sekundart_h3k4me1": m4_ext_pass,
    }
    print(f"\n{'=' * 70}\nForregistrerade kriterier (commit {PREREG}):")
    for k, v in crit.items():
        print(f"  {'PASS' if v else 'FAIL'}  {k}")
    print(f"\n  Samlad bedomning (M0 + M1_HC + M2_NEONATAL_SEP + M3_UTR): {verdict}")
    print(f"  Sekundart tvärlabbskriterium (M4_EXT): {'PASS' if m4_ext_pass else 'FAIL'}")

    out = {
        "test": "Utvardering av moget kromatinorakel (P21cSC) pa chr6/chr18",
        "prereg_commit": PREREG,
        "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
        "git_commit": git_commit(),
        "genome_build": C.GENOME_BUILD,
        "contains_alphagenome_output": False,
        "device": device,
        "model_path": str(MODEL.relative_to(ROOT)),
        "model_val_loss": float(ckpt["val_loss"]),
        "test_chroms": list(TEST_CHROMS),
        "n_bootstrap": N_BOOT,
        "random_seed": C.RANDOM_SEED,
        "normalisation": {
            "source": "konsensusfonster i peak_matrix.parquet",
            "n_consensus_windows": int(len(consensus)),
            "constants": norm_consts,
            "note": "slumpfonstren normaliseras ALDRIG over sig sjalva",
        },
        "M0": {
            "n_windows": int(len(t0)),
            "rho_T0": round(rho_t0, 4),
            "target_rho": RHO_T0_PUBLICERAT,
            "tolerance": RHO_T0_TOLERANS,
            "pass": m0_pass,
        },
        "K_HC": {"arm_A": res_a_hc, "arm_B": res_b_hc},
        "K_UTR": {"arm_A": res_a_utr, "arm_B": res_b_utr},
        "M_EXT": res_ext,
        "prereg_criteria": crit,
        "verdict": verdict,
    }
    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    out_path = C.RESULTS / f"mogen_orakel_{stamp}.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nSparat: {out_path.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
