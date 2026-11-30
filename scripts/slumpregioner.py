#!/usr/bin/env python3
"""Hur mycket flaterar toppankringen? Kriterium R1-R3.

Forregistrering: docs/slumpregioner_prereg.md, commit aacc427.
Atgardar punkt 6 i docs/sjalvgranskning.md, oppen sedan 2026-11-22.

Samtliga rapporterade korrelationer i projektet ar matta pa fonster som valts med hjalp
av facit. Detta skript mater samma sak pa SLUMPADE genomiska fonster.

DEN AVGORANDE KORREKTHETSPUNKTEN ar normaliseringen. build_peak_matrix_v2 normaliserar
varje replikat till medelvarde 1 over de fonster den far. Om slumpfonstren normaliserades
over sig sjalva vore arm A och B pa olika skalor, och jamforelsen meningslos. Darfor
beraknas normaliseringskonstanten over KONSENSUSFONSTREN (samma mangd som matrisen) och
tillampas pa slumpfonstren. Projektet har gatt i den fallan en gang: per-fonster- mot
genomtackande normalisering kastade om tecknet pa ett resultat.

    python scripts/slumpregioner.py [--dry-run]
"""

from __future__ import annotations

import argparse
import datetime as dt
import gzip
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
from train_planb_v2 import POPS, SmallCNN  # noqa: E402

from otoswitch import config as C  # noqa: E402
from otoswitch import encoding  # noqa: E402
from otoswitch.metrics import spearman  # noqa: E402

PREREG = "aacc427"
GENOME = ROOT / "data" / "raw" / "genome" / "mm10.fa"
MATRIX = ROOT / "data" / "processed" / "peak_matrix_v2.parquet"
MODEL = ROOT / "results" / "planb_v2" / "model_best.pt"
RAW = ROOT / "data" / "raw" / "GSE150010"

TEST_CHROMS = ("chr6", "chr18")
WIDTH = 1000
N_RANDOM = 20_000
N_BOOT = 1_000
POPS_NEEDED = ("P1SC", "P1HC")
FILES = {"P1SC": ["GSM4519366_P1SC_ATACseq_1.narrowPeak.gz",
                  "GSM4519367_P1SC_ATACseq_2.narrowPeak.gz"],
         "P1HC": ["GSM4519349_P1HC_ATACseq_1.narrowPeak.gz",
                  "GSM4519350_P1HC_ATACseq_2.narrowPeak.gz"]}


def read_peaks(fn: str) -> pd.DataFrame:
    with gzip.open(RAW / fn, "rt") as fh:
        df = pd.read_csv(fh, sep="\t", header=None,
                         names=["chrom", "start", "end", "name", "score", "strand",
                                "signalValue", "p", "q", "peak"])
    return df[["chrom", "start", "end", "signalValue"]]


def max_signal(peaks: pd.DataFrame, win: pd.DataFrame) -> np.ndarray:
    """Max signalValue per fonster. Samma regel som build_peak_matrix_v2."""
    vals = np.zeros(len(win), dtype=float)
    for chrom, grp in win.groupby("chrom", sort=False):
        sub = peaks[peaks.chrom == chrom]
        if sub.empty:
            continue
        order = np.argsort(sub.start.values)
        ps, pe = sub.start.values[order], sub.end.values[order]
        sig = sub.signalValue.values[order]
        left = np.searchsorted(pe, grp.start.to_numpy(), side="right")
        right = np.searchsorted(ps, grp.end.to_numpy(), side="left")
        idx = grp.index.to_numpy()
        for k, (lo, hi) in enumerate(zip(left, right, strict=True)):
            if hi > lo:
                vals[idx[k]] = sig[lo:hi].max()
    return vals


def log_ratio(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return np.log2((a + C.PSEUDOCOUNT) / (b + C.PSEUDOCOUNT))


def boot_ci(x: np.ndarray, y: np.ndarray, rng: np.random.Generator,
            n: int) -> tuple[float, float, float]:
    r = spearman(x, y)
    vals = [spearman(x[i], y[i]) for i in
            (rng.integers(0, len(x), len(x)) for _ in range(n))]
    return r, float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()
    n_rand = 500 if args.dry_run else N_RANDOM
    n_boot = 100 if args.dry_run else N_BOOT
    rng = np.random.default_rng(C.RANDOM_SEED)
    device = C.CANONICAL_DEVICE
    if device == "cuda" and not torch.cuda.is_available():
        print("AVBRYTER: kanonisk enhet ar cuda men cuda saknas.")
        return 1

    mat = pd.read_parquet(MATRIX)
    print(f"Forregistrering {PREREG}   genombygge {C.GENOME_BUILD}")
    print(f"konsensusfonster totalt: {len(mat)}")

    # ---- normaliseringskonstanter over KONSENSUSFONSTREN ----
    print("\nnormaliseringskonstanter ur konsensusmangden (ej ur slumpfonstren) ...")
    consensus = mat[["chrom", "start", "end"]].reset_index(drop=True)
    norm: dict[str, list[float]] = {}
    peaks_cache: dict[str, pd.DataFrame] = {}
    for pop in POPS_NEEDED:
        norm[pop] = []
        for fn in FILES[pop]:
            peaks_cache[fn] = read_peaks(fn)
            m = float(max_signal(peaks_cache[fn], consensus).mean())
            norm[pop].append(m)
            print(f"  {fn.split('_')[0]:12} {pop:6} medel over konsensus {m:.4f}")

    def population_values(win: pd.DataFrame, pop: str) -> np.ndarray:
        reps = []
        for fn, m in zip(FILES[pop], norm[pop], strict=True):
            v = max_signal(peaks_cache[fn], win)
            reps.append(v / m if m > 0 else v)
        return np.mean(reps, axis=0)

    # ---- fonstermangderna ----
    fa = Fasta(str(GENOME), sequence_always_upper=True)
    arm_a = mat[(mat.split == "test") & mat.chrom.isin(TEST_CHROMS)].copy()
    arm_a = arm_a[(arm_a.P1SC > 0) | (arm_a.P1HC > 0)].reset_index(drop=True)
    if args.dry_run:
        arm_a = arm_a.head(2000).reset_index(drop=True)
    print(f"\narm A toppankrad: {len(arm_a)} fonster pa {list(TEST_CHROMS)}")

    rows = []
    taken: dict[str, list[tuple[int, int]]] = {c: [] for c in TEST_CHROMS}
    tries = 0
    while len(rows) < n_rand and tries < n_rand * 50:
        tries += 1
        c = TEST_CHROMS[int(rng.integers(len(TEST_CHROMS)))]
        size = len(fa[c])
        s = int(rng.integers(3_000_000, size - 3_000_000))
        e = s + WIDTH
        if any(b > s and a < e for a, b in taken[c][-200:]):
            continue
        seq = str(fa[c][s:e])
        if seq.count("N") > WIDTH // 10:
            continue
        taken[c].append((s, e))
        rows.append({"chrom": c, "start": s, "end": e})
    rnd = pd.DataFrame(rows)
    print(f"slumpade fonster: {len(rnd)} (av {tries} forsok, N-block uteslutna)")

    # Arm A har sina varden ur matrisen; slumpfonstren maste raknas, med
    # konsensusmangdens normaliseringskonstanter.
    for pop in POPS_NEEDED:
        rnd[pop] = population_values(rnd[["chrom", "start", "end"]], pop)

    arm_b = rnd[(rnd.P1SC > 0) | (rnd.P1HC > 0)].reset_index(drop=True)
    frac_zero = 1.0 - len(arm_b) / len(rnd)
    print(f"arm B slumpad med signal: {len(arm_b)} fonster")
    print(f"arm C slumpad, allt: {len(rnd)} fonster, "
          f"andel med NOLL i bada populationerna: {frac_zero * 100:.1f} %")

    # ---- modellen ----
    ck = torch.load(MODEL, map_location=device, weights_only=False)
    model = SmallCNN().to(device)
    model.load_state_dict(ck["state_dict"])
    model.eval()
    i_sc, i_hc = POPS.index("P1SC"), POPS.index("P1HC")

    def predict(win: pd.DataFrame) -> np.ndarray:
        seqs = [str(fa[r.chrom][r.start:r.end]) for r in win.itertuples()]
        out = np.zeros((len(seqs), len(POPS)), dtype=np.float32)
        with torch.no_grad():
            for i in range(0, len(seqs), C.CANONICAL_BATCH):
                x = encoding.one_hot_batch(seqs[i:i + C.CANONICAL_BATCH])
                out[i:i + x.shape[0]] = model(
                    torch.from_numpy(x).to(device)).cpu().numpy()
        return np.expm1(np.clip(out, 0, None))

    def gc_of(win: pd.DataFrame) -> np.ndarray:
        out = []
        for r in win.itertuples():
            s = str(fa[r.chrom][r.start:r.end]).upper()
            n = sum(s.count(b) for b in "ACGT")
            out.append(sum(s.count(b) for b in "GC") / n if n else np.nan)
        return np.array(out)

    res: dict[str, dict] = {}
    for name, win in (("A_toppankrad", arm_a), ("B_slump_med_signal", arm_b),
                      ("C_slump_allt", rnd)):
        p = predict(win)
        meas = log_ratio(win.P1SC.to_numpy(), win.P1HC.to_numpy())
        arms = {"modell": log_ratio(p[:, i_sc], p[:, i_hc]),
                "kontroll_naiv": p[:, i_sc] + p[:, i_hc],
                "kontroll_gc": gc_of(win)}
        perm = meas.copy()
        rng.shuffle(perm)
        res[name] = {"n": int(len(win))}
        print(f"\n{name}  (n = {len(win)})")
        for arm, x in arms.items():
            r, lo, hi = boot_ci(np.asarray(x, dtype=float), meas, rng, n_boot)
            res[name][arm] = {"rho": r, "ci95": [lo, hi]}
            print(f"  {arm:16} rho {r:+.4f}  [{lo:+.4f}, {hi:+.4f}]")
        res[name]["kontroll_permuterad"] = {
            "rho": spearman(np.asarray(arms["modell"], dtype=float), perm), "ci95": None}

        # DIAGNOS, inget kriterium: parad bootstrap av SKILLNADEN modell - naiv.
        # R1 ar formulerat som icke-overlappande marginal-CI, vilket ar ett svagt
        # test for tva korrelationer pa SAMMA data: de delar brus, och marginella
        # intervall kan overlappa aven nar skillnaden ar entydig. Projektet anvander
        # parad bootstrap pa andra stallen (planb_resultat: +0,198 [+0,142; +0,251]).
        # Utfallet pa R1 avgors anda av R1:s egen formulering - detta rapporteras
        # separat, som diagnos.
        mdl = np.asarray(arms["modell"], dtype=float)
        nai = np.asarray(arms["kontroll_naiv"], dtype=float)
        diffs = []
        for _ in range(n_boot):
            i = rng.integers(0, len(meas), len(meas))
            diffs.append(spearman(mdl[i], meas[i]) - spearman(nai[i], meas[i]))
        d_lo, d_hi = float(np.percentile(diffs, 2.5)), float(np.percentile(diffs, 97.5))
        d_obs = spearman(mdl, meas) - spearman(nai, meas)
        res[name]["diagnos_parad_skillnad"] = {
            "diff": d_obs, "ci95": [d_lo, d_hi],
            "utesluter_noll": bool(d_lo > 0 or d_hi < 0)}
        print(f"  {'DIAGNOS parad':16} skillnad {d_obs:+.4f}  [{d_lo:+.4f}, {d_hi:+.4f}]"
              f"  {'utesluter noll' if (d_lo > 0 or d_hi < 0) else 'inkluderar noll'}")

        # Per-fonster-varden sparas, sa att diagnoser inte kraver en ny korning.
        pd.DataFrame({"chrom": win.chrom.to_numpy(), "start": win.start.to_numpy(),
                      "uppmatt": meas, "modell": mdl, "naiv": nai,
                      "gc": np.asarray(arms["kontroll_gc"], dtype=float)}).to_parquet(
            C.RESULTS / f"slumpregioner_{name}.parquet", index=False)
        print(f"  {'kontroll_permuterad':16} rho "
              f"{res[name]['kontroll_permuterad']['rho']:+.4f}")

    # ---- R1: slar modellen naiv i arm B? ----
    b = res["B_slump_med_signal"]
    r1 = bool(b["modell"]["ci95"][0] > b["kontroll_naiv"]["ci95"][1])
    print(f"\nR1 modell slar naiv i arm B med icke-overlappande CI: "
          f"{b['modell']['ci95'][0]:+.4f} mot {b['kontroll_naiv']['ci95'][1]:+.4f}"
          f"  -> {'PASS' if r1 else 'FAIL'}")

    # ---- R2: ar arm C tolkbar? ----
    r2 = True
    print(f"R2 arm C rapporteras med nollandelen: {frac_zero * 100:.1f} % "
          "-> PASS (tolkningssparr)")

    # ---- R3: degraderingen ----
    a_rho = res["A_toppankrad"]["modell"]["rho"]
    b_rho = b["modell"]["rho"]
    r3 = bool(np.isfinite(a_rho) and np.isfinite(b_rho))
    print(f"R3 degradering rho(A) - rho(B) = {a_rho - b_rho:+.4f} "
          f"({a_rho:+.4f} mot {b_rho:+.4f})  -> {'PASS' if r3 else 'FAIL'}")

    crit = {"R1_slar_naiv_utan_toppankring": r1, "R2_arm_C_tolkbar": r2,
            "R3_degradering_kvantifierad": r3}
    verdict = "STAR" if r1 else "FALLER (regionvalet flaterar)"
    print(f"\n{'-' * 72}")
    for k, v in crit.items():
        print(f"  {'PASS' if v else 'FAIL'}  {k}")
    print(f"\n  Utfall: {verdict}")

    out = {"test": "Slumpregionsarmen (punkt 6 i sjalvgranskningen)",
           "prereg_commit": PREREG,
           "git_commit": subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                                        capture_output=True, text=True).stdout.strip(),
           "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
           "genome_build": C.GENOME_BUILD, "contains_alphagenome_output": False,
           "dry_run": bool(args.dry_run), "test_chroms": list(TEST_CHROMS),
           "normalisation": {"source": "konsensusfonster", "constants": norm,
                             "note": "slumpfonstren normaliseras INTE over sig sjalva"},
           "n_random_requested": n_rand, "frac_zero_both_pops": frac_zero,
           "arms": res, "prereg_criteria": crit, "verdict": verdict,
           "n_bootstrap": n_boot, "random_seed": C.RANDOM_SEED}
    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    p = C.RESULTS / f"slumpregioner_{stamp}.json"
    p.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nSparat: {p.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
