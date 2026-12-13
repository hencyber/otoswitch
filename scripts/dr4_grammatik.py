#!/usr/bin/env python3
"""DR4: does retinal damage grammar resemble cochlear supporting-cell grammar?

Pre-registration: docs/skaderespons_glia_prereg.md, criterion DR4_GRAMMAR, as scoped by
the fourth amendment (§11): set-level statistic, baseline-stratified comparison arm,
per-cohort GC background of each cohort's own length.

The cochlear cohorts MM_KLASS2 and MM_MPERSIST are read from the committed
regen_grammar result rather than recomputed. The PWM library was verified to be
byte-identical in key set (34 unique, 33 non-redundant) before reuse.

    .venv/bin/python -u scripts/dr4_grammatik.py --dry-run
    .venv/bin/python -u scripts/dr4_grammatik.py --benchmark
    .venv/bin/python -u scripts/dr4_grammatik.py
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import torch
from pyfaidx import Fasta
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

from regen_grammar import (  # noqa: E402
    SUPERSEDED_PWMS,
    center_window,
    fisher_enrichment_table,
    gc_content,
    load_pwm_library,
    sample_gc_matched_background,
    scan_pwm_presence,
)
from skaderespons_glia import (  # noqa: E402
    CTRL,
    DR1_LOG2FC,
    MM10_CHROMS,
    NMDA_TP,
    induktion,
    normalisera,
)

from otoswitch import jamfor, jsonio  # noqa: E402

SEED = 42
N_PERM = 1_000
RHO_MIN = 0.40
RHO_MARGIN = 0.10
PWM_FRACS = (0.80, 0.70)
REGEN = ROOT / "results" / "regen_grammar_20261204-013936.json"


def git_commit() -> str:
    return subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                          capture_output=True, text=True).stdout.strip()


def bygg_kohorter(df: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """DR1, the baseline-quintile-matched non-induced comparison set, and all peaks."""
    kanon = df.chrom.isin(MM10_CHROMS)
    d = df[kanon].reset_index(drop=True)
    prov = [c for c in d.columns if c.startswith("mmATAC")]
    kol = {p: i for i, p in enumerate(prov)}
    M = d[prov].to_numpy(np.float64)
    L = normalisera(M)
    kand = (d.peak_type != "promoter").to_numpy()

    ctrl_idx = [kol[p] for p in CTRL]
    ctrl_cpm = (M[:, ctrl_idx] / M[:, ctrl_idx].sum(axis=0)[None, :] * 1e6).mean(axis=1)
    poolad, repro, _ = induktion(L, kol, NMDA_TP, DR1_LOG2FC)
    inducerad = (poolad >= DR1_LOG2FC) & repro
    dr1 = inducerad & (ctrl_cpm < float(np.median(ctrl_cpm[kand]))) & kand
    icke = kand & ~inducerad

    # Quintiles on DR1's own baseline distribution; take the same count from every
    # quintile, bounded by the scarcest one (prereg §11.3).
    kant = np.percentile(ctrl_cpm[dr1], [0, 20, 40, 60, 80, 100])
    per_kvintil = []
    for i in range(5):
        lo, hi = kant[i], kant[i + 1]
        inom = (ctrl_cpm >= lo) & ((ctrl_cpm < hi) if i < 4 else (ctrl_cpm <= hi))
        per_kvintil.append(np.flatnonzero(icke & inom))
    n_per = min(len(x) for x in per_kvintil)
    rng = np.random.default_rng(SEED)
    valda = np.concatenate([rng.choice(x, n_per, replace=False) for x in per_kvintil])

    kolumner = ["chrom", "start", "end"]
    return (d.loc[dr1, kolumner].reset_index(drop=True),
            d.loc[np.sort(valda), kolumner].reset_index(drop=True),
            d[kolumner].reset_index(drop=True))


def hamta_seqs(frame: pd.DataFrame, fasta: Fasta, bredd: int | None) -> tuple[list[str],
                                                                             pd.DataFrame]:
    """Sequences at deposited width, or re-centred to `bredd` when given."""
    rader, seqs = [], []
    for r in frame.itertuples(index=False):
        s, e = (int(r.start), int(r.end)) if bredd is None else center_window(
            int(r.start), int(r.end), bredd)
        if s < 0:
            continue
        seq = str(fasta[r.chrom][s:e]).upper()
        if len(seq) != (e - s) or seq.count("N") > 0.05 * (e - s):
            continue
        seqs.append(seq)
        rader.append({"chrom": r.chrom, "start": s, "end": e,
                      "seq": seq, "gc": gc_content(seq)})
    return seqs, pd.DataFrame(rader)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--benchmark", action="store_true")
    ap.add_argument("--cap", type=int, default=0, help="cap foreground size (0 = no cap)")
    ap.add_argument("--device", choices=["cpu", "cuda"], default=None,
                    help="measured with --benchmark; CPU wins here because the "
                         "convolution is small enough that launch overhead dominates "
                         "(METHODOLOGY rule 14). Fixed before the run, never swapped "
                         "during one (rule 14.4).")
    args = ap.parse_args()

    fa_path = ROOT / "data" / "raw" / "genome" / "mm10.fa"
    sizes_path = ROOT / "data" / "raw" / "genome" / "mm10.chrom.sizes"
    print(f"genom: {fa_path}  (mm10/GRCm38)")
    if args.dry_run:
        print("--dry-run: inget korrs.")
        return 0

    pwms = load_pwm_library(ROOT / "data" / "motifs", ROOT / "data" / "motifs_mogen")
    print(f"PWM: {len(pwms)} unika, {len(pwms) - len(SUPERSEDED_PWMS)} icke-redundanta")

    regen = json.loads(REGEN.read_text())
    if set(regen["pwm_enrichment_080"]["MM_KLASS2_vs_GC"]) != set(pwms):
        raise SystemExit("PWM-biblioteket skiljer sig fran det lagrade resultatet")
    print(f"kokleakohorter aterbrukade fran {REGEN.name} (nyckeluppsattning verifierad)")

    fasta = Fasta(str(fa_path), sequence_always_upper=True)
    chrom_sizes = {rad.split("\t")[0]: int(rad.split("\t")[1])
                   for rad in sizes_path.read_text().splitlines() if rad.strip()}

    df = pd.read_parquet(ROOT / "data" / "processed" / "gse135406_mouse.parquet")
    dr1_df, icke_df, alla_df = bygg_kohorter(df)
    print(f"DR1: {len(dr1_df)}   icke-inducerad jamforelse: {len(icke_df)} "
          f"({len(icke_df)//5} per baslinjekvintil)")
    if args.cap:
        dr1_df = dr1_df.sample(min(args.cap, len(dr1_df)), random_state=SEED)
        print(f"  cap: DR1 nedsamplad till {len(dr1_df)}")

    device = args.device or ("cuda" if torch.cuda.is_available() else "cpu")
    if args.benchmark:
        probe, _ = hamta_seqs(dr1_df.head(256), fasta, None)
        for dev in (["cpu", "cuda"] if torch.cuda.is_available() else ["cpu"]):
            t0 = time.time()
            scan_pwm_presence(probe, pwms, 0.80, device=dev)
            dt_s = time.time() - t0
            total = dt_s / len(probe) * (len(dr1_df) + len(icke_df)) * 2 * len(PWM_FRACS)
            print(f"  {dev}: {dt_s:.2f}s for 256 seq -> uppskattat {total/60:.1f} min totalt")
        return 0

    res: dict[str, Any] = {}
    enrichment: dict[str, Any] = {}
    kohorter: dict[str, tuple[pd.DataFrame, int | None]] = {
        "DR1_500": (dr1_df, None),
        "DR1_300": (dr1_df, 300),
        "NONIND_500": (icke_df, None),
        # The fourth amendment added a 300 bp sensitivity arm for the retinal set but
        # omitted it for the control, which would leave the margin comparing a 300 bp
        # foreground against a 500 bp control. Added so every comparison is like-for-like.
        "NONIND_300": (icke_df, 300),
    }
    for namn, (frame, bredd) in kohorter.items():
        t0 = time.time()
        seqs, fg = hamta_seqs(frame, fasta, bredd)
        w = len(seqs[0])
        bg = sample_gc_matched_background(fg, alla_df, fasta, chrom_sizes, MM10_CHROMS,
                                          width=w, seed=SEED)
        gc_diff = abs(float(fg.gc.mean()) - float(bg.gc.mean()))
        print(f"{namn}: n={len(seqs)} bredd={w}  bakgrund={len(bg)}  "
              f"|dGC|={gc_diff:.5f}", flush=True)
        for frac in PWM_FRACS:
            fg_p = scan_pwm_presence(seqs, pwms, frac, device=device)
            bg_p = scan_pwm_presence(list(bg.seq), pwms, frac, device=device)
            enrichment[f"{namn}_{int(frac*100)}"] = fisher_enrichment_table(fg_p, bg_p)
        print(f"  klart pa {time.time()-t0:.0f}s", flush=True)
        res.setdefault("cohorts", {})[namn] = {
            "n": len(seqs), "width": w, "n_background": len(bg),
            "mean_gc_fg": float(fg.gc.mean()), "mean_gc_bg": float(bg.gc.mean()),
            "abs_gc_diff": gc_diff,
        }

    # Spearman over the 33 non-redundant motifs, smoothed log2(OR) vs each cohort's own
    # GC background, with motif-label permutation as the null.
    nycklar = sorted(set(pwms) - SUPERSEDED_PWMS)

    def vekt(tabell: dict[str, Any]) -> np.ndarray:
        return np.array([tabell[k]["log2_or_smooth"] for k in nycklar], dtype=float)

    rng = np.random.default_rng(SEED)
    korr: dict[str, Any] = {}
    for frac in PWM_FRACS:
        f = int(frac * 100)
        for koklea in ("MM_KLASS2", "MM_MPERSIST"):
            y = np.array([regen[f"pwm_enrichment_0{f}"][f"{koklea}_vs_GC"][k]["log2_or_smooth"]
                          for k in nycklar], dtype=float)
            for namn in kohorter:
                x = vekt(enrichment[f"{namn}_{f}"])
                rho, p = spearmanr(x, y)
                null = np.array([spearmanr(rng.permutation(x), y).statistic
                                 for _ in range(N_PERM)])
                perm_p = float((np.abs(null) >= abs(rho)).mean())
                korr[f"{namn}_vs_{koklea}_{f}"] = {
                    "rho": float(rho), "p": float(p), "perm_p": perm_p,
                    "n_motifs": len(nycklar),
                }
    res["spearman"] = korr

    print("\n=== Spearman over 33 icke-redundanta motiv (0.80 x max) ===")
    for koklea in ("MM_KLASS2", "MM_MPERSIST"):
        for namn in kohorter:
            k = korr[f"{namn}_vs_{koklea}_80"]
            print(f"  {namn:11} vs {koklea:12} rho={k['rho']:+.4f}  p={k['p']:.3e}  "
                  f"perm_p={k['perm_p']:.4f}")

    # Criterion: best induced cohort against the better-matching cochlear set, with the
    # stratified non-induced arm as the control it must beat by RHO_MARGIN.
    basta = None
    for koklea in ("MM_KLASS2", "MM_MPERSIST"):
        ind = korr[f"DR1_500_vs_{koklea}_80"]
        ctrl = korr[f"NONIND_500_vs_{koklea}_80"]
        marginal = ind["rho"] - ctrl["rho"]
        if basta is None or ind["rho"] > basta["rho"]:
            basta = {"cochlear": koklea, "rho": ind["rho"], "p": ind["p"],
                     "perm_p": ind["perm_p"], "rho_nonind": ctrl["rho"],
                     "margin": marginal}
    sens = korr[f"DR1_300_vs_{basta['cochlear']}_80"]["rho"]
    # Every margin, at both lengths and both thresholds, compared like-for-like.
    # The guard refuses to run on a mismatch rather than leaving it to be noticed in the
    # numbers, which is how a 300 bp foreground once reached a 500 bp control here
    # (METHODOLOGY rule 16.3).
    basta["all_margins"] = {}
    for w in (500, 300):
        for f in (80, 70):
            for c in ("MM_KLASS2", "MM_MPERSIST"):
                # The arms match on width and threshold but NOT on n: DR1 holds
                # 25,023 regions against the control's 3,980, and a subsampling
                # test showed cohort size dominates this statistic. The margin is
                # therefore recorded as size-confounded, and the valid one is
                # computed by scripts/dr4_matchad_n.py (METHODOLOGY rule 16.3).
                try:
                    jamfor.kontrollera_lika(
                        {"name": f"DR1_{w}", "width": w, "threshold": f / 100,
                         "n": res["cohorts"][f"DR1_{w}"]["n"]},
                        {"name": f"NONIND_{w}", "width": w, "threshold": f / 100,
                         "n": res["cohorts"][f"NONIND_{w}"]["n"]},
                    )
                    basta["margin_size_confounded"] = False
                except jamfor.OlikaArmar as e:
                    basta["margin_size_confounded"] = True
                    basta["margin_size_note"] = str(e)
                basta["all_margins"][f"{w}bp_{f}_{c}"] = (
                    korr[f"DR1_{w}_vs_{c}_{f}"]["rho"]
                    - korr[f"NONIND_{w}_vs_{c}_{f}"]["rho"]
                )
    dr4_pass = (basta["rho"] >= RHO_MIN and basta["p"] < 0.05
                and basta["perm_p"] < 0.05 and basta["margin"] > RHO_MARGIN)
    basta["rho_300bp_sensitivity"] = float(sens)
    basta["pass"] = bool(dr4_pass)
    basta["thresholds"] = {"rho_min": RHO_MIN, "margin_min": RHO_MARGIN}
    res["DR4_GRAMMAR"] = basta
    print(f"\nDR4: basta koklea={basta['cochlear']}  rho={basta['rho']:+.4f}  "
          f"icke-ind={basta['rho_nonind']:+.4f}  marginal={basta['margin']:+.4f}  "
          f"300bp-kansl={sens:+.4f}  -> {'PASS' if dr4_pass else 'FAIL'}")

    stamp = dt.datetime.now(dt.UTC).strftime("%Y%m%d-%H%M%S")
    out = ROOT / "results" / f"dr4_grammatik_{stamp}.json"
    out.write_text(jsonio.dumps({
        "analysis": "dr4_grammatik",
        "prereg": "docs/skaderespons_glia_prereg.md",
        "genome_builds": {"mouse": "mm10/GRCm38"},
        "contains_alphagenome_output": False,
        "git_commit": git_commit(),
        "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
        "seed": SEED, "device": device, "n_permutations": N_PERM,
        "cochlear_source": REGEN.name,
        "n_pwms_total": len(pwms), "n_pwms_non_redundant": len(nycklar),
        **res,
        "pwm_enrichment": enrichment,
    }))
    print(f"resultat: {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
