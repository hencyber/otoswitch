#!/usr/bin/env python3
"""Stratifierat urval till vatlabb. Kriterium U1-U3.

Forregistrering: docs/urval_prereg.md, commit 8f71663.

Topplistans 50 har SOX-kopietal 1/12/37 i strata 1/2/3 - nastan en enda
konstruktionsgrad. Denna lista tar 10 per stratum, sa att kopietalet gar att testa som
en dos-responsserie i stallet for att vara konstant.

Rangordningen ar samma matt som den forregistrerade topplistan (exklusivitetsmarginalen).
Inget nytt matt infors, ingen troskel andras: alla 30 har redan passerat D1-D9 mot det
committade reference_lock.json.

    python scripts/urval.py [godkanda_<stamp>.csv]
"""

from __future__ import annotations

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

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from designref import MOTIF_FRAC_OF_MAX, SCAN_DEVICE, gc  # noqa: E402
from designref import OUT as REF_JSON  # noqa: E402
from inbaddning import embed, neutral_flank  # noqa: E402
from motivberoende import pwm_logodds, replace  # noqa: E402
from train_planb import POPS, SmallCNN  # noqa: E402

from otoswitch import config as C  # noqa: E402
from otoswitch import encoding, motifscan, reflock  # noqa: E402

PREREG = "8f71663"   # U3' i avsnitt 6, se nedan
GENOME = ROOT / "data" / "raw" / "genome" / "mm10.fa"
MODEL = ROOT / "results" / "planb" / "model_best.pt"
EXCL_MODEL = ROOT / "results" / "exklusivitet" / "model_best.pt"
MOTIF_DIR = ROOT / "data" / "motifs"
OUT_DIR = ROOT / "results" / "ap3"

STRATA = (1, 2, 3)
PER_STRATUM = 10
TARGET = 30
U1_MIN_PER_STRATUM = 3
U2_MIN_FRACTION = 0.80
N_ABL = 5
CORE, FULL = 300, 1000


def main() -> int:
    src = Path(sys.argv[1]) if len(sys.argv) > 1 else sorted(
        OUT_DIR.glob("godkanda_*.csv"))[-1]
    df = pd.read_csv(src)
    rng = np.random.default_rng(C.RANDOM_SEED)
    print(f"Forregistrering {PREREG}   kalla {src.name}   {len(df)} godkanda")

    ref = json.loads(REF_JSON.read_text())
    lock = reflock.verify(ref)
    print(f"referenslaset verifierat: {lock['reference_content_sha256'][:16]}...")

    df["margin"] = df.a3 - df.a3_need
    df["seq_sha"] = [hashlib.sha256(s.encode()).hexdigest() for s in df.seq]
    sizes = {k: int((df.n_sox == k).sum()) for k in STRATA}
    print("\nstrata fore urval: "
          + "  ".join(f"{k} saten: {v}" for k, v in sizes.items()))

    # ---- steg 2-4 i forregistreringen ----
    order = ["margin", "dsox", "a5", "seq_sha"]
    asc = [False, False, True, True]
    picked = []
    for k in STRATA:
        s = df[df.n_sox == k].sort_values(order, ascending=asc)
        take = s.head(min(PER_STRATUM, len(s))).copy()
        take["stratum"] = k
        take["rank_i_stratum"] = range(1, len(take) + 1)
        picked.append(take)
    sel = pd.concat(picked, ignore_index=True)

    shortfall = TARGET - len(sel)
    if shortfall > 0:
        biggest = max(sizes, key=lambda k: sizes[k])
        rest = df[(df.n_sox == biggest) & ~df.seq_sha.isin(sel.seq_sha)]
        fill = rest.sort_values(order, ascending=asc).head(shortfall).copy()
        fill["stratum"] = biggest
        fill["rank_i_stratum"] = range(PER_STRATUM + 1, PER_STRATUM + 1 + len(fill))
        sel = pd.concat([sel, fill], ignore_index=True)
        print(f"underskott {shortfall} fyllt ur stratum {biggest} "
              f"(storsta), enligt steg 3")

    print(f"\nurval: {len(sel)} kandidater")
    for k in STRATA:
        d = sel[sel.stratum == k]
        if len(d):
            print(f"  stratum {k}: {len(d):2} st   marginal median "
                  f"{d.margin.median():+.4f}   A1 median {d.a1.median():+.4f}")
        else:
            print(f"  stratum {k}:  0 st")

    # ---- U1 ----
    per = {k: int((sel.stratum == k).sum()) for k in STRATA}
    u1 = all(v >= U1_MIN_PER_STRATUM for v in per.values())
    print(f"\nU1 minst {U1_MIN_PER_STRATUM} per stratum: {per} -> "
          f"{'PASS' if u1 else 'FAIL'}")

    # ---- U2 ----
    top30 = df.sort_values(order, ascending=asc).head(TARGET)
    frac = float(sel.margin.median() / top30.margin.median())
    u2 = bool(frac >= U2_MIN_FRACTION)
    print(f"U2 medianmarginal >= {U2_MIN_FRACTION:.0%} av topp-30: "
          f"{sel.margin.median():.4f} mot {top30.margin.median():.4f} "
          f"= {frac:.1%} -> {'PASS' if u2 else 'FAIL'}")

    # ---- U3: rakna om varje rad fran sekvensen ----
    print("\nU3 omrakning fran sekvens ...")
    device = C.CANONICAL_DEVICE
    if device == "cuda" and not torch.cuda.is_available():
        print("AVBRYTER: kanonisk enhet ar cuda, men cuda ar inte tillgangligt.")
        return 1
    ck = torch.load(MODEL, map_location=device, weights_only=False)
    model = SmallCNN().to(device)
    model.load_state_dict(ck["state_dict"])
    model.eval()
    eck = torch.load(EXCL_MODEL, map_location=device, weights_only=False)
    excl = SmallCNN(n_out=1).to(device)
    excl.load_state_dict(eck["state_dict"])
    excl.eval()
    i_sc, i_hc, i_u = POPS.index("P1SC"), POPS.index("P1HC"), POPS.index("P21uSC")
    fa = Fasta(str(GENOME), sequence_always_upper=True)
    flank = neutral_flank(fa, np.random.default_rng(C.RANDOM_SEED))
    assert hashlib.sha256(flank.encode()).hexdigest() == lock["flank_sha256"]

    def raw(m, seqs, n_out):
        out = np.zeros((len(seqs), n_out), dtype=np.float32)
        with torch.no_grad():
            for i in range(0, len(seqs), C.CANONICAL_BATCH):
                x = encoding.one_hot_batch(seqs[i:i + C.CANONICAL_BATCH])
                out[i:i + x.shape[0]] = m(torch.from_numpy(x).to(device)).cpu().numpy()
        return out

    def recompute(cores: list[str]) -> pd.DataFrame:
        emb = [embed(c, "fast_neutral", flank, rng) for c in cores]
        p = np.expm1(np.clip(raw(model, emb, len(POPS)), 0, None))
        a1 = np.log2((p[:, i_sc] + 0.01) / (p[:, i_hc] + 0.01))
        a3 = 1.0 / (1.0 + np.exp(-raw(excl, emb, 1)[:, 0]))
        sox = json.loads((MOTIF_DIR / "SOX2_MA0143.5.json").read_text())["pfm"]
        lo = pwm_logodds(sox)
        thr = MOTIF_FRAC_OF_MAX * float(lo.max(axis=0).sum())
        hl = motifscan.scan(cores, lo, thr, SCAN_DEVICE)
        draws = []
        for d in range(N_ABL):
            # Sadd ur SEKVENSENS egen hash - samma definition som generera.py efter
            # avsnitt 11.3. Denna kontroll anvande den GAMLA delade strommen, vilket
            # gjorde U3:s dSOX-jamforelse till apples mot paron (avvikelse 1,16).
            abl = []
            for s_, h in zip(cores, hl, strict=True):
                r = np.random.default_rng([int.from_bytes(s_.encode()[:8], "big"), d])
                abl.append(embed(replace(s_, h, r) if h else s_,
                                 "fast_neutral", flank, r))
            pa = np.expm1(np.clip(raw(model, abl, len(POPS)), 0, None))
            draws.append(np.log2((pa[:, i_sc] + 0.01) / (pa[:, i_hc] + 0.01)))
        all_lo = {n: pwm_logodds(json.loads((MOTIF_DIR / m["file"]).read_text())["pfm"])
                  for n, m in json.loads(
                      (MOTIF_DIR / "index.json").read_text())["factors"].items()}
        return pd.DataFrame({
            "a1": a1, "a3": a3, "a4": [gc(c) for c in cores], "a5": p[:, i_u],
            "dsox": a1 - np.mean(np.stack(draws), axis=0),
            "n_sox": [len(h) for h in hl],
            "coverage": motifscan.coverage(cores, all_lo, MOTIF_FRAC_OF_MAX, SCAN_DEVICE),
            "repeat": [float(v) for v in encoding.longest_repeat_batch(cores)]})

    rc = recompute(sel.seq.tolist())
    # U3' (urval_prereg.md avsnitt 6): modellbaserade armar inom sitt uppmatta delta,
    # sekvensbaserade exakt. U3:s 1e-5 var 0,0007x delta for A1 - ett omojligt krav.
    delta = lock["delta"]
    bad = []
    for col in ("a1", "a3", "a4", "a5", "dsox", "n_sox", "coverage", "repeat"):
        d = np.abs(rc[col].to_numpy() - sel[col].to_numpy())
        worst = float(d.max())
        tol = delta.get(col, 0.0)
        ok = worst <= tol
        print(f"  {col:10} storsta avvikelse {worst:.3e}  tolerans {tol:.3e}  "
              f"{'OK' if ok else 'FEL'}" + (f"  ({worst / tol:.2f}x)" if tol else "  (exakt)"))
        if not ok:
            bad.append(col)
    u3 = not bad
    print(f"  U3 -> {'PASS' if u3 else 'FAIL (' + ', '.join(bad) + ')'}")

    crit = {"U1_alla_strata": u1, "U2_kvalitet_bevarad": u2,
            "U3prim_omraknad_inom_delta": u3}
    verdict = ("LEVERERBAR" if all(crit.values())
               else "TVASTRATUMMIG" if (u2 and u3) else "EJ LEVERERBAR")
    print(f"\n{'-' * 72}")
    for k, v in crit.items():
        print(f"  {'PASS' if v else 'FAIL'}  {k}")
    print(f"\n  Utfall: {verdict}")

    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    cols = ["stratum", "rank_i_stratum", "seq", "a1", "a3", "a3_need", "margin",
            "a4", "a5", "dsox", "n_sox", "coverage", "repeat", "n_neighbours",
            "neighbour_scope", "n_gfi1", "seq_sha"]
    sel[cols].sort_values(["stratum", "rank_i_stratum"]).to_csv(
        OUT_DIR / f"urval_vatlabb_{stamp}.csv", index=False)
    out = {"test": "Stratifierat urval till vatlabb", "prereg_commit": PREREG,
           "git_commit": subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                                        capture_output=True, text=True).stdout.strip(),
           "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
           "genome_build": C.GENOME_BUILD, "contains_alphagenome_output": False,
           "source": src.name, "n_qualified": int(len(df)),
           "strata_sizes": sizes, "selected_per_stratum": per,
           "target": TARGET, "per_stratum": PER_STRATUM,
           "reference_lock_sha256": lock["reference_content_sha256"],
           # Per-stratum figures used to go to stdout only, so the result document's
           # table could not be reconciled from the stored record. Verified on
           # 2026-12-13 to reproduce exactly from the tracked source CSV.
           "per_stratum_figures": {str(k): {
               "n_selected": int((sel.stratum == k).sum()),
               "median_margin": float(sel.loc[sel.stratum == k, "margin"].median()),
               "median_a1": float(sel.loc[sel.stratum == k, "a1"].median()),
           } for k in STRATA},
           "median_margin_selection": float(sel.margin.median()),
           "median_margin_top30": float(top30.margin.median()),
           "u2_fraction": frac, "prereg_criteria": crit, "verdict": verdict,
           "random_seed": C.RANDOM_SEED}
    (C.RESULTS / f"urval_{stamp}.json").write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nSparat: results/ap3/urval_vatlabb_{stamp}.csv och results/urval_{stamp}.json")
    return 0


if __name__ == "__main__":
    sys.exit(main())
