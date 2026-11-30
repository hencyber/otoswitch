#!/usr/bin/env python3
"""Referensfordelningen for AP3:s designfilter. Ingen kandidat ror detta skript.

Forregistrering: docs/designspec_prereg.md, commit 29c09c8.

Trosklarna i designspecifikationen ar angivna som PERCENTILER av de naturliga klass
2-lika karnorna, poangsatta pa exakt det satt kandidater ska poangsattas: centrala
300 bp i fast neutral flank. Detta skript beraknar de percentilerna och ingenting annat.

Att den beraknas fore generering ar hela poangen: en percentil som laggs fast innan
kandidaterna finns kan inte justeras efterat utan att git-diffen visar det.

    python scripts/designref.py --dry-run      # 40 toppar, snabb
    python scripts/designref.py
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
import torch
from pyfaidx import Fasta

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from inbaddning import embed, neutral_flank  # noqa: E402
from motivberoende import find_hits, pwm_logodds, replace  # noqa: E402

# Fyrakanalsmodellen - se rattelsen i designspec_prereg.md avsnitt 3.
# Inbaddningsvalideringen (rho = 0,8219) mattes pa denna checkpoint.
from train_planb import POPS, SmallCNN  # noqa: E402

from otoswitch import config as C  # noqa: E402
from otoswitch import encoding, motifscan, reflock  # noqa: E402
from otoswitch.metrics import spearman  # noqa: E402

PREREG = "29c09c8"
GENOME = ROOT / "data" / "raw" / "genome" / "mm10.fa"
BED = ROOT / "data" / "processed" / "klass2_lika_toppar.bed"
MODEL = ROOT / "results" / "planb" / "model_best.pt"
EXCL_MODEL = ROOT / "results" / "exklusivitet" / "model_best.pt"
MOTIF_DIR = ROOT / "data" / "motifs"
OUT = ROOT / "data" / "processed" / "designref.json"
CORES_OUT = ROOT / "data" / "processed" / "designref_cores.parquet"

FULL, CORE = 1000, 300
HELD_OUT = ("chr6", "chr18")        # modellens undanhallna kromosomer
MOTIF_FRAC_OF_MAX = 0.80            # samma troskel som motivberoende.py
GC_WINDOW = 0.02                    # D3:s matchningsfonster
GC_MIN_NEIGHBOURS = 50              # under detta: genomtackande mangd, enligt prereg
N_ABL = 5                           # ablationsdragningar per karna, medelvardesbildas
# Enhet for motivskanningen. Uppmatt pa 400 sekvenser x 8 motiv: numpy 137 ms,
# cuda 173 ms - konvolutionen ar for liten for att overforingen ska betala sig.
# Se docs/prestanda.md och regel 14. Mats om vid annan batchstorlek.
SCAN_DEVICE = "cpu"
STRATEGY = "fast_neutral"           # last i inbaddning_resultat.md


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def gc(seq: str) -> float:
    s = seq.upper()
    n = sum(s.count(b) for b in "ACGT")
    return float(sum(s.count(b) for b in "GC") / n) if n else float("nan")



def motif_coverage(seq: str, los: dict[str, np.ndarray]) -> float:
    """Andel baser tackta av NAGON konsensustraff. Union, sa overlapp raknas en gang.

    Behalls for enstaka sekvenser och som referens i test; i het kod anvands
    motifscan.coverage, som ar bitidentisk och 16x snabbare.
    """
    mask = np.zeros(len(seq), dtype=bool)
    for lo in los.values():
        t = MOTIF_FRAC_OF_MAX * float(lo.max(axis=0).sum())
        for a, b in find_hits(seq, lo, t):
            mask[a:b] = True
    return float(mask.mean())


def longest_repeat(seq: str, kmax: int = 150) -> int:
    """Langsta delstrang som forekommer minst tva ganger i sekvensen."""
    lo_k, hi_k, best = 4, min(kmax, len(seq) // 2), 0
    while lo_k <= hi_k:
        k = (lo_k + hi_k) // 2
        seen, dup = set(), False
        for i in range(len(seq) - k + 1):
            kmer = seq[i:i + k]
            if kmer in seen:
                dup = True
                break
            seen.add(kmer)
        if dup:
            best, lo_k = k, k + 1
        else:
            hi_k = k - 1
    return best

def load_cores(fa: Fasta, n_limit: int | None, rng: np.random.Generator) -> list[dict]:
    """Varje klass 2-lik topp som (fullangd 1 000 bp, central 300 bp-karna)."""
    rows = []
    for ln in BED.read_text().strip().split("\n"):
        f = ln.split("\t")
        rows.append((f[0], int(f[1]), int(f[2])))
    if n_limit is not None and n_limit < len(rows):
        idx = rng.choice(len(rows), n_limit, replace=False)
        rows = [rows[i] for i in sorted(idx)]
    out = []
    off = (FULL - CORE) // 2
    for c, a, b in rows:
        mid = (a + b) // 2
        full = str(fa[c][mid - FULL // 2: mid + FULL // 2])
        if len(full) < FULL or full.count("N") > FULL // 10:
            continue
        out.append({"chrom": c, "start": a, "end": b,
                    "full": full, "core": full[off:off + CORE]})
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true",
                    help="40 toppar, for att hitta buggar utan att branna tid")
    ap.add_argument("--update-lock", action="store_true",
                    help="skriv om reference_lock.json. Ska synas i en diff: det "
                         "ar detta som andrar vad kriterierna betyder.")
    args = ap.parse_args()
    rng = np.random.default_rng(C.RANDOM_SEED)
    device = "cuda" if torch.cuda.is_available() else "cpu"

    print(f"Forregistrering {PREREG}   genombygge {C.GENOME_BUILD}   enhet {device}")
    print(f"peakmangd {BED.name}  sha256 {sha256(BED)[:16]}...")

    # ---- modeller ----
    ck = torch.load(MODEL, map_location=device, weights_only=False)
    model = SmallCNN().to(device)
    model.load_state_dict(ck["state_dict"])
    model.eval()
    i_sc, i_hc = POPS.index("P1SC"), POPS.index("P1HC")
    i_u = POPS.index("P21uSC")
    print(f"orakel: {MODEL.relative_to(ROOT)}  POPS={POPS}")

    eck = torch.load(EXCL_MODEL, map_location=device, weights_only=False)
    excl = SmallCNN(n_out=1).to(device)
    excl.load_state_dict(eck["state_dict"])
    excl.eval()
    print(f"exklusivitet: {EXCL_MODEL.relative_to(ROOT)}  "
          f"sha256 {sha256(EXCL_MODEL)[:16]}...")

    def raw(m, seqs: list[str], n_out: int) -> np.ndarray:
        out = np.zeros((len(seqs), n_out), dtype=np.float32)
        with torch.no_grad():
            for i in range(0, len(seqs), 256):
                x = encoding.one_hot_batch(seqs[i:i + 256])
                out[i:i + x.shape[0]] = m(torch.from_numpy(x).to(device)).cpu().numpy()
        return out

    def a1_a5(seqs: list[str]) -> tuple[np.ndarray, np.ndarray]:
        """A1 log2(P1SC/P1HC) och A5 predikterad P21uSC."""
        p = np.expm1(np.clip(raw(model, seqs, len(POPS)), 0, None))
        a1 = np.log2((p[:, i_sc] + 0.01) / (p[:, i_hc] + 0.01))
        return a1, p[:, i_u]

    def a3(seqs: list[str]) -> np.ndarray:
        return 1.0 / (1.0 + np.exp(-raw(excl, seqs, 1)[:, 0]))

    fa = Fasta(str(GENOME), sequence_always_upper=True)
    cores = load_cores(fa, 40 if args.dry_run else None, rng)
    print(f"\n{len(cores)} klass 2-lika toppar inlasta "
          f"({sum(c['chrom'] in HELD_OUT for c in cores)} pa {list(HELD_OUT)})")

    # Egen rng for flanken, sa att varje skript far EXAKT samma flank oavsett hur
    # manga slumpdragningar som gjorts innan. Hashen loggas, och generatorn
    # verifierar mot den i stallet for att forutsatta att den blev samma.
    print("hamtar fast neutral flank (chr19, stangd i alla tolv matningar) ...")
    flank = neutral_flank(fa, np.random.default_rng(C.RANDOM_SEED))
    flank_sha = hashlib.sha256(flank.encode()).hexdigest()
    print(f"  {len(flank)} bp, GC {gc(flank):.3f}, sha256 {flank_sha[:16]}...")

    emb = [embed(c["core"], STRATEGY, flank, rng) for c in cores]

    # ---- A1, A4, A5 ----
    print("\nA1/A5 orakel ...")
    a1, a5 = a1_a5(emb)
    a4 = np.array([gc(c["core"]) for c in cores])

    # ---- A3 exklusivitet, plus en diagnos specifikationen inte hade ----
    print("A3 exklusivitet ...")
    a3_core = a3(emb)
    a3_full = a3([c["full"] for c in cores])
    rho_excl = spearman(a3_core, a3_full)
    print(f"  diagnos: rho(300 bp-karna, fullangd) = {rho_excl:.4f}")

    # ---- A2 SOX-beroende ----
    print("A2 SOX-beroende (ablation) ...")
    sox = json.loads((MOTIF_DIR / "SOX2_MA0143.5.json").read_text())["pfm"]
    lo_sox = pwm_logodds(sox)
    thr_sox = MOTIF_FRAC_OF_MAX * float(lo_sox.max(axis=0).sum())
    # dSOX medelvardesbildas over N_ABL utfyllnader. Med EN dragning flyttade sig den
    # betingade medianen fran +0,876 till +0,797 enbart for att rng-tillstandet bytte.
    # Medelvardet gjorde talet stabilare men inte oberoende av LISTANS ORDNING - darfor
    # sas varje karnas utfyllnad nu ur sin egen sekvens (avsnitt 11.3).
    cores_seq = [c["core"] for c in cores]
    hitlists = motifscan.scan(cores_seq, lo_sox, thr_sox, SCAN_DEVICE)
    n_sox = np.array([len(h) for h in hitlists])
    draws = []
    for d in range(N_ABL):
        # Sadd ur SEKVENSENS egen hash, inte ur en delad strom: dSOX ska vara en
        # egenskap hos karnan, inte hos listan den star i (avsnitt 11.3).
        abl = []
        for core, h in zip(cores_seq, hitlists, strict=True):
            r = np.random.default_rng([int.from_bytes(core.encode()[:8], "big"), d])
            abl.append(embed(replace(core, h, r) if h else core, STRATEGY, flank, r))
        draws.append(a1_a5(abl)[0])
        print(f"  ablationsdragning {d + 1}/{N_ABL}")
    stack = np.stack(draws)
    a2 = a1 - stack.mean(axis=0)
    a2_spread = float(np.mean(np.std(stack, axis=0, ddof=1)))
    print(f"  medelspridning mellan dragningar: {a2_spread:.4f}")


    # ---- A6 GFI1-saten ----
    print("A6 GFI1-saten ...")
    gfi = json.loads((MOTIF_DIR / "GFI1_MA0038.3.json").read_text())["pfm"]
    lo_gfi = pwm_logodds(gfi)
    thr_gfi = MOTIF_FRAC_OF_MAX * float(lo_gfi.max(axis=0).sum())
    a6 = np.array([len(h) for h in
                   motifscan.scan(cores_seq, lo_gfi, thr_gfi, SCAN_DEVICE)])

    # ---- D9:s referens: motivtackning och inre upprepning ----
    # Ett tak pa POANGEN hindrade inte att kandidaterna blev motivstaplar. Dessa tva
    # mater sekvensens form i stallet for modellens utfall. Se ap3_generering_resultat.md.
    print("D9-referens: motivtackning (8 faktorer) och langsta inre upprepning ...")
    all_lo = {}
    for name, meta in json.loads(
            (MOTIF_DIR / "index.json").read_text())["factors"].items():
        pfm = json.loads((MOTIF_DIR / meta["file"]).read_text())["pfm"]
        all_lo[name] = pwm_logodds(pfm)
    cov = motifscan.coverage(cores_seq, all_lo, MOTIF_FRAC_OF_MAX, SCAN_DEVICE)
    rep = np.array(encoding.longest_repeat_batch(cores_seq), dtype=float)
    print(f"  motivtackning: median {np.median(cov):.4f}  p95 {np.percentile(cov, 95):.4f}")
    print(f"  langsta upprepning: median {np.median(rep):.0f} bp  "
          f"p95 {np.percentile(rep, 95):.0f} bp")

    # ---- Regel 12: ar nollorna i A2 och A6 verkliga, eller en troskelartefakt? ----
    # En nolla som beror pa en for strang troskel ser ut som ett fynd och stoppar
    # inga larmklockor. Svepet gor kontrollen reproducerbar i stallet for muntlig.
    print("regel 12: troskelsvep for bada motiven ...")
    sweep = {}
    sw_idx = np.random.default_rng(C.RANDOM_SEED + 2).choice(
        len(cores), min(500, len(cores)), replace=False)
    for nm, lo_m in (("SOX2_MA0143.5", lo_sox), ("GFI1_MA0038.3", lo_gfi)):
        mx = float(lo_m.max(axis=0).sum())
        sweep[nm] = {"width_bp": int(lo_m.shape[1]), "max_score": mx, "fractions": {}}
        for fr in (0.65, 0.70, 0.75, 0.80, 0.85):
            h300 = [len(h) for h in motifscan.scan(
                [cores[i]["core"] for i in sw_idx], lo_m, fr * mx, SCAN_DEVICE)]
            h1000 = [len(h) for h in motifscan.scan(
                [cores[i]["full"] for i in sw_idx], lo_m, fr * mx, SCAN_DEVICE)]
            sweep[nm]["fractions"][f"{fr:.2f}"] = {
                "frac_ge1_300bp": float(np.mean(np.array(h300) > 0)),
                "mean_hits_300bp": float(np.mean(h300)),
                "frac_ge1_1000bp": float(np.mean(np.array(h1000) > 0)),
                "mean_hits_1000bp": float(np.mean(h1000))}
        f80 = sweep[nm]["fractions"]["0.80"]
        f65 = sweep[nm]["fractions"]["0.65"]
        print(f"  {nm:16} andel karnor med >=1 traff: "
              f"{f80['frac_ge1_300bp'] * 100:5.1f} % vid 80 % av max, "
              f"{f65['frac_ge1_300bp'] * 100:5.1f} % vid 65 %")

    # ---- percentilerna, bada referenserna ----
    held = np.array([c["chrom"] in HELD_OUT for c in cores])
    arms = {"A1_selektivitet": a1, "A2_dsox": a2, "A3_exklusivitet": a3_core,
            "A4_gc": a4, "A5_p21usc": a5, "A6_gfi1_traffar": a6.astype(float),
            "A7_motivtackning": cov, "A8_langsta_upprepning": rep,
            "A9_sox_kopietal": n_sox.astype(float)}

    def dist(v: np.ndarray) -> dict:
        """NaN = "ingen matning for den karnan", inte noll. Droppas, raknas separat."""
        f = v[np.isfinite(v)]
        if f.size == 0:
            return {"n": 0, "n_total": int(v.size), "p25": None, "median": None,
                    "p75": None, "mean": None, "sd": None}
        return {"n": int(f.size), "n_total": int(v.size),
                "p25": float(np.percentile(f, 25)), "median": float(np.median(f)),
                "p75": float(np.percentile(f, 75)),
                "p90": float(np.percentile(f, 90)),
                "p95": float(np.percentile(f, 95)),
                "p99": float(np.percentile(f, 99)),
                "max": float(np.max(f)),
                "mean": float(np.mean(f)),
                "sd": float(np.std(f, ddof=1)) if f.size > 1 else None}

    # A2 ar nollinflaterad: de flesta 300 bp-karnor saknar SOX-traff helt, och da ar
    # ablation per definition en nolloperation. Den BETINGADE fordelningen - karnor som
    # faktiskt har ett sate - ar den enda som bar information om magnitud.
    has_sox = n_sox > 0
    arms["A2_dsox_med_sox"] = np.where(has_sox, a2, np.nan)

    refs = {}
    for label, mask in (("undanhallen", held), ("genomtackande", np.ones_like(held))):
        if not mask.any():
            continue
        refs[label] = {k: dist(v[mask]) for k, v in arms.items()}

    print(f"\n{'arm':20} {'undanhallen (n=' + str(int(held.sum())) + ')':>34}"
          f"{'genomtackande (n=' + str(len(cores)) + ')':>34}")
    for k in arms:
        u = refs.get("undanhallen", {}).get(k)
        g = refs["genomtackande"][k]
        us = (f"p25 {u['p25']:+7.3f} med {u['median']:+7.3f} p75 {u['p75']:+7.3f}"
              if u and u["median"] is not None else " " * 34)
        if g["median"] is None:
            print(f"  {k:18} {us:>32}   (ingen matning)")
            continue
        print(f"  {k:18} {us:>32}  "
              f"p25 {g['p25']:+7.3f} med {g['median']:+7.3f} p75 {g['p75']:+7.3f}")

    # ---- D3:s GC-grannar: hur tunt blir det faktiskt? ----
    gc_held = a4[held]
    neigh = [int(np.sum(np.abs(gc_held - x) <= GC_WINDOW)) for x in a4]
    thin = int(np.sum(np.array(neigh) < GC_MIN_NEIGHBOURS))
    print(f"\nD3 GC-grannar inom +/-{GC_WINDOW} i den undanhallna mangden:")
    print(f"  median {int(np.median(neigh))}, min {min(neigh)}, max {max(neigh)}")
    print(f"  andel karnor under {GC_MIN_NEIGHBOURS} grannar: "
          f"{thin}/{len(neigh)} ({thin / len(neigh) * 100:.1f} %) "
          f"-> dessa utvarderas genomtackande, enligt forregistreringen")

    out = {
        "test": "Referensfordelning for AP3:s designfilter", "prereg_commit": PREREG,
        "git_commit": subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                                     capture_output=True, text=True).stdout.strip(),
        "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
        "genome_build": C.GENOME_BUILD, "contains_alphagenome_output": False,
        "dry_run": bool(args.dry_run),
        "peakset": {"file": str(BED.relative_to(ROOT)), "sha256": sha256(BED),
                    "n_used": len(cores), "n_held_out": int(held.sum())},
        "oracle": {"checkpoint": str(MODEL.relative_to(ROOT)), "pops": POPS,
                   "sha256": sha256(MODEL)},
        "exclusivity_model": {"checkpoint": str(EXCL_MODEL.relative_to(ROOT)),
                              "sha256": sha256(EXCL_MODEL)},
        "embedding": {"strategy": STRATEGY, "full_length": FULL, "core_length": CORE,
                      "flank_gc": gc(flank)},
        # Kanonisk konfiguration och delta med i utdatan, sa att laset kan lasa dem
        # och avbryta en korning som anvander nagot annat (avsnitt 11.1-11.2).
        "canonical": {"device": C.CANONICAL_DEVICE, "batch": C.CANONICAL_BATCH},
        "delta": (json.loads(C.DELTA_JSON.read_text())["delta"]
                  if C.DELTA_JSON.exists() else None),
        "motifs": {"sox2": "MA0143.5", "gfi1": "MA0038.3",
                   "threshold_frac_of_max": MOTIF_FRAC_OF_MAX,
                   "median_sox_hits_per_core": float(np.median(n_sox)),
                   "frac_cores_with_sox": float(np.mean(n_sox > 0)),
                   "frac_cores_with_gfi1": float(np.mean(a6 > 0)),
                   "threshold_sweep": sweep},
        "diagnostics": {"excl_rho_core_vs_full": rho_excl,
                        "dsox_draws": N_ABL,
                        "dsox_mean_sd_between_draws": a2_spread},
        "d9_reference": {"motifs": sorted(all_lo), "note":
                         "motivtackning = andel baser tackta av nagon konsensustraff"},
        "gc_neighbours": {"window": GC_WINDOW, "min_required": GC_MIN_NEIGHBOURS,
                          "median": int(np.median(neigh)), "min": min(neigh),
                          "n_below_min": thin},
        "reference": refs, "random_seed": C.RANDOM_SEED,
    }
    # Per-karna-tabellen: D3 kraver medianen bland GC-GRANNAR, alltsa varje karnas
    # egen (GC, A3) och inte bara en sammanfattning. Data, darfor ocommittad.
    import pandas as pd
    tbl = pd.DataFrame({
        "chrom": [c["chrom"] for c in cores],
        "start": [c["start"] for c in cores], "end": [c["end"] for c in cores],
        "held_out": held, "gc": a4, "a1": a1, "a3": a3_core, "a5": a5,
        "dsox": a2, "n_sox": n_sox, "n_gfi1": a6,
        "coverage": cov, "repeat": rep})
    tbl.to_parquet(CORES_OUT, index=False)
    out["cores_table"] = str(CORES_OUT.relative_to(ROOT))
    out["embedding"]["flank_sha256"] = flank_sha

    OUT.write_text(json.dumps(out, indent=2) + "\n")

    # ---- laset: committad kontroll av att trosklarna inte andrats tyst ----
    if args.dry_run:
        print("\ntorrkorning: laset rors inte och kontrolleras inte")
    elif args.update_lock:
        path = reflock.write(out, {"updated_by": "scripts/designref.py --update-lock"})
        print(f"\nLASET UPPDATERAT: {path.name} - granska diffen innan commit")
    else:
        try:
            reflock.verify(out)
            print("\nlaset stammer: trosklarna ar identiska med reference_lock.json")
        except reflock.ReferenceMismatch as e:
            print(f"\n{'!' * 72}\n{e}\n{'!' * 72}")
            return 1
    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    (C.RESULTS / f"designref_{stamp}.json").write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nSparat: {OUT.relative_to(ROOT)} och results/designref_{stamp}.json")
    print("\nIngen kandidat har poangsatts. Trosklarna ar nu tal.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
