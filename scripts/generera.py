#!/usr/bin/env python3
"""AP3: generera och filtrera 300 bp kandidatenhancers.

Forregistreringar: docs/designspec_prereg.md (29c09c8, kriterier D0-D7),
docs/generator_prereg.md (b892f27, sokningen).

Trosklarna kommer ur data/processed/designref.json och rors inte har. Budgeten ar
last i forregistreringen: 400 startpunkter, 250 steg, 8 varianter. En korning.

    python scripts/generera.py --dry-run     # 8 startpunkter, 20 steg
    python scripts/generera.py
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

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from designref import CORES_OUT, MOTIF_FRAC_OF_MAX, gc  # noqa: E402
from designref import OUT as REF_JSON  # noqa: E402
from inbaddning import embed, neutral_flank  # noqa: E402
from motivberoende import dinuc_fill, find_hits, pwm_logodds, replace  # noqa: E402
from train_planb import POPS, SmallCNN  # noqa: E402

from otoswitch import config as C  # noqa: E402
from otoswitch import encoding, motifscan, reflock  # noqa: E402

PREREG_SPEC, PREREG_GEN = "0ea5a87", "0ea5a87"   # D9/D10-tillagget
GENOME = ROOT / "data" / "raw" / "genome" / "mm10.fa"
BED = ROOT / "data" / "processed" / "klass2_lika_toppar.bed"
MODEL = ROOT / "results" / "planb" / "model_best.pt"
EXCL_MODEL = ROOT / "results" / "exklusivitet" / "model_best.pt"
MOTIF_DIR = ROOT / "data" / "motifs"
OUT_DIR = ROOT / "results" / "ap3"

CORE, FULL = 300, 1000
N_START, N_STEPS, K_VAR = 400, 250, 8
N_ABL = 5                      # samma som referensen
GC_WINDOW = 0.02
GC_MIN_NEIGHBOURS = 50
W_U, W_M, W_S = 2.0, 4.0, 20.0      # utriculus, exklusivitetsmarginal, straff
SOX_MIN, SOX_MAX = 1, 3             # D9a, naturligt maximum
SCAN_DEVICE = "cpu"                 # uppmatt, se docs/prestanda.md + regel 14
# D11' (designspec_prereg.md avsnitt 12): marginalkravet ar 2*delta, och delta ar
# maxet over HELA den naturliga karnmangden. Faktorn ar uppmatt: ett typiskt
# 400-urval ger halva det fulla maxet, och min forsta skattning var fel 1,07-3,05x.
MARGIN = 2.0
P_POINT, P_SOX, P_SEG = 0.80, 0.15, 0.05
TOP_N = 50
HELD_OUT = ("chr6", "chr18")


def sha(x: str | bytes) -> str:
    return hashlib.sha256(x.encode() if isinstance(x, str) else x).hexdigest()


def sox_consensus(pfm: dict) -> str:
    m = np.array([pfm[b] for b in "ACGT"], dtype=float)
    return "".join("ACGT"[i] for i in m.argmax(axis=0))


def mutate(seq: str, rng: np.random.Generator, sox: str) -> str:
    u = rng.random()
    s = list(seq)
    if u < P_POINT:
        for _ in range(int(rng.integers(1, 4))):
            i = int(rng.integers(len(s)))
            s[i] = "ACGT"[int(rng.integers(4))]
        return "".join(s)
    if u < P_POINT + P_SOX:
        i = int(rng.integers(len(seq) - len(sox)))
        return seq[:i] + sox + seq[i + len(sox):]
    a = int(rng.integers(len(seq) - 40))
    w = int(rng.integers(20, 41))
    return seq[:a] + dinuc_fill(w, rng, seq[a:a + w]) + seq[a + w:]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()
    n_start = 8 if args.dry_run else N_START
    n_steps = 20 if args.dry_run else N_STEPS
    rng = np.random.default_rng(C.RANDOM_SEED)
    # Kanonisk poangsattning (avsnitt 11.1). Ingen tyst fallback till cpu.
    device = C.CANONICAL_DEVICE
    if device == "cuda" and not torch.cuda.is_available():
        print("AVBRYTER: kanonisk enhet ar cuda, men cuda ar inte tillgangligt.")
        return 1
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    ref = json.loads(REF_JSON.read_text())
    # Trosklarna kommer ur en GITIGNORERAD fil som varje designref-korning skriver
    # over. Utan detta stopp kan en korning rapportera sig som forregistrerad mot
    # tal som inte langre ar de forregistrerade. Avbryter, utan tolerans.
    lock = reflock.verify(ref)
    D = lock["delta"]
    if not D:
        print("AVBRYTER: laset saknar delta. Kor scripts/matprecision.py forst.")
        return 1
    print(f"referenslaset verifierat: {lock['reference_content_sha256'][:16]}...")
    print(f"D11' marginal {MARGIN:g}x delta: " + "  ".join(f"{k} {v:.2e}" for k, v in D.items()))
    tbl = pd.read_parquet(CORES_OUT)
    print(f"Forregistreringar: spec {PREREG_SPEC}, generator {PREREG_GEN}")
    print(f"referens: {ref['peakset']['n_used']} karnor, "
          f"dSOX over {ref['diagnostics']['dsox_draws']} dragningar")

    # ---- trosklarna, lasta: lasta ur referensen, aldrig skrivna har ----
    def thr(arm: str, stat: str, scope: str = "undanhallen") -> float:
        return float(ref["reference"][scope][arm][stat])

    T = {"D1": thr("A1_selektivitet", "median"),
         "D8": thr("A1_selektivitet", "p95"),
         "D2": thr("A2_dsox_med_sox", "median"),
         "D4lo": thr("A4_gc", "p25"), "D4hi": thr("A4_gc", "p75"),
         "D5": thr("A5_p21usc", "p75"),
         "D9b": thr("A7_motivtackning", "p99"),
         "D9c": thr("A8_langsta_upprepning", "p99")}
    Tg = {"D1": thr("A1_selektivitet", "median", "genomtackande"),
          "D8": thr("A1_selektivitet", "p95", "genomtackande"),
          "D2": thr("A2_dsox_med_sox", "median", "genomtackande"),
          "D4lo": thr("A4_gc", "p25", "genomtackande"),
          "D4hi": thr("A4_gc", "p75", "genomtackande"),
          "D5": thr("A5_p21usc", "p75", "genomtackande"),
          "D9b": thr("A7_motivtackning", "p99", "genomtackande"),
          "D9c": thr("A8_langsta_upprepning", "p99", "genomtackande")}
    print(f"trosklar (undanhallen): D1>{T['D1']:+.3f} D2'>{T['D2']:+.3f} "
          f"D4 {T['D4lo']:.3f}-{T['D4hi']:.3f} D5<={T['D5']:+.3f} "
          f"D8<={T['D8']:+.3f}\n"
          f"  D9a SOX {SOX_MIN}-{SOX_MAX}  D9b tackning<={T['D9b']:.4f}  "
          f"D9c upprepning<={T['D9c']:.0f} bp")

    # ---- modeller ----
    ck = torch.load(MODEL, map_location=device, weights_only=False)
    model = SmallCNN().to(device)
    model.load_state_dict(ck["state_dict"])
    model.eval()
    i_sc, i_hc, i_u = POPS.index("P1SC"), POPS.index("P1HC"), POPS.index("P21uSC")
    eck = torch.load(EXCL_MODEL, map_location=device, weights_only=False)
    excl = SmallCNN(n_out=1).to(device)
    excl.load_state_dict(eck["state_dict"])
    excl.eval()

    fa = Fasta(str(GENOME), sequence_always_upper=True)
    flank = neutral_flank(fa, np.random.default_rng(C.RANDOM_SEED))
    fsha = sha(flank)
    assert fsha == ref["embedding"]["flank_sha256"], (
        "flanken ar inte densamma som referensen poangsattes i - avbryter")
    print(f"flank verifierad mot referensen: {fsha[:16]}...")

    def raw(m, seqs: list[str], n_out: int) -> np.ndarray:
        out = np.zeros((len(seqs), n_out), dtype=np.float32)
        with torch.no_grad():
            for i in range(0, len(seqs), C.CANONICAL_BATCH):
                x = encoding.one_hot_batch(seqs[i:i + C.CANONICAL_BATCH])
                out[i:i + x.shape[0]] = m(torch.from_numpy(x).to(device)).cpu().numpy()
        return out

    def arms(cores: list[str]) -> dict[str, np.ndarray]:
        """A1, A3, A4, A5 for en lista 300 bp-karnor."""
        emb = [embed(c, "fast_neutral", flank, rng) for c in cores]
        p = np.expm1(np.clip(raw(model, emb, len(POPS)), 0, None))
        a3 = 1.0 / (1.0 + np.exp(-raw(excl, emb, 1)[:, 0]))
        return {"a1": np.log2((p[:, i_sc] + 0.01) / (p[:, i_hc] + 0.01)),
                "a3": a3, "a4": np.array([gc(c) for c in cores]), "a5": p[:, i_u]}

    # D3:s referens forberaknas pa ett GC-rutnat. Att filtrera tabellen per sekvens
    # skulle bli 800 000 pandas-anrop; rutnatet ger exakt samma tal.
    GRID = np.round(np.arange(0.0, 1.0 + 1e-9, 0.001), 3)
    _h = tbl[tbl.held_out]
    _hg, _ha = _h.gc.to_numpy(), _h.a3.to_numpy()
    _ag, _aa = tbl.gc.to_numpy(), tbl.a3.to_numpy()
    _need = np.full(GRID.size, np.nan)
    _cnt = np.zeros(GRID.size, dtype=int)
    _scope: list[str] = []
    for gi, gv in enumerate(GRID):
        m = np.abs(_hg - gv) <= GC_WINDOW
        if m.sum() >= GC_MIN_NEIGHBOURS:
            _need[gi], _cnt[gi] = np.median(_ha[m]), int(m.sum())
            _scope.append("undanhallen")
        else:
            m2 = np.abs(_ag - gv) <= GC_WINDOW
            _need[gi] = np.median(_aa[m2]) if m2.any() else np.nan
            _cnt[gi] = int(m.sum())
            _scope.append("genomtackande")

    def _bin(g: np.ndarray) -> np.ndarray:
        return np.clip(np.round(np.asarray(g) * 1000).astype(int), 0, GRID.size - 1)

    def a3_neighbour_median(g: float) -> tuple[float, int, str]:
        i = int(_bin(np.array([g]))[0])
        return float(_need[i]), int(_cnt[i]), _scope[i]

    def shape(cores: list[str]) -> dict[str, np.ndarray]:
        """D9:s matt: kopietal, motivtackning, inre upprepning."""
        return {"n_sox": np.array([len(h) for h in motifscan.scan(
                    cores, lo_sox, thr_sox, SCAN_DEVICE)]),
                "cov": motifscan.coverage(cores, all_lo, MOTIF_FRAC_OF_MAX,
                                          SCAN_DEVICE),
                "rep": np.array(encoding.longest_repeat_batch(cores),
                                dtype=float)}

    def infeasible(a: dict[str, np.ndarray], sh: dict[str, np.ndarray]) -> np.ndarray:
        """D10: avstand till det tillatna omradet. Noll = tillaten variant."""
        return (np.clip(a["a1"] - (T["D8"] - MARGIN * D["a1"]), 0, None)
                + np.clip(T["D4lo"] - a["a4"], 0, None)
                + np.clip(a["a4"] - T["D4hi"], 0, None)
                + np.clip(SOX_MIN - sh["n_sox"], 0, None)
                + np.clip(sh["n_sox"] - SOX_MAX, 0, None)
                + np.clip(sh["cov"] - T["D9b"], 0, None)
                + np.clip(sh["rep"] - T["D9c"], 0, None) / 100.0)

    def objective(a: dict[str, np.ndarray],
                  sh: dict[str, np.ndarray]) -> np.ndarray:
        need = np.nan_to_num(_need[_bin(a["a4"])], nan=0.0)
        margin = a["a3"] - need                      # exklusivitetsmarginalen
        u_pen = np.clip(a["a5"] - T["D5"], 0, None)
        # min(A1, tak) mattas vid taket - darefter ligger all vinst i marginalen.
        return (np.minimum(a["a1"], T["D8"]) + W_M * margin - W_U * u_pen
                - W_S * infeasible(a, sh))

    # ---- startpunkter ----
    sox_pfm = json.loads((MOTIF_DIR / "SOX2_MA0143.5.json").read_text())["pfm"]
    lo_sox = pwm_logodds(sox_pfm)
    thr_sox = MOTIF_FRAC_OF_MAX * float(lo_sox.max(axis=0).sum())
    sox_seq = sox_consensus(sox_pfm)
    gfi_pfm = json.loads((MOTIF_DIR / "GFI1_MA0038.3.json").read_text())["pfm"]
    lo_gfi = pwm_logodds(gfi_pfm)
    thr_gfi = MOTIF_FRAC_OF_MAX * float(lo_gfi.max(axis=0).sum())
    gfi_seq = sox_consensus(gfi_pfm)
    print(f"SOX2-konsensus {sox_seq}, GFI1-konsensus {gfi_seq}")
    all_lo = {}
    for name, meta in json.loads(
            (MOTIF_DIR / "index.json").read_text())["factors"].items():
        all_lo[name] = pwm_logodds(
            json.loads((MOTIF_DIR / meta["file"]).read_text())["pfm"])

    gc_med = float(ref["reference"]["genomtackande"]["A4_gc"]["median"])
    starts, fam = [], []
    for _ in range(n_start // 2):
        p = [(1 - gc_med) / 2, gc_med / 2, gc_med / 2, (1 - gc_med) / 2]
        starts.append("".join(rng.choice(list("ACGT"), CORE, p=p)))
        fam.append("R")
    # Familj B: blandade naturliga karnor, fran andra kromosomer an referensen mats pa
    rows = [ln.split("\t") for ln in BED.read_text().strip().split("\n")]
    rows = [(c, int(a), int(b)) for c, a, b in rows if c not in HELD_OUT]
    pick = rng.choice(len(rows), n_start - len(starts), replace=False)
    for i in pick:
        c, a, b = rows[i]
        mid = (a + b) // 2
        s = str(fa[c][mid - CORE // 2: mid + CORE // 2])
        if len(s) < CORE or "N" in s:
            s = "".join(rng.choice(list("ACGT"), CORE))
        starts.append(dinuc_fill(CORE, rng, s))
        fam.append("B")
    print(f"\n{len(starts)} startpunkter: "
          f"{fam.count('R')} slumpade, {fam.count('B')} blandade")

    # ---- girig klattring, alla startpunkter parallellt over varianter ----
    cur = list(starts)
    cur_a, cur_s = arms(cur), shape(cur)
    cur_j = objective(cur_a, cur_s)
    print(f"start: J median {np.median(cur_j):+.3f}, "
          f"tillatna {int((infeasible(cur_a, cur_s) == 0).sum())}/{len(cur)}")
    for step in range(n_steps):
        best_j, best_seq = cur_j.copy(), list(cur)
        best_a, best_s = dict(cur_a), dict(cur_s)
        for _ in range(K_VAR):
            cand = [mutate(s, rng, sox_seq) for s in cur]
            a, sh = arms(cand), shape(cand)
            j = objective(a, sh)
            take = j > best_j
            for i in np.nonzero(take)[0]:
                best_seq[i] = cand[i]
                for k in best_a:
                    best_a[k][i] = a[k][i]
                for k in best_s:
                    best_s[k][i] = sh[k][i]
            best_j = np.where(take, j, best_j)
        cur, cur_j, cur_a, cur_s = best_seq, best_j, best_a, best_s
        if (step + 1) % max(1, n_steps // 10) == 0:
            ok = int((infeasible(cur_a, cur_s) == 0).sum())
            print(f"  steg {step + 1:4}/{n_steps}  J median {np.median(cur_j):+.3f}"
                  f"  A1 {np.median(cur_a['a1']):+.3f}"
                  f"  SOX {np.median(cur_s['n_sox']):.0f}"
                  f"  tillatna {ok}/{len(cur)}")

    # ---- kontrollarmar, samma filter ----
    print("\nkontrollarmar ...")
    k_shuf = [dinuc_fill(CORE, rng, s) for s in cur]
    gc_cand = float(np.median([gc(s) for s in cur]))
    p = [(1 - gc_cand) / 2, gc_cand / 2, gc_cand / 2, (1 - gc_cand) / 2]
    k_rand = ["".join(rng.choice(list("ACGT"), CORE, p=p)) for _ in cur]

    def dsox(cores: list[str]) -> tuple[np.ndarray, np.ndarray]:
        """dSOX som medelvarde over N_ABL utfyllnader - samma som referensen."""
        hl = motifscan.scan(cores, lo_sox, thr_sox, SCAN_DEVICE)
        n = np.array([len(h) for h in hl])
        base = arms(cores)["a1"]
        draws = []
        for d in range(N_ABL):
            # Sadd ur SEKVENSENS egen hash: dSOX ska vara en egenskap hos kandidaten,
            # inte hos listan den star i. Avvikelsen var 0,88 innan (avsnitt 11.3).
            abl = []
            for s_, h in zip(cores, hl, strict=True):
                r = np.random.default_rng([int.from_bytes(s_.encode()[:8], "big"), d])
                abl.append(replace(s_, h, r) if h else s_)
            draws.append(arms(abl)["a1"])
        return base - np.mean(np.stack(draws), axis=0), n

    def evaluate(cores: list[str], label: str) -> pd.DataFrame:
        a = arms(cores)
        sh = shape(cores)
        d2, nsox = dsox(cores)
        need, nn, scope = zip(*[a3_neighbour_median(g) for g in a["a4"]], strict=True)
        df = pd.DataFrame({"arm": label, "seq": cores, "a1": a["a1"], "a3": a["a3"],
                           "a4": a["a4"], "a5": a["a5"], "dsox": d2, "n_sox": nsox,
                           "a3_need": need, "n_neighbours": nn, "neighbour_scope": scope,
                           "coverage": sh["cov"], "repeat": sh["rep"],
                           "n_gfi1": [len(h) for h in motifscan.scan(
                               cores, lo_gfi, thr_gfi, SCAN_DEVICE)]})
        # D11: ett modellbaserat troskelutfall raknas bara med minst delta marginal.
        # GC, kopietal, tackning och upprepning raknas exakt ur sekvensen - U3 visade
        # avvikelse noll for alla fyra - och far darfor ingen marginal.
        for scope_name, th in (("", T), ("_g", Tg)):
            df["D1" + scope_name] = df.a1 > th["D1"] + MARGIN * D["a1"]
            df["D2" + scope_name] = (df.n_sox >= 1) & (
                df.dsox > th["D2"] + MARGIN * D["dsox"])
            df["D4" + scope_name] = (df.a4 >= th["D4lo"]) & (df.a4 <= th["D4hi"])
            df["D5" + scope_name] = df.a5 <= th["D5"] - MARGIN * D["a5"]
            df["D8" + scope_name] = df.a1 <= th["D8"] - MARGIN * D["a1"]
            df["D9b" + scope_name] = df.coverage <= th["D9b"]
            df["D9c" + scope_name] = df.repeat <= th["D9c"]
        df["D3"] = df.a3 > df.a3_need + MARGIN * D["a3"]
        df["D9a"] = (df.n_sox >= SOX_MIN) & (df.n_sox <= SOX_MAX)
        # Obestamd: ett modellbaserat varde ligger INOM +/-delta fran sin troskel, sa
        # utfallet skulle kunna vaxla med enhet eller batchstorlek.
        df["obestamd"] = (
            (np.abs(df.a1 - T["D1"]) <= MARGIN * D["a1"])
            | (np.abs(df.a1 - T["D8"]) <= MARGIN * D["a1"])
            | (np.abs(df.dsox - T["D2"]) <= MARGIN * D["dsox"])
            | (np.abs(df.a5 - T["D5"]) <= MARGIN * D["a5"])
            | (np.abs(df.a3 - df.a3_need) <= MARGIN * D["a3"]))
        df["pass_held"] = (df.D1 & df.D2 & df.D3 & df.D4 & df.D5 & df.D8
                       & df.D9a & df.D9b & df.D9c)
        df["pass_genome"] = (df.D1_g & df.D2_g & df.D3 & df.D4_g & df.D5_g
                             & df.D8_g & df.D9a & df.D9b_g & df.D9c_g)
        df["flagged"] = df.pass_held != df.pass_genome
        df["qualified"] = df.pass_held & ~df.flagged & ~df.obestamd
        return df

    res = pd.concat([evaluate(cur, "kandidat"), evaluate(k_shuf, "K-blandad"),
                     evaluate(k_rand, "K-slump")], ignore_index=True)

    print(f"\n{'arm':12} {'n':>5} {'D1':>5} {'D2':>5} {'D3':>5} {'D4':>5} {'D5':>5} "
          f"{'D8':>5} {'D9a':>5} {'D9b':>5} {'D9c':>5} {'pass':>6} {'flagg':>6} "
          f"{'obest':>6} {'godk':>6}")
    summary = {}
    for label, d in res.groupby("arm", sort=False):
        summary[label] = {
            "n": int(len(d)),
            **{k: int(d[k].sum()) for k in
               ("D1", "D2", "D3", "D4", "D5", "D8", "D9a", "D9b", "D9c")},
            "pass_held": int(d.pass_held.sum()), "flagged": int(d.flagged.sum()),
            "obestamd": int(d.obestamd.sum()),
            "qualified": int(d.qualified.sum()),
            "qualified_frac": float(d.qualified.mean())}
        s = summary[label]
        print(f"  {label:10} {s['n']:5} {s['D1']:5} {s['D2']:5} {s['D3']:5} "
              f"{s['D4']:5} {s['D5']:5} {s['D8']:5} {s['D9a']:5} {s['D9b']:5} "
              f"{s['D9c']:5} {s['pass_held']:6} {s['flagged']:6} "
              f"{s['obestamd']:6} {s['qualified']:6}")

    cand_frac = summary["kandidat"]["qualified_frac"]
    ctrl = max(summary["K-blandad"]["qualified_frac"],
               summary["K-slump"]["qualified_frac"])
    d6 = bool(ctrl < cand_frac / 10) if cand_frac > 0 else False
    n_ok = summary["kandidat"]["qualified"]
    print(f"\nD6 kontrollarmarnas andel < 1/10 av kandidaternas: "
          f"{ctrl:.4f} mot {cand_frac / 10:.4f}  -> {'PASS' if d6 else 'FAIL'}")

    # ---- GFI1-armen: satts in EFTER optimeringen ----
    # Med ett tak ar "hogst A1" inte langre "bast". Topplistan rangordnas pa
    # exklusivitetsmarginalen over GC-grannarnas median - det kriterium som ar
    # svarast att na och som bar sakerhetsargumentet.
    q = res[(res.arm == "kandidat") & res.qualified].copy()
    q["a3_margin"] = q.a3 - q.a3_need
    top = q.nlargest(TOP_N, "a3_margin").copy()
    gfi_rows = []
    if len(top):
        print(f"\nGFI1-arm pa {len(top)} kandidater ...")
        for s, a1_0 in zip(top.seq, top.a1, strict=True):
            variants = [s[:i] + gfi_seq + s[i + len(gfi_seq):]
                        for i in range(0, CORE - len(gfi_seq), 10)]
            a = arms(variants)
            # "Sanker A1 minst" betyder narmast ursprungsvardet, inte hogst mojligt:
            # att maximera A1 skulle trycka kandidaten over D8:s tak.
            best = int(np.argmin(np.abs(a["a1"] - a1_0)))
            gfi_rows.append({"seq": variants[best], "a1": float(a["a1"][best]),
                             "a3": float(a["a3"][best]), "a4": float(a["a4"][best]),
                             "a5": float(a["a5"][best]),
                             "insert_pos": best * 10,
                             "a1_utan_sate": float(a1_0),
                             "D8": bool(a["a1"][best] <= T["D8"]),
                             "n_gfi1": len(find_hits(variants[best], lo_gfi, thr_gfi))})
        g = pd.DataFrame(gfi_rows)
        print(f"  A1 median utan sate {top.a1.median():+.3f}, "
              f"med sate {g.a1.median():+.3f} "
              f"(kostnad {top.a1.median() - g.a1.median():+.3f})")

    verdict = ("GO" if (d6 and n_ok >= 20) else
               "DELVIS" if (d6 and n_ok > 0) else "NO-GO")
    print(f"\n{'-' * 72}\nKandidater godkanda: {n_ok}   D6: {'PASS' if d6 else 'FAIL'}"
          f"\nUtfall: {verdict}")

    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    res.drop(columns=["seq"]).to_parquet(OUT_DIR / f"alla_{stamp}.parquet", index=False)
    top.to_csv(OUT_DIR / f"topplista_{stamp}.csv", index=False)
    # Samtliga godkanda med sekvens. Forsta korningarna sparade bara topplistans 50,
    # sa sekvenserna for 240 av 290 godkanda kandidater fanns inte kvar - huvudleveransen
    # var delvis kastad. Parquetfilen behalls utan seq for att vara latt att lasa.
    res[res.qualified & (res.arm == "kandidat")].to_csv(
        OUT_DIR / f"godkanda_{stamp}.csv", index=False)
    if gfi_rows:
        pd.DataFrame(gfi_rows).to_csv(OUT_DIR / f"topplista_gfi1_{stamp}.csv",
                                      index=False)
    out = {"test": "AP3: generering och filtrering av 300 bp kandidater",
           "prereg_commits": {"spec": PREREG_SPEC, "generator": PREREG_GEN},
           "git_commit": subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                                        capture_output=True, text=True).stdout.strip(),
           "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
           "genome_build": C.GENOME_BUILD, "contains_alphagenome_output": False,
           "dry_run": bool(args.dry_run),
           "budget": {"n_start": len(starts), "n_steps": n_steps, "k_var": K_VAR,
                      "families": {"R": fam.count("R"), "B": fam.count("B")}},
           "weights": {"utricle": W_U, "margin": W_M, "infeasible": W_S},
           "delta_D11": D, "margin_factor": MARGIN,
           "canonical": {"device": device, "batch": C.CANONICAL_BATCH},
           "hard_constraints": {"sox_min": SOX_MIN, "sox_max": SOX_MAX,
                                "a1_cap": T["D8"], "gc": [T["D4lo"], T["D4hi"]],
                                "coverage": T["D9b"], "repeat": T["D9c"]},
           "thresholds_held_out": T, "thresholds_genome": Tg,
           "flank_sha256": fsha,
           # Filhashen andras vid varje referenskorning, eftersom JSON:en bar sin egen
           # tidsstampel och commit. En harkomstkontroll som alltid utloser lases inte
           # av nagon. Innehallshashen over "reference"-tradet andras bara nar ett
           # troskelvarde faktiskt andras - det ar den som ar vard att jamfora.
           "reference_content_sha256": reflock.content_hash(ref),
           "reference_lock_verified": True,
           "reference_json_sha256": sha(REF_JSON.read_bytes()),
           "oracle_sha256": sha(MODEL.read_bytes()),
           "exclusivity_sha256": sha(EXCL_MODEL.read_bytes()),
           "summary": summary, "D6_pass": d6, "n_qualified": n_ok,
           "gfi1_arm": {"n": len(gfi_rows),
                        "a1_median_without": float(top.a1.median()) if len(top) else None,
                        "a1_median_with": float(pd.DataFrame(gfi_rows).a1.median())
                        if gfi_rows else None},
           "verdict": verdict, "random_seed": C.RANDOM_SEED}
    (C.RESULTS / f"ap3_generering_{stamp}.json").write_text(
        json.dumps(out, indent=2) + "\n")
    print(f"Sparat: results/ap3_generering_{stamp}.json och results/ap3/")
    return 0


if __name__ == "__main__":
    sys.exit(main())
