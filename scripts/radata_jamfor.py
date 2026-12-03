#!/usr/bin/env python3
"""R0-R5: haller facitet nar det raknas om ur radata?

Forregistrering: docs/radata_prereg.md (f94120b) + hamtruttstillagget (623c041).
Skrivet FORE att en enda tackningssiffra finns.

Trosklarna ar andelar av det UTRAKNADE taket, inte absoluta tal. Skalet star i
forregistreringen avsnitt 4: P21cSC har 80,1 % nollor och kan darfor aldrig overstiga
rho = 0,697 mot forfattarnas varden, hur ratt var matning an ar. En absolut troskel hade
fallit av ren struktur.

Inget kriterium berors av chr6/chr18.

    .venv/bin/python -u scripts/radata_jamfor.py --dry-run
    .venv/bin/python -u scripts/radata_jamfor.py
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from eval_planb import predict  # noqa: E402
from train_planb import POPS, SmallCNN  # noqa: E402

from otoswitch import config as C  # noqa: E402
from otoswitch.kvantisering import bindningsprofil  # noqa: E402
from otoswitch.metrics import log_ratio  # noqa: E402
from otoswitch.spearman_torch import bootstrap, bootstrap_diff, valj_enhet  # noqa: E402

PREREG = "623c041"
DERAS = ROOT / "data" / "processed" / "peak_matrix.parquet"
VART = ROOT / "data" / "processed" / "radata_matrix.parquet"
KLASS2 = ROOT / "data" / "processed" / "klass2_lika_toppar.bed"
ORAKEL = ROOT / "results" / "planb" / "model_best.pt"
MACS2 = ROOT / "data" / "interim" / "radata" / "macs2"
DERAS_TOPPAR = ROOT / "data" / "raw" / "GSE150010"

UTESLUTNA = ["chr6", "chr18"]          # testmangdens budget
VAL_CHROMS = ["chr13", "chr9"]
R1_ANDEL = 0.50                        # av taket, per population
R2_ANDEL = 0.60                        # av kontrastens tak
R3_MAX_FALL = 0.1057                   # projektets storsta uppmatta degradering
PAD = 2000                             # TSS-flank for markorpromotorer
ENHET = "cpu"                          # satts i main() ur --enhet eller matning

# Panelen vald MOT forfattarnas data fore korning. Fyra kandidater foll den
# kontrollen och ar uteslutna: Fgfr3 (-0,871), Prox1 (-0,739), Myo6 (+0,150),
# Ikzf2 (+0,632). Alla atta nedan ligger pa train-kromosomer.
PANEL = {"SC": ["Sox2", "Fabp7", "Lfng", "Hes5"],
         "HC": ["Myo7a", "Gfi1", "Otof", "Ocm"]}
POPULATIONER = ["P1SC", "P1HC", "P21cSC", "P21uSC"]


def git_commit() -> str:
    return subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                          capture_output=True, text=True).stdout.strip()


def rho_ci(x, y, rng, n=C.N_BOOTSTRAP) -> tuple[float, list[float]]:
    """Punktskattningen med scipy, de n omsamplingarna pa GPU.

    Punktskattningen - talet som rapporteras - raknas av referensimplementationen.
    GPU:n gor bara bootstrappen, och testet i tests/test_spearman_torch.py laser fast
    att de ger samma CI pa fyra decimaler vid samma fro (projektregel 14.3).
    """
    v = bootstrap(np.asarray(x, float), np.asarray(y, float), rng, n, enhet=ENHET)
    lo, hi = np.nanpercentile(v, [2.5, 97.5])
    return float(stats.spearmanr(x, y).statistic), [float(lo), float(hi)]


def parad_diff(pred, facit_a, facit_b, rng, n=C.N_BOOTSTRAP) -> dict:
    """CI for rho(pred, facit_a) - rho(pred, facit_b) pa SAMMA omsampling."""
    d = bootstrap_diff(np.asarray(pred, float), np.asarray(facit_a, float),
                       np.asarray(facit_b, float), rng, n, enhet=ENHET)
    lo, hi = np.nanpercentile(d, [2.5, 97.5])
    return {"diff": float(np.nanmean(d)), "ci": [float(lo), float(hi)]}


def jaccard(a: pd.DataFrame, b: pd.DataFrame) -> float:
    """Baspardelad Jaccard mellan tva toppmangder, kromosomvis och vektoriserat."""
    tot_snitt = tot_union = 0
    for ch in sorted(set(a.chrom) | set(b.chrom)):
        sa = a[a.chrom == ch]
        sb = b[b.chrom == ch]
        if not len(sa) and not len(sb):
            continue
        # Slasamman varje mangd for sig, sedan matt via handelsesvep.
        def slasamman(df):
            if not len(df):
                return np.empty(0, int), np.empty(0, int)
            o = np.argsort(df.start.to_numpy())
            s, e = df.start.to_numpy()[o], df.end.to_numpy()[o]
            keep_s, keep_e = [s[0]], [e[0]]
            for i in range(1, len(s)):
                if s[i] <= keep_e[-1]:
                    keep_e[-1] = max(keep_e[-1], e[i])
                else:
                    keep_s.append(s[i])
                    keep_e.append(e[i])
            return np.array(keep_s), np.array(keep_e)
        s1, e1 = slasamman(sa)
        s2, e2 = slasamman(sb)
        gr = np.concatenate([s1, e1, s2, e2])
        if not len(gr):
            continue
        gr = np.unique(gr)
        mid = (gr[:-1] + gr[1:]) / 2
        bredd = np.diff(gr)
        i1 = np.searchsorted(s1, mid, "right") - np.searchsorted(e1, mid, "right")
        i2 = np.searchsorted(s2, mid, "right") - np.searchsorted(e2, mid, "right")
        in1, in2 = i1 > 0, i2 > 0
        tot_snitt += float(bredd[in1 & in2].sum())
        tot_union += float(bredd[in1 | in2].sum())
    return tot_snitt / tot_union if tot_union else float("nan")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--enhet", default=None, choices=["cpu", "cuda"],
                    help="tvinga enhet for bootstrappen; standard ar matt bast")
    args = ap.parse_args()
    global ENHET
    ENHET = valj_enhet(args.enhet)
    print(f"bootstrap pa {ENHET}  (uppmatt 2026-12-03: 7,6 ms mot 90,6 ms per "
          f"iteration vid n = 409 680, alltsa 11,8x)")

    for p in (DERAS, VART, KLASS2, ORAKEL):
        if not p.exists():
            print(f"  SAKNAS: {p}")
            if not args.dry_run:
                return 1
    if args.dry_run:
        print("--dry-run: indata kontrollerade, inget beraknas.")
        return 0

    d = pd.read_parquet(DERAS)
    v = pd.read_parquet(VART)
    m = d.merge(v, on=["chrom", "start", "end"], suffixes=("_d", "_v"),
                validate="one_to_one")
    if len(m) != len(d):
        raise SystemExit(f"sammanslagning gav {len(m)} rader, vantade {len(d)}")
    print(f"fonster: {len(m)}  (samma mangd i bada facit)")

    bas = ~m.chrom.isin(UTESLUTNA).to_numpy()
    train = bas & (m.split_d == "train").to_numpy()
    val = bas & m.chrom.isin(VAL_CHROMS).to_numpy()
    rng = np.random.default_rng(C.RANDOM_SEED)
    rap = {"test": "R0-R5: facitet omraknat ur radata", "prereg_commit": PREREG,
           "git_commit": git_commit(), "genome_build": C.GENOME_BUILD,
           "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
           "contains_alphagenome_output": False, "bootstrap_enhet": ENHET,
           "n_fonster": int(len(m)), "uteslutna_chroms": UTESLUTNA}

    # ---------------------------------------------------------- R0
    print(f"\n{'=' * 70}\nR0  fungerar pipelinen? (grind)\n{'=' * 70}")
    regioner = json.loads((ROOT / "data" / "regions.json").read_text())["genes"]["mm10"]
    r0a, tecken_ok = {}, 0
    for roll, gener in PANEL.items():
        for g in gener:
            r = regioner[g]
            if r["chrom"] in UTESLUTNA:
                raise SystemExit(f"{g} ligger pa {r['chrom']} - panelen ar fel")
            sel = ((m.chrom == r["chrom"]) & (m.end > r["tss"] - PAD)
                   & (m.start < r["tss"] + PAD)).to_numpy()
            vart = float(np.log2((m.P1SC_v[sel].mean() + C.PSEUDOCOUNT)
                                 / (m.P1HC_v[sel].mean() + C.PSEUDOCOUNT)))
            deras = float(np.log2((m.P1SC_d[sel].mean() + C.PSEUDOCOUNT)
                                  / (m.P1HC_d[sel].mean() + C.PSEUDOCOUNT)))
            ratt = (vart > 0) if roll == "SC" else (vart < 0)
            tecken_ok += ratt
            r0a[g] = {"roll": roll, "n_fonster": int(sel.sum()),
                      "vart_log2": round(vart, 4), "deras_log2": round(deras, 4),
                      "tecken_ratt": bool(ratt)}
            print(f"  {roll}  {g:8} vart {vart:+8.4f}   deras {deras:+8.4f}   "
                  f"{'ok' if ratt else 'FEL TECKEN'}")
    sc_medel = float(np.mean([x["vart_log2"] for x in r0a.values()
                              if x["roll"] == "SC"]))
    hc_medel = float(np.mean([x["vart_log2"] for x in r0a.values()
                              if x["roll"] == "HC"]))
    r0a_pass = bool(sc_medel > 0 and hc_medel < 0 and tecken_ok >= 7)
    print(f"  medel SC {sc_medel:+.4f} (>0)   medel HC {hc_medel:+.4f} (<0)   "
          f"tecken {tecken_ok}/8 (>=7)   R0a {'PASS' if r0a_pass else 'FAIL'}")

    k2 = pd.read_csv(KLASS2, sep="\t", header=None, names=["chrom", "start", "end"])
    ar_k2 = np.zeros(len(m), dtype=bool)
    for ch, g in k2.groupby("chrom"):
        mm = (m.chrom == ch).to_numpy()
        if not mm.any():
            continue
        ws, we = m.start.to_numpy()[mm], m.end.to_numpy()[mm]
        ar_k2[mm] = ((ws[:, None] < g.end.to_numpy()[None, :])
                     & (we[:, None] > g.start.to_numpy()[None, :])).any(1)
    sel = train & ar_k2
    k2_vart = float(np.median(log_ratio(m.P1SC_v[sel].to_numpy(),
                                        m.P1HC_v[sel].to_numpy())))
    r0b_pass = bool(k2_vart > 0)
    print(f"  R0b klass 2 (train, n={sel.sum()}): median log2 {k2_vart:+.4f}  "
          f"{'PASS' if r0b_pass else 'FAIL'}   [deklarerat cirkulart]")
    rap["R0"] = {"a_markorer": r0a, "a_medel_SC": round(sc_medel, 4),
                 "a_medel_HC": round(hc_medel, 4), "a_tecken_ratt": int(tecken_ok),
                 "a_pass": r0a_pass, "b_klass2_median": round(k2_vart, 4),
                 "b_n": int(sel.sum()), "b_pass": r0b_pass,
                 "pass": bool(r0a_pass and r0b_pass)}
    if not rap["R0"]["pass"]:
        print("\n  R0 FALLER. R1-R5 beraknas men far INTE tolkas som utfall om facitet.")

    # ---------------------------------------------------------- R1
    print(f"\n{'=' * 70}\nR1  haller signalen per population?\n{'=' * 70}")
    rap["R1"] = {}
    for pop in POPULATIONER:
        prof = bindningsprofil(m[f"{pop}_d"].to_numpy()[train])
        grans = R1_ANDEL * prof["tak"]
        rho, ci = rho_ci(m[f"{pop}_v"].to_numpy()[train],
                         m[f"{pop}_d"].to_numpy()[train], rng)
        ok = bool(rho >= grans)
        rap["R1"][pop] = {"rho": round(rho, 4), "ci": [round(c, 4) for c in ci],
                          "tak": round(prof["tak"], 4), "grans": round(grans, 4),
                          "andel_av_tak": round(rho / prof["tak"], 4),
                          "nollandel": round(prof["nollandel"], 4), "pass": ok}
        print(f"  {pop:8} rho {rho:+.4f} [{ci[0]:+.4f}, {ci[1]:+.4f}]   "
              f"tak {prof['tak']:.4f}  grans {grans:.4f}  "
              f"{100 * rho / prof['tak']:5.1f} % av tak   {'PASS' if ok else 'FAIL'}")
    rap["R1"]["pass"] = bool(all(x["pass"] for x in rap["R1"].values()
                                 if isinstance(x, dict)))

    # ---------------------------------------------------------- R2
    print(f"\n{'=' * 70}\nR2  haller kontrasten? (primart)\n{'=' * 70}")
    kd = log_ratio(m.P1SC_d.to_numpy()[train], m.P1HC_d.to_numpy()[train])
    kv = log_ratio(m.P1SC_v.to_numpy()[train], m.P1HC_v.to_numpy()[train])
    tak_k = bindningsprofil(kd)["tak"]
    grans = R2_ANDEL * tak_k
    rho, ci = rho_ci(kv, kd, rng)
    r2_pass = bool(rho >= grans)
    rap["R2"] = {"rho": round(rho, 4), "ci": [round(c, 4) for c in ci],
                 "tak": round(tak_k, 4), "grans": round(grans, 4),
                 "andel_av_tak": round(rho / tak_k, 4), "n": int(train.sum()),
                 "pass": r2_pass}
    print(f"  log2(P1SC/P1HC)  rho {rho:+.4f} [{ci[0]:+.4f}, {ci[1]:+.4f}]   "
          f"tak {tak_k:.4f}  grans {grans:.4f}   {100 * rho / tak_k:.1f} % av tak")
    print(f"  R2 {'PASS' if r2_pass else 'FAIL'}")

    # ---------------------------------------------------------- R3
    print(f"\n{'=' * 70}\nR3  overlever modellen ett oberoende facit? (primart)\n{'=' * 70}")
    device = "cuda" if torch.cuda.is_available() else "cpu"
    ck = torch.load(ORAKEL, map_location=device, weights_only=False)
    mod = SmallCNN().to(device)
    mod.load_state_dict(ck["state_dict"])
    # Samma inklusionsregel som eval_planb: minst en av de jamforda har signal
    # i DERAS facit, sa fonstermangden inte valjs av var egen matning.
    har = (m.P1SC_d.to_numpy() > 0) | (m.P1HC_d.to_numpy() > 0)
    sel = val & har
    fonster = m[sel][["chrom", "start", "end"]].reset_index(drop=True)
    print(f"  {len(fonster)} fonster pa {', '.join(VAL_CHROMS)}")
    p = predict(mod, fonster, device)
    pred = log_ratio(p[:, POPS.index("P1SC")], p[:, POPS.index("P1HC")])
    fd = log_ratio(m.P1SC_d.to_numpy()[sel], m.P1HC_d.to_numpy()[sel])
    fv = log_ratio(m.P1SC_v.to_numpy()[sel], m.P1HC_v.to_numpy()[sel])
    rho_d, ci_d = rho_ci(pred, fd, rng)
    rho_v, ci_v = rho_ci(pred, fv, rng)
    pd_ = parad_diff(pred, fd, fv, rng)
    r3_pass = bool(ci_v[0] > 0 and pd_["ci"][1] < R3_MAX_FALL)
    rap["R3"] = {"n": int(len(fonster)), "chroms": VAL_CHROMS,
                 "rho_mot_deras": round(rho_d, 4), "ci_deras": [round(c, 4) for c in ci_d],
                 "rho_mot_vart": round(rho_v, 4), "ci_vart": [round(c, 4) for c in ci_v],
                 "parat_fall": round(pd_["diff"], 4),
                 "fall_ci": [round(c, 4) for c in pd_["ci"]],
                 "max_fall": R3_MAX_FALL, "pass": r3_pass}
    print(f"  rho mot DERAS facit  {rho_d:+.4f} [{ci_d[0]:+.4f}, {ci_d[1]:+.4f}]")
    print(f"  rho mot VART  facit  {rho_v:+.4f} [{ci_v[0]:+.4f}, {ci_v[1]:+.4f}]")
    print(f"  parat fall deras-vart {pd_['diff']:+.4f} "
          f"[{pd_['ci'][0]:+.4f}, {pd_['ci'][1]:+.4f}]   krav < {R3_MAX_FALL}")
    print(f"  R3 {'PASS' if r3_pass else 'FAIL'}")

    # ---------------------------------------------------------- R4
    print(f"\n{'=' * 70}\nR4  replikatoverensstammelse ur lasningarna (diagnostik)\n{'=' * 70}")
    rap["R4"] = {}
    for pop in POPULATIONER:
        a, b = f"{pop}_1", f"{pop}_2"
        if a not in m.columns:
            print(f"  {pop}: replikatkolumner saknas")
            continue
        r = float(stats.spearmanr(m[a].to_numpy()[train], m[b].to_numpy()[train]).statistic)
        bada = ((m[a].to_numpy()[train] > 0) & (m[b].to_numpy()[train] > 0)).mean()
        rap["R4"][pop] = {"spearman": round(r, 4), "andel_bada_over_noll": round(float(bada), 4)}
        print(f"  {pop:8} replikat-rho {r:+.4f}   bada > 0 i {100 * bada:5.1f} % av fonstren")

    # ---------------------------------------------------------- R5
    print(f"\n{'=' * 70}\nR5  eget toppanrop (beskrivande, ingen troskel)\n{'=' * 70}")
    rap["R5"] = {}
    deras_filer = {"P1SC_1": "GSM4519366_P1SC_ATACseq_1.narrowPeak.gz",
                   "P1SC_2": "GSM4519367_P1SC_ATACseq_2.narrowPeak.gz",
                   "P1HC_1": "GSM4519349_P1HC_ATACseq_1.narrowPeak.gz",
                   "P1HC_2": "GSM4519350_P1HC_ATACseq_2.narrowPeak.gz",
                   "P21cSC_1": "GSM4519384_P21cSC_ATACseq_1.narrowPeak.gz",
                   "P21cSC_2": "GSM4519385_P21cSC_ATACseq_2.narrowPeak.gz",
                   "P21uSC_1": "GSM4519388_P21uSC_ATACseq_1.narrowPeak.gz",
                   "P21uSC_2": "GSM4519389_P21uSC_ATACseq_2.narrowPeak.gz"}
    for namn, fil in deras_filer.items():
        vart_fil = MACS2 / f"{namn}_peaks.narrowPeak"
        deras_fil = DERAS_TOPPAR / fil
        if not vart_fil.exists() or not deras_fil.exists():
            print(f"  {namn}: hoppas over (toppfil saknas)")
            continue
        kol = ["chrom", "start", "end"]
        vt = pd.read_csv(vart_fil, sep="\t", header=None, usecols=[0, 1, 2], names=kol)
        dt_ = pd.read_csv(deras_fil, sep="\t", header=None, usecols=[0, 1, 2], names=kol)
        j = jaccard(vt, dt_)
        rap["R5"][namn] = {"vara_toppar": int(len(vt)), "deras_toppar": int(len(dt_)),
                           "jaccard": round(j, 4)}
        print(f"  {namn:10} vara {len(vt):>7}  deras {len(dt_):>7}  Jaccard {j:.4f}")

    # ------------------------------------------------- Eh1-Eh7 (beskrivande)
    print(f"\n{'=' * 70}\nEh1-Eh7 pa chr6 (beskrivande, inget kriterium)\n{'=' * 70}")
    enh = json.loads((ROOT / "data" / "enhancers.json").read_text())["enhancers"]
    rap["Eh_beskrivande"] = {}
    for x in enh:
        if x.get("genome_build") != "mm10":
            continue
        s = ((m.chrom == x["chrom"]) & (m.end > x["start"])
             & (m.start < x["end"])).to_numpy()
        if not s.any():
            continue
        vl = float(np.log2((m.P1SC_v[s].mean() + C.PSEUDOCOUNT)
                           / (m.P1HC_v[s].mean() + C.PSEUDOCOUNT)))
        dl = float(np.log2((m.P1SC_d[s].mean() + C.PSEUDOCOUNT)
                           / (m.P1HC_d[s].mean() + C.PSEUDOCOUNT)))
        rap["Eh_beskrivande"][x["id"]] = {"vart_log2": round(vl, 4),
                                          "deras_log2": round(dl, 4),
                                          "n_fonster": int(s.sum())}
        print(f"  {x['id']:10} vart {vl:+8.4f}   deras {dl:+8.4f}")

    rap["samlat_utfall"] = {
        "R0": rap["R0"]["pass"], "R1": rap["R1"]["pass"],
        "R2": rap["R2"]["pass"], "R3": rap["R3"]["pass"]}
    print(f"\n{'=' * 70}\nSAMLAT\n{'=' * 70}")
    for k, ok in rap["samlat_utfall"].items():
        print(f"  {'PASS' if ok else 'FAIL'}  {k}")

    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    sti = C.RESULTS / f"radata_jamfor_{stamp}.json"
    sti.write_text(json.dumps(rap, indent=2) + "\n")
    print(f"\nSparat: {sti}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
