#!/usr/bin/env python3
"""Replikatoverensstammelse i GSE150010. Forregistrering: docs/idr_prereg.md (21fe3f7).

Sjalvgranskningens punkt 2. Fyra steg, i den ordning forregistreringen anger:

  V1/V2  validera idr-verktyget mot kand sanning, och avgor gaffeln (tillampligt?)
  I1     overlapp mellan replikat mot slumpniva, per population
  I2     hur stor del av facit vilar pa ett enda replikat
  I0/I3/I4  samma kontrast som eval_planb.py pa tre facitmangder

Enhetsval (projektregel 14.2): intervallaritmetiken ar searchsorted over sorterade
heltalsvektorer - ingen matrisoperation, inget att hamta pa GPU. Modellanropen gar pa
cuda. Det ar uppmatt, inte antaget: se docs/prestanda.md.

    python scripts/replikat_idr.py --idr-python /sokvag/till/idrenv/bin/python
    python scripts/replikat_idr.py --dry-run          # bara V1/V2 pa syntetiska data
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import torch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

from eval_planb import TEST_CHROMS, gc_content, predict  # noqa: E402
from train_planb import MATRIX, POPS, SmallCNN  # noqa: E402

from otoswitch import config as C  # noqa: E402
from otoswitch.measured import _load  # noqa: E402
from otoswitch.metrics import log_ratio, norm, spearman  # noqa: E402

PREREG = "21fe3f7"
CHROMSIZES = ROOT / "data" / "raw" / "genome" / "mm10.chrom.sizes"
MODEL = ROOT / "results" / "planb" / "model_best.pt"
RHO_T0_PUBLICERAT = 0.4084      # results/planb_eval_20261122-211841.json
RHO_T0_TOLERANS = 0.002         # I0
IDR_CUT = 0.05                  # ENCODE-standard, forregistrerad
V1_MIN = 0.90                   # V1 recall och precision
V2_CUT = 0.70                   # V2 gaffeln
I1_MIN_KVOT = 2.0               # I1
I3_MAX_FALL = 0.05              # I3 (a)
N_BOOT = 2000
N_NULL = 10                     # nolldragningar i I1
KVANT_NIVAER = 58               # uppmatt upplosning i varsta GSE150010-filen


# --------------------------------------------------------------------- hjalpmedel

def git_commit() -> str:
    return subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                          capture_output=True, text=True).stdout.strip()


def indatafiler() -> list[Path]:
    """Alla externa filer som I1-I4 och diagnoserna kraver pa disk."""
    filer = [CHROMSIZES, MATRIX, MODEL]
    for rep_filer in C.MEASURED.values():
        for fn in rep_filer:
            filer.append(C.RAW / C.SERIES / fn)
    return filer


def kontrollera_indatafiler() -> list[Path]:
    """Returnera saknade indatafiler (tom lista om samtliga existerar)."""
    return [p for p in indatafiler() if not p.exists()]


def write_narrowpeak(path: Path, chrom: str, starts: np.ndarray, widths: np.ndarray,
                     signal: np.ndarray) -> None:
    """Minimal narrowPeak. Kolumn 7 ar signalValue, som ar den idr rangordnar pa."""
    with path.open("w") as fh:
        for i, (s, w, v) in enumerate(zip(starts, widths, signal, strict=True)):
            fh.write(f"{chrom}\t{s}\t{s + w}\tp{i}\t{min(1000, int(v * 10))}\t.\t"
                     f"{v:.5f}\t{v:.5f}\t{v:.5f}\t{w // 2}\n")


def run_idr(idr_python: str, a: Path, b: Path, out: Path) -> str:
    """Kor idr 2.0.3 och returnera dess logg. Rapporterar ALLA toppar (ingen spärr)."""
    runner = out.parent / "_run_idr.py"
    runner.write_text("import sys\nfrom idr.idr import main\n"
                      "sys.argv = ['idr'] + sys.argv[1:]\nmain()\n")
    r = subprocess.run(
        [idr_python, str(runner), "--samples", str(a), str(b),
         "--input-file-type", "narrowPeak", "--rank", "signal.value",
         "--output-file", str(out), "--random-seed", str(C.RANDOM_SEED)],
        capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"idr avbrot (kod {r.returncode}):\n{r.stderr[-3000:]}")
    return r.stderr


def parse_idr(out: Path) -> pd.DataFrame:
    """bed6 + 3 signalkolumner + summit, darefter -log10(localIDR), -log10(globalIDR)."""
    df = pd.read_csv(out, sep="\t", header=None)
    df = df.rename(columns={0: "chrom", 1: "start", 2: "end",
                            10: "neglog10_local", 11: "neglog10_global"})
    df["idr"] = 10.0 ** (-df.neglog10_global)
    return df


def kvantisera(x: np.ndarray, nivaer: int) -> np.ndarray:
    """Lagg varden pa ett gitter med `nivaer` steg, som en grov peak-callerpoang."""
    kanter = np.quantile(x, np.linspace(0, 1, nivaer + 1))
    kanter = np.unique(kanter)
    idx = np.clip(np.searchsorted(kanter, x, side="right") - 1, 0, len(kanter) - 2)
    mitt = (kanter[:-1] + kanter[1:]) / 2
    return mitt[idx]


def kvantisera_som_fil(x: np.ndarray, filename: str) -> np.ndarray:
    """Lagg varden pa ETT RIKTIGT provs poanggitter, med dess egen nivabeläggning.

    Likformig kvantilkvantisering lagger 1/58 av massan i varje niva. GSM4519350 lagger
    48,6 % i EN niva, darfor att signalValue ar ett heltalsantal lasningar gangrat med en
    konstant. Skillnaden ar hela fragan: det ar belaggningen, inte nivaantalet, som
    forstor en rangordning. Varje syntetiskt varde far det riktiga provets varde vid
    samma kvantil, sa bade nivaantal och belaggning ar provets.
    """
    v = np.sort(_load(filename).signalValue.to_numpy())
    r = (np.argsort(np.argsort(x, kind="stable"), kind="stable") + 0.5) / len(x)
    return v[np.clip((r * len(v)).astype(int), 0, len(v) - 1)]


# --------------------------------------------------------- V1/V2 syntetisk validering

def syntetisk(idr_python: str, nivaer: int | None, rng: np.random.Generator,
              gap: float = 1.0, som_fil: str | None = None) -> dict:
    """5 000 reproducerbara + 5 000 brusregioner, alla narvarande i bada replikaten.

    De reproducerbara har korrelerad signal mellan replikaten; brusregionerna har
    oberoende signal. Det ar precis den blandning IDR:s copula-modell ska separera.
    """
    n_true = n_noise = 5000
    n = n_true + n_noise
    starts = np.arange(n) * 1000 + 10_000
    widths = np.full(n, 300)

    z = rng.normal(0, 1, n_true)
    s1 = np.empty(n)
    s2 = np.empty(n)
    s1[:n_true] = np.exp(1.0 + gap + 0.8 * z + 0.3 * rng.normal(0, 1, n_true))
    s2[:n_true] = np.exp(1.0 + gap + 0.8 * z + 0.3 * rng.normal(0, 1, n_true))
    s1[n_true:] = np.exp(1.0 + 0.8 * rng.normal(0, 1, n_noise))
    s2[n_true:] = np.exp(1.0 + 0.8 * rng.normal(0, 1, n_noise))

    if som_fil is not None:
        s1, s2 = kvantisera_som_fil(s1, som_fil), kvantisera_som_fil(s2, som_fil)
    elif nivaer is not None:
        s1, s2 = kvantisera(s1, nivaer), kvantisera(s2, nivaer)

    sant = np.zeros(n, dtype=bool)
    sant[:n_true] = True

    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        a, b, out = td / "rep1.narrowPeak", td / "rep2.narrowPeak", td / "idr.out"
        write_narrowpeak(a, "chr1", starts, widths, s1)
        write_narrowpeak(b, "chr1", starts, widths, s2)
        logg = run_idr(idr_python, a, b, out)
        res = parse_idr(out)

    idx = ((res.start.to_numpy() - 10_000) // 1000).astype(int)
    kallad = np.zeros(n, dtype=bool)
    kallad[idx[res.idr.to_numpy() <= IDR_CUT]] = True

    tp = int((kallad & sant).sum())
    recall = tp / int(sant.sum())
    precision = tp / max(int(kallad.sum()), 1)
    return {"nivaer": nivaer, "gap": gap, "som_fil": som_fil, "n_regioner": n,
            "n_kallade": int(kallad.sum()),
            "recall": round(recall, 4), "precision": round(precision, 4),
            "idr_konvergens": [ln for ln in logg.splitlines() if "mean" in ln.lower()][-3:]}


# ------------------------------------------------------------- intervallhjalpmedel

def slasamman(starts: np.ndarray, ends: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Slå samman overlappande intervall. Ger sorterade, disjunkta intervall."""
    o = np.argsort(starts, kind="stable")
    s, e = starts[o], ends[o]
    if len(s) == 0:
        return s, e
    ny = np.empty(len(s), dtype=bool)
    ny[0] = True
    hogsta = np.maximum.accumulate(e)
    ny[1:] = s[1:] > hogsta[:-1]
    grupp = np.cumsum(ny) - 1
    ms = s[ny]
    me = np.zeros(grupp[-1] + 1, dtype=e.dtype)
    np.maximum.at(me, grupp, e)
    return ms, me


def overlappar(qs: np.ndarray, qe: np.ndarray,
               ts: np.ndarray, te: np.ndarray) -> np.ndarray:
    """Vilka fragor overlappar minst 1 bp av malmangden? Malet maste vara disjunkt."""
    if len(ts) == 0:
        return np.zeros(len(qs), dtype=bool)
    i = np.clip(np.searchsorted(ts, qe, side="left") - 1, 0, len(ts) - 1)
    traff = (te[i] > qs) & (ts[i] < qe)
    j = np.clip(i - 1, 0, len(ts) - 1)
    return traff | ((te[j] > qs) & (ts[j] < qe))


def las_replikat(filename: str, chroms: set[str] | None = None,
                 merge: bool = True) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """Toppintervall per kromosom. Samma toppmangd som build_peak_matrix anvander i
    signal_matrix: ingen signaltroskel (MIN_SIGNAL galler bara konsensusbygget).

    merge=True ger disjunkta intervall, vilket `overlappar` kraver av MALmangden.
    Sammanslagningen andrar inte vilka baspar som tacks, bara hur de ar indelade.
    merge=False behaller varje topp for sig - det behovs nar NAMNAREN ska vara
    antalet toppar, som i I1.
    """
    df = _load(filename)
    df = df[df.chrom.str.match(r"^chr([0-9]+|X)$")]
    if chroms is not None:
        df = df[df.chrom.isin(chroms)]
    ut = {}
    for chrom, grp in df.groupby("chrom", sort=False):
        st, en = grp.start.to_numpy(), grp.end.to_numpy()
        ut[chrom] = slasamman(st, en) if merge else (st, en)
    return ut


# ------------------------------------------------------------------- I1 overlapp

def i1_overlapp(rng: np.random.Generator) -> dict:
    storlek = dict(ln.split("\t")[:2] for ln in
                   CHROMSIZES.read_text().strip().split("\n"))
    storlek = {k: int(v) for k, v in storlek.items()}
    ut = {}
    for pop, filer in C.MEASURED.items():
        n = [len(_load(f)) for f in filer]
        liten, stor = (0, 1) if n[0] <= n[1] else (1, 0)
        q = las_replikat(filer[liten], merge=False)
        t = las_replikat(filer[stor])

        n_q = sum(len(s) for s, _ in q.values())   # antal TOPPAR
        traff = sum(int(overlappar(qs, qe, *t.get(c, (np.array([]), np.array([]))))
                        .sum()) for c, (qs, qe) in q.items())
        obs = traff / n_q

        nollor = []
        for _ in range(N_NULL):
            traff_n = 0
            for c, (qs, qe) in q.items():
                ts, te = t.get(c, (np.array([]), np.array([])))
                if len(ts) == 0:
                    continue
                w = te - ts
                ns = rng.integers(0, max(storlek[c] - int(w.max()), 1), len(ts))
                ms, me = slasamman(ns, ns + w)
                traff_n += int(overlappar(qs, qe, ms, me).sum())
            nollor.append(traff_n / n_q)

        kvot = obs / max(float(np.mean(nollor)), 1e-12)
        ut[pop] = {"fil_liten": filer[liten], "fil_stor": filer[stor],
                   "n_toppar": [int(n[0]), int(n[1])],
                   "n_fragor_toppar": int(n_q),
                   "andel_overlapp": round(obs, 4),
                   "noll_medel": round(float(np.mean(nollor)), 4),
                   "noll_max": round(float(np.max(nollor)), 4),
                   "kvot": round(float(kvot), 2),
                   "pass": bool(kvot >= I1_MIN_KVOT and obs > float(np.max(nollor)))}
    return ut


# ---------------------------------------------------- I2 enreplikatsstott facit

def narvaro(fonster: pd.DataFrame) -> dict[str, np.ndarray]:
    """Boolesk narvaro per population och replikat over fonstren."""
    chroms = set(fonster.chrom.unique())
    ut = {}
    for pop, filer in C.MEASURED.items():
        for k, f in enumerate(filer):
            iv = las_replikat(f, chroms)
            v = np.zeros(len(fonster), dtype=bool)
            for c, grp in fonster.groupby("chrom", sort=False):
                ts, te = iv.get(c, (np.array([]), np.array([])))
                v[grp.index.to_numpy()] = overlappar(
                    grp.start.to_numpy(), grp.end.to_numpy(), ts, te)
            ut[f"{pop}_r{k + 1}"] = v
    return ut


def i2_enreplikat(mat: pd.DataFrame, pres: dict[str, np.ndarray]) -> dict:
    ut = {}
    for pop in C.MEASURED:
        a, b = pres[f"{pop}_r1"], pres[f"{pop}_r2"]
        bada, en = a & b, a ^ b
        # Samstammighet mot den publicerade matrisen: varde > 0 ska vara exakt (a | b).
        stammer = float((( mat[pop].to_numpy() > 0) == (a | b)).mean())
        ut[pop] = {"n_fonster": int(len(mat)),
                   "andel_bada_replikat": round(float(bada.mean()), 4),
                   "andel_ett_replikat": round(float(en.mean()), 4),
                   "andel_inget": round(float((~(a | b)).mean()), 4),
                   "andel_av_stodda_som_ar_enreplikat": round(
                       float(en.sum() / max((a | b).sum(), 1)), 4),
                   "samstammighet_med_matris": round(stammer, 6)}
    return ut


# ------------------------------------------------------- I0/I3/I4 modellmatning

def parad_bootstrap(x: np.ndarray, y: np.ndarray, meas: np.ndarray,
                    rng: np.random.Generator) -> tuple[float, float, float]:
    """95 %-CI for rho(x, meas) - rho(y, meas), samma omsampling for bada."""
    n = len(meas)
    d = np.empty(N_BOOT)
    for i in range(N_BOOT):
        idx = rng.integers(0, n, n)
        d[i] = spearman(x[idx], meas[idx]) - spearman(y[idx], meas[idx])
    return (float(np.nanpercentile(d, 2.5)), float(np.nanpercentile(d, 97.5)),
            float(spearman(x, meas) - spearman(y, meas)))


def _ladda_test_och_prediktera(
    mat: pd.DataFrame,
) -> tuple[pd.DataFrame, dict[str, np.ndarray], dict[str, np.ndarray], np.ndarray]:
    """Ladda fryst Plan B-modell och berakna prediktioner + GC pa testkromosomerna."""
    device = C.CANONICAL_DEVICE if torch.cuda.is_available() else "cpu"
    if C.CANONICAL_DEVICE == "cuda" and not torch.cuda.is_available():
        print("VARNING: kanonisk enhet ar cuda men cuda saknas - kor pa cpu")
    ck = torch.load(MODEL, map_location=device, weights_only=False)
    m = SmallCNN().to(device)
    m.load_state_dict(ck["state_dict"])

    test = mat[(mat.split == "test") & (mat.chrom.isin(TEST_CHROMS))].reset_index(drop=True)
    pres = narvaro(test)
    pred = predict(m, test, device)
    pr = {pop: pred[:, i] for i, pop in enumerate(POPS)}
    gc = gc_content(test)
    return test, pres, pr, gc


def _utvardera_kontrast(
    test: pd.DataFrame,
    pres: dict[str, np.ndarray],
    pr: dict[str, np.ndarray],
    gc: np.ndarray,
    pop_a: str,
    pop_b: str,
    komplement_nyckel: str,
    rng: np.random.Generator,
) -> dict:
    """Berakna T0/T1/T2/komplement-tabellen for kontrasten log2(pop_a / pop_b)."""
    bada_a = pres[f"{pop_a}_r1"] & pres[f"{pop_a}_r2"]
    bada_b = pres[f"{pop_b}_r1"] & pres[f"{pop_b}_r2"]
    en_a = pres[f"{pop_a}_r1"] ^ pres[f"{pop_a}_r2"]
    en_b = pres[f"{pop_b}_r1"] ^ pres[f"{pop_b}_r2"]

    t0 = ((test[pop_a] > 0) | (test[pop_b] > 0)).to_numpy()
    t1 = t0 & (bada_a | bada_b)
    t2 = t1 & ~en_a & ~en_b
    komp = t0 & ~t2                      # allt som strikt-armen kastar
    mangder = {
        "T0_publicerat": t0,
        "T1_reproducerbar": t1,
        "T2_strikt": t2,
        komplement_nyckel: komp,
    }

    meas_alla = log_ratio(test[pop_a].to_numpy(), test[pop_b].to_numpy())
    ut = {}
    for namn, mask in mangder.items():
        if mask.sum() < 100:
            ut[namn] = {"n": int(mask.sum()), "for_fa_fonster": True}
            continue
        meas = meas_alla[mask]
        modell = log_ratio(pr[pop_a][mask], pr[pop_b][mask])
        naiv = norm(pr[pop_a][mask] + pr[pop_b][mask])
        lo, hi, obs = parad_bootstrap(modell, naiv, meas, rng)
        ut[namn] = {"n": int(mask.sum()),
                    "rho_modell": round(spearman(modell, meas), 4),
                    "rho_naiv": round(spearman(naiv, meas), 4),
                    "rho_gc": round(spearman(gc[mask], meas), 4),
                    "parad_skillnad": round(obs, 4),
                    "parad_ci95": [round(lo, 4), round(hi, 4)],
                    "utesluter_noll": bool(lo > 0 or hi < 0)}
    return ut


def i3_facitmangder(mat: pd.DataFrame, rng: np.random.Generator) -> dict:
    test, pres, pr, gc = _ladda_test_och_prediktera(mat)
    return _utvardera_kontrast(test, pres, pr, gc, "P1SC", "P1HC", "I4_komplement", rng)


def i5_mogen_diagnos(mat: pd.DataFrame, rng: np.random.Generator) -> dict:
    """Icke-trosklad diagnos for de tva mogna kontrasterna (paverkar ej verdict).

    Beraknar samma T0/T1/T2/komplement-tabell definierad pa respektive kontrasts
    tva populationer: log2(P21cSC / P1HC) och log2(P21cSC / P21uSC).
    """
    test, pres, pr, gc = _ladda_test_och_prediktera(mat)
    return {
        "P21cSC_vs_P1HC": _utvardera_kontrast(
            test, pres, pr, gc, "P21cSC", "P1HC", "komplement", rng
        ),
        "P21cSC_vs_P21uSC": _utvardera_kontrast(
            test, pres, pr, gc, "P21cSC", "P21uSC", "komplement", rng
        ),
    }


# ------------------------------------------------------------------------- main

def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--idr-python", default=os.environ.get("IDR_PYTHON"),
                    help="python i den isolerade miljo dar idr 2.0.3 ar byggd")
    ap.add_argument("--dry-run", action="store_true",
                    help="bara V1/V2 pa syntetiska data, inga riktiga data")
    ap.add_argument("--stege", action="store_true",
                    help="diagnosstege: separation x poanggitter, kord 2026-12-01 efter "
                         "att V1 fallit, for att skilja trasigt verktyg fran fel "
                         "svarighetsgrad (rapporteras som diagnos, inte som kriterium)")
    args = ap.parse_args()
    rng = np.random.default_rng(C.RANDOM_SEED)

    print(f"Forregistrering {PREREG}   genombygge {C.GENOME_BUILD}")
    ut = {"test": "Replikatoverensstammelse (sjalvgranskning punkt 2)",
          "prereg_commit": PREREG, "git_commit": git_commit(),
          "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
          "genome_build": C.GENOME_BUILD, "contains_alphagenome_output": False,
          "idr_version": "2.0.3 (nboley/idr, numpy.int-lappad)",
          "random_seed": C.RANDOM_SEED}

    # ---- V1/V2
    if not args.idr_python:
        print("AVBRYTER: --idr-python saknas. V1 kan inte koras, och utan V1 far "
              "ingen IDR-siffra rapporteras (forregistreringen, avsnitt 2).")
        return 1
    print("\nV1 kontinuerliga poang (kand sanning 5000/5000) ...")
    v1 = syntetisk(args.idr_python, None, rng)
    print(f"  kallade {v1['n_kallade']}  recall {v1['recall']:.4f}  "
          f"precision {v1['precision']:.4f}")
    v1_pass = v1["recall"] >= V1_MIN and v1["precision"] >= V1_MIN
    print(f"  V1 recall och precision >= {V1_MIN}  -> {'PASS' if v1_pass else 'FAIL'}")

    print(f"\nV2 samma sanning, poang kvantiserade till {KVANT_NIVAER} nivaer ...")
    v2 = syntetisk(args.idr_python, KVANT_NIVAER, rng)
    print(f"  kallade {v2['n_kallade']}  recall {v2['recall']:.4f}  "
          f"precision {v2['precision']:.4f}")
    idr_tillampligt = min(v2["recall"], v2["precision"]) >= V2_CUT
    print(f"  V2: min(recall, precision) >= {V2_CUT} -> "
          f"{'IDR TILLAMPLIGT' if idr_tillampligt else 'IDR OTILLAMPLIGT pa GSE150010'}")
    ut["V1"] = v1 | {"pass": bool(v1_pass)}
    ut["V2"] = v2 | {"idr_tillampligt": bool(idr_tillampligt)}

    if args.stege:
        print("\nDIAGNOSSTEGE (ingen forregistrerad troskel) ...")
        print(f"  {'gap':>5} {'arm':>20} {'kallade':>8} {'recall':>8} {'precision':>10}")
        stege = []
        for gap in (1.0, 2.0, 3.0):
            for fil, namn in ((None, "kontinuerlig"),
                              (C.MEASURED["P1HC"][1], "GSM4519350-gitter")):
                r = syntetisk(args.idr_python, None,
                              np.random.default_rng(C.RANDOM_SEED), gap=gap, som_fil=fil)
                stege.append(r | {"arm": namn})
                print(f"  {gap:5.1f} {namn:>20} {r['n_kallade']:8d} "
                      f"{r['recall']:8.4f} {r['precision']:10.4f}", flush=True)
        ut["diagnosstege"] = stege

    if not v1_pass:
        # Forregistreringen (avsnitt 2) forbjuder vid V1-fall varje IDR-SIFFRA. Den
        # forbjuder inte I1-I4, som inte ar IDR-matt. Diagnosstegen visar att verktyget
        # fungerar (recall 0.990 vid gap 3.0) och att det ar poanggittret som faller
        # sonder (0.512), sa overlappsmattet blir primart - samma gren som V2 pekade
        # pa, men nadd pa ratt satt. Ingen IDR-siffra pa riktiga data rakans eller
        # rapporteras nagonstans i denna korning.
        print("\nV1 FOLL. Ingen IDR-siffra rapporteras for riktiga data. I1-I4, som "
              "inte ar IDR-matt, kors vidare enligt forregistreringens avsnitt 3-4.")
    saknade = kontrollera_indatafiler()
    if args.dry_run:
        print(f"\nIndatakontroll ({len(indatafiler())} filer):")
        if saknade:
            for p in saknade:
                print(f"  SAKNAS: {p}")
            return 1
        print("  Alla indatafiler finns pa disk.")
        print("\n--dry-run: stannar efter V1/V2 och indatakontroll.")
        return 0
    if saknade:
        for p in saknade:
            print(f"SAKNAS: {p}")
        return 1

    # ---- I1
    print("\nI1 overlapp mellan replikat mot slumpniva ...")
    i1 = i1_overlapp(rng)
    for pop, r in i1.items():
        print(f"  {pop:7} n {r['n_toppar'][0]:7d}/{r['n_toppar'][1]:7d}  "
              f"overlapp {r['andel_overlapp']:.4f}  noll {r['noll_medel']:.4f} "
              f"(max {r['noll_max']:.4f})  kvot {r['kvot']:5.2f}x  "
              f"{'PASS' if r['pass'] else 'FAIL'}")
    i1_pass = all(r["pass"] for r in i1.values())
    ut["I1"] = i1 | {"_pass": bool(i1_pass)}

    # ---- I2
    print("\nI2 hur stor del av facit vilar pa ett replikat (alla konsensusfonster) ...")
    mat = pd.read_parquet(MATRIX)
    pres_alla = narvaro(mat.reset_index(drop=True))
    i2 = i2_enreplikat(mat.reset_index(drop=True), pres_alla)
    for pop, r in i2.items():
        print(f"  {pop:7} bada {r['andel_bada_replikat']:.3f}  "
              f"ett {r['andel_ett_replikat']:.3f}  inget {r['andel_inget']:.3f}  "
              f"-> {r['andel_av_stodda_som_ar_enreplikat']:.1%} av stodda fonster ar "
              f"enreplikat   (matrissamstammighet {r['samstammighet_med_matris']:.4f})")
    ut["I2"] = i2

    # ---- I0/I3/I4
    print("\nI0/I3/I4 samma kontrast som eval_planb.py pa tre facitmangder ...")
    i3 = i3_facitmangder(mat, rng)
    for namn, r in i3.items():
        if r.get("for_fa_fonster"):
            print(f"  {namn:18} n {r['n']} - for fa fonster")
            continue
        print(f"  {namn:18} n {r['n']:6d}  modell {r['rho_modell']:+.4f}  "
              f"naiv {r['rho_naiv']:+.4f}  GC {r['rho_gc']:+.4f}  "
              f"parad {r['parad_skillnad']:+.4f} "
              f"[{r['parad_ci95'][0]:+.4f}, {r['parad_ci95'][1]:+.4f}]")

    rho_t0 = i3["T0_publicerat"]["rho_modell"]
    i0_pass = abs(rho_t0 - RHO_T0_PUBLICERAT) <= RHO_T0_TOLERANS
    print(f"\nI0 reproduktion: rho(T0) {rho_t0:+.4f} mot publicerat "
          f"{RHO_T0_PUBLICERAT:+.4f} (tolerans {RHO_T0_TOLERANS}) -> "
          f"{'PASS' if i0_pass else 'FAIL'}")

    i3a = all(i3[k]["rho_modell"] >= rho_t0 - I3_MAX_FALL
              for k in ("T1_reproducerbar", "T2_strikt"))
    i3b = all(i3[k]["utesluter_noll"] and i3[k]["parad_skillnad"] > 0
              for k in ("T1_reproducerbar", "T2_strikt"))
    print(f"I3 (a) rho faller hogst {I3_MAX_FALL} pa T1 och T2 -> "
          f"{'PASS' if i3a else 'FAIL'}")
    print(f"I3 (b) parad skillnad modell-naiv utesluter noll pa T1 och T2 -> "
          f"{'PASS' if i3b else 'FAIL'}")

    krit = {"V1_verktyget_validerat": bool(v1_pass),
            "V2_idr_tillampligt": bool(idr_tillampligt),
            
            "I0_reproduktion_av_publicerat_rho": bool(i0_pass),
            "I1_overlapp_over_slumpniva": bool(i1_pass),
            "I3a_rho_haller_pa_rent_facit": bool(i3a),
            "I3b_slar_naiv_pa_rent_facit": bool(i3b)}
    ut["I0_I3_I4"] = i3
    ut["prereg_criteria"] = krit
    # Go/No-Go enligt forregistreringen avsnitt 5: I3 avgor.
    utfall = "GO (facitet ar stabilt)" if (i0_pass and i3a and i3b) else "FALLER"
    ut["verdict"] = utfall

    print("\nI5_diagnos_p21 (icke-trosklad diagnos, paverkar ej verdict) ...")
    i5 = i5_mogen_diagnos(mat, rng)
    for kontrast, tab in i5.items():
        print(f"  [{kontrast}]")
        for namn, r in tab.items():
            if r.get("for_fa_fonster"):
                print(f"    {namn:18} n {r['n']} - for fa fonster")
                continue
            print(f"    {namn:18} n {r['n']:6d}  modell {r['rho_modell']:+.4f}  "
                  f"naiv {r['rho_naiv']:+.4f}  GC {r['rho_gc']:+.4f}  "
                  f"parad {r['parad_skillnad']:+.4f} "
                  f"[{r['parad_ci95'][0]:+.4f}, {r['parad_ci95'][1]:+.4f}]")
    ut["I5_diagnos_p21"] = i5

    print(f"\n{'-' * 72}")
    for k, v in krit.items():
        print(f"  {'PASS' if v else 'FAIL'}  {k}")
    print(f"\n  Utfall: {utfall}")

    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    p = C.RESULTS / f"replikat_idr_{stamp}.json"
    p.write_text(json.dumps(ut, indent=2) + "\n")
    print(f"\nSparat: {p.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
