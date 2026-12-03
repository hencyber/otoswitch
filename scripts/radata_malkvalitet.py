#!/usr/bin/env python3
"""Premisskontroll: ar det nya facitet ett battre TRANINGSMAL, eller bara lattare?

Inget kriterium, ingen troskel, inget utfall avgors. Skrivet for att avgora om en
omtraning alls ar vard att forregistrera.

`R3` visade att den befintliga modellen korrelerar battre med vart facit (`+0,4442`)
an med deras (`+0,3973`). Tva forklaringar ar forenliga med det:

  (a) vart facit ar en mindre bruskantad matning av samma biologi -> battre mal
  (b) vart facit domineras av generell tillganglighet - promotorer och bakgrund - som
      modellen redan forutsager latt, sa vinsten ligger i den LATTA delen

Skillnaden ar avgorande. Under (b) vore en omtraning pa rat tackning ett steg bakat:
modellen skulle bli battre pa att saga "promotorer ar oppna" och samre pa det
celltypsspecifika. Det ar projektregel 2 och regel 3 i samma fraga.

Provet: bryt ner `R3`:s vinst efter regionklass och efter kontraststyrka. Haller
vinsten distalt OCH i det celltypsspecifika skiktet galler (a).

Dessutom provas en tredje malvariant: lokalt bakgrundskorrigerad tackning, alltsa
`signalValue`:s dygd utan dess kvantisering.

    .venv/bin/python -u scripts/radata_malkvalitet.py
"""

from __future__ import annotations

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
from radata_diagnos import avstand_till_tss  # noqa: E402
from train_planb import POPS, SmallCNN  # noqa: E402

from otoswitch import config as C  # noqa: E402
from otoswitch.metrics import log_ratio  # noqa: E402
from otoswitch.spearman_torch import bootstrap_diff, valj_enhet  # noqa: E402

DERAS = ROOT / "data" / "processed" / "peak_matrix.parquet"
VART = ROOT / "data" / "processed" / "radata_matrix.parquet"
ORAKEL = ROOT / "results" / "planb" / "model_best.pt"
UTESLUTNA = ["chr6", "chr18"]
VAL_CHROMS = ["chr13", "chr9"]
PROMOTOR = 2000
DISTAL = 10_000
BAKGRUND = 10          # fonster pa var sida = +/- 10 kb lokal bakgrund


def git_commit() -> str:
    return subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                          capture_output=True, text=True).stdout.strip()


def lokal_bakgrund(win: pd.DataFrame, v: np.ndarray, k: int = BAKGRUND) -> np.ndarray:
    """Glidande median over 2k+1 fonster inom samma kromosom, vektoriserat.

    Median och inte medel: en enstaka stark topp ska inte lyfta sin egen bakgrund.
    """
    ut = np.empty(len(v))
    for ch in win.chrom.unique():
        m = (win.chrom == ch).to_numpy()
        x = v[m]
        n = len(x)
        if n <= 2 * k + 1:
            ut[m] = np.median(x) if n else 0.0
            continue
        # Fonstervis median via stride_tricks: ingen Python-loop over positioner.
        kantad = np.concatenate([x[:k][::-1], x, x[-k:][::-1]])
        vy = np.lib.stride_tricks.sliding_window_view(kantad, 2 * k + 1)
        ut[m] = np.median(vy, axis=1)
    return ut


def main() -> int:
    d = pd.read_parquet(DERAS)
    v = pd.read_parquet(VART)
    m = d.merge(v, on=["chrom", "start", "end"], suffixes=("_d", "_v"),
                validate="one_to_one")
    enhet = valj_enhet()
    rng = np.random.default_rng(C.RANDOM_SEED)

    har = (m.P1SC_d.to_numpy() > 0) | (m.P1HC_d.to_numpy() > 0)
    val = m.chrom.isin(VAL_CHROMS).to_numpy() & ~m.chrom.isin(UTESLUTNA).to_numpy() & har
    sel = m[val].reset_index(drop=True)
    print(f"valideringsfonster: {len(sel)}  ({', '.join(VAL_CHROMS)})")

    device = "cuda" if torch.cuda.is_available() else "cpu"
    ck = torch.load(ORAKEL, map_location=device, weights_only=False)
    mod = SmallCNN().to(device)
    mod.load_state_dict(ck["state_dict"])
    p = predict(mod, sel[["chrom", "start", "end"]], device)
    pred = log_ratio(p[:, POPS.index("P1SC")], p[:, POPS.index("P1HC")])

    fd = log_ratio(m.P1SC_d.to_numpy()[val], m.P1HC_d.to_numpy()[val])
    fv = log_ratio(m.P1SC_v.to_numpy()[val], m.P1HC_v.to_numpy()[val])

    print("beraknar avstand till TSS ...", flush=True)
    avst = avstand_till_tss(sel)
    rap = {"test": "Premisskontroll: ar nya facitet ett battre traningsmal",
           "kriterium": False, "git_commit": git_commit(),
           "genome_build": C.GENOME_BUILD, "contains_alphagenome_output": False,
           "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
           "n_val": int(len(sel)), "enhet": enhet}

    def jamfor(namn: str, mask: np.ndarray) -> None:
        if mask.sum() < 200:
            print(f"  {namn:34} n {mask.sum()} - for fa")
            return
        rd = float(stats.spearmanr(pred[mask], fd[mask]).statistic)
        rv = float(stats.spearmanr(pred[mask], fv[mask]).statistic)
        diff = bootstrap_diff(pred[mask], fv[mask], fd[mask], rng, 400, enhet=enhet)
        lo, hi = (float(x) for x in np.nanpercentile(diff, [2.5, 97.5]))
        rap.setdefault("skikt", {})[namn] = {
            "n": int(mask.sum()), "rho_deras": round(rd, 4), "rho_vart": round(rv, 4),
            "vinst_vart_minus_deras": round(float(np.nanmean(diff)), 4),
            "ci": [round(lo, 4), round(hi, 4)],
            "vinst_signifikant": bool(lo > 0)}
        print(f"  {namn:34} n {mask.sum():>6}  deras {rd:+.4f}  vart {rv:+.4f}  "
              f"vinst {np.nanmean(diff):+.4f} [{lo:+.4f}, {hi:+.4f}]"
              f"{'  *' if lo > 0 else ''}")

    print("\n=== Var ligger R3:s vinst? (vinst = rho mot vart - rho mot deras) ===")
    jamfor("alla valideringsfonster", np.ones(len(sel), dtype=bool))
    jamfor("promotornara (<= 2 kb)", avst <= PROMOTOR)
    jamfor("distala (> 10 kb)", avst > DISTAL)
    jamfor("celltypsspecifika (|deras| >= 1)", np.abs(fd) >= 1)
    jamfor("distala OCH specifika", (avst > DISTAL) & (np.abs(fd) >= 1))
    jamfor("svag kontrast (|deras| < 0,5)", np.abs(fd) < 0.5)

    print("\n=== Tredje malvariant: lokalt bakgrundskorrigerad tackning ===")
    hel = m.sort_values(["chrom", "start"]).reset_index(drop=True)
    ordning = hel.index.to_numpy()
    korr = {}
    for pop in ("P1SC", "P1HC"):
        raa = hel[f"{pop}_v"].to_numpy()
        bg = lokal_bakgrund(hel, raa)
        korr[pop] = raa / np.maximum(bg, np.median(raa) * 0.01)
    hel["fold_P1SC"], hel["fold_P1HC"] = korr["P1SC"], korr["P1HC"]
    tillbaka = hel.set_index(["chrom", "start"]).loc[
        list(zip(m.chrom, m.start, strict=True))]
    ff = log_ratio(tillbaka.fold_P1SC.to_numpy()[val],
                   tillbaka.fold_P1HC.to_numpy()[val])
    del ordning
    for namn, facit in (("rat tackning", fv), ("bakgrundskorrigerad", ff),
                        ("deras signalValue", fd)):
        r = float(stats.spearmanr(pred, facit).statistic)
        rap.setdefault("malvarianter", {})[namn] = round(r, 4)
        print(f"  rho(modell, {namn:22}) = {r:+.4f}")
    inbördes = {
        "rat_mot_bakgrundskorrigerad": round(
            float(stats.spearmanr(fv, ff).statistic), 4),
        "rat_mot_deras": round(float(stats.spearmanr(fv, fd).statistic), 4),
        "bakgrundskorrigerad_mot_deras": round(
            float(stats.spearmanr(ff, fd).statistic), 4)}
    rap["inbordes"] = inbördes
    print("\n  inbordes overensstammelse mellan de tre facitvarianterna:")
    for k, x in inbördes.items():
        print(f"    {k:34} {x:+.4f}")

    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    sti = C.RESULTS / f"radata_malkvalitet_{stamp}.json"
    sti.write_text(json.dumps(rap, indent=2) + "\n")
    print(f"\nSparat: {sti}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
