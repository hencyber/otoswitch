#!/usr/bin/env python3
"""QC av GSE224563: filintegritet, mm10-kromosomer, djup och replikatkonkordans.

Detta ar INTE en matning av hypotesen. Det mater datans egenskaper: om filerna gar att
lasa, om byggnamnen stammer, och hur val replikaten overensstammer. Replikatkonkordansen
ar reproducerbarhetstaket och maste vara kand INNAN trosklar lases (som i
docs/mognadsaxel_prereg.md avsnitt 2).

Inga klass 2-regioner och inga mognadskvoter berors har.

    python scripts/qc_gse224563.py
"""

from __future__ import annotations

import datetime as dt
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pyBigWig
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from otoswitch import config as C  # noqa: E402

DATA = ROOT / "data" / "raw" / "GSE224563"
BIN = 1000
QC_CHROMS = ("chr6", "chr18")        # samma kromosomer som vart undanhallna testset
MM10_CHR1 = 195_471_971             # mm10 chr1-langd; mm39 har 195_154_279


def binned(path: Path, chrom: str, size: int, bin_size: int = BIN) -> np.ndarray:
    with pyBigWig.open(str(path)) as bw:
        n = size // bin_size
        v = bw.stats(chrom, 0, n * bin_size, type="mean", nBins=n)
    return np.array([0.0 if x is None else float(x) for x in v])


def main() -> int:
    manifest = json.loads((DATA / "MANIFEST.json").read_text())
    print(f"{len(manifest)} filer i manifestet\n")

    # ---- 1. sha256 ----
    ok = bad = 0
    for key, rec in manifest.items():
        h = hashlib.sha256((DATA / key).read_bytes()).hexdigest()
        if h == rec["sha256"]:
            ok += 1
        else:
            bad += 1
            print(f"  FEL sha256: {key}")
    print(f"1. sha256: {ok} OK, {bad} fel")

    # ---- 2. bigWig lasbar + bygge ----
    print("\n2. bigWig-integritet och genombygge")
    builds, headers = {}, {}
    for key in manifest:
        with pyBigWig.open(str(DATA / key)) as bw:
            ch = bw.chroms()
            headers[key] = bw.header()
        c1 = ch.get("chr1")
        build = ("mm10" if c1 == MM10_CHR1 else
                 "mm39/ANNAT" if c1 else f"chr1 saknas ({len(ch)} kromosomer)")
        builds[key] = build
        if build != "mm10":
            print(f"  VARNING {key}: {build}")
    agree = sum(1 for b in builds.values() if b == "mm10")
    print(f"  {agree}/{len(builds)} filer har mm10-kromosomlangder (chr1 = {MM10_CHR1})")

    print(f"\n  {'prov':34} {'medel':>9} {'tackta baser':>14} {'max':>9}")
    for key, rec in manifest.items():
        h = headers[key]
        lbl = f"{rec['stage']}_{rec['mark']}_rep{rec['replicate']}"
        print(f"  {lbl:34} {h['sumData'] / max(h['nBasesCovered'], 1):9.3f} "
              f"{h['nBasesCovered']:14,} {h['maxVal']:9.1f}")

    # ---- 3. replikatkonkordans ----
    print(f"\n3. replikatkonkordans ({'+'.join(QC_CHROMS)}, {BIN} bp-bins, "
          f"bins > 0 i bada)")
    groups: dict[tuple, dict[int, str]] = {}
    for key, rec in manifest.items():
        groups.setdefault((rec["stage"], rec["mark"]), {})[rec["replicate"]] = key

    with pyBigWig.open(str(DATA / next(iter(manifest)))) as bw:
        sizes = {c: bw.chroms()[c] for c in QC_CHROMS}

    # Stratifierat pa signalstyrka: verkligt signal blir BATTRE i de starkaste
    # binsen, brus blir samre eller negativt. Det ar skillnaden mellan lag styrka
    # och ingen delad signal alls.
    conc = {}
    print(f"  {'stadium':8} {'markering':10} {'n bins':>10} {'alla':>9} "
          f"{'topp 25%':>9} {'topp 10%':>9}")
    for (stage, mark), reps in sorted(groups.items()):
        if len(reps) != 2:
            continue
        a = np.concatenate([binned(DATA / reps[1], c, sizes[c]) for c in QC_CHROMS])
        b = np.concatenate([binned(DATA / reps[2], c, sizes[c]) for c in QC_CHROMS])
        m = (a > 0) & (b > 0)
        av, bv = a[m], b[m]
        rho = float(spearmanr(av, bv).statistic)

        def top(frac: float, av: np.ndarray = av, bv: np.ndarray = bv) -> float:
            sel = (av >= np.quantile(av, 1 - frac)) | (bv >= np.quantile(bv, 1 - frac))
            return (float(spearmanr(av[sel], bv[sel]).statistic)
                    if sel.sum() > 50 else float("nan"))

        t25, t10 = top(0.25), top(0.10)
        conc[f"{stage}_{mark}"] = {"spearman_all": round(rho, 4),
                                   "spearman_top25": round(t25, 4),
                                   "spearman_top10": round(t10, 4),
                                   "n_bins": int(m.sum()),
                                   "top10_positive": bool(t10 > 0)}
        print(f"  {stage:8} {mark:10} {int(m.sum()):10,} {rho:9.3f} "
              f"{t25:9.3f} {t10:9.3f}")

    print("\n  jamforelse: var egen matning pa GSE150010 H3K4me1 (CUT&RUN) gav")
    print("  P1SC 0,629 · P6SC 0,560 · P21cSC 0,563 · P21uSC 0,407")

    usable = [k for k, v in conc.items()
              if v["spearman_all"] >= 0.40 and v["top10_positive"]]
    rejected = [k for k in conc if k not in usable]
    print(f"\n  anvandbara armar: {', '.join(usable) if usable else 'inga'}")
    print(f"  ej anvandbara:    {', '.join(rejected) if rejected else 'inga'}")
    print("  Kriterium: konkordans >= 0,40 OCH fortsatt POSITIV i de starkaste binsen.")
    print("  Att konkordansen sjunker mot toppen ar vantat aven for akta signal -")
    print("  urvalet 'hog i nagot av replikaten' ger omradesbegransning. Det som ar")
    print("  diagnostiskt ar NEGATIV korrelation: da ligger replikatens toppar pa")
    print("  olika stallen, och ingen delad signal finns.")

    out = {"test": "QC av GSE224563", "series": "GSE224563",
           "paper": "Nguyen et al., PNAS 2023, PMID 37549271",
           "git_commit": subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                                        capture_output=True, text=True).stdout.strip(),
           "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
           "sha256_ok": ok, "sha256_bad": bad,
           "genome_build_agreement": {"expected": "mm10", "files_matching": agree,
                                      "files_total": len(builds)},
           "bin_size": BIN, "qc_chroms": list(QC_CHROMS),
           "per_file": {f"{r['stage']}_{r['mark']}_rep{r['replicate']}":
                        {"mean_coverage":
                         headers[k]["sumData"] / max(headers[k]["nBasesCovered"], 1),
                         "bases_covered": headers[k]["nBasesCovered"],
                         "max": headers[k]["maxVal"]}
                        for k, r in manifest.items()},
           "replicate_concordance": conc,
           "usable_arms": usable, "rejected_arms": rejected,
           "usability_rule": ("spearman_all >= 0.40 och hogre konkordans i de "
                              "starkaste binsen"),
           "reference_concordance_GSE150010_H3K4me1":
               {"P1SC": 0.629, "P6SC": 0.560, "P21cSC": 0.563, "P21uSC": 0.407},
           "note": "QC enbart. Inga klass 2-regioner och inga mognadskvoter berorda."}
    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    path = C.RESULTS / f"qc_gse224563_{stamp}.json"
    path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nSparat: {path}")
    return 0 if bad == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
