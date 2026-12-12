#!/usr/bin/env python3
"""Downloads GSE135406: Muller glia injury ATAC in mouse and zebrafish.

GEO series title: "Comparative transcriptomic and epigenomic analysis identifies key
regulators of injury response and neurogenic competence in retinal glia".
The paper it links to is Hoang et al., "Gene regulatory networks controlling
vertebrate retinal regeneration", Science 370(6519):eabb8598, 2020 (PubMed 33004674);
the two titles differ and are not interchangeable.
Suggested by Litao Tao as a source of damage-responsive elements,
on the reasoning that cochlear supporting cells and retinal Muller glia are
functionally similar.

Two files are enough; the raw reads are not needed:

  GSE135406_RAW.tar   40 narrowPeak files, one per ATAC library (47 MB)
  counts.xlsx         per-peak raw counts for all 40 libraries (52 MB), with
                      GRCm38 and GRCz10 coordinates and peak-type annotation

Why the counts table matters: narrowPeak alone gives presence or absence, and the
selection needs induction, which requires counts per region per sample.

    .venv/bin/python -u scripts/download_gse135406.py --dry-run
    .venv/bin/python -u scripts/download_gse135406.py
"""

from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import subprocess
import sys
import tarfile
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
UT = ROOT / "data" / "raw" / "GSE135406"
BAS = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE135nnn/GSE135406/suppl/"
FILER = {
    "GSE135406_RAW.tar": "GSE135406_RAW.tar",
    "counts.xlsx": ("GSE135406_Table_1_Counts_of_open_chromatin_regions_in_"
                    "zebrafish_and_mouse_Muller_glia_identified_by_ATAC-Seq.xlsx"),
}
VANTAT_ANTAL_PEAKFILER = 40


def git_commit() -> str:
    return subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                          capture_output=True, text=True).stdout.strip()


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        while chunk := f.read(8 << 20):
            h.update(chunk)
    return h.hexdigest()


def hamta(url: str, mal: Path) -> None:
    with urllib.request.urlopen(url, timeout=600) as r, mal.open("wb") as f:
        while chunk := r.read(8 << 20):
            f.write(chunk)


def packa_upp(tar_path: Path, mal: Path) -> list[str]:
    """Extract into its own directory, refusing any member that escapes it."""
    mal.mkdir(parents=True, exist_ok=True)
    with tarfile.open(tar_path) as t:
        namn = t.getnames()
        for n in namn:
            if n.startswith("/") or ".." in Path(n).parts:
                raise SystemExit(f"arkivet innehaller en osaker sokvag: {n}")
        t.extractall(mal, filter="data")
    return namn


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()
    UT.mkdir(parents=True, exist_ok=True)

    print(f"mal: {UT}")
    for lokal, fjarr in FILER.items():
        print(f"  {lokal:18} <- {fjarr[:60]}")
    if args.dry_run:
        print("--dry-run: inget hamtas.")
        return 0

    poster = []
    for lokal, fjarr in FILER.items():
        p = UT / lokal
        if not p.exists():
            print(f"hamtar {lokal} ...", flush=True)
            hamta(BAS + fjarr, p)
        s = sha256(p)
        print(f"  {lokal:18} {p.stat().st_size:>12,} byte  sha256 {s[:16]}…")
        poster.append({"fil": lokal, "kalla": BAS + fjarr,
                       "bytes": p.stat().st_size, "sha256": s})

    namn = packa_upp(UT / "GSE135406_RAW.tar", UT / "peaks")
    atac = [n for n in namn if "ATAC" in n]
    print(f"\nuppackat: {len(namn)} filer, varav {len(atac)} ATAC")
    if len(atac) != VANTAT_ANTAL_PEAKFILER:
        raise SystemExit(f"vantade {VANTAT_ANTAL_PEAKFILER} ATAC-filer, fick {len(atac)}")
    mus = sum(1 for n in atac if n.split("_")[1].startswith("mm"))
    zf = sum(1 for n in atac if n.split("_")[1].startswith("zf"))
    print(f"  mus {mus}, zebrafisk {zf}")
    if mus != 20 or zf != 20:
        raise SystemExit(f"vantade 20 + 20, fick {mus} + {zf}")

    manifest = {
        "series": "GSE135406",
        "geo_series_title": ("Comparative transcriptomic and epigenomic analysis "
                             "identifies key regulators of injury response and "
                             "neurogenic competence in retinal glia"),
        "paper_title": ("Gene regulatory networks controlling vertebrate retinal "
                        "regeneration"),
        "paper_citation": "Science 370(6519):eabb8598, 2020",
        "pubmed": "33004674",
        "genome_builds": {"mouse": "GRCm38/mm10", "zebrafish": "GRCz10/danRer10"},
        "species": ["Mus musculus", "Danio rerio"],
        "assay": "ATAC-seq on FACS-sorted GFP+ Muller glia",
        "drivers": {"mouse": "GlastCreERT2/Sun1-sGFP",
                    "zebrafish": "Tg[gfap:EGFP]nt11 / Tg[gfap:GFP]mi2001"},
        "injury_models": ["NMDA treatment", "Light damage"],
        "n_atac_libraries": len(atac),
        "git_commit": git_commit(),
        "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
        "contains_alphagenome_output": False,
        "filer": poster,
    }
    (UT / "MANIFEST.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"\nManifest: {UT / 'MANIFEST.json'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
