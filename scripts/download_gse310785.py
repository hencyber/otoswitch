#!/usr/bin/env python3
"""Hamta GSE310785: 10x multiome av P0-kokleaexplantat med och utan Notch-hammare.

Delserie av GSE327017, "Multimodal profiling reveals a Notch-responsive regenerative
subpopulation of cochlear supporting cells" (GEO 2026-04-30, mm10). Fyra
filtered_feature_bc_matrix.h5 som bar BADA modaliteterna for samma celler: genuttryck
for celltypning och en toppmatris for tillganglighet.

Varfor just den har serien: projektets AP3 riktar sig mot "skadad vuxen stodjecell" utan
en datadriven definition av VILKEN subpopulation som faktiskt kan konverteras. Den har
studien definierar en Notch-responsiv regenerativ subpopulation. Explantaten ar P0, alltsa
neonatala - serien loser inte mognadsmalet och ska inte anvandas som om den gjorde det.

Samma grindordning som GSE224563-multiomet (regel 10): h5 forst, fragmentfiler bara om
celltypsgrinden haller. Den grinden foll senast pa for fa celler och fel
vavnadssammansattning, och den ska provas igen innan nagot tyngre hamtas.

Filerna ligger pa serien, inte pa proverna (Sample_supplementary_file = NONE).

    .venv/bin/python scripts/download_gse310785.py --dry-run
    .venv/bin/python scripts/download_gse310785.py
"""

from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "raw" / "GSE310785"
SERIES = "GSE310785"
BASE = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{SERIES[:-3]}nnn/{SERIES}/suppl"
UA = "research-client/1.0"

# (kort namn, filnamn utan serieprefix, behandling, replikat, ungefarlig storlek)
FILER = [
    ("CompE_rep1", "P0_cochlea_CompE_rep1_filtered_feature_bc_matrix.h5",
     "Notch-hammare (CompE)", 1, "121 MB"),
    ("CompE_rep2", "P0_cochlea_CompE_rep2_filtered_feature_bc_matrix.h5",
     "Notch-hammare (CompE)", 2, "116 MB"),
    ("DMSO_rep1", "P0_cochlea_DMSO_rep1_filtered_feature_bc_matrix.h5",
     "vehikel (DMSO)", 1, "119 MB"),
    ("DMSO_rep2", "P0_cochlea_DMSO_rep2_filtered_feature_bc_matrix.h5",
     "vehikel (DMSO)", 2, "53 MB"),
]


def url_for(fname: str) -> str:
    return f"{BASE}/{SERIES}_{fname}"


def fetch(url: str, dest: Path, tries: int = 6) -> int:
    delay = 4.0
    for attempt in range(1, tries + 1):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA})
            with urllib.request.urlopen(req, timeout=900) as r, dest.open("wb") as fh:
                n = 0
                while chunk := r.read(1 << 20):
                    fh.write(chunk)
                    n += len(chunk)
            return n
        except (urllib.error.HTTPError, urllib.error.URLError, TimeoutError) as e:
            if attempt == tries:
                raise
            print(f"      forsok {attempt} gav {getattr(e, 'code', '?')}, "
                  f"vantar {delay:.0f}s")
            time.sleep(delay)
            delay *= 1.6
    raise RuntimeError("onaabart")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    if args.dry_run:
        print(f"--dry-run: {len(FILER)} filer till {OUT}\n")
        for kort, fname, beh, rep, size in FILER:
            print(f"  {kort:11} {beh:22} rep{rep}  {size:>7}  {url_for(fname)}")
        return 0

    OUT.mkdir(parents=True, exist_ok=True)
    mpath = OUT / "MANIFEST.json"
    manifest = json.loads(mpath.read_text()) if mpath.exists() else {}
    total = 0
    print(f"{SERIES} -> {OUT}\n")
    for i, (kort, fname, beh, rep, size) in enumerate(FILER, 1):
        key = f"{SERIES}_{fname}"
        dest = OUT / key
        if key in manifest and dest.exists():
            if hashlib.sha256(dest.read_bytes()).hexdigest() == manifest[key]["sha256"]:
                print(f"[{i}/{len(FILER)}] {kort}  redan hamtad, sha256 OK")
                total += dest.stat().st_size
                continue
        print(f"[{i}/{len(FILER)}] {kort} ({size}) ...", flush=True)
        n = fetch(url_for(fname), dest)
        h = hashlib.sha256(dest.read_bytes()).hexdigest()
        manifest[key] = {"series": SERIES, "superseries": "GSE327017",
                         "genome_build": "mm10", "stage": "P0 explantat",
                         "treatment": beh, "replicate": rep,
                         "modality": "RNA+peaks", "bytes": n, "sha256": h,
                         "url": url_for(fname),
                         "downloaded_utc": dt.datetime.now(dt.UTC).isoformat(
                             timespec="seconds")}
        mpath.write_text(json.dumps(manifest, indent=2) + "\n")
        total += n
        print(f"        {n / 1048576:.1f} MB  sha256 {h[:16]}...")
        time.sleep(2)

    print(f"\n{len(manifest)} filer, {total / 1048576:.1f} MB\nmanifest: {mpath}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
