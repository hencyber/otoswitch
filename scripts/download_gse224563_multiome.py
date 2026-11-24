#!/usr/bin/env python3
"""Hamta GSE224563:s scMultiome h5 (RNA + toppar, samma streckkoder), mm10.

Nguyen et al., PNAS 2023. Inventering: docs/externa_data_mognadsaxeln.md.

Varfor h5 fore fragmentfilerna: ett 10x multiome-h5 bar BADA modaliteterna for samma
celler - genuttryck for celltypning och en toppmatris for tillganglighet. Det ar precis
vad klustringens lardom kraver (uttryck diskriminerar stodjeceller dar tillganglighet
inte gor det, Ocm 47,3x). De fyra h5-filerna ar 199 MB; fragmentfilerna ar 5 GB och
behovs forst om vi vill anropa toppar vid egna regioner.

Ordningen ar en avsiktlig grind: gar stodjeceller inte att identifiera vid P70 ar
fragmentfilerna bortkastade (regel 10 - bran inte kvot pa buggar).

    python scripts/download_gse224563_multiome.py --dry-run
    python scripts/download_gse224563_multiome.py
    python scripts/download_gse224563_multiome.py --fragments   # de 5 GB, efter grinden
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
OUT = ROOT / "data" / "raw" / "GSE224563_multiome"
UA = "research-client/1.0"

# (GSM, filnamn, stadium, modalitet, ungefarlig storlek)
H5 = [
    ("GSM7026046", "P1_wildtype_10x_scRNA_scATAC_filtered_feature_bc_matrix.h5",
     "P1", "RNA+peaks", "85.1 Mb"),
    ("GSM7026048", "P8_wildtype_10x_scRNA_scATAC_filtered_feature_bc_matrix.h5",
     "P8", "RNA+peaks", "86.6 Mb"),
    ("GSM7026050", "P70_cochlea_wildtype_10x_scRNA_scATAC_filtered_feature_bc_matrix.h5",
     "P70wt", "RNA+peaks", "8.5 Mb"),
    ("GSM7026052", "P70_cochlea_deafened_10x_scRNA_scATAC_filtered_feature_bc_matrix.h5",
     "P70deaf", "RNA+peaks", "18.4 Mb"),
]
FRAGMENTS = [
    ("GSM7026047", "P1_wildtype_10x_scRNA_scATAC_atac_fragments.tsv.gz",
     "P1", "fragments", "1.0 Gb"),
    ("GSM7026049", "P8_wildtype_10x_scRNA_scATAC_atac_fragments.tsv.gz",
     "P8", "fragments", "3.5 Gb"),
    ("GSM7026051", "P70_cochlea_wildtype_10x_scRNA_scATAC_atac_fragments.tsv.gz",
     "P70wt", "fragments", "179.9 Mb"),
    ("GSM7026053", "P70_cochlea_deafened_10x_scRNA_scATAC_atac_fragments.tsv.gz",
     "P70deaf", "fragments", "269.2 Mb"),
]


def url_for(gsm: str, fname: str) -> str:
    return (f"https://ftp.ncbi.nlm.nih.gov/geo/samples/{gsm[:-3]}nnn/{gsm}"
            f"/suppl/{gsm}_{fname}")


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
    ap.add_argument("--fragments", action="store_true",
                    help="hamta aven fragmentfilerna (~5 GB) - gor detta efter grinden")
    args = ap.parse_args()
    files = H5 + (FRAGMENTS if args.fragments else [])

    if args.dry_run:
        print(f"--dry-run: {len(files)} filer till {OUT}\n")
        for gsm, fname, stage, mod, size in files:
            print(f"  {stage:8} {mod:10} {size:>10}  {url_for(gsm, fname)}")
        if not args.fragments:
            print(f"\n  (fragmentfilerna, {len(FRAGMENTS)} st ~5 GB, kraver --fragments)")
        return 0

    OUT.mkdir(parents=True, exist_ok=True)
    mpath = OUT / "MANIFEST.json"
    manifest = json.loads(mpath.read_text()) if mpath.exists() else {}
    total = 0
    print(f"GSE224563 multiome -> {OUT}\n")
    for i, (gsm, fname, stage, mod, size) in enumerate(files, 1):
        key = f"{gsm}_{fname}"
        dest = OUT / key
        if key in manifest and dest.exists():
            if hashlib.sha256(dest.read_bytes()).hexdigest() == manifest[key]["sha256"]:
                print(f"[{i}/{len(files)}] {stage} {mod}  redan hamtad, sha256 OK")
                total += dest.stat().st_size
                continue
        print(f"[{i}/{len(files)}] {stage} {mod} ({size}) ...")
        n = fetch(url_for(gsm, fname), dest)
        h = hashlib.sha256(dest.read_bytes()).hexdigest()
        manifest[key] = {"gsm": gsm, "series": "GSE224563", "genome_build": "mm10",
                         "stage": stage, "modality": mod, "bytes": n, "sha256": h,
                         "url": url_for(gsm, fname),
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
