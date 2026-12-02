#!/usr/bin/env python3
"""Hamta forfattarnas EGNA cellannoteringar for GSE327017 fran gEAR-portalen.

Varfor inte vår egen klustring: grinden 2026-12-02 (`docs/notch_subpop_resultat.md`) foll
pa att en handskriven markorpanel inte kunde avgransa den konverterande subpopulationen -
argmax over rawa markormedelvarden gav 96,8 % stodjeceller och noll Schwannceller. Att
fortsatta justera definitioner tills en ger p < 0,01 vore statistikshopping. Forfattarna
har redan gjort annoteringen; da ska den anvandas.

Harkomst: artikelns egen Data-availability-mening pekar ut gEAR-portalen vid sidan av GEO:

    "Data presented in this paper are available through the gEAR Portal:
     https://umgear.org/landing/cochlearSC_transdifferentiation-notch_inhibition/"

Artikel: Science Advances, sciadv.aed3887 (PMC13274614). GEO: GSE327017 / GSE310785.
Datamangderna listas via gEAR:s eget CGI-granssnitt for samlingens permalank (b3dce123).

OBS: h5ad fran gEAR ar INTE samma filer som GEO:s h5. De ar integrerade over alla fyra
prov, QC:ade och klustrade av forfattarna. Streckkoderna maste matchas mot GEO-h5:erna
innan nagon tillganglighet kan kopplas till en annotering - det gors inte har.

    .venv/bin/python scripts/download_gear_notch.py --dry-run
    .venv/bin/python scripts/download_gear_notch.py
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
OUT = ROOT / "data" / "raw" / "gEAR_notch"
LANDING = "https://umgear.org/landing/cochlearSC_transdifferentiation-notch_inhibition/"
SAMLING = "b3dce123"
UA = "research-client/1.0"

# (dataset_id, lokalt filnamn, beskrivning) - id:n ur gEAR:s get_dataset_list.cgi
MANGDER = [
    ("1b1d8512-31a6-45b7-acfc-d98def3ba8b1", "annoterad_delmangd.h5ad",
     "Annotated Cell Subset: har- och stodjeceller med subtyper (IHC, OHC, DC, PC, "
     "IPhC/BC) samt transdifferentierande celler"),
    ("2bd68ef4-977c-418e-8ef1-1c79e808c9a0", "oannoterad_alla.h5ad",
     "Unannotated: alla fyra prov efter QC och klustring, utan celltypsannotering"),
]


def url_for(dataset_id: str) -> str:
    return ("https://umgear.org/cgi/download_source_file.cgi"
            f"?type=h5ad&dataset_id={dataset_id}")


def fetch(url: str, dest: Path, tries: int = 5) -> int:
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
        print(f"--dry-run: {len(MANGDER)} filer till {OUT}")
        print(f"  kalla: {LANDING}  (samling {SAMLING})\n")
        for did, fname, desc in MANGDER:
            print(f"  {fname:26} {url_for(did)}")
            print(f"  {'':26} {desc}")
        return 0

    OUT.mkdir(parents=True, exist_ok=True)
    mpath = OUT / "MANIFEST.json"
    manifest = json.loads(mpath.read_text()) if mpath.exists() else {}
    total = 0
    print(f"gEAR -> {OUT}\n")
    for i, (did, fname, desc) in enumerate(MANGDER, 1):
        dest = OUT / fname
        if fname in manifest and dest.exists():
            if hashlib.sha256(dest.read_bytes()).hexdigest() == manifest[fname]["sha256"]:
                print(f"[{i}/{len(MANGDER)}] {fname}  redan hamtad, sha256 OK")
                total += dest.stat().st_size
                continue
        print(f"[{i}/{len(MANGDER)}] {fname} ...", flush=True)
        n = fetch(url_for(did), dest)
        h = hashlib.sha256(dest.read_bytes()).hexdigest()
        manifest[fname] = {"dataset_id": did, "description": desc,
                           "source": "gEAR Portal", "landing_page": LANDING,
                           "collection_share_id": SAMLING,
                           "paper": "Science Advances sciadv.aed3887 (PMC13274614)",
                           "geo_superseries": "GSE327017", "genome_build": "mm10",
                           "bytes": n, "sha256": h, "url": url_for(did),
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
