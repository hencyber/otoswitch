#!/usr/bin/env python3
"""Ladda ned AP1:s facitfiler från GEO med checksumma och härkomst.

Varje fil får en rad i data/raw/<GSE>/MANIFEST.json med URL, storlek, sha256 och
tidsstämpel. Checksumman är det som gör att ett resultat går att återskapa: utan den
vet ingen om filen som analyserades är samma fil som ligger där idag.

Nedladdad data är indata, inte kod. Den hamnar i en egen katalog, och inga skript körs
därifrån.

    python scripts/download_data.py --dry-run
    python scripts/download_data.py
"""

from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import sys
from pathlib import Path

import requests

ROOT = Path(__file__).resolve().parents[1]

SERIES = "GSE150010"
# GEO serverar per-prov under /geo/samples/<GSMxxxnnn>/<GSM>/suppl/, inte under seriens
# suppl-katalog (den innehaller bara RAW.tar). Verifierat 2026-11-22.
def sample_url(filename: str) -> str:
    gsm = filename.split("_")[0]
    return f"https://ftp.ncbi.nlm.nih.gov/geo/samples/{gsm[:-3]}nnn/{gsm}/suppl/{filename}"

# AP1:s facit. Fyra populationer, tva replikat var, uppmatt ATAC i mm10.
# Namnen ar verifierade mot GEO:s filelist.txt 2026-11-22.
FILES = [
    "GSM4519349_P1HC_ATACseq_1.narrowPeak.gz",
    "GSM4519350_P1HC_ATACseq_2.narrowPeak.gz",
    "GSM4519366_P1SC_ATACseq_1.narrowPeak.gz",
    "GSM4519367_P1SC_ATACseq_2.narrowPeak.gz",
    "GSM4519384_P21cSC_ATACseq_1.narrowPeak.gz",
    "GSM4519385_P21cSC_ATACseq_2.narrowPeak.gz",
    "GSM4519388_P21uSC_ATACseq_1.narrowPeak.gz",
    "GSM4519389_P21uSC_ATACseq_2.narrowPeak.gz",
]


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true", help="visa vad som skulle hamtas")
    args = ap.parse_args()

    outdir = ROOT / "data" / "raw" / SERIES
    outdir.mkdir(parents=True, exist_ok=True)
    manifest_path = outdir / "MANIFEST.json"
    manifest = json.loads(manifest_path.read_text()) if manifest_path.exists() else {}

    for name in FILES:
        url = sample_url(name)
        dest = outdir / name

        if args.dry_run:
            print(f"[torr] {url}")
            continue

        if dest.exists() and name in manifest:
            if sha256(dest) == manifest[name]["sha256"]:
                print(f"[finns] {name}")
                continue
            print(f"[AVVIKER] {name}: checksumman matchar inte manifestet - laddar om")

        print(f"[hamtar] {name} ...", end=" ", flush=True)
        r = requests.get(url, timeout=300, stream=True)
        r.raise_for_status()
        with dest.open("wb") as fh:
            for chunk in r.iter_content(1 << 20):
                fh.write(chunk)

        digest = sha256(dest)
        manifest[name] = {
            "url": url,
            "bytes": dest.stat().st_size,
            "sha256": digest,
            "downloaded_utc": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
            "genome_build": "mm10",
        }
        print(f"{dest.stat().st_size / 1e6:.1f} MB  sha256:{digest[:12]}...")

    if not args.dry_run:
        manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
        print(f"\nManifest: {manifest_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
