#!/usr/bin/env python3
"""Hamta GSE224563: sorterade stodjeceller vid P1, P8, P21 (CUTAC + H3K4me1), mm10.

Nguyen et al., PNAS 2023, DOI 10.1073/pnas.2300839120, PMID 37549271.
Inventering och verifiering: docs/externa_data_mognadsaxeln.md.

Skriver MANIFEST.json med sha256, GSM, kall-URL, bygge och roll per fil, sa att
harkomsten foljer med datan (regel 10).

NCBI:s FTP-spegel ger slumpmassiga 403 vid tat trafik. Darfor: serienedladdning med
backoff, aldrig parallellt. Ett 403 betyder inte att filen saknas.

    python scripts/download_gse224563.py --dry-run
    python scripts/download_gse224563.py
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
OUT = ROOT / "data" / "raw" / "GSE224563"
SERIES = "GSE224563"
GENOME = "mm10"
UA = "research-client/1.0"

# (GSM, filnamn, stadium, markering, replikat, roll)
FILES = [
    # P1HC H3K4me1 behovs som positiv kontroll: klass 2-lika toppar definierades som
    # SC-selektiva i GSE150010:s ATAC och ska da vara SC-anrikade aven har.
    ("GSM7026016", "P1_HC_H3K4me1_CutnTag_rep1.bw", "P1HC", "H3K4me1", 1, "celltyp"),
    ("GSM7026017", "P1_HC_H3K4me1_CutnTag_rep2.bw", "P1HC", "H3K4me1", 2, "celltyp"),
    ("GSM7026018", "P1_SC_H3K4me1_CutnTag_rep1.bw", "P1SC", "H3K4me1", 1, "replikering"),
    ("GSM7026019", "P1_SC_H3K4me1_CutnTag_rep2.bw", "P1SC", "H3K4me1", 2, "replikering"),
    ("GSM7026028", "P8_SC_H3K4me1_CutnTag_rep1.bw", "P8SC", "H3K4me1", 1, "replikering"),
    ("GSM7026029", "P8_SC_H3K4me1_CutnTag_rep2.bw", "P8SC", "H3K4me1", 2, "replikering"),
    ("GSM7026030", "P21_SC_H3K4me1_CutnTag_rep1.bw", "P21SC", "H3K4me1", 1, "replikering"),
    ("GSM7026031", "P21_SC_H3K4me1_CutnTag_rep2.bw", "P21SC", "H3K4me1", 2, "replikering"),
    ("GSM7026032", "P1_HC_CUTAC_H3K4me2_CutnTag_rep1.bw", "P1HC", "CUTAC", 1, "celltyp"),
    ("GSM7026033", "P1_HC_CUTAC_H3K4me2_CutnTag_rep2.bw", "P1HC", "CUTAC", 2, "celltyp"),
    ("GSM7026034", "P1_SC_CUTAC_H3K4me2_CutnTag_rep1.bw", "P1SC", "CUTAC", 1, "mognad"),
    ("GSM7026035", "P1_SC_CUTAC_H3K4me2_CutnTag_rep2.bw", "P1SC", "CUTAC", 2, "mognad"),
    ("GSM7026036", "P8_SC_CUTAC_H3K4me2_CutnTag_rep1.bw", "P8SC", "CUTAC", 1, "mognad"),
    ("GSM7026037", "P8_SC_CUTAC_H3K4me2_CutnTag_rep2.bw", "P8SC", "CUTAC", 2, "mognad"),
    ("GSM7026038", "P21_SC_CUTAC_H3K4me2_CutnTag_rep1.bw", "P21SC", "CUTAC", 1, "mognad"),
    ("GSM7026039", "P21_SC_CUTAC_H3K4me2_CutnTag_rep2.bw", "P21SC", "CUTAC", 2, "mognad"),
]


def url_for(gsm: str, fname: str) -> str:
    return (f"https://ftp.ncbi.nlm.nih.gov/geo/samples/{gsm[:-3]}nnn/{gsm}"
            f"/suppl/{gsm}_{fname}")


def fetch(url: str, dest: Path, tries: int = 6) -> int:
    """Serienedladdning med exponentiell backoff. 403 = hastighetsbegransning."""
    delay = 4.0
    for attempt in range(1, tries + 1):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA})
            with urllib.request.urlopen(req, timeout=300) as r, dest.open("wb") as fh:
                n = 0
                while chunk := r.read(1 << 20):
                    fh.write(chunk)
                    n += len(chunk)
            return n
        except (urllib.error.HTTPError, urllib.error.URLError, TimeoutError) as e:
            code = getattr(e, "code", "?")
            if attempt == tries:
                raise
            print(f"      forsok {attempt} gav {code}, vantar {delay:.0f}s")
            time.sleep(delay)
            delay *= 1.6
    raise RuntimeError("onaabart")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true",
                    help="visa vad som skulle hamtas, hamta inget")
    args = ap.parse_args()

    if args.dry_run:
        print(f"--dry-run: {len(FILES)} filer skulle hamtas till {OUT}\n")
        for gsm, fname, stage, mark, rep, role in FILES:
            print(f"  {stage:6} {mark:8} rep{rep}  {role:12} {url_for(gsm, fname)}")
        return 0

    OUT.mkdir(parents=True, exist_ok=True)
    manifest_path = OUT / "MANIFEST.json"
    manifest = json.loads(manifest_path.read_text()) if manifest_path.exists() else {}

    print(f"GSE224563 -> {OUT}\n")
    total = 0
    for i, (gsm, fname, stage, mark, rep, role) in enumerate(FILES, 1):
        key = f"{gsm}_{fname}"
        dest = OUT / key
        if key in manifest and dest.exists():
            h = hashlib.sha256(dest.read_bytes()).hexdigest()
            if h == manifest[key]["sha256"]:
                print(f"[{i:2}/{len(FILES)}] {key}  redan hamtad, sha256 OK")
                total += dest.stat().st_size
                continue
        url = url_for(gsm, fname)
        print(f"[{i:2}/{len(FILES)}] {stage} {mark} rep{rep} ...")
        n = fetch(url, dest)
        h = hashlib.sha256(dest.read_bytes()).hexdigest()
        manifest[key] = {"gsm": gsm, "series": SERIES, "genome_build": GENOME,
                         "stage": stage, "mark": mark, "replicate": rep, "role": role,
                         "bytes": n, "sha256": h, "url": url,
                         "downloaded_utc": dt.datetime.now(dt.UTC).isoformat(
                             timespec="seconds")}
        manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
        total += n
        print(f"          {n / 1048576:.1f} MB  sha256 {h[:16]}...")
        time.sleep(2)                      # var hygglig mot NCBI

    print(f"\n{len(manifest)} filer, {total / 1048576:.1f} MB")
    print(f"manifest: {manifest_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
