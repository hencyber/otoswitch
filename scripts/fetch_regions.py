#!/usr/bin/env python3
"""Hämta genkoordinater från UCSC och skriv dem med full härkomst.

Ingen koordinat i det här projektet får skrivas för hand eller ur minnet. Varje siffra
ska komma från ett API-anrop som går att köra om, och filen som skapas här bär med sig
genombygge, källa, spår och tidsstämpel.

Bygge: mm10 (GRCm38) för mus och hg38 (GRCh38) för människa — valt för att matcha
AlphaGenome (`dna_model.py`: "MUS_MUSCULUS: Mouse reference genome (GRCm38 / mm10)")
och GEO-datan (GSE150010 och GSE157398 anger båda `Genome_build: mm10`).

    python scripts/fetch_regions.py
"""

from __future__ import annotations

import datetime as dt
import json
import sys
from pathlib import Path

import requests

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "regions.json"
UCSC = "https://api.genome.ucsc.edu/search"

# Spår vi litar på, i prioritetsordning. Kuraterad RefSeq före allt annat.
TRUSTED_TRACKS = ["ncbiRefSeqCurated", "wgEncodeGencodeBasicVM25", "refGene",
                  "wgEncodeGencodeBasicV44", "knownGene"]

GENES = {
    "mm10": ["Atoh1", "Pou4f3", "Gfi1", "Sox2", "Lfng"],
    "hg38": ["ATOH1", "POU4F3", "GFI1", "SOX2", "LFNG"],
}


def lookup(gene: str, genome: str) -> dict | None:
    r = requests.get(UCSC, params={"search": gene, "genome": genome}, timeout=60)
    r.raise_for_status()
    matches = {m.get("trackName"): m.get("matches", [])
               for m in r.json().get("positionMatches", [])}

    for track in TRUSTED_TRACKS:
        for hit in matches.get(track, []):
            pos = hit.get("position", "")
            if ":" not in pos or "-" not in pos:
                continue
            chrom, span = pos.split(":")
            start, end = span.replace(",", "").split("-")
            # Hoppa över alternativa kontiger (chr6_random etc.)
            if "_" in chrom:
                continue
            return {
                "gene": gene,
                "genome": genome,
                "chrom": chrom,
                "start": int(start),
                "end": int(end),
                "source_track": track,
                "source_name": hit.get("posName"),
            }
    return None


def main() -> int:
    out: dict = {
        "_provenance": {
            "fetched_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
            "api": UCSC,
            "note": "Genkroppar, inte enhancers. Enhancerkoordinater kommer ur primarlitteratur.",
        },
        "genes": {},
    }

    for genome, genes in GENES.items():
        out["genes"][genome] = {}
        for gene in genes:
            rec = lookup(gene, genome)
            if rec is None:
                print(f"[SAKNAS] {gene} ({genome}) - ingen traff i betrodda spar")
                continue
            out["genes"][genome][gene] = rec
            span = rec["end"] - rec["start"]
            print(f"[OK] {genome:6} {gene:8} {rec['chrom']}:{rec['start']}-{rec['end']}"
                  f"  ({span} bp, {rec['source_track']})")

    OUT.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nSkrivet till {OUT}")
    print("\nOBS: detta ar genkroppar. Klass 2-enhancers vid Atoh1 ligger upp till ~300 kb bort")
    print("och maste lasas ur primarkallan (PNAS 2024) - de far INTE gissas.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
