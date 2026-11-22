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
    # Markorer for extern validering (docs/extern_validering_preregistrering.md):
    # delning pa Atoh1/Pou4f3 (HC) mot Sox2/Fgfr3 (SC); validering pa Myo6/Myo7a (HC)
    # mot Lfng/Hes5 (SC) - markorer som INTE anvands for delningen.
    # Markorer for OVRIGA celltyper i GSE157398, ur Wang et al. 2021 Genome Research:
    # periotiskt mesenkym (Pou3f4, Tbx18), Schwannceller (Fabp7, Mpz), pelar-/Deiters
    # (Prox1). Behovs for att kontrollera vad var "HC-grupp" faktiskt innehaller.
    "mm10": ["Atoh1", "Pou4f3", "Gfi1", "Sox2", "Lfng",
             "Fgfr3", "Myo6", "Myo7a", "Hes5",
             "Pou3f4", "Tbx18", "Fabp7", "Mpz", "Prox1",
             # Forfattarnas egna harcellsmarkorer (Seurat_pipeline.R): Otof och Slc26a5
             # for inre/yttre harceller, Insm1 och Ikzf2 for subtyp. Plus Myo15 och Ocm.
             "Otof", "Slc26a5", "Insm1", "Ikzf2", "Myo15", "Ocm",
             # Stodjecellssidan: Sox10 och Cdkn1b (p27Kip1)
             "Sox10", "Cdkn1b"],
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
            # UCSC:s sokning ar luddig: "Sox2" returnerade Sox2ot (117 kb, TSS
            # 89.6 kb fran riktiga Sox2). Darfor bekraftas traffen alltid mot
            # ncbiRefSeqCurated, dar name2 maste matcha genen exakt.
            exact = exact_transcript(gene, genome, chrom, int(start), int(end))
            if exact is None:
                continue
            rec = {
                "gene": gene,
                "genome": genome,
                "chrom": chrom,
                "start": exact["txStart"],
                "end": exact["txEnd"],
                "source_track": "ncbiRefSeqCurated",
                "source_name": exact["name"],
                "search_hit_was": hit.get("posName"),
            }
            rec["strand"] = exact["strand"]
            # TSS beror pa strand. For en minus-strandad gen ligger den vid end -
            # att alltid anvanda start placerar ett TSS-fonster i fel ande av genen,
            # vilket for en 150 kb-gen kan bli 150 kb fel utan felmeddelande.
            rec["tss"] = rec["start"] if rec["strand"] != "-" else rec["end"]
            return rec
    return None


def exact_transcript(gene: str, genome: str, chrom: str,
                     start: int, end: int) -> dict | None:
    """Transkript i ncbiRefSeqCurated vars name2 matchar genen exakt.

    Soker i ett generost fonster runt traffen, eftersom sokningen kan ha gett ett
    overlappande transkript i stallet for genen sjalv. Vid flera transkript valjs det
    langsta - de delar TSS-region men skiljer i 3-prim-ande.
    """
    pad = 200_000
    r = requests.get("https://api.genome.ucsc.edu/getData/track",
                     params={"genome": genome, "track": "ncbiRefSeqCurated",
                             "chrom": chrom, "start": max(0, start - pad),
                             "end": end + pad}, timeout=90)
    if not r.ok:
        return None
    hits = [x for x in r.json().get("ncbiRefSeqCurated", [])
            if str(x.get("name2", "")).lower() == gene.lower()]
    if not hits:
        return None
    return max(hits, key=lambda x: x["txEnd"] - x["txStart"])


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
