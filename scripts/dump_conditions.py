#!/usr/bin/env python3
"""Hämta AlphaGenome 2:s fullständiga lista över conditions och leta efter inneröra.

Detta är projektets första skarpa fråga till modellen, och den kan avgöra AP1a på fem
minuter: finns koklea, inneröra eller hårcell överhuvudtaget som condition — och med
vilket imputeringsläge för ATAC?

    python scripts/dump_conditions.py

Skriver results/supported_conditions_{human,mouse}.csv och sammanfattar träffarna.
"""

from __future__ import annotations

import os
import sys
from pathlib import Path

from dotenv import load_dotenv

ROOT = Path(__file__).resolve().parents[1]
load_dotenv(ROOT / ".env")

# Termer som skulle göra AP1a direkt genomförbar, och närliggande surrogat.
EAR_TERMS = [
    "cochlea", "inner ear", "auditory", "hair cell", "organ of corti",
    "vestibular", "utricle", "saccule", "otic", "spiral gangli",
]


def main() -> int:
    api_key = os.environ.get("ALPHA_GENOME_API_KEY")
    if not api_key:
        print("ALPHA_GENOME_API_KEY saknas.")
        print("1. Hämta nyckel: https://deepmind.google.com/science/alphagenome")
        print("2. cp .env.example .env  och klistra in nyckeln")
        return 1

    from alphagenome.models.v2 import dna_client

    client = dna_client.create(api_key)
    outdir = ROOT / "results"
    outdir.mkdir(exist_ok=True)

    for name, organism in [
        ("human", dna_client.Organism.HOMO_SAPIENS),
        ("mouse", dna_client.Organism.MUS_MUSCULUS),
    ]:
        print(f"\n{'=' * 70}\n{name.upper()}\n{'=' * 70}")
        try:
            df = client.supported_conditions(organism=organism)
        except Exception as exc:
            print(f"Anropet misslyckades: {exc}")
            continue

        path = outdir / f"supported_conditions_{name}.csv"
        df.to_csv(path, index=False)
        print(f"{len(df)} rader sparade till {path}")
        print(f"Kolumner: {list(df.columns)}")

        # Sök igenom alla textkolumner efter öronrelaterade termer.
        text_cols = [c for c in df.columns if df[c].dtype == object]
        blob = df[text_cols].astype(str).agg(" | ".join, axis=1).str.lower()

        hits = {}
        for term in EAR_TERMS:
            mask = blob.str.contains(term, regex=False)
            if mask.any():
                hits[term] = df[mask]

        if not hits:
            print("\nINGEN träff på inneröre-relaterade termer.")
            print("-> AP1a kan inte köras på en äkta koklea-condition.")
            print("-> Välj surrogatvävnad medvetet och dokumentera vad det gör med tolkningen,")
            print("   eller gå direkt till Plan B (CREsted tränad på mus-scATAC).")
        else:
            print(f"\nTRÄFFAR på {len(hits)} term(er):")
            for term, sub in hits.items():
                print(f"\n--- {term} ({len(sub)} rader) ---")
                print(sub.to_string(max_rows=20))

    print("\nKlart. Granska CSV-filerna innan analysplanen låses.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
