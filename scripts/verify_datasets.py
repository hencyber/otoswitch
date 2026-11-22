#!/usr/bin/env python3
"""Verifiera att varje GEO-accession i data/datasets.yaml faktiskt existerar
och beskriver det vi tror att den beskriver.

Allt i planen vilar på att dessa dataset finns och innehåller rätt art, vävnad
och assay. Kör detta FÖRST, innan en enda rad analys skrivs.

    python scripts/verify_datasets.py
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

import requests
import yaml

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "data" / "datasets.yaml"
ESUMMARY = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
ESEARCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"


def geo_summary(accession: str) -> dict | None:
    """Slå upp en GSE-accession via NCBI E-utilities."""
    r = requests.get(
        ESEARCH,
        params={"db": "gds", "term": f"{accession}[Accession]", "retmode": "json"},
        timeout=30,
    )
    r.raise_for_status()
    ids = r.json().get("esearchresult", {}).get("idlist", [])
    if not ids:
        return None
    time.sleep(0.4)  # NCBI tillåter 3 anrop/s utan API-nyckel
    r = requests.get(
        ESUMMARY, params={"db": "gds", "id": ids[0], "retmode": "json"}, timeout=30
    )
    r.raise_for_status()
    result = r.json().get("result", {})
    return result.get(ids[0])


def main() -> int:
    manifest = yaml.safe_load(MANIFEST.read_text())
    failures = 0

    for entry in manifest.get("geo", []):
        acc = entry["id"]
        try:
            summary = geo_summary(acc)
        except Exception as exc:  # nätfel ska inte se ut som ett saknat dataset
            print(f"[FEL ] {acc}: kunde inte nå NCBI ({exc})")
            failures += 1
            continue

        if summary is None:
            print(f"[SAKNAS] {acc}: ingen träff i GEO")
            failures += 1
            continue

        title = summary.get("title", "")
        taxon = summary.get("taxon", "")
        n_samples = summary.get("n_samples", "?")
        print(f"[OK  ] {acc}  {taxon}  n={n_samples}")
        print(f"       {title}")
        expected = " / ".join(str(entry.get(k, "?")) for k in ("species", "tissue", "stage"))
        print(f"       förväntat: {expected}")
        print(f"       -> granska raden ovan manuellt och sätt verified: true i manifestet\n")
        time.sleep(0.4)

    if failures:
        print(f"\n{failures} post(er) kunde inte verifieras.")
        return 1
    print("\nAlla accessioner hittades. Sätt verified: true först efter manuell granskning.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
