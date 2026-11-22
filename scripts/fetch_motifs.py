#!/usr/bin/env python3
"""Hämta TF-bindningsmotiv från JASPAR för de faktorer OtoSwitch bygger på.

Behövs för Plan B (CREsted) och för AP3:s designmål: enhancern ska vara aktiv i skadad
vuxen stödjecell (SOX2 m.fl.) och stänga av sig själv när hårcellsprogrammet startar
(GFI1-repressorsäten).

Endast CORE-matriser hämtas som standard. JASPAR:s UNVALIDATED-kollektion innehåller
predikterade dimerer som inte är experimentellt bekräftade — de hör inte hemma i en
designmålfunktion utan att det sägs ut.

    python scripts/fetch_motifs.py
    python scripts/fetch_motifs.py --include-unvalidated
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import sys
from pathlib import Path

import requests

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "motifs"
API = "https://jaspar.elixir.no/api/v1/matrix/"

# Faktorerna projektet faktiskt resonerar om, med skälet till att de är med.
FACTORS = {
    "ATOH1":  "huvudströmbrytaren för hårcellsöde",
    "POU4F3": "pionjärfaktor, öppnar ATOH1-måltavlor",
    "GFI1":   "DNA-bindande repressor - kärnan i AUTO-AV-avstängningen",
    "SOX2":   "stödjecellsmarkör - PÅ-sidan i skadad vuxen stödjecell",
    "HES1":   "Notch-effektor, bromsen som måste släppas",
    "HEY1":   "Notch-effektor",
    "IKZF2":  "subtypsfaktor, yttre hårcell",
    "TBX2":   "subtypsfaktor, inre hårcell",
}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--include-unvalidated", action="store_true",
                    help="ta med JASPAR:s predikterade, ej validerade matriser")
    args = ap.parse_args()

    OUT.mkdir(parents=True, exist_ok=True)
    index: dict = {
        "_provenance": {
            "fetched_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
            "api": API,
            "source": "JASPAR",
            "collections": "CORE" + (" + UNVALIDATED" if args.include_unvalidated else ""),
            "note": "JASPAR-data har egna anvandningsvillkor, se jaspar.elixir.no",
        },
        "factors": {},
    }

    for tf, why in FACTORS.items():
        # page_size maste sattas explicit: API:ets standard klipper traffarna och
        # gav falskt "saknas" for SOX2 och TBX2 forsta gangen.
        r = requests.get(API, params={"search": tf, "tax_group": "vertebrates",
                                      "format": "json", "page_size": 100}, timeout=60)
        r.raise_for_status()
        hits = []
        for m in r.json().get("results", []):
            name = (m.get("name") or "")
            collection = m.get("collection")
            # Exakt namnmatchning: "GFI1" ja, "ATOH1::BACH2" nej.
            if name.upper() != tf:
                continue
            if collection != "CORE" and not args.include_unvalidated:
                continue
            hits.append({"matrix_id": m.get("matrix_id"), "name": name,
                         "collection": collection, "version": m.get("version")})

        if not hits:
            print(f"[SAKNAS] {tf:7} ingen exakt CORE-matris")
            index["factors"][tf] = {"why": why, "matrices": [], "pfm": None}
            continue

        # Senaste versionen av varje matris-id-stam.
        hits.sort(key=lambda h: str(h["matrix_id"]))
        best = hits[-1]
        detail = requests.get(f"{API}{best['matrix_id']}/", params={"format": "json"},
                              timeout=60)
        detail.raise_for_status()
        d = detail.json()
        pfm = d.get("pfm")

        path = OUT / f"{tf}_{best['matrix_id']}.json"
        path.write_text(json.dumps({"factor": tf, "why": why, **d}, indent=2) + "\n")

        width = len(next(iter(pfm.values()))) if pfm else 0
        print(f"[OK] {tf:7} {best['matrix_id']:10} {width:2} bp  {why}")
        index["factors"][tf] = {"why": why, "matrices": hits,
                                "chosen": best["matrix_id"], "width": width,
                                "file": path.name}

    (OUT / "index.json").write_text(json.dumps(index, indent=2) + "\n")
    print(f"\nSkrivet till {OUT}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
