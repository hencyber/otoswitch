#!/usr/bin/env python3
"""Läs in Atoh1-enhancerkoordinater och Class 2-motiv ur PNAS 2024:s bilagor.

Källa: Dataset S1 (enhancerkoordinater, kodade i bladrubrikerna) och Dataset S5
(HOMER-motivanrikning i Class 2-toppar). Filerna hämtas manuellt från artikelsidan
och läggs i data/raw/pnas2024/ — PMC blockerar automatisk nedladdning.

Genombygge: **mm10**. Inte antaget utan belagt — SI Appendix anger att mus-datan kommer
från GEO GSE150010, och GEO:s metadata för den serien säger `Genome_build: mm10`. Det är
samma data som ligger i data/raw/GSE150010/, och samma bygge som AlphaGenome använder.

    python scripts/ingest_pnas.py
"""

from __future__ import annotations

import datetime as dt
import hashlib
import json
import re
import sys
from pathlib import Path

import openpyxl

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "pnas2024"

# "Eh4(pt1)-mm-6-64863183-64864285" -> namn, art, kromosom, start, slut
PATTERN = re.compile(r"^(?P<name>.+?)-(?P<sp>mm|dr)-(?P<chrom>\w+)-(?P<start>\d+)-(?P<end>\d+)$")

SPECIES = {"mm": ("mouse", "mm10"), "dr": ("zebrafish", "GRCz11")}

# Klassindelningen är definierad i ZEBRAFISK (eh1-9). Mus-enhancerna Eh1-7 är de
# syntena motsvarigheterna. Klass 1 = autoregulatoriska, hårcellsspecifika, med
# ATOH1-motiv. Klass 2 = stödjecellsspecifika, saknar ATOH1-motiv.
ZEBRAFISH_CLASS = {"eh1": 1, "eh2": 1, "eh3": 1, "eh4": 1,
                   "eh5": 2, "eh6": None, "eh7": 2, "eh8": 2, "eh9": 2}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_enhancers() -> list[dict]:
    path = RAW / "pnas.2418098121.sd01.xlsx"
    wb = openpyxl.load_workbook(path, read_only=True)
    out = []
    for ws in wb.worksheets:
        header = next(ws.iter_rows(min_row=1, max_row=1, values_only=True))[0]
        m = PATTERN.match(str(header).strip())
        if not m:
            print(f"  [hoppar] {ws.title}: '{header}' matchar inte mönstret")
            continue
        species, build = SPECIES[m["sp"]]
        base = re.sub(r"\(pt\d+\)", "", m["name"]).lower()
        out.append({
            "id": m["name"],
            "base": base,
            "species": species,
            "genome_build": build,
            "chrom": f"chr{m['chrom']}",
            "start": int(m["start"]),
            "end": int(m["end"]),
            "length": int(m["end"]) - int(m["start"]),
            "enhancer_class": ZEBRAFISH_CLASS.get(base),
            "source_sheet": ws.title,
        })
    wb.close()
    return out


def top_motifs(sheet: str, n: int = 15) -> list[dict]:
    """Kända HOMER-motiv anrikade i Class 2-toppar."""
    path = RAW / "pnas.2418098121.sd05.xlsx"
    wb = openpyxl.load_workbook(path, read_only=True)
    ws = wb[sheet]
    rows = list(ws.iter_rows(min_row=3, max_row=2 + n, values_only=True))
    wb.close()
    return [{"motif": str(r[0]), "consensus": str(r[1]), "p_value": str(r[2]),
             "pct_target": r[6] if len(r) > 6 else None,
             "pct_background": r[8] if len(r) > 8 else None} for r in rows if r[0]]


def main() -> int:
    if not RAW.exists():
        print(f"Saknas: {RAW}. Lagg PNAS-bilagorna dar forst.")
        return 1

    enhancers = parse_enhancers()
    mouse = [e for e in enhancers if e["species"] == "mouse"]
    n_dr = len(enhancers) - len(mouse)
    print(f"{len(enhancers)} enhancers ({len(mouse)} mus, {n_dr} zebrafisk)\n")

    # Avstand till Atoh1, ur var egen verifierade koordinatfil.
    regions = json.loads((ROOT / "data" / "regions.json").read_text())
    atoh1 = regions["genes"]["mm10"]["Atoh1"]
    print(f"Atoh1 mm10: {atoh1['chrom']}:{atoh1['start']}-{atoh1['end']}\n")
    print(f"{'enhancer':14} {'koordinat (mm10)':30} {'langd':>6} {'fran Atoh1 3-prim':>18} klass")
    for e in mouse:
        dist = e["start"] - atoh1["end"]
        e["kb_downstream_of_atoh1"] = round(dist / 1000, 1)
        cls = e["enhancer_class"]
        print(f"  {e['id']:12} {e['chrom']}:{e['start']}-{e['end']:<10} {e['length']:6} "
              f"{dist/1000:15.1f} kb  {cls if cls else '-'}")

    out = {
        "_provenance": {
            "generated_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
            "source": "PNAS 2024, doi:10.1073/pnas.2418098121, Dataset S1 + S5",
            "genome_build_mouse": "mm10",
            "build_evidence": (
                "SI Appendix: 'Mouse data obtained from GEO: GSE150010'. "
                "GEO-metadata for GSE150010: Genome_build: mm10."
            ),
            "class_definition": (
                "Klass 1/2 ar definierade i zebrafisk (eh1-9). Mus Eh1-7 ar syntena "
                "motsvarigheter. Klassetiketten nedan ar overford fran zebrafisk."
            ),
            "files": {f.name: sha256(f)[:16] for f in sorted(RAW.glob("*.xlsx"))},
        },
        "enhancers": enhancers,
        "class2_motifs_mouse": top_motifs("Dataset S5B"),
        "class2_motifs_zebrafish": top_motifs("Dataset S5D"),
    }
    path = ROOT / "data" / "enhancers.json"
    path.write_text(json.dumps(out, indent=2) + "\n")

    print("\nTopp-5 kanda motiv i MUS Class 2-toppar (HOMER):")
    for m in out["class2_motifs_mouse"][:5]:
        print(f"  {m['motif'][:42]:44} {m['consensus']:12} p={m['p_value']}")

    print(f"\nSkrivet till {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
