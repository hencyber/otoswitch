#!/usr/bin/env python3
"""Check dataset and publication claims in documents against GEO and PubMed.

Written after two errors of this exact kind on 2026-12-13:

  * `docs/HANDOFF_BRIEF.md` called `GSE157398` "External bulk ATAC". GEO gives it as
    single-cell multi-omics, with `Cochlea-scATACseq` samples. That document is the one
    linked in outside correspondence.
  * The GEO *series* title of `GSE135406` was cited as the *paper's* title alongside its
    PubMed id. Both strings are genuine and they are not interchangeable.

Neither had any mechanism. `scripts/granska_siffror.py` checks figures against stored
results; this checks the claims that surround them against the primary sources.

Needs network, so it cannot run in CI. Run it before anything leaves the project.

    .venv/bin/python -u scripts/granska_citat.py docs/HANDOFF_BRIEF.md
    .venv/bin/python -u scripts/granska_citat.py docs/*.md --tyst
"""

from __future__ import annotations

import argparse
import gzip
import json
import re
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
GEO_FTP = "https://ftp.ncbi.nlm.nih.gov/geo/series/{pre}/{acc}/soft/{acc}_family.soft.gz"
EUTILS = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
          "?db=pubmed&id={pmid}&retmode=json")

# Words a document uses to describe an assay, and what in GEO contradicts them.
BULK_ORD = re.compile(r"\bbulk\b", re.I)
SC_ORD = re.compile(r"\bsc(ATAC|RNA)|single[- ]cell|snATAC|10x|multiome\b", re.I)
NARHET = 120  # characters either side of an accession that count as describing it


def hamta(url: str, binar: bool = False) -> bytes | str | None:
    for forsok in range(3):
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                data = r.read()
            return data if binar else data.decode("utf-8", "replace")
        except (urllib.error.URLError, TimeoutError):
            time.sleep(2 * (forsok + 1))
    return None


def geo_fakta(acc: str) -> dict[str, object] | None:
    pre = acc[:-3] + "nnn"
    rad = hamta(GEO_FTP.format(pre=pre, acc=acc), binar=True)
    if rad is None:
        return None
    try:
        text = gzip.decompress(rad).decode("utf-8", "replace")
    except Exception:  # noqa: BLE001
        return None
    def falt(namn: str) -> list[str]:
        return [m.group(1).strip() for m in
                re.finditer(rf"^!{namn} = (.*)$", text, re.M)]
    titlar = falt("Series_title")
    return {
        "series_title": titlar[0] if titlar else None,
        "pubmed": falt("Series_pubmed_id"),
        "library_strategy": sorted(set(falt("Sample_library_strategy"))),
        "sample_titles": falt("Sample_title")[:6],
        "n_samples": len(re.findall(r"^\^SAMPLE", text, re.M)),
    }


def pubmed_fakta(pmid: str) -> dict[str, str] | None:
    svar = hamta(EUTILS.format(pmid=pmid))
    if svar is None:
        return None
    try:
        d = json.loads(svar)["result"][pmid]
    except Exception:  # noqa: BLE001
        return None
    return {"title": d.get("title", ""), "journal": d.get("fulljournalname", ""),
            "pubdate": d.get("pubdate", ""), "author": d.get("sortfirstauthor", "")}


def granska(doc: Path, tyst: bool) -> int:
    text = doc.read_text(encoding="utf-8")
    accs = sorted(set(re.findall(r"\bGSE\d{4,}\b", text)))
    pmids = sorted(set(re.findall(r"(?:PMID|PubMed)[ `]*(\d{7,8})", text)))
    if not accs and not pmids:
        return 0

    problem = 0
    rader: list[str] = []
    for acc in accs:
        f = geo_fakta(acc)
        if f is None:
            rader.append(f"  {acc}: kunde inte hamtas fran GEO")
            continue
        strategier = f["library_strategy"]
        sc_i_geo = bool(SC_ORD.search(str(f["series_title"]) + " "
                                     + " ".join(f["sample_titles"])))
        # Does the document call it bulk where GEO shows single cell?
        for m in re.finditer(rf"\b{acc}\b", text):
            narhet = text[max(0, m.start() - NARHET):m.end() + NARHET]
            if BULK_ORD.search(narhet) and sc_i_geo:
                problem += 1
                rader.append(f"  {acc}: dokumentet sager 'bulk' men GEO visar enkelcell")
                rader.append(f"      GEO-titel: {f['series_title']}")
                rader.append(f"      provtitlar: {', '.join(f['sample_titles'][:3])}")
                break
        if not tyst:
            rader.append(f"  {acc}: {f['n_samples']} prov, strategier "
                         f"{', '.join(strategier) or 'okand'}, enkelcell enligt GEO: "
                         f"{'ja' if sc_i_geo else 'nej'}")
            rader.append(f"      serietitel: {f['series_title']}")
            if f["pubmed"]:
                rader.append(f"      GEO anger PubMed: {', '.join(f['pubmed'])}")
                for pm in f["pubmed"]:
                    pf = pubmed_fakta(pm)
                    if pf:
                        rader.append(f"      artikelns titel ({pm}): {pf['title']}")
                        if str(f["series_title"]) and pf["title"] and \
                                str(f["series_title"]).rstrip(".").lower() != \
                                pf["title"].rstrip(".").lower():
                            rader.append("      OBS: serietitel och artikeltitel skiljer "
                                         "sig; de far inte bytas ut mot varandra")

    for pmid in pmids:
        pf = pubmed_fakta(pmid)
        if pf is None:
            rader.append(f"  PMID {pmid}: kunde inte hamtas")
            continue
        if not tyst:
            rader.append(f"  PMID {pmid}: {pf['author']}, {pf['journal']} {pf['pubdate']}")
            rader.append(f"      titel: {pf['title']}")

    if rader:
        print(f"{doc.name}:")
        print("\n".join(rader))
    return problem


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("dokument", nargs="+")
    ap.add_argument("--tyst", action="store_true",
                    help="skriv bara motsagelser, inte varje uppslag")
    args = ap.parse_args()
    problem = 0
    for d in args.dokument:
        p = Path(d) if Path(d).is_absolute() else ROOT / d
        if not p.exists():
            print(f"{d}: finns inte")
            continue
        problem += granska(p, args.tyst)
    print(f"\n{problem} motsagelse(r) mellan dokument och primarkalla")
    return 1 if problem else 0


if __name__ == "__main__":
    sys.exit(main())
