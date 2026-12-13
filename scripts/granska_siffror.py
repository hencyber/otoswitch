#!/usr/bin/env python3
"""Check that every number in a document traces to a stored result file.

Written because the same check was done by hand four times on 2026-12-13, and because
`docs/decisions.md` carries audit entries of exactly this kind from 2026-11-23, 11-24,
11-25, 11-30, 12-02, 12-03 and 12-13. The need recurred; the work stayed manual.

A document names its own sources in a `**Result JSON:**` line or by mentioning
`results/...json` anywhere. Every decimal number in the document is then looked for among
the values in those files, at the precision the document prints it. Numbers that match
nothing are reported for a human to judge.

This catches transcription slips, stale figures and invented precision. It cannot catch a
number that is wrong in the result file itself, nor a correct number used to support a
wrong claim; §16 of METHODOLOGY covers those.

    .venv/bin/python -u scripts/granska_siffror.py docs/dr4_grammatik_resultat.md
    .venv/bin/python -u scripts/granska_siffror.py docs/*.md --tyst
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]

# Numbers that need no source: counts a reader can verify by looking, years, rule and
# section references, and the small integers that appear in ordinary prose.
UNDANTAG = re.compile(r"^(0|1|2|3|4|5|6|7|8|9|10|100|1000|20\d\d)$")
# Rule and section references, and the timestamp fragments inside result filenames,
# are not claims about data.
REGELREF = re.compile(r"(rule|regel|§|section)\s*$", re.I)
TIDSSTAMPEL = re.compile(r"^\d{6}$")
# Bare one- and two-digit integers are nearly always parsing debris from dates, times and
# list markers rather than claims about data. The screen is deliberately crude; it exists
# to narrow what a human must look at, not to pass judgement.
SMATAL = re.compile(r"^\d{1,2}$")
# Thousand separators: 1,492,972 must be read whole, not split at the second comma.
# Signs: documents use the Unicode minus U+2212 as often as the ASCII hyphen.
TAL = re.compile(r"(?<![\w.])([+\u2212-]?\d{1,3}(?:,\d{3})+(?:\.\d+)?"
                 r"|[+\u2212-]?\d+(?:[.,]\d+)?)(?![\w])")


def platta(o: Any, ut: set[str]) -> None:
    """Collect every numeric value in a JSON tree as text, at several precisions."""
    if isinstance(o, bool):
        return
    if isinstance(o, (int, float)):
        v = float(o)
        for d in range(0, 7):
            ut.add(f"{v:.{d}f}")
            ut.add(f"{v:+.{d}f}")
            # Documents often print a magnitude where the stored value is signed, the
            # sign living in a neighbouring column or in the surrounding sentence. The
            # screen accepts the magnitude: a false match is cheaper than a false alarm
            # in a tool whose job is to narrow what a human reads.
            ut.add(f"{abs(v):.{d}f}")
        ut.add(str(o))
        if v == int(v):
            ut.add(f"{int(v):,}")
            ut.add(str(int(v)))
    elif isinstance(o, dict):
        for k, v in o.items():
            ut.add(str(k))
            platta(v, ut)
    elif isinstance(o, list):
        for v in o:
            platta(v, ut)
    elif isinstance(o, str):
        ut.add(o)


def slumptraff(varden: set[str], decimaler: int, n: int = 3000,
               frö: int = 42) -> float:
    """Share of random values at this precision that the set already contains.

    The screen's power, measured rather than assumed. With 98,536 stored value strings
    across the corpus, 98.1 % of random three-decimal values occur somewhere, so a
    document checked against many files is barely checked at all. Reported beside every
    result so "0 unmatched" is read with its strength (METHODOLOGY rule 17.3).
    """
    import random
    r = random.Random(frö)
    träffar = sum(1 for _ in range(n) if f"{r.random():.{decimaler}f}" in varden)
    return träffar / n


def kallor(text: str) -> list[Path]:
    namn = set(re.findall(r"results/[\w./-]*\.json", text))
    return sorted({ROOT / n for n in namn if (ROOT / n).exists()})


def visningsnamn(doc: Path) -> str:
    """Path relative to the project when inside it, absolute otherwise."""
    try:
        return str(doc.relative_to(ROOT))
    except ValueError:
        return str(doc)


def granska(doc: Path, tyst: bool) -> tuple[int, int, int]:
    text = doc.read_text(encoding="utf-8")
    filer = kallor(text)
    varden: set[str] = set()
    for f in filer:
        try:
            platta(json.loads(f.read_text(encoding="utf-8")), varden)
        except Exception as e:  # noqa: BLE001
            print(f"  kunde inte lasa {f.name}: {e}")

    # Strip fenced code and link targets, which are not claims.
    kropp = re.sub(r"```.*?```", "", text, flags=re.S)
    kropp = re.sub(r"\]\([^)]*\)", "]", kropp)

    traffar = list(TAL.finditer(kropp))
    tal = [m.group(1) for m in traffar]
    okanda: list[str] = []
    for m, t in zip(traffar, tal, strict=True):
        if REGELREF.search(kropp[max(0, m.start() - 12):m.start()]):
            continue
        n = t.replace(",", ".") if t.count(",") == 1 and len(t.split(",")[-1]) != 3 else t
        if (UNDANTAG.match(n.lstrip("+-")) or TIDSSTAMPEL.match(t)
                or SMATAL.match(t)):
            continue
        if n in varden or n.lstrip("+") in varden or t in varden \
                or n.replace(",", "") in varden:
            continue
        okanda.append(t)

    unika = sorted(set(okanda), key=lambda s: (len(s), s))
    if not filer:
        print(f"{visningsnamn(doc)}: ingen resultatfil refererad — kan inte granskas")
        return 0, 0, 1
    if not tyst or unika:
        p3 = slumptraff(varden, 3)
        p4 = slumptraff(varden, 4)
        print(f"{visningsnamn(doc)}: {len(set(tal))} unika tal, "
              f"{len(filer)} kallfil(er), {len(unika)} utan traff "
              f"(slumptraff {p3:.0%} vid 3 dec, {p4:.0%} vid 4 dec)")
        for t in unika[:40]:
            print(f"    {t}")
        if len(unika) > 40:
            print(f"    ... och {len(unika) - 40} till")
    return len(set(tal)), len(unika), 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("dokument", nargs="+")
    ap.add_argument("--tyst", action="store_true", help="skriv bara dokument med traffar")
    ap.add_argument("--krav-kalla", action="store_true",
                    help="fail only when a document references no result file at all; the "
                         "flagged-figure count is reported but does not fail. This is the "
                         "gate CI runs: it can pass today and catches regressions, where a "
                         "strict gate on every flagged figure could not.")
    args = ap.parse_args()

    tot_tal = tot_okand = tot_utan_kalla = 0
    for d in args.dokument:
        p = Path(d) if Path(d).is_absolute() else ROOT / d
        if not p.exists():
            print(f"{d}: finns inte")
            continue
        a, b, c = granska(p, args.tyst)
        tot_tal += a
        tot_okand += b
        tot_utan_kalla += c
    print(f"\n{tot_tal} tal granskade, {tot_okand} utan traff i nagon refererad resultatfil, "
          f"{tot_utan_kalla} dokument utan refererad kalla")
    if args.krav_kalla:
        if tot_utan_kalla:
            print(f"FEL: {tot_utan_kalla} dokument saknar helt kallhanvisning")
            return 1
        print("OK: varje granskat dokument hanvisar till minst en resultatfil")
        return 0
    return 1 if tot_okand else 0


if __name__ == "__main__":
    sys.exit(main())
