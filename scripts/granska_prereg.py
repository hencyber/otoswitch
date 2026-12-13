#!/usr/bin/env python3
"""Check that each pre-registered criterion carries what the rules require.

Rule 13 says every criterion needs a concrete failure scenario. Rule 16.1 says every control
arm needs a positive and a null demonstration, run before the verdict. Both were prose, and
every conceptual defect of 2026-12-12 and 13 fell under them: a gate that no biology could
pass, a degenerate sub-test, a control the same document had already declared invalid, a
comparison set that could not be built.

This does not judge whether a criterion is sound, which no text check can. It reports the
ones that do not even state their failure scenario or name their controls, which is where
such defects were found to hide.

    .venv/bin/python -u scripts/granska_prereg.py docs/skaderespons_glia_prereg.md
    .venv/bin/python -u scripts/granska_prereg.py docs/*prereg*.md --krav-felscenario
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

# A criterion heading: "### `DR1_INDUCTION` — ..." or "### R1: ..." or a bold leading token.
# A criterion names itself, then separates: backticked, or followed by an em-dash or colon.
# Requiring that separator keeps narrative headings such as "### A5 Is an Arm We Did Not Know
# We Had" out, which the looser pattern counted as criteria.
KRITERIUM = re.compile(r"^#{3,4}\s+(?:`([A-Z][A-Z0-9_]{1,30})`|([A-Z][A-Z0-9_]{1,30}))"
                       r"\s*(?:[\u2014\u2013:-]|$)", re.M)
FELSCENARIO = re.compile(r"fails? if|faller om|misslyckas om", re.I)
# A heading may say outright that it is not a gate, in which case rule 13 does not apply:
# all eight flags on the first run over 120 criteria were of this kind, and every criterion
# that actually gates did state its failure scenario.
EJ_GRIND = re.compile(r"no threshold|without threshold|does not gate|diagnostic"
                      r"|descriptive|rapporteras|reported, does not", re.I)
POSITIV = re.compile(r"positive control|positiv kontroll|sanity check|known[- ]positive", re.I)
NULL = re.compile(r"\bnull\b|permut|negative control|negativ kontroll|shuffl|scrambl", re.I)


def avsnitt(text: str) -> list[tuple[str, str]]:
    """Each criterion name with the text that follows it, up to the next heading."""
    traffar = list(KRITERIUM.finditer(text))
    ut: list[tuple[str, str]] = []
    for i, m in enumerate(traffar):
        slut = traffar[i + 1].start() if i + 1 < len(traffar) else len(text)
        rubrik_slut = text.find("\n", m.start())
        rubrik = text[m.start():rubrik_slut if rubrik_slut > 0 else slut]
        if EJ_GRIND.search(rubrik):
            continue
        ut.append((m.group(1) or m.group(2), text[m.end():slut]))
    return ut


def granska(doc: Path, tyst: bool) -> tuple[int, int, int]:
    text = doc.read_text(encoding="utf-8")
    krit = avsnitt(text)
    if not krit:
        if not tyst:
            print(f"{doc.name}: inga kriterierubriker hittade")
        return 0, 0, 0

    # The null and positive demonstrations may sit in a shared controls section rather than
    # under each criterion, so the document as a whole counts for those.
    har_null_globalt = bool(NULL.search(text))
    har_pos_globalt = bool(POSITIV.search(text))

    utan_fel = [n for n, kropp in krit if not FELSCENARIO.search(kropp)]
    rader = []
    if utan_fel:
        rader.append(f"  utan felscenario (regel 13): {', '.join(utan_fel)}")
    # Reported, not judged: 23 of 38 pre-registrations name no positive control, and a
    # deterministic selection procedure does not need one. Rule 16.1 asks for the two
    # demonstrations where a control arm carries a verdict, which no text check can tell
    # apart from a procedure. Only the rule 13 check gates.
    if not har_null_globalt:
        rader.append("  noterat: ingen null- eller permutationskontroll namns (regel 16.1)")
    if not har_pos_globalt:
        rader.append("  noterat: ingen positiv kontroll namns (regel 16.1)")
    if rader or not tyst:
        print(f"{doc.name}: {len(krit)} kriterier"
              + (f", {len(utan_fel)} utan felscenario" if utan_fel else ""))
        print("\n".join(rader))
    return len(krit), len(utan_fel), int(not har_null_globalt) + int(not har_pos_globalt)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("dokument", nargs="+")
    ap.add_argument("--tyst", action="store_true")
    ap.add_argument("--krav-felscenario", action="store_true",
                    help="fail when a criterion states no failure scenario")
    args = ap.parse_args()

    tot_k = tot_f = tot_c = 0
    for d in args.dokument:
        p = Path(d) if Path(d).is_absolute() else ROOT / d
        if not p.exists():
            continue
        k, f, c = granska(p, args.tyst)
        tot_k += k
        tot_f += f
        tot_c += c
    print(f"\n{tot_k} grindande kriterier, {tot_f} utan felscenario (regel 13), "
          f"{tot_c} noteringar om namngivna kontroller")
    if args.krav_felscenario and tot_f:
        print(f"FEL: {tot_f} kriterier saknar felscenario")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
