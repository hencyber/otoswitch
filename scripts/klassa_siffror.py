#!/usr/bin/env python3
"""Classify each unmatched figure in a document, so the archaeology is not done by hand.

`scripts/granska_siffror.py` says which figures have no stored source. Resolving them one
document at a time took many steps each, so this sorts them into the categories the first
two resolutions revealed:

  derived   the figure is a difference, sum, mean or ratio of values stored in the files the
            document already references, within rounding
  sibling   it occurs in a result file whose name stem matches the document's own analysis,
            so the document's source line is incomplete rather than the figure unstored
  chance    it occurs only in result files of unrelated analyses; with 98,536 stored value
            strings a random three-decimal value occurs somewhere 98.1 % of the time, so such
            matches carry no information
  unstored  it occurs nowhere

Only `sibling` is mechanically actionable. `derived` and `unstored` need a human to look.

    .venv/bin/python -u scripts/klassa_siffror.py docs/urval_resultat.md
    .venv/bin/python -u scripts/klassa_siffror.py docs/*resultat*.md --sammanfatta
"""

from __future__ import annotations

import argparse
import glob
import itertools
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from granska_siffror import (  # noqa: E402
    REGELREF,
    SMATAL,
    TAL,
    TIDSSTAMPEL,
    UNDANTAG,
    kallor,
    platta,
)

RESULTATLIK = re.compile(r"[+−-]?[01][.,]\d{3,4}")


def tal_i(fil: Path) -> set[float]:
    """Every finite number in a result file, as floats."""
    ut: set[float] = set()

    def gar(o: object) -> None:
        if isinstance(o, bool):
            return
        if isinstance(o, (int, float)):
            ut.add(float(o))
        elif isinstance(o, dict):
            for v in o.values():
                gar(v)
        elif isinstance(o, list):
            for v in o:
                gar(v)
    try:
        gar(json.loads(fil.read_text(encoding="utf-8")))
    except Exception:  # noqa: BLE001
        pass
    return ut


def harledd_i_text(mal: float, rad: str, varden: set[float], tol: float) -> str | None:
    """Is the target derived from operands the document itself names on the same line?

    The combinatorial version of this check was useless: a pairwise sweep over 191 stored
    values explains 91.7 % of random targets, against 9.2 % over 55. Requiring the operands
    to appear beside the claim makes the category mean something, at the cost of missing
    derivations the prose leaves implicit. Those fall to `chance` or `unstored`, which is the
    safe direction.
    """
    i_rad = [float(x.replace("\u2212", "-")) for x in
             re.findall(r"[+\u2212-]?\d+\.\d+", rad)
             if abs(float(x.replace("\u2212", "-")) - mal) > tol]
    for a, b in itertools.permutations(i_rad, 2):
        if abs(abs(a - b) - abs(mal)) <= tol:
            return f"{a} - {b} (angivet i texten)"
        if abs((a + b) - mal) <= tol:
            return f"{a} + {b} (angivet i texten)"
        if abs((a + b) / 2 - mal) <= tol:
            return f"mean({a}, {b}) (angivet i texten)"
        if b and abs(a / b - mal) <= tol:
            return f"{a} / {b} (angivet i texten)"
    return None


def harledd(mal: float, varden: set[float], tol: float) -> str | None:
    """Combinatorial version, retained only for the measurement that condemned it."""
    nara = [v for v in varden if abs(v) < 1e6]
    if len(nara) > 600:  # keep the pairwise sweep bounded
        nara = sorted(nara, key=lambda v: abs(abs(v) - abs(mal)))[:600]
    for a, b in itertools.combinations(nara, 2):
        if abs(abs(a - b) - abs(mal)) <= tol:
            return f"{a} - {b}"
        if abs((a + b) - mal) <= tol:
            return f"{a} + {b}"
        if abs((a + b) / 2 - mal) <= tol:
            return f"mean({a}, {b})"
        if b and abs(a / b - mal) <= tol:
            return f"{a} / {b}"
    return None


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("dokument", nargs="+")
    ap.add_argument("--sammanfatta", action="store_true")
    args = ap.parse_args()

    alla_filer = {Path(f): tal_i(Path(f))
                  for f in glob.glob(str(ROOT / "results/**/*.json"), recursive=True)}

    summa: dict[str, int] = {"derived": 0, "sibling": 0, "chance": 0, "unstored": 0}
    for d in args.dokument:
        doc = Path(d) if Path(d).is_absolute() else ROOT / d
        if not doc.exists():
            continue
        text = doc.read_text(encoding="utf-8")
        ref = kallor(text)
        ref_strangar: set[str] = set()
        ref_tal: set[float] = set()
        for p in ref:
            platta(json.loads(p.read_text(encoding="utf-8")), ref_strangar)
            ref_tal |= alla_filer.get(p, set())
        stam = doc.name.replace("_resultat.md", "").replace("_v2", "")

        kropp = re.sub(r"```.*?```", "", text, flags=re.S)
        kropp = re.sub(r"\]\([^)]*\)", "]", kropp)
        rader: list[tuple[str, str, str]] = []
        sedda: set[str] = set()
        for m in TAL.finditer(kropp):
            t = m.group(1)
            n = t.replace(",", ".") if t.count(",") == 1 and len(t.split(",")[-1]) != 3 else t
            n = n.replace("−", "-")
            if UNDANTAG.match(n.lstrip("+-")) or TIDSSTAMPEL.match(t) or SMATAL.match(t):
                continue
            if REGELREF.search(kropp[max(0, m.start() - 12):m.start()]):
                continue
            if n in ref_strangar or n.lstrip("+") in ref_strangar or t in ref_strangar:
                continue
            if not RESULTATLIK.fullmatch(t) or t in sedda:
                continue
            sedda.add(t)
            # "1,367" matches the result-like shape but is a thousand separator, not a
            # decimal comma; strip it before converting.
            try:
                mal = float(n.lstrip("+").replace(",", "")
                            if re.fullmatch(r"[+-]?\d{1,3},\d{3}", n) else n.lstrip("+"))
            except ValueError:
                continue
            dec = len(n.split(".")[-1]) if "." in n else 0
            tol = 0.5 * 10 ** (-dec)
            syskon = [p.name for p, v in alla_filer.items()
                      if any(abs(x - mal) <= tol for x in v)
                      and p.name.split("_20")[0] in stam]
            annat = [p.name for p, v in alla_filer.items()
                     if any(abs(x - mal) <= tol for x in v)]
            r = kropp[:m.start()].count("\n")
            h = harledd_i_text(mal, kropp.split("\n")[r], ref_tal, tol)
            if syskon:
                kat, detalj = "sibling", syskon[0]
            elif h:
                kat, detalj = "derived", h
            elif annat:
                kat, detalj = "chance", f"{len(annat)} orelaterade filer"
            else:
                kat, detalj = "unstored", "-"
            summa[kat] += 1
            rader.append((t, kat, detalj))
        if rader and not args.sammanfatta:
            print(f"\n{doc.name}  ({len(ref)} kallfil(er))")
            for t, kat, detalj in rader:
                print(f"  {t:9} {kat:9} {detalj[:58]}")
    print("\n" + "  ".join(f"{k}={v}" for k, v in summa.items()))
    return 0


if __name__ == "__main__":
    sys.exit(main())
