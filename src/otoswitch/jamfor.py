"""Refuse comparisons whose two sides are not like-for-like (METHODOLOGY rule 16.3).

Written after a 300 bp foreground was scored against a 500 bp control in
`scripts/dr4_grammatik.py`, which made a margin of `+0.0307` look like `+0.247`. The
mismatch was invisible in the numbers and visible only in the code, so the check belongs
in the code.

    arm_fg = {"name": "DR1_300", "width": 300, "threshold": 0.70}
    arm_bg = {"name": "NONIND_500", "width": 500, "threshold": 0.70}
    kontrollera_lika(arm_fg, arm_bg)       # raises: width differs, 300 vs 500
"""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any

# Rule 16.3 names length, threshold, stratum and n. `n` belongs here: a
# subsampling test showed cohort size can dominate a rank correlation
# entirely (rho +0.5752 at n=25,023 against mean -0.0151 at n=591), so a
# margin measured across unequal n measures size, not the effect.
STANDARDKRAV: tuple[str, ...] = ("width", "threshold", "n")


class OlikaArmar(ValueError):
    """Two comparison arms differ on an axis that must match."""


def kontrollera_lika(
    a: Mapping[str, Any],
    b: Mapping[str, Any],
    *,
    krav: tuple[str, ...] = STANDARDKRAV,
    tolerans: float = 0.0,
) -> None:
    """Raise `OlikaArmar` unless both arms agree on every required axis.

    `krav` names the keys that must match. A key missing from either arm is itself a
    failure: an axis that was never recorded cannot be shown to match. Numeric values
    may differ by at most `tolerans`, which stays 0.0 unless a caller has a measured
    reason to loosen it.
    """
    namn_a = str(a.get("name", "arm A"))
    namn_b = str(b.get("name", "arm B"))
    problem: list[str] = []

    for nyckel in krav:
        if nyckel not in a or nyckel not in b:
            saknas = [n for n, m in ((namn_a, a), (namn_b, b)) if nyckel not in m]
            problem.append(f"{nyckel!r} saknas i {', '.join(saknas)}")
            continue
        va, vb = a[nyckel], b[nyckel]
        # A bool on one side and a number on the other must fail even when they compare
        # equal: in Python `True == 1`, so a flag would silently match a count.
        if isinstance(va, bool) != isinstance(vb, bool):
            problem.append(f"{nyckel!r} skiljer i typ: {va!r} mot {vb!r}")
        elif isinstance(va, bool):
            if va != vb:
                problem.append(f"{nyckel!r} skiljer: {va!r} mot {vb!r}")
        elif isinstance(va, (int, float)) and isinstance(vb, (int, float)):
            if abs(float(va) - float(vb)) > tolerans:
                problem.append(f"{nyckel!r} skiljer: {va} mot {vb}")
        elif va != vb:
            problem.append(f"{nyckel!r} skiljer: {va!r} mot {vb!r}")

    if problem:
        raise OlikaArmar(
            f"{namn_a} och {namn_b} ar inte jamforbara: " + "; ".join(problem)
        )


def kontrollera_alla(
    armar: Mapping[str, Mapping[str, Any]],
    par: list[tuple[str, str]],
    *,
    krav: tuple[str, ...] = STANDARDKRAV,
) -> None:
    """Check every named pair, reporting all failures at once rather than the first."""
    fel: list[str] = []
    for namn_a, namn_b in par:
        for n in (namn_a, namn_b):
            if n not in armar:
                fel.append(f"okand arm {n!r}")
        if namn_a not in armar or namn_b not in armar:
            continue
        try:
            kontrollera_lika(armar[namn_a], armar[namn_b], krav=krav)
        except OlikaArmar as e:
            fel.append(str(e))
    if fel:
        raise OlikaArmar("; ".join(fel))
