"""JSON writing that every parser can read back.

Python's json module writes `NaN`, `Infinity` and `-Infinity` as bare literals. They are
accepted by Python itself and by jq, but they are NOT part of the JSON standard, and
`JSON.parse` - the reference implementation, and what a reviewer opening a provenance
file in a browser tool or a JS notebook uses - rejects the whole file.

Five tracked result files in this repository were affected (measured 2026-12-04), and the
repository is public and aimed at external readers. A provenance report that a reviewer
cannot load is not provenance.

The fix is to write `null` where a value is not finite. That is JSON's own way of saying
"no value", and it is what a non-finite float means here: an odds ratio with zero
background hits, or a correlation that is undefined because one input is constant. No
finite number is altered.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

ICKE_FINITA = ("NaN", "Infinity", "-Infinity")


def sanera(obj: Any) -> Any:
    """Return obj with every non-finite float replaced by None.

    Walks dicts, lists and tuples. Leaves every finite number untouched, including
    integers, so round-tripping a clean report changes nothing.
    """
    if isinstance(obj, float):
        return None if not math.isfinite(obj) else obj
    if isinstance(obj, dict):
        return {k: sanera(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanera(v) for v in obj]
    return obj


def dumps(obj: Any, *, indent: int = 2) -> str:
    """Serialise to a string that is valid JSON, with a trailing newline.

    `allow_nan=False` is the guard: if anything non-finite survives `sanera`, this
    raises instead of writing a file that cannot be read back.
    """
    return json.dumps(sanera(obj), indent=indent, allow_nan=False) + "\n"


def dump(obj: Any, path: str | Path, *, indent: int = 2) -> Path:
    p = Path(path)
    p.write_text(dumps(obj, indent=indent), encoding="utf-8")
    return p


def ar_strikt_giltig(path: str | Path) -> bool:
    """True if the file parses under strict JSON rules (no NaN/Infinity literals)."""
    def avvisa(c: str) -> None:
        raise ValueError(c)
    try:
        json.loads(Path(path).read_text(encoding="utf-8"), parse_constant=avvisa)
    except ValueError:
        return False
    return True
