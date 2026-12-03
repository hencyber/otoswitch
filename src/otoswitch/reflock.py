"""Lock the reference distribution so a threshold cannot change silently.

Problem this solves: all thresholds in D1-D9 are read from `data/processed/designref.json`.
That file is **gitignored** (`data/processed/*`), and every run of `designref.py`
overwrites it. A change in how an arm metric is computed, a different peak set, or a
different seed therefore produces new thresholds — and `generera.py` reads them with
nothing stopping it. The result would be a run claiming to be pre-registered against
numbers that are no longer the pre-registered ones.

The solution is a **committed lock**: `reference_lock.json` in the repo root stores a
content hash of the reference's `reference` tree plus the exact numbers used as
thresholds. `verify()` compares and **aborts** on mismatch, naming the threshold that
moved.

Why a content hash rather than a file hash: `designref.json` carries its own timestamp
and git commit, so the file hash changes on every run even when every threshold value is
unchanged. A provenance check that always triggers is read by nobody.

Updating the lock is a deliberate step: `python scripts/designref.py --update-lock`.
It must appear in a diff, because that is precisely what changes what the criteria mean.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
LOCK = ROOT / "reference_lock.json"

# The numbers that actually gate candidates: (arm, statistic, criterion label).
LOCKED = [
    ("A1_selektivitet", "median", "D1 golv"),
    ("A1_selektivitet", "p95", "D8 tak"),
    ("A2_dsox_med_sox", "median", "D2' betingad median"),
    ("A3_exklusivitet", "median", "D3 referensniva"),
    ("A4_gc", "p25", "D4 undre korridor"),
    ("A4_gc", "p75", "D4 ovre korridor"),
    ("A5_p21usc", "p75", "D5 tak"),
    ("A7_motivtackning", "p99", "D9b tak"),
    ("A8_langsta_upprepning", "p99", "D9c tak"),
]
SCOPES = ("undanhallen", "genomtackande")


class ReferenceMismatch(RuntimeError):
    """The reference does not match the committed lock."""


def content_hash(ref: dict) -> str:
    """sha256 of the reference's `reference` tree, canonically serialized."""
    return hashlib.sha256(
        json.dumps(ref["reference"], sort_keys=True).encode()).hexdigest()


def thresholds(ref: dict) -> dict[str, float]:
    """The gating numbers, flattened, with human-readable keys."""
    out = {}
    for scope in SCOPES:
        for arm, stat, _why in LOCKED:
            v = ref["reference"].get(scope, {}).get(arm, {}).get(stat)
            if v is not None:
                out[f"{scope}/{arm}/{stat}"] = float(v)
    return out


def build(ref: dict, extra: dict | None = None) -> dict:
    return {
        "_note": ("Committat las over referensfordelningen. verify() avbryter om "
                  "data/processed/designref.json inte stammer. Uppdateras med "
                  "scripts/designref.py --update-lock, vilket ska synas i en diff."),
        "reference_content_sha256": content_hash(ref),
        "peakset_sha256": ref.get("peakset", {}).get("sha256"),
        "peakset_n_used": ref.get("peakset", {}).get("n_used"),
        "flank_sha256": ref.get("embedding", {}).get("flank_sha256"),
        "oracle_sha256": ref.get("oracle", {}).get("sha256"),
        "exclusivity_sha256": ref.get("exclusivity_model", {}).get("sha256"),
        "dsox_draws": ref.get("diagnostics", {}).get("dsox_draws"),
        "canonical_device": ref.get("canonical", {}).get("device"),
        "canonical_batch": ref.get("canonical", {}).get("batch"),
        "delta": ref.get("delta"),
        "thresholds": thresholds(ref),
        **(extra or {}),
    }


def load() -> dict:
    if not LOCK.exists():
        raise ReferenceMismatch(
            f"{LOCK.name} saknas. Skapa det med: "
            "python scripts/designref.py --update-lock")
    return json.loads(LOCK.read_text())


def verify(ref: dict, *, tol: float = 0.0) -> dict:
    """Compare the reference against the lock. Aborts naming whatever drifted.

    `tol` defaults to zero and should stay zero: the thresholds are computed with the
    same seed and the same code, so they must be bit-identical. A tolerance would hide
    the exact kind of silent drift the lock exists to catch.
    """
    lock = load()
    problems: list[str] = []

    for key, label in (("canonical_device", "kanonisk enhet"),
                       ("canonical_batch", "kanonisk batchstorlek"),
                       ("peakset_sha256", "peakmangdens sha256"),
                       ("flank_sha256", "flankens sha256"),
                       ("oracle_sha256", "oraklets checkpoint"),
                       ("exclusivity_sha256", "exklusivitetsmodellen"),
                       ("dsox_draws", "antal ablationsdragningar"),
                       ("delta", "delta per arm (D11)")):
        want = lock.get(key)
        got = build(ref).get(key)
        if want is not None and got != want:
            problems.append(f"  {label}: lasets {want!r} mot referensens {got!r}")

    now = thresholds(ref)
    why = {f"{sc}/{a}/{s}": w for sc in SCOPES for a, s, w in LOCKED}
    for key, want in lock.get("thresholds", {}).items():
        got = now.get(key)
        if got is None:
            problems.append(f"  {why.get(key, key)} ({key}) saknas i referensen")
        elif abs(got - want) > tol:
            problems.append(f"  {why.get(key, key)} ({key}): "
                            f"last {want:.6f} mot berakad {got:.6f} "
                            f"(diff {got - want:+.2e})")
    for key in now:
        if key not in lock.get("thresholds", {}):
            problems.append(f"  {why.get(key, key)} ({key}) finns i referensen "
                            "men inte i laset")

    got_hash = content_hash(ref)
    if got_hash != lock.get("reference_content_sha256"):
        problems.append(f"  innehallshash: last {lock.get('reference_content_sha256')} "
                        f"mot berakad {got_hash}")

    if problems:
        raise ReferenceMismatch(
            "Referensfordelningen stammer inte med " + LOCK.name + ":\n"
            + "\n".join(problems)
            + "\n\nIngen korning startas. Antingen ar referensen oavsiktligt andrad - "
              "da ska den aterstallas - eller ar andringen avsedd, och da ska laset "
              "uppdateras medvetet med: python scripts/designref.py --update-lock")
    return lock


def write(ref: dict, extra: dict | None = None) -> Path:
    LOCK.write_text(json.dumps(build(ref, extra), indent=2, sort_keys=False) + "\n")
    return LOCK
