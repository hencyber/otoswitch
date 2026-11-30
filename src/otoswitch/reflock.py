"""Las referensfordelningen, sa att en troskel inte kan andras tyst.

Problemet detta loser: samtliga trosklar i D1-D9 lases ur
`data/processed/designref.json`. Den filen ar **gitignorerad** (`data/processed/*`), och
varje korning av `designref.py` skriver over den. En andring i hur ett arm-matt beraknas,
en annan peakmangd eller ett annat fro ger darmed nya trosklar - och `generera.py` laser
dem utan att nagot stoppar den. Resultatet blir en korning som rapporterar sig som
forregistrerad mot tal som inte langre ar de forregistrerade.

Losningen ar ett **committat las**: `reference_lock.json` i repo-roten innehaller en
innehallshash over referensens `reference`-trad plus de tal som faktiskt anvands som
trosklar. `verify()` jamfor och **avbryter** vid avvikelse, med namnet pa den troskel som
flyttat sig.

Varfor innehallshash och inte filhash: `designref.json` bar sin egen tidsstampel och
git-commit, sa filhashen andras vid varje korning aven nar varje troskelvarde ar
oforandrat. En harkomstkontroll som alltid utloser lases inte av nagon.

Att uppdatera laset ar ett medvetet steg: `python scripts/designref.py --update-lock`.
Det ska synas i en diff, eftersom det ar precis det som andrar vad kriterierna betyder.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
LOCK = ROOT / "reference_lock.json"

# De tal som faktiskt grindar kandidater. (arm, statistik) -> kriterium.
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
    """Referensen stammer inte med det committade laset."""


def content_hash(ref: dict) -> str:
    """sha256 over referensens `reference`-trad, kanoniskt serialiserat."""
    return hashlib.sha256(
        json.dumps(ref["reference"], sort_keys=True).encode()).hexdigest()


def thresholds(ref: dict) -> dict[str, float]:
    """De grindande talen, platt, med lasbara nycklar."""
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
    """Jamfor referensen mot laset. Avbryter med namnet pa det som flyttat sig.

    `tol` ar noll som standard och ska vara det: trosklarna ar beraknade med samma
    fro och samma kod, sa de ska vara bitidentiska. En tolerans hade dolt precis den
    sortens tysta drift laset finns for att fanga.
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
