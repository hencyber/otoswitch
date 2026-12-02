#!/usr/bin/env python3
"""Hämta JASPAR CORE-motiv för triangulering av mogna kokleära stödjecells-TF:er.

Förregistrering: docs/tf_mogen_prereg.md.
Sparar matriser och index.json i data/motifs_mogen/.

    .venv/bin/python scripts/fetch_motifs_mogen.py
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import sys
import time
from pathlib import Path

import requests

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "motifs_mogen"
API = "https://jaspar.elixir.no/api/v1/matrix/"

CANDIDATE_TFS: dict[str, dict[str, str]] = {
    # Nukleära receptorer (AGGTCA)
    "THRB": {"family": "Nukleär receptor", "why": "AGGTCA-kandidat, hörselmognad (T3-receptor)"},
    "THRA": {"family": "Nukleär receptor", "why": "AGGTCA-kandidat, sköldkörtelhormonreceptor"},
    "RORA": {"family": "Nukleär receptor", "why": "AGGTCA-kandidat, ROR-alfa"},
    "RORB": {"family": "Nukleär receptor", "why": "AGGTCA-kandidat, ROR-beta"},
    "ESRRB": {"family": "Nukleär receptor", "why": "AGGTCA-kandidat, östrogenrelaterad receptor"},
    "ESRRA": {"family": "Nukleär receptor", "why": "AGGTCA-kandidat, metabol/mogen regulator"},
    "NR2F1": {"family": "Nukleär receptor", "why": "AGGTCA-kandidat, COUP-TFI (kokleär mognad)"},
    "NR2F2": {"family": "Nukleär receptor", "why": "AGGTCA-kandidat, COUP-TFII"},
    "RXRA": {"family": "Nukleär receptor", "why": "AGGTCA-kandidat, RXR-partner för heterodimerer"},
    "RARA": {"family": "Nukleär receptor", "why": "AGGTCA-kandidat, retinsyrareceptor alfa"},
    "RARB": {"family": "Nukleär receptor", "why": "AGGTCA-kandidat, retinsyrareceptor beta"},
    "NR1D1": {"family": "Nukleär receptor", "why": "AGGTCA-kandidat, REV-ERB alpha"},
    "NR4A1": {"family": "Nukleär receptor", "why": "AGGTCA-kandidat, Nur77"},
    # AP-1 / bZIP (GACTCA / AGTCAC)
    "FOS::JUN": {"family": "AP-1 / bZIP", "why": "Kanonisk AP-1-heterodimer (GACTCA)"},
    "FOSL2::JUNB": {"family": "AP-1 / bZIP", "why": "AP-1-heterodimer i mogna epitel"},
    "JUNB": {"family": "AP-1 / bZIP", "why": "AP-1 monomer/homodimer"},
    "FOS": {"family": "AP-1 / bZIP", "why": "AP-1 c-Fos monomer"},
    "ATF3": {"family": "AP-1 / bZIP", "why": "bZIP / AP-1-relaterad stress/mognadsfaktor"},
    "BACH2": {"family": "AP-1 / bZIP", "why": "bZIP-repressor/regulator vid AP-1-säten"},
    # Övriga mogna SC-kandidater & referens
    "RFX1": {"family": "Mogen SC / Ref", "why": "RFX-kandidat för kokleära stödjeceller"},
    "RFX3": {"family": "Mogen SC / Ref", "why": "RFX-kandidat för mogna stödjeceller"},
    "NFIB": {"family": "Mogen SC / Ref", "why": "NFI-familj, mognadsfaktor"},
    "NFIX": {"family": "Mogen SC / Ref", "why": "NFI-familj, mognadsfaktor"},
    "SOX9": {"family": "Mogen SC / Ref", "why": "Stödjecellsfaktor som kvarstår postnatalt"},
    "PROX1": {"family": "Mogen SC / Ref", "why": "Kokleär stödjecellsmarkör (Deiters/pelar)"},
    "SOX2": {"family": "Mogen SC / Ref", "why": "Referens: SC-faktor (utarmad i M_PERSIST)"},
    "GFI1": {"family": "Mogen SC / Ref", "why": "Negativ referens: hårcellsspecifik repressor"},
}


def safe_motif_filename(tf_name: str, matrix_id: str) -> str:
    """Bygg säkert filnamn utan kolon för heterodimerer som FOS::JUN."""
    clean = tf_name.replace("::", "__")
    return f"{clean}_{matrix_id}.json"


def match_jaspar_core(
    results: list[dict], tf_name: str, include_unvalidated: bool = False
) -> list[dict]:
    """Filtrera JASPAR-träffar med exakt skiftlägesokänslig namnmatchning och CORE."""
    target = tf_name.upper()
    hits = []
    for m in results:
        name = (m.get("name") or "").strip()
        collection = m.get("collection")
        if name.upper() != target:
            continue
        if collection != "CORE" and not include_unvalidated:
            continue
        hits.append({
            "matrix_id": m.get("matrix_id"),
            "name": name,
            "collection": collection,
            "version": m.get("version"),
        })
    return hits


def _matrix_sort_key(hit: dict) -> tuple[str, int]:
    mid = str(hit.get("matrix_id") or "")
    base = mid.split(".")[0]
    try:
        ver = int(hit.get("version") or (mid.split(".")[1] if "." in mid else 0))
    except ValueError:
        ver = 0
    return (base, ver)


def choose_latest_matrix(hits: list[dict]) -> dict:
    """Välj senaste matrisversionen deterministiskt."""
    if not hits:
        raise ValueError("Tom träfflista till choose_latest_matrix")
    return sorted(hits, key=_matrix_sort_key)[-1]


def _get_json(
    session: requests.Session,
    url: str,
    params: dict | None = None,
    retries: int = 3,
    backoff: float = 2.0,
) -> dict:
    last_err: Exception | None = None
    for attempt in range(1, retries + 1):
        try:
            r = session.get(url, params=params, timeout=60)
            r.raise_for_status()
            return r.json()
        except requests.RequestException as exc:
            last_err = exc
            if attempt < retries:
                time.sleep(backoff * attempt)
    raise RuntimeError(f"JASPAR-anrop misslyckades efter {retries} försök ({url}): {last_err}")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--include-unvalidated",
        action="store_true",
        help="ta med JASPAR:s ej validerade matriser om CORE saknas",
    )
    args = ap.parse_args()

    OUT.mkdir(parents=True, exist_ok=True)
    index: dict = {
        "_provenance": {
            "fetched_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
            "api": API,
            "source": "JASPAR",
            "tax_group": "vertebrates",
            "collections": "CORE" + (" + UNVALIDATED" if args.include_unvalidated else ""),
            "prereg": "docs/tf_mogen_prereg.md",
        },
        "factors": {},
        "missing": [],
    }

    session = requests.Session()
    for tf, meta in CANDIDATE_TFS.items():
        search_q = tf.split("::")[0] if "::" in tf else tf
        data = _get_json(
            session,
            API,
            params={
                "search": search_q,
                "tax_group": "vertebrates",
                "format": "json",
                "page_size": 100,
            },
        )
        hits = match_jaspar_core(
            data.get("results", []), tf, include_unvalidated=args.include_unvalidated
        )
        # Fallback: om sökning på hela namnet eller första komponenten missade pagination
        if not hits and "::" in tf:
            data2 = _get_json(
                session,
                API,
                params={
                    "search": tf,
                    "tax_group": "vertebrates",
                    "format": "json",
                    "page_size": 100,
                },
            )
            hits = match_jaspar_core(
                data2.get("results", []), tf, include_unvalidated=args.include_unvalidated
            )

        if not hits:
            print(f"[SAKNAS] {tf:14} ingen exakt CORE-matris i JASPAR vertebrates")
            index["factors"][tf] = {
                "family": meta["family"],
                "why": meta["why"],
                "matrices": [],
                "chosen": None,
                "file": None,
            }
            index["missing"].append(tf)
            continue

        best = choose_latest_matrix(hits)
        d = _get_json(session, f"{API}{best['matrix_id']}/", params={"format": "json"})
        pfm = d.get("pfm")
        fname = safe_motif_filename(tf, best["matrix_id"])
        path = OUT / fname
        payload = {"factor": tf, "family": meta["family"], "why": meta["why"], **d}
        path.write_text(json.dumps(payload, indent=2) + "\n")

        width = len(next(iter(pfm.values()))) if pfm else 0
        print(f"[OK]     {tf:14} {best['matrix_id']:10} {width:2} bp  {meta['family']}")
        index["factors"][tf] = {
            "family": meta["family"],
            "why": meta["why"],
            "matrices": hits,
            "chosen": best["matrix_id"],
            "width": width,
            "file": fname,
        }

    (OUT / "index.json").write_text(json.dumps(index, indent=2) + "\n")
    n_ok = sum(1 for v in index["factors"].values() if v.get("chosen") is not None)
    print(f"\nHämtat {n_ok}/{len(CANDIDATE_TFS)} motiv till {OUT}")
    if index["missing"]:
        print(f"Saknade (fallback-rapport): {index['missing']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
