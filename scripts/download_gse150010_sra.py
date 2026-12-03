#!/usr/bin/env python3
"""Hamtar GSE150010:s atta ATAC-korningar som .sra fran AWS SRA Open Data.

Forregistrering: docs/radata_prereg.md (f94120b) + tillagget om hamtrutt (623c041).

Varfor AWS och inte ENA: uppmatt 2026-12-02. ENA ger 0,36-0,44 MB/s pa en strom och
BLIR SAMRE parallellt (0,03 MB/s pa fyra), medan AWS ger 19,3 MB/s pa fyra strommar.
Skillnaden ar fyra tiopotenser, inte en marginal.

Integritetskontrollen ersatter ENA:s md5 med tre oberoende kontroller:
  1. vdb-validate mot .sra-filens INTERNA checksummor
  2. spots/bases jamfort mot SRA runinfo OCH ENA filereport (tva metadatakallor)
  3. sha256 i vart eget manifest

    .venv/bin/python -u scripts/download_gse150010_sra.py --dry-run
    .venv/bin/python -u scripts/download_gse150010_sra.py
"""

from __future__ import annotations

import argparse
import concurrent.futures as cf
import datetime as dt
import hashlib
import json
import os
import subprocess
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
UT = ROOT / "data" / "raw" / "GSE150010_sra"

SRA_TOOLS = ("quay.io/biocontainers/sra-tools@sha256:"
             "d388f70b57293aaaab21275ebfc7e6bde9f51103561cda9a36cb410375c12179")
AWS = "https://sra-pub-run-odp.s3.amazonaws.com/sra/{r}/{r}"
ENA = ("https://www.ebi.ac.uk/ena/portal/api/filereport?accession={}&result=read_run"
       "&fields=run_accession,read_count,base_count,library_layout,library_strategy"
       "&format=tsv")
RUNINFO = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra"
           "&id={}&rettype=runinfo&retmode=text")

# Provtitlarna lasta ur SRA:s EXPERIMENT_PACKAGE, inte antagna.
KORNINGAR = {
    "SRR11714315": ("GSM4519366", "P1SC_ATACseq_1"),
    "SRR11714316": ("GSM4519367", "P1SC_ATACseq_2"),
    "SRR11714298": ("GSM4519349", "P1HC_ATACseq_1"),
    "SRR11714299": ("GSM4519350", "P1HC_ATACseq_2"),
    "SRR11714333": ("GSM4519384", "P21cSC_ATACseq_1"),
    "SRR11714334": ("GSM4519385", "P21cSC_ATACseq_2"),
    "SRR11714337": ("GSM4519388", "P21uSC_ATACseq_1"),
    "SRR11714338": ("GSM4519389", "P21uSC_ATACseq_2"),
}
PARALLELLT = 4          # uppmatt optimum; fler ger ingen vinst pa denna anslutning


def git_commit() -> str:
    return subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                          capture_output=True, text=True).stdout.strip()


def hamta_text(url: str) -> str:
    with urllib.request.urlopen(url, timeout=120) as r:
        return r.read().decode()


def ena_metadata(run: str) -> dict:
    rader = hamta_text(ENA.format(run)).strip().split("\n")
    return dict(zip(rader[0].split("\t"), rader[1].split("\t"), strict=True))


def sra_metadata() -> dict:
    """runinfo for alla atta korningar i ett anrop."""
    txt = hamta_text(RUNINFO.format(",".join(KORNINGAR)))
    rader = [r for r in txt.strip().split("\n") if r.strip()]
    huvud = rader[0].split(",")
    ut = {}
    for r in rader[1:]:
        f = r.split(",")
        d = dict(zip(huvud, f, strict=False))
        if d.get("Run") in KORNINGAR:
            ut[d["Run"]] = d
    return ut


def hamta_en(run: str) -> tuple[str, int]:
    fil = UT / f"{run}.sra"
    if fil.exists() and fil.stat().st_size > 0:
        return run, fil.stat().st_size
    r = subprocess.run(["curl", "-sSL", "--retry", "5", "--retry-delay", "5",
                        "--continue-at", "-", "-o", str(fil), AWS.format(r=run)],
                       capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"{run}: curl {r.returncode} {r.stderr[-200:]}")
    return run, fil.stat().st_size


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        while chunk := f.read(8 << 20):
            h.update(chunk)
    return h.hexdigest()


def docker_sra(argv: list[str]) -> subprocess.CompletedProcess:
    # NCBI-verktygen skriver sin VDB-konfiguration i HOME; peka dit nagonstans skrivbart.
    hem = ROOT / "data" / "interim" / "radata" / "ncbi_home"
    hem.mkdir(parents=True, exist_ok=True)
    return subprocess.run(
        ["docker", "run", "--rm", "--user", f"{os.getuid()}:{os.getgid()}",
         "-e", f"HOME={hem}", "-v", f"{ROOT}:{ROOT}", "-w", str(ROOT), SRA_TOOLS, *argv],
        capture_output=True, text=True)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()
    UT.mkdir(parents=True, exist_ok=True)

    print("laser metadata fran tva oberoende kallor ...")
    sra = sra_metadata()
    saknas = set(KORNINGAR) - set(sra)
    if saknas:
        raise SystemExit(f"runinfo saknar {sorted(saknas)}")
    ena = {r: ena_metadata(r) for r in KORNINGAR}

    vantat, total_mb = {}, 0
    for run, (gsm, titel) in KORNINGAR.items():
        s, e = sra[run], ena[run]
        if int(s["spots"]) != int(e["read_count"]):
            raise SystemExit(f"{run}: SRA spots {s['spots']} != ENA {e['read_count']}")
        if int(s["bases"]) != int(e["base_count"]):
            raise SystemExit(f"{run}: SRA bases {s['bases']} != ENA {e['base_count']}")
        if s["LibraryLayout"] != "PAIRED" or "ATAC" not in s["LibraryStrategy"].upper():
            raise SystemExit(f"{run}: {s['LibraryLayout']} / {s['LibraryStrategy']}")
        vantat[run] = {"gsm": gsm, "titel": titel, "spots": int(s["spots"]),
                       "bases": int(s["bases"]), "size_MB": int(s["size_MB"])}
        total_mb += int(s["size_MB"])
        print(f"  {run}  {gsm}  {titel:18} {int(s['spots']):>10} laspar  "
              f"{int(s['size_MB']) / 1024:5.2f} GB   SRA==ENA")

    print(f"\n{len(vantat)} korningar, {total_mb / 1024:.2f} GB .sra -> {UT}")
    if args.dry_run:
        print("--dry-run: inget hamtas.")
        return 0

    print(f"\nhamtar {PARALLELLT} parallellt ...")
    with cf.ThreadPoolExecutor(PARALLELLT) as ex:
        for run, storlek in ex.map(hamta_en, list(KORNINGAR)):
            print(f"  {run}: {storlek / 1e9:.2f} GB", flush=True)

    poster = []
    for run, v in vantat.items():
        fil = UT / f"{run}.sra"
        print(f"\n{run}: vdb-validate ...", flush=True)
        r = docker_sra(["vdb-validate", str(fil.relative_to(ROOT))])
        utdata = (r.stdout + r.stderr).strip()
        # Kravet ar ett uttryckligt godkannande, inte franvaron av ordet "error":
        # 3.4.1 segfaultade utan att skriva "error" nagonstans.
        ok = (r.returncode == 0 and "is consistent" in utdata
              and "fatal" not in utdata.lower())
        for rad in utdata.splitlines()[-3:]:
            print("   ", rad[:160])
        if not ok:
            raise SystemExit(f"{run}: vdb-validate underkande filen")
        s = sha256(fil)
        print(f"    sha256 {s[:16]}…  OK")
        poster.append({"run": run, **v, "fil": fil.name,
                       "bytes": fil.stat().st_size, "sha256": s,
                       "vdb_validate": "ok"})

    manifest = {
        "source": "AWS SRA Open Data (sra-pub-run-odp)",
        "bioproject": "PRJNA630881", "geo_series": "GSE150010",
        "prereg": "docs/radata_prereg.md",
        "git_commit": git_commit(),
        "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
        "genome_build_of_published_peaks": "mm10",
        "contains_alphagenome_output": False,
        "integritet": ("vdb-validate mot .sra:s interna checksummor; spots/bases "
                       "korskontrollerade mot SRA runinfo OCH ENA filereport; sha256 har"),
        "varfor_sra_och_inte_fastq": ("ENA ger 0,36-0,44 MB/s och blir samre parallellt "
                                      "(0,03 MB/s pa fyra strommar); AWS ger 19,3 MB/s pa "
                                      "fyra. Uppmatt 2026-12-02."),
        "varfor_inte_bigwig_eller_bam": ("Finns inte. GEO FTP-listningen av "
                                         "GSM4519366/suppl/ har endast narrowPeak.gz."),
        "p6_atac": ("Finns inte heller som lasningar: samtliga 16 ATAC-korningar i "
                    "PRJNA630881 ar P1HC, P1SC, P21cSC, P21uSC, E17HC_ATOH1_CutnRun "
                    "(felmarkt som ATAC-seq i SRA) och P1SC_*_48h explantat."),
        "sra_tools": SRA_TOOLS,
        "korningar": poster,
    }
    (UT / "MANIFEST.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"\nManifest: {UT / 'MANIFEST.json'}")
    print(f"Totalt: {sum(p['bytes'] for p in poster) / 1e9:.2f} GB")
    return 0


if __name__ == "__main__":
    sys.exit(main())
