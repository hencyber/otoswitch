#!/usr/bin/env python3
"""Hamtar ra-FASTQ for GSE150010:s atta ATAC-prover fran ENA.

Forregistrering: docs/radata_prereg.md (commit f94120b).

Varfor ENA och inte SRA: ENA serverar fardiga fastq.gz med md5 per fil, sa ingen
sra-toolkit behovs och checksumman kommer fran en annan organisation an den som
producerade datan. Bada halvorna av harkomsten blir darmed kontrollerbara.

Varfor inte bigWig eller BAM: de finns inte. GEO FTP-listningen av
GSM4519366/suppl/ innehaller endast narrowPeak.gz (verifierat 2026-12-02, HTTP 200
mot ftp.ncbi.nlm.nih.gov, inte mot acc.cgi som svarar med reCAPTCHA).

    .venv/bin/python -u scripts/download_gse150010_fastq.py --dry-run
    .venv/bin/python -u scripts/download_gse150010_fastq.py
"""

from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import subprocess
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
UT = ROOT / "data" / "raw" / "GSE150010_fastq"

# Provtitlarna ar lasta ur SRA:s EXPERIMENT_PACKAGE, inte antagna.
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
ENA = ("https://www.ebi.ac.uk/ena/portal/api/filereport?accession={}&result=read_run"
       "&fields=run_accession,fastq_ftp,fastq_bytes,fastq_md5,read_count,base_count,"
       "library_layout,library_strategy&format=tsv")
BIOPROJECT = "PRJNA630881"


def git_commit() -> str:
    return subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                          capture_output=True, text=True).stdout.strip()


def hamta_filereport(run: str) -> dict:
    with urllib.request.urlopen(ENA.format(run), timeout=120) as r:
        rader = r.read().decode().strip().split("\n")
    huvud, varden = rader[0].split("\t"), rader[1].split("\t")
    d = dict(zip(huvud, varden, strict=True))
    if d["library_layout"] != "PAIRED":
        raise SystemExit(f"{run}: vantade PAIRED, fick {d['library_layout']}")
    if "ATAC" not in d["library_strategy"].upper():
        raise SystemExit(f"{run}: vantade ATAC, fick {d['library_strategy']}")
    return d


def summor(path: Path) -> tuple[str, str]:
    """md5 (att jamfora mot ENA) och sha256 (vart eget manifest) i en last."""
    m, s = hashlib.md5(), hashlib.sha256()  # noqa: S324 - md5 kravs av ENA
    with path.open("rb") as f:
        while chunk := f.read(8 << 20):
            m.update(chunk)
            s.update(chunk)
    return m.hexdigest(), s.hexdigest()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    UT.mkdir(parents=True, exist_ok=True)
    plan, total = [], 0
    for run, (gsm, titel) in KORNINGAR.items():
        d = hamta_filereport(run)
        urler = d["fastq_ftp"].split(";")
        md5er = d["fastq_md5"].split(";")
        byten = [int(x) for x in d["fastq_bytes"].split(";")]
        if not (len(urler) == len(md5er) == len(byten) == 2):
            raise SystemExit(f"{run}: vantade tva filer, fick {len(urler)}")
        for url, md5, b in zip(urler, md5er, byten, strict=True):
            plan.append({"run": run, "gsm": gsm, "titel": titel,
                         "url": "https://" + url, "md5_ena": md5, "bytes_ena": b,
                         "fil": UT / Path(url).name})
            total += b
        print(f"  {run}  {gsm}  {titel:18} {d['read_count']:>10} laspar  "
              f"{sum(byten) / 1e9:5.2f} GB")

    print(f"\n{len(plan)} filer, {total / 1e9:.2f} GB totalt -> {UT}")
    if args.dry_run:
        print("--dry-run: inget hamtas.")
        return 0

    poster = []
    for i, p in enumerate(plan, 1):
        f = p["fil"]
        if f.exists() and f.stat().st_size == p["bytes_ena"]:
            print(f"[{i}/{len(plan)}] {f.name} finns redan, kontrollerar")
        else:
            print(f"[{i}/{len(plan)}] hamtar {f.name} ({p['bytes_ena'] / 1e9:.2f} GB)")
            # curl med --continue-at halier avbrutna hamtningar vid liv.
            r = subprocess.run(["curl", "-sSL", "--retry", "5", "--retry-delay", "5",
                                "--continue-at", "-", "-o", str(f), p["url"]])
            if r.returncode != 0:
                raise SystemExit(f"{f.name}: curl gav {r.returncode}")
        md5, sha = summor(f)
        if md5 != p["md5_ena"]:
            raise SystemExit(f"{f.name}: md5 {md5} != ENA:s {p['md5_ena']}")
        print(f"            md5 stammer mot ENA, sha256 {sha[:16]}…")
        poster.append({k: v for k, v in p.items() if k != "fil"}
                      | {"fil": f.name, "sha256": sha, "bytes": f.stat().st_size})

    manifest = {
        "source": "ENA (European Nucleotide Archive)",
        "bioproject": BIOPROJECT,
        "geo_series": "GSE150010",
        "prereg": "docs/radata_prereg.md",
        "git_commit": git_commit(),
        "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
        "genome_build_of_published_peaks": "mm10",
        "contains_alphagenome_output": False,
        "why_fastq": ("GEO har endast narrowPeak.gz som supplementarfil for dessa prover; "
                      "ingen bigWig och ingen BAM. Verifierat mot GEO FTP-listning."),
        "p6_atac": ("Finns inte heller som lasningar. Samtliga 16 ATAC-korningar i "
                    "PRJNA630881 ar P1HC, P1SC, P21cSC, P21uSC, E17HC_ATOH1_CutnRun "
                    "(felmarkt som ATAC-seq i SRA) och P1SC_*_48h explantat."),
        "filer": poster,
    }
    (UT / "MANIFEST.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"\nManifest: {UT / 'MANIFEST.json'}")
    print(f"Totalt pa disk: {sum(p['bytes'] for p in poster) / 1e9:.2f} GB")
    return 0


if __name__ == "__main__":
    sys.exit(main())
