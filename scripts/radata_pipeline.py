#!/usr/bin/env python3
"""Egen inriktning av GSE150010:s ATAC-lasningar och tackning over konsensusfonster.

Forregistrering: docs/radata_prereg.md (commit f94120b).

Steg (kors i ordning, vart for sig):

    index      bowtie2-index ur projektets EGEN data/raw/genome/mm10.fa
    align      fastp -> bowtie2 -> samtools sort -> sambamba markdup -r, per korning
    tackning   samtools bedcov over data/processed/peak_matrix.parquet:s fonster
    toppar     macs2 p < 0,01 per replikat (beskrivande, R5)

Verktygen kors i biocontainers lasta pa digest (se forregistreringen avsnitt 3). SAM
ror aldrig disken: bowtie2 skriver till stdout och samtools laser fran stdin genom en
rorledning pa varden.

    .venv/bin/python -u scripts/radata_pipeline.py --steg index --dry-run
    .venv/bin/python -u scripts/radata_pipeline.py --steg index
    .venv/bin/python -u scripts/radata_pipeline.py --steg align
    .venv/bin/python -u scripts/radata_pipeline.py --steg tackning
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import os
import shlex
import shutil
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

SRA = ROOT / "data" / "raw" / "GSE150010_sra"
GENOME = ROOT / "data" / "raw" / "genome" / "mm10.fa"
INTERIM = ROOT / "data" / "interim" / "radata"
IDX = INTERIM / "bt2_mm10"
MATRIX = ROOT / "data" / "processed" / "peak_matrix.parquet"
UT = ROOT / "data" / "processed"

# Lasta pa digest, inte pa tagg: en tagg kan flyttas, en digest kan inte.
_Q = "quay.io/biocontainers/"
DIGEST = {
    "fastp": "d17d1ef366c69cfee83684f117bc6657ddf0c8182950c6986b11366dfcd43d9b",
    "bowtie2": "d1f46765ab7c21ac43c5ae12f7291b80d2e07f2aba5d277eb3db5534c3f26eed",
    "samtools": "d9652375d1cccafca56738b2c7c4fe6c5234dd798af3c3874f96f5f49f92c8a1",
    "sambamba": "c10cc00a218b682cf8d5a255fd53a5e73ef6f5f720a12e20b354b040a6a33fe9",
    "macs2": "5009013d700d473c4aa4ceb514fd28cbe31919125578c4bc1866efcfee5ff2d2",
    "sra-tools": "d388f70b57293aaaab21275ebfc7e6bde9f51103561cda9a36cb410375c12179",
}
BILDER = {k: f"{_Q}{k}@sha256:{v}" for k, v in DIGEST.items()}

KORNINGAR = {
    "SRR11714315": "P1SC_1", "SRR11714316": "P1SC_2",
    "SRR11714298": "P1HC_1", "SRR11714299": "P1HC_2",
    "SRR11714333": "P21cSC_1", "SRR11714334": "P21cSC_2",
    "SRR11714337": "P21uSC_1", "SRR11714338": "P21uSC_2",
}
TRADAR = min(20, os.cpu_count() or 4)
# -X 2000: ATAC-fragment overstiger regelbundet bowtie2:s standardgrans 500, och de
# paren skulle annars kastas. Deklarerad avvikelse 2 i forregistreringen.
BOWTIE2_FLAGGOR = ["--very-sensitive", "-X", "2000", "--no-mixed", "--no-discordant"]


def git_commit() -> str:
    return subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                          capture_output=True, text=True).stdout.strip()


def docker(verktyg: str, argv: list[str], *, interaktiv: bool = False) -> list[str]:
    """Docker-anrop med projektroten monterad och anroparens uid, sa inga root-filer."""
    bas = ["docker", "run", "--rm"]
    if interaktiv:
        bas.append("-i")
    bas += ["--user", f"{os.getuid()}:{os.getgid()}"]
    if verktyg == "sra-tools":
        hem = INTERIM / "ncbi_home"
        hem.mkdir(parents=True, exist_ok=True)
        bas += ["-e", f"HOME={hem}"]
    bas += ["-v", f"{ROOT}:{ROOT}", "-w", str(ROOT), BILDER[verktyg]]
    return bas + argv


def kor(argv: list[str], **kw) -> subprocess.CompletedProcess:
    print("    $", " ".join(shlex.quote(a) for a in argv[:6]), "...", flush=True)
    r = subprocess.run(argv, **kw)
    if r.returncode != 0:
        raise SystemExit(f"misslyckades ({r.returncode}): {argv[0]}")
    return r


def steg_index(dry: bool) -> dict:
    if not GENOME.exists():
        raise SystemExit(f"saknas: {GENOME}")
    IDX.mkdir(parents=True, exist_ok=True)
    prefix = IDX / "mm10"
    fardig = prefix.with_suffix(".rev.2.bt2")
    if fardig.exists():
        print(f"  index finns redan: {prefix}*")
        return {"status": "fanns", "prefix": str(prefix.relative_to(ROOT))}
    argv = docker("bowtie2", ["bowtie2-build", "--threads", str(TRADAR),
                              str(GENOME.relative_to(ROOT)),
                              str(prefix.relative_to(ROOT))])
    if dry:
        print("  --dry-run:", " ".join(argv[-4:]))
        return {"status": "dry-run"}
    t0 = time.time()
    kor(argv)
    return {"status": "byggt", "prefix": str(prefix.relative_to(ROOT)),
            "sekunder": round(time.time() - t0, 1),
            "bytes": sum(p.stat().st_size for p in IDX.glob("mm10*.bt2"))}


def steg_align(dry: bool) -> dict:
    prefix = IDX / "mm10"
    if not prefix.with_suffix(".rev.2.bt2").exists():
        raise SystemExit("index saknas - kor --steg index forst")
    bam_dir = INTERIM / "bam"
    bam_dir.mkdir(parents=True, exist_ok=True)
    rapport = {}

    manifest = json.loads((SRA / "MANIFEST.json").read_text())
    vantat = {k["run"]: k for k in manifest["korningar"]}

    # Minsta korningen forst. Ren schemalaggning utan vetenskaplig verkan: proven ar
    # oberoende. Skalet ar praktiskt - hastigheten blir mojlig att mata tidigt, och om
    # korningen maste avbrytas har fler prov hunnit bli fardiga.
    ordning = sorted(KORNINGAR, key=lambda r: vantat[r]["bases"])
    print(f"  ordning (minsta forst): "
          f"{', '.join(KORNINGAR[r] for r in ordning)}")

    for run in ordning:
        namn = KORNINGAR[run]
        sra = SRA / f"{run}.sra"
        if not sra.exists():
            raise SystemExit(f"saknas: {sra}")
        dedup = bam_dir / f"{namn}.dedup.bam"
        if dedup.exists():
            print(f"  {namn}: finns redan")
            rapport[namn] = {"status": "fanns"}
            continue
        r1 = INTERIM / f"{run}_1.fastq"
        r2 = INTERIM / f"{run}_2.fastq"
        t1, t2 = INTERIM / f"{run}_1.trim.fq.gz", INTERIM / f"{run}_2.trim.fq.gz"

        # Stada bort rester fran ett avbrutet forsok innan diskbehovet rakmas:
        # annars ligger de kvar och ater just det utrymme som kontrollen provar.
        for rest in (r1, r2, t1, t2, bam_dir / f"{namn}.sorted.bam"):
            if rest.exists():
                print(f"    tar bort rest: {rest.name}")
                rest.unlink()
        for rest in INTERIM.glob(f"{run}*.tmp*"):
            rest.unlink(missing_ok=True)

        # Diskspark: okomprimerad FASTQ ar ~2x baserna, plus trimmad kopia och en
        # sorterad BAM samtidigt. Tre ganger FASTQ-storleken ar en marginal som
        # haller for det storsta provet.
        behov = 3 * (2 * vantat[run]["bases"] + 2 * vantat[run]["spots"] * 60)
        ledigt = shutil.disk_usage(INTERIM).free
        print(f"    disk: {ledigt / 1e9:.1f} GB ledigt, behover ~{behov / 1e9:.1f} GB")
        if ledigt < behov:
            raise SystemExit(
                f"{namn}: for lite diskutrymme ({ledigt / 1e9:.1f} GB ledigt, "
                f"~{behov / 1e9:.1f} GB behovs). Avbryter FORE arbetet, sa inget "
                f"halvfardigt lamnas kvar.")
        fastp_json = INTERIM / f"{namn}.fastp.json"
        sorted_bam = bam_dir / f"{namn}.sorted.bam"
        print(f"\n  === {namn} ({run}) ===", flush=True)
        if dry:
            print("    --dry-run: fastp -> bowtie2 | samtools sort -> sambamba markdup")
            rapport[namn] = {"status": "dry-run"}
            continue

        t0 = time.time()
        rel = lambda p: str(p.relative_to(ROOT))  # noqa: E731

        # FASTQ skapas har och raderas efterat: .sra ar 8,6 GB, okomprimerad
        # FASTQ for alla atta korningarna omkring 45 GB.
        kor(docker("sra-tools", ["fasterq-dump", "--split-files", "--threads",
                                 str(min(TRADAR, 8)), "--temp", rel(INTERIM),
                                 "--outdir", rel(INTERIM), rel(sra)]))
        if not (r1.exists() and r2.exists()):
            raise SystemExit(f"{namn}: fasterq-dump gav inte tva filer")
        # Lasantalet ska stamma exakt mot bada metadatakallorna (forregistreringens
        # integritetskontroll 2). En enda laasning fel stoppar korningen.
        rader = int(subprocess.run(["wc", "-l", str(r1)], capture_output=True,
                                   text=True).stdout.split()[0])
        if rader // 4 != vantat[run]["spots"]:
            raise SystemExit(f"{namn}: {rader // 4} laspar, vantade "
                             f"{vantat[run]['spots']}")
        print(f"    fasterq-dump: {rader // 4:,} laspar, stammer mot metadatan")

        kor(docker("fastp", ["fastp", "-i", rel(r1), "-I", rel(r2),
                             "-o", rel(t1), "-O", rel(t2),
                             "--thread", str(min(TRADAR, 16)),
                             "-j", rel(fastp_json), "-h", "/dev/null"]))

        # SAM ror aldrig disken. bowtie2 -> stdout -> samtools sort -> BAM.
        bt2 = docker("bowtie2", ["bowtie2", *BOWTIE2_FLAGGOR, "-p", str(TRADAR),
                                 "-x", rel(prefix), "-1", rel(t1), "-2", rel(t2)])
        st = docker("samtools", ["samtools", "sort", "-@", "4", "-m", "1G",
                                 "-o", rel(sorted_bam), "-"], interaktiv=True)
        print("    $ bowtie2 ... | samtools sort ...", flush=True)
        logg = INTERIM / f"{namn}.bowtie2.log"
        with logg.open("wb") as lf:
            p1 = subprocess.Popen(bt2, stdout=subprocess.PIPE, stderr=lf)
            p2 = subprocess.Popen(st, stdin=p1.stdout)
            p1.stdout.close()
            rc2 = p2.wait()
            rc1 = p1.wait()
        if rc1 != 0 or rc2 != 0:
            raise SystemExit(f"{namn}: bowtie2 {rc1}, samtools {rc2} - se {logg}")

        kor(docker("sambamba", ["sambamba", "markdup", "-r", "-t", str(TRADAR),
                                "--tmpdir", rel(INTERIM), rel(sorted_bam), rel(dedup)]))
        kor(docker("samtools", ["samtools", "index", "-@", "4", rel(dedup)]))

        fp = json.loads(fastp_json.read_text())
        stat = subprocess.run(docker("samtools", ["samtools", "flagstat", rel(dedup)]),
                              capture_output=True, text=True).stdout
        rapport[namn] = {
            "run": run, "sekunder": round(time.time() - t0, 1),
            "laspar_ur_sra": rader // 4,
            "spots_i_metadata": vantat[run]["spots"],
            "fastp_fore": fp["summary"]["before_filtering"]["total_reads"],
            "fastp_efter": fp["summary"]["after_filtering"]["total_reads"],
            "bowtie2_logg": logg.read_text().strip().splitlines()[-1:],
            "flagstat_forsta": stat.strip().splitlines()[:1],
            "dedup_bytes": dedup.stat().st_size,
        }
        print(f"    klart pa {rapport[namn]['sekunder']:.0f} s, "
              f"{dedup.stat().st_size / 1e9:.2f} GB", flush=True)
        for tmp in (r1, r2, t1, t2, sorted_bam):
            tmp.unlink(missing_ok=True)
    return rapport


def steg_tackning(dry: bool) -> dict:
    import numpy as np
    import pandas as pd

    win = pd.read_parquet(MATRIX).sort_values(["chrom", "start"]).reset_index(drop=True)
    bed = INTERIM / "fonster.bed"
    win[["chrom", "start", "end"]].to_csv(bed, sep="\t", header=False, index=False)
    print(f"  {len(win)} fonster -> {bed.name}")
    if dry:
        print("  --dry-run: samtools bedcov per prov")
        return {"status": "dry-run"}

    rel = lambda p: str(p.relative_to(ROOT))  # noqa: E731
    ut = win[["chrom", "start", "end", "split"]].copy()
    djup = {}
    for namn in KORNINGAR.values():
        bam = INTERIM / "bam" / f"{namn}.dedup.bam"
        if not bam.exists():
            raise SystemExit(f"saknas: {bam}")
        print(f"  bedcov {namn} ...", flush=True)
        r = subprocess.run(
            docker("samtools", ["samtools", "bedcov", rel(bed), rel(bam)]),
            capture_output=True, text=True)
        if r.returncode != 0:
            raise SystemExit(f"bedcov {namn}: {r.stderr[-400:]}")
        kol = np.array([float(line.rsplit("\t", 1)[1])
                        for line in r.stdout.rstrip("\n").split("\n")])
        if len(kol) != len(win):
            raise SystemExit(f"{namn}: bedcov gav {len(kol)} rader, vantade {len(win)}")
        # Djupnormalisering ur BAM:ens egna kartlagda baser, inte ur fonstersumman:
        # annars normaliseras bort just de skillnader i toppankring vi vill behalla.
        idx = subprocess.run(docker("samtools", ["samtools", "idxstats", rel(bam)]),
                             capture_output=True, text=True).stdout
        kartlagda = sum(int(line.split("\t")[2]) for line in idx.strip().split("\n")
                        if line and not line.startswith("*"))
        ut[namn] = kol
        djup[namn] = {"kartlagda_lasningar": kartlagda,
                      "basdjup_i_fonster": float(kol.sum())}
        print(f"    {kartlagda:,} kartlagda lasningar, "
              f"{kol.sum():.3g} basdjup i fonster")

    # Populationsvarde = medel av de tva replikaten efter var sin djupnormalisering.
    for pop in ("P1SC", "P1HC", "P21cSC", "P21uSC"):
        a, b = f"{pop}_1", f"{pop}_2"
        na = ut[a] / djup[a]["kartlagda_lasningar"] * 1e6
        nb = ut[b] / djup[b]["kartlagda_lasningar"] * 1e6
        ut[pop] = (na + nb) / 2
    sti = UT / "radata_matrix.parquet"
    ut.to_parquet(sti, index=False)
    meta = {"prereg": "docs/radata_prereg.md", "git_commit": git_commit(),
            "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
            "genome_build": "mm10", "contains_alphagenome_output": False,
            "n_fonster": int(len(ut)), "bilder": BILDER,
            "bowtie2_flaggor": BOWTIE2_FLAGGOR, "djup": djup,
            "matt": ("samtools bedcov: summerat basdjup per fonster, normaliserat per "
                     "prov till kartlagda lasningar (CPM-liknande), replikatmedel")}
    (UT / "radata_matrix.meta.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(f"\n  Sparat: {sti}")
    return {"status": "klart", "n_fonster": int(len(ut)), "djup": djup}


def steg_toppar(dry: bool) -> dict:
    rel = lambda p: str(p.relative_to(ROOT))  # noqa: E731
    topp_dir = INTERIM / "macs2"
    topp_dir.mkdir(parents=True, exist_ok=True)
    rapport = {}
    for namn in KORNINGAR.values():
        bam = INTERIM / "bam" / f"{namn}.dedup.bam"
        if not bam.exists():
            raise SystemExit(f"saknas: {bam}")
        # p < 0,01 och BAMPE som forfattarna anger; -g mm ar mus.
        argv = docker("macs2", ["macs2", "callpeak", "-t", rel(bam), "-f", "BAMPE",
                                "-g", "mm", "-p", "0.01", "-n", namn,
                                "--outdir", rel(topp_dir)])
        if dry:
            print(f"  --dry-run: macs2 {namn}")
            continue
        print(f"  macs2 {namn} ...", flush=True)
        kor(argv, capture_output=True)
        np_fil = topp_dir / f"{namn}_peaks.narrowPeak"
        n = sum(1 for _ in np_fil.open())
        rapport[namn] = {"n_toppar": n, "fil": rel(np_fil)}
        print(f"    {n} toppar")
    return rapport


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--steg", required=True,
                    choices=["index", "align", "tackning", "toppar"])
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    INTERIM.mkdir(parents=True, exist_ok=True)
    print(f"steg {args.steg}  tradar {TRADAR}  git {git_commit()}")
    res = {"index": steg_index, "align": steg_align,
           "tackning": steg_tackning, "toppar": steg_toppar}[args.steg](args.dry_run)
    if not args.dry_run:
        logg = INTERIM / f"steg_{args.steg}.json"
        logg.write_text(json.dumps(res, indent=2, default=str) + "\n")
        print(f"\nStegrapport: {logg}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
