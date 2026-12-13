#!/usr/bin/env python3
"""Store the read counts for the GSE150010 re-derivation, from the pipeline's own records.

`231,259,538` appeared in five documents with three different labels — "read pairs",
"raw reads" and "SRA reads" — and in no result file, so it could not be checked. The fastp
records settle it: that figure is read *pairs* before filtering, and the alignment processed
a smaller number.

    .venv/bin/python -u scripts/radata_lasrakning.py
"""

from __future__ import annotations

import datetime as dt
import json
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from otoswitch import jsonio  # noqa: E402

INTERIM = ROOT / "data" / "interim" / "radata"


def main() -> int:
    per: dict[str, dict[str, int]] = {}
    for f in sorted(INTERIM.glob("*.fastp.json")):
        namn = f.name.replace(".fastp.json", "")
        d = json.loads(f.read_text())
        per[namn] = {
            "reads_before": int(d["summary"]["before_filtering"]["total_reads"]),
            "reads_after": int(d["summary"]["after_filtering"]["total_reads"]),
        }
    for f in sorted(INTERIM.glob("*.bowtie2.log")):
        namn = f.name.replace(".bowtie2.log", "")
        m = re.search(r"^(\d+) reads; of these:", f.read_text(), re.M)
        if m and namn in per:
            per[namn]["pairs_into_bowtie2"] = int(m.group(1))

    fore = sum(v["reads_before"] for v in per.values())
    efter = sum(v["reads_after"] for v in per.values())
    bowtie = sum(v.get("pairs_into_bowtie2", 0) for v in per.values())
    if fore % 2 or efter % 2:
        raise SystemExit("ojamnt antal lasningar: inte parvis data?")
    if efter // 2 != bowtie:
        raise SystemExit(f"fastp efter ({efter // 2}) matchar inte bowtie2 ({bowtie})")

    print(f"  prover: {len(per)}")
    print(f"  read pairs downloaded (fastp input):  {fore // 2:,}")
    print(f"  total reads downloaded:               {fore:,}")
    print(f"  read pairs into alignment:            {bowtie:,}")
    print(f"  filtered out by fastp:                "
          f"{fore // 2 - bowtie:,}  ({100 - 100 * bowtie / (fore // 2):.2f} %)")

    stamp = dt.datetime.now(dt.UTC).strftime("%Y%m%d-%H%M%S")
    ut = ROOT / "results" / f"radata_lasrakning_{stamp}.json"
    ut.write_text(jsonio.dumps({
        "analysis": "radata_lasrakning",
        "purpose": ("give the GSE150010 re-derivation read counts a stored source; the "
                    "figure 231,259,538 appeared in five documents with three different "
                    "labels and in no result file"),
        "source": "data/interim/radata/*.fastp.json and *.bowtie2.log",
        "geo_series": "GSE150010",
        "contains_alphagenome_output": False,
        "git_commit": subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
                                     capture_output=True, text=True).stdout.strip(),
        "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
        "n_samples": len(per),
        "read_pairs_downloaded": fore // 2,
        "total_reads_downloaded": fore,
        "read_pairs_into_alignment": bowtie,
        "total_reads_into_alignment": efter,
        "pairs_filtered_by_fastp": fore // 2 - bowtie,
        "per_sample": per,
    }))
    print(f"\nresultat: {ut}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
