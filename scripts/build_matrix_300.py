#!/usr/bin/env python3
"""Bygg 300 bp replikatren träningsmatris (matrix_300_repro.parquet).

Förregistrering: docs/orakel_300_prereg.md (commit b1a71a1).
Genombygge: mm10 (GRCm38).

Skillnader mot peak_matrix_v2.parquet:
1. PEAK_WIDTH = 300 bp (summit +/- 150 bp) i stället för 1 000 bp.
2. Konsensus byggs enbart av reproducerbara summits (signalValue >= 2.0 med >= 1 bp
   överlapp mot minst en topp >= 2.0 i andra replikatet av samma population).
3. Läckagesäker normalisering: per-replikat-medelvärdet beräknas ENBART över
   split == "train" konsensusfönster och appliceras på train/val/test.
4. Replikatmaskning: pop (replikatmedelvärde om båda har topp, annars 0.0),
   pop_raw (ofiltrerat medelvärde) och pop_valid (True om båda eller inget
   replikat har topp; False om exakt ett replikat har topp).
5. Äkta stängda 300 bp genomiska negativ (30 000 train, 5 000 val, 5 000 test)
   utan N och med 0 bp överlapp mot samtliga 34 narrowPeak/bed-filer i
   GSE150010, GSE150010_histones och ENCODE_brain_mm10.

    .venv/bin/python scripts/build_matrix_300.py --dry-run
    .venv/bin/python -u scripts/build_matrix_300.py
"""

from __future__ import annotations

import argparse
import bisect
import datetime as dt
import gzip
import hashlib
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from pyfaidx import Fasta

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from otoswitch import config as C  # noqa: E402

PREREG = "b1a71a1"
PEAK_WIDTH = 300
HALF_WIDTH = PEAK_WIDTH // 2
MIN_SIGNAL = 2.0
VAL_CHROMS = {"chr9", "chr13"}
TEST_CHROMS = {"chr6", "chr18"}
CHROM_RE = re.compile(r"^chr([0-9]+|X)$")

RAW = ROOT / "data" / "raw"
GENOME = RAW / "genome" / "mm10.fa"
CHROMSIZES = RAW / "genome" / "mm10.chrom.sizes"
BRAIN_DIR = RAW / "ENCODE_brain_mm10"
HISTONE_DIR = RAW / "GSE150010_histones"
ATAC_DIR = RAW / "GSE150010"

MAIN_PROCESSED = Path("/home/cybercore/Skrivbord/OtoSwitch/data/processed")
WORKTREE_PROCESSED = ROOT / "data" / "processed"

POPS_6 = ["P1SC", "P1HC", "P21cSC", "P21uSC", "BRAIN_P0_ATAC", "BRAIN_P0_H3K27ac"]
POP_FILES: dict[str, list[tuple[Path, str]]] = {
    "P1SC": [(ATAC_DIR / fn, "narrowPeak") for fn in C.MEASURED["P1SC"]],
    "P1HC": [(ATAC_DIR / fn, "narrowPeak") for fn in C.MEASURED["P1HC"]],
    "P21cSC": [(ATAC_DIR / fn, "narrowPeak") for fn in C.MEASURED["P21cSC"]],
    "P21uSC": [(ATAC_DIR / fn, "narrowPeak") for fn in C.MEASURED["P21uSC"]],
    "BRAIN_P0_ATAC": [
        (BRAIN_DIR / "ENCFF198WWJ.bed.gz", "bed"),
        (BRAIN_DIR / "ENCFF552XOK.bed.gz", "bed"),
    ],
    "BRAIN_P0_H3K27ac": [
        (BRAIN_DIR / "ENCFF676TSV.bed.gz", "bed"),
        (BRAIN_DIR / "ENCFF792TCD.bed.gz", "bed"),
    ],
}

N_CLOSED_NEG = {"train": 30_000, "val": 5_000, "test": 5_000}
NEG_MARGIN = 100_000


def load_chrom_sizes() -> dict[str, int]:
    """Ladda kanoniska mm10-kromosomstorlekar (chr1-19, chrX)."""
    sizes: dict[str, int] = {}
    for ln in CHROMSIZES.read_text().strip().splitlines():
        chrom, sz = ln.split("\t")[:2]
        if CHROM_RE.match(chrom):
            sizes[chrom] = int(sz)
    return sizes


def read_peak_file(path: Path, fmt: str, min_signal: float | None = MIN_SIGNAL) -> pd.DataFrame:
    """Läs narrowPeak (10 kol) eller ENCODE bed (7+ kol), filtrerat till kanoniska kromosomer."""
    with gzip.open(path, "rt") as fh:
        if fmt == "narrowPeak":
            df = pd.read_csv(
                fh,
                sep="\t",
                header=None,
                usecols=[0, 1, 2, 6, 9],
                names=["chrom", "start", "end", "signalValue", "peak"],
            )
        else:
            df = pd.read_csv(
                fh,
                sep="\t",
                header=None,
                usecols=[0, 1, 2, 6],
                names=["chrom", "start", "end", "signalValue"],
            )
            df["peak"] = -1
    df = df[df.chrom.str.match(r"^chr([0-9]+|X)$")].copy()
    if min_signal is not None:
        df = df[df.signalValue >= min_signal].copy()
    return df.reset_index(drop=True)


def list_all_34_peak_files() -> list[tuple[Path, str]]:
    """Lista exakt de 34 narrowPeak/bed-filerna i GSE150010, histoner och ENCODE_brain_mm10."""
    files: list[tuple[Path, str]] = []
    for p in sorted(ATAC_DIR.glob("*.narrowPeak.gz")):
        files.append((p, "narrowPeak"))
    for p in sorted(HISTONE_DIR.glob("*.narrowPeak.gz")):
        files.append((p, "narrowPeak"))
    for p in sorted(BRAIN_DIR.glob("*.bed.gz")):
        files.append((p, "bed"))
    assert len(files) == 34, f"Förväntade 34 peak/bed-filer, hittade {len(files)}"
    return files


def merge_intervals_by_chrom(
    frames: list[pd.DataFrame],
) -> dict[str, np.ndarray]:
    """Slå ihop intervall per kromosom till sorterade disjunkta (start, end)-arrayer."""
    by_c: dict[str, list[tuple[int, int]]] = {}
    for df in frames:
        if df.empty:
            continue
        for c, s, e in zip(df.chrom, df.start, df.end, strict=True):
            by_c.setdefault(str(c), []).append((int(s), int(e)))
    merged_out: dict[str, np.ndarray] = {}
    for c, iv in by_c.items():
        iv.sort()
        merged: list[list[int]] = []
        for s, e in iv:
            if merged and s <= merged[-1][1]:
                if e > merged[-1][1]:
                    merged[-1][1] = e
            else:
                merged.append([s, e])
        merged_out[c] = np.asarray(merged, dtype=np.int64)
    return merged_out


def intervals_overlap_any(
    df: pd.DataFrame, merged_by_chrom: dict[str, np.ndarray]
) -> np.ndarray:
    """Returnera boolesk mask där df-raden överlappar >= 1 bp med merged_by_chrom."""
    mask = np.zeros(len(df), dtype=bool)
    if df.empty:
        return mask
    starts = df.start.to_numpy(dtype=np.int64)
    ends = df.end.to_numpy(dtype=np.int64)
    for chrom, idx in df.groupby("chrom", sort=False).groups.items():
        arr = merged_by_chrom.get(str(chrom))
        if arr is None or len(arr) == 0:
            continue
        loc_idx = df.index.get_indexer(np.asarray(list(idx), dtype=np.int64))
        s = starts[loc_idx]
        e = ends[loc_idx]
        j = np.searchsorted(arr[:, 1], s, side="right")
        ok = j < len(arr)
        hit = np.zeros(len(loc_idx), dtype=bool)
        ok_idx = np.flatnonzero(ok)
        hit[ok_idx] = arr[j[ok_idx], 0] < e[ok_idx]
        mask[loc_idx] = hit
    return mask


def reproducible_summits(rep1: pd.DataFrame, rep2: pd.DataFrame) -> pd.DataFrame:
    """Extrahera summits från toppar (>= 2.0) med >= 1 bp överlapp i andra replikatet."""
    m2 = merge_intervals_by_chrom([rep2])
    m1 = merge_intervals_by_chrom([rep1])
    keep1 = intervals_overlap_any(rep1, m2)
    keep2 = intervals_overlap_any(rep2, m1)
    r1 = rep1[keep1].copy()
    r2 = rep2[keep2].copy()
    both = pd.concat([r1, r2], ignore_index=True)
    if both.empty:
        return pd.DataFrame(columns=["chrom", "summit"])
    offset = both.peak.where(both.peak >= 0, (both.end - both.start) // 2)
    both["summit"] = both.start + offset
    return both[["chrom", "summit"]].reset_index(drop=True)


def build_consensus_windows(
    peaks_by_pop: dict[str, list[pd.DataFrame]],
    chrom_sizes: dict[str, int],
    half_width: int = HALF_WIDTH,
) -> pd.DataFrame:
    """Bygg icke-överlappande 300 bp konsensusfönster från reproducerbara summits."""
    frames = [reproducible_summits(reps[0], reps[1]) for reps in peaks_by_pop.values()]
    all_s = pd.concat(frames, ignore_index=True)
    all_s = all_s.sort_values(["chrom", "summit"], kind="mergesort").reset_index(drop=True)
    rows: list[tuple[str, int, int]] = []
    for chrom, grp in all_s.groupby("chrom", sort=True):
        c_str = str(chrom)
        c_len = chrom_sizes[c_str]
        last_end = 0
        for s in grp.summit.to_numpy(dtype=np.int64):
            a = int(s) - half_width
            b = int(s) + half_width
            if a >= last_end and a >= 0 and b <= c_len:
                rows.append((c_str, a, b))
                last_end = b
    return pd.DataFrame(rows, columns=["chrom", "start", "end"])


def max_signal_per_window(peaks: pd.DataFrame, win: pd.DataFrame) -> np.ndarray:
    """Max signalValue per fönster med exakt intervallöverlapp (>= 1 bp)."""
    vals = np.zeros(len(win), dtype=np.float64)
    if peaks.empty or win.empty:
        return vals
    for chrom, grp in win.groupby("chrom", sort=False):
        sub = peaks[peaks.chrom == chrom]
        if sub.empty:
            continue
        order = np.argsort(sub.start.to_numpy())
        ps = sub.start.to_numpy(dtype=np.int64)[order]
        pe = sub.end.to_numpy(dtype=np.int64)[order]
        sig = sub.signalValue.to_numpy(dtype=np.float64)[order]
        max_w = int(np.max(pe - ps))
        starts = grp.start.to_numpy(dtype=np.int64)
        ends = grp.end.to_numpy(dtype=np.int64)
        lo_arr = np.searchsorted(ps, starts - max_w, side="left")
        hi_arr = np.searchsorted(ps, ends, side="left")
        idx = grp.index.to_numpy()
        for k, (s, lo, hi) in enumerate(zip(starts, lo_arr, hi_arr, strict=True)):
            if hi > lo:
                mask = pe[lo:hi] > s
                if mask.any():
                    vals[idx[k]] = float(sig[lo:hi][mask].max())
    return vals


def assign_split(chroms: pd.Series) -> np.ndarray:
    return np.where(
        chroms.isin(TEST_CHROMS),
        "test",
        np.where(chroms.isin(VAL_CHROMS), "val", "train"),
    )


def score_consensus_train_norm(
    consensus: pd.DataFrame,
    peaks_by_pop: dict[str, list[pd.DataFrame]],
) -> tuple[pd.DataFrame, dict[str, list[float]]]:
    """Beräkna normaliseringskonstanter ENBART på train och skapa pop/pop_raw/pop_valid."""
    out = consensus.copy()
    out["split"] = assign_split(out.chrom)
    train_mask = (out["split"] == "train").to_numpy()
    assert train_mask.any(), "Inga train-fönster i konsensus"
    norm_consts: dict[str, list[float]] = {}

    for pop in POPS_6:
        reps = peaks_by_pop[pop]
        raw_sigs = [max_signal_per_window(rep_df, out) for rep_df in reps]
        consts = [float(rs[train_mask].mean()) for rs in raw_sigs]
        norm_consts[pop] = consts

        scaled = [rs / m if m > 0 else rs for rs, m in zip(raw_sigs, consts, strict=True)]
        has1 = raw_sigs[0] > 0.0
        has2 = raw_sigs[1] > 0.0
        both = has1 & has2
        neither = (~has1) & (~has2)
        mean_scaled = 0.5 * (scaled[0] + scaled[1])

        out[f"{pop}_raw"] = mean_scaled.astype(np.float32)
        out[pop] = np.where(both, mean_scaled, 0.0).astype(np.float32)
        out[f"{pop}_valid"] = both | neither

    out["is_closed_neg"] = False
    return out, norm_consts


def sample_closed_negatives(
    fa: Fasta,
    chrom_sizes: dict[str, int],
    excl_by_chrom: dict[str, np.ndarray],
    consensus_df: pd.DataFrame,
    n_targets: dict[str, int],
    rng: np.random.Generator,
    width: int = PEAK_WIDTH,
    margin: int = NEG_MARGIN,
) -> pd.DataFrame:
    """Sampla stängda 300 bp-fönster utan N och med 0 bp överlapp mot alla 34 filer + konsensus."""
    cons_merged = merge_intervals_by_chrom([consensus_df[["chrom", "start", "end"]]])
    combined_excl: dict[str, np.ndarray] = {}
    all_chroms = sorted(chrom_sizes.keys())
    for c in all_chroms:
        parts = []
        if c in excl_by_chrom:
            parts.append(excl_by_chrom[c])
        if c in cons_merged:
            parts.append(cons_merged[c])
        if parts:
            cat = np.concatenate(parts, axis=0)
            cat = cat[np.argsort(cat[:, 0])]
            merged: list[list[int]] = []
            for s, e in cat:
                if merged and int(s) <= merged[-1][1]:
                    if int(e) > merged[-1][1]:
                        merged[-1][1] = int(e)
                else:
                    merged.append([int(s), int(e)])
            combined_excl[c] = np.asarray(merged, dtype=np.int64)

    split_chroms = {
        "test": sorted(c for c in all_chroms if c in TEST_CHROMS),
        "val": sorted(c for c in all_chroms if c in VAL_CHROMS),
        "train": sorted(c for c in all_chroms if c not in TEST_CHROMS and c not in VAL_CHROMS),
    }

    rows: list[tuple[str, int, int, str]] = []
    for sp, n_target in n_targets.items():
        chroms = split_chroms[sp]
        weights = np.array([chrom_sizes[c] for c in chroms], dtype=float)
        weights /= weights.sum()
        taken: dict[str, list[int]] = {c: [] for c in chroms}
        count = 0
        tries = 0
        max_tries = n_target * 100
        while count < n_target and tries < max_tries:
            # Batcha kandidatsampling för snabbhet
            need = min(max((n_target - count) * 4, 256), 20_000)
            tries += need
            cs = rng.choice(chroms, size=need, p=weights)
            for c in cs:
                if count >= n_target:
                    break
                c_str = str(c)
                sz = chrom_sizes[c_str]
                if sz <= 2 * margin + width:
                    continue
                s = int(rng.integers(margin, sz - margin - width))
                e = s + width

                # Inbördes icke-överlappande
                sl = taken[c_str]
                pos = bisect.bisect_left(sl, s)
                if pos > 0 and sl[pos - 1] + width > s:
                    continue
                if pos < len(sl) and sl[pos] < e:
                    continue

                # 0 bp överlapp mot samtliga 34 peak/bed-filer + konsensus
                arr = combined_excl.get(c_str)
                if arr is not None and len(arr) > 0:
                    j = int(np.searchsorted(arr[:, 1], s, side="right"))
                    if j < len(arr) and arr[j, 0] < e:
                        continue

                # Noll N-baser
                seq = str(fa[c_str][s:e]).upper()
                if len(seq) != width or "N" in seq:
                    continue

                sl.insert(pos, s)
                rows.append((c_str, s, e, sp))
                count += 1
        assert count == n_target, f"Hittade bara {count}/{n_target} stängda negativ för {sp}"

    neg_df = pd.DataFrame(rows, columns=["chrom", "start", "end", "split"])
    for pop in POPS_6:
        neg_df[pop] = np.float32(0.0)
        neg_df[f"{pop}_raw"] = np.float32(0.0)
        neg_df[f"{pop}_valid"] = True
    neg_df["is_closed_neg"] = True
    return neg_df


def verify_legacy_matrices_untouched(before_hashes: dict[str, str] | None = None) -> dict[str, str]:
    """Hård assert att peak_matrix.parquet och peak_matrix_v2.parquet aldrig rörs."""
    hashes: dict[str, str] = {}
    for fn in ("peak_matrix.parquet", "peak_matrix_v2.parquet"):
        p = WORKTREE_PROCESSED / fn
        assert p.exists(), f"Saknad legacy-matris: {p}"
        h = hashlib.sha256(p.resolve().read_bytes()).hexdigest()
        hashes[fn] = h
        if before_hashes is not None:
            assert h == before_hashes[fn], f"KRITISKT FEL: {fn} ändrades!"
    return hashes


def run_dry_run() -> int:
    print("TORRKÖRNING build_matrix_300: verifierar indata och kör syntetiska tester ...")
    required = [GENOME, CHROMSIZES]
    all_34 = list_all_34_peak_files()
    required.extend(p for p, _ in all_34)
    missing = [p for p in required if not p.exists()]
    if missing:
        for p in missing:
            print(f"  SAKNAS: {p}")
        return 1
    verify_legacy_matrices_untouched()
    print(f"  Verifierade {len(required)} indatafiler (inkl. exakt {len(all_34)} peak/bed-filer).")

    # 1. Reproducerbara summits (>= 1 bp överlapp)
    r1 = pd.DataFrame({
        "chrom": ["chr1", "chr1"],
        "start": [1000, 5000],
        "end": [1200, 5200],
        "signalValue": [4.0, 5.0],
        "peak": [100, 100],
    })
    r2 = pd.DataFrame({
        "chrom": ["chr1", "chr1"],
        "start": [1150, 8000],
        "end": [1350, 8200],
        "signalValue": [3.0, 6.0],
        "peak": [100, 100],
    })
    rs = reproducible_summits(r1, r2)
    assert sorted(rs.summit.tolist()) == [1100, 1250], f"Oväntade summits: {rs}"

    # 2. Läckagesäker normalisering (oberoende av val/test) + replikatmaskning
    cons = pd.DataFrame({
        "chrom": ["chr1", "chr1", "chr6"],
        "start": [1000, 2000, 1000],
        "end": [1300, 2300, 1300],
    })
    rep_a = pd.DataFrame({
        "chrom": ["chr1", "chr1", "chr6"],
        "start": [1050, 2050, 1050],
        "end": [1250, 2250, 1250],
        "signalValue": [10.0, 30.0, 999.0],
    })
    rep_b = pd.DataFrame({
        "chrom": ["chr1", "chr6"],
        "start": [1050, 1050],
        "end": [1250, 1250],
        "signalValue": [4.0, 999.0],
    })
    peaks_syn = {p: [rep_a, rep_b] for p in POPS_6}
    mat_syn, consts = score_consensus_train_norm(cons, peaks_syn)
    # Train-medel: rep_a = (10 + 30)/2 = 20, rep_b = (4 + 0)/2 = 2
    assert np.allclose(consts["P21cSC"], [20.0, 2.0]), f"Oväntade train-konstanter: {consts}"
    # Rad 1 (chr1:2000-2300) har bara rep_a -> pop=0.0, pop_valid=False, pop_raw=(1.5+0)/2=0.75
    assert mat_syn.loc[1, "P21cSC"] == 0.0
    assert bool(mat_syn.loc[1, "P21cSC_valid"]) is False
    assert np.isclose(mat_syn.loc[1, "P21cSC_raw"], 0.75)
    # Rad 0 och rad 2 har båda replikat -> pop_valid=True
    assert bool(mat_syn.loc[0, "P21cSC_valid"]) is True
    assert bool(mat_syn.loc[2, "P21cSC_valid"]) is True

    print("Dry-run OK: syntetiska kontroller och 34-filsinventering passerade.")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()
    if args.dry_run:
        return run_dry_run()

    before_hashes = verify_legacy_matrices_untouched()
    chrom_sizes = load_chrom_sizes()
    all_34 = list_all_34_peak_files()
    print(f"Förregistrering {PREREG} | genombygge {C.GENOME_BUILD} | {len(all_34)} peak/bed-filer")

    print("Läser populationstoppar (signalValue >= 2.0) ...")
    peaks_by_pop: dict[str, list[pd.DataFrame]] = {}
    for pop in POPS_6:
        peaks_by_pop[pop] = [read_peak_file(p, fmt, MIN_SIGNAL) for p, fmt in POP_FILES[pop]]
        print(f"  {pop:18} rep1={len(peaks_by_pop[pop][0]):,}  rep2={len(peaks_by_pop[pop][1]):,}")

    print("Bygger 300 bp reproducerbara konsensusfönster ...")
    cons = build_consensus_windows(peaks_by_pop, chrom_sizes, HALF_WIDTH)
    print(f"  {len(cons):,} icke-överlappande 300 bp konsensusfönster")

    print("Beräknar train-normaliserad signal och replikatmaskning ...")
    mat_cons, norm_consts = score_consensus_train_norm(cons, peaks_by_pop)
    for pop in POPS_6:
        v_frac = float(mat_cons[f"{pop}_valid"].mean()) * 100.0
        pos_frac = float((mat_cons[pop] > 0).mean()) * 100.0
        print(
            f"  {pop:18} train_consts={[round(x, 4) for x in norm_consts[pop]]}  "
            f"valid={v_frac:5.1f}%  pos={pos_frac:5.1f}%"
        )

    print("Läser samtliga 34 filer (utan signalfilter) för stängda negativ ...")
    all_34_frames = [read_peak_file(p, fmt, min_signal=None) for p, fmt in all_34]
    excl_by_chrom = merge_intervals_by_chrom(all_34_frames)

    fa = Fasta(str(GENOME), sequence_always_upper=True)
    rng = np.random.default_rng(C.RANDOM_SEED)
    print(f"Samplar äkta stängda 300 bp-negativ: {N_CLOSED_NEG} ...")
    neg_df = sample_closed_negatives(fa, chrom_sizes, excl_by_chrom, mat_cons, N_CLOSED_NEG, rng)

    # Slutgiltig assertsäkring på stängda negativ
    assert not intervals_overlap_any(neg_df, excl_by_chrom).any(), "Stängt negativ överlappar peak!"
    mat = pd.concat([mat_cons, neg_df], ignore_index=True)

    # Läckagespärrar
    train_chroms = set(mat.loc[mat.split == "train", "chrom"])
    val_chroms = set(mat.loc[mat.split == "val", "chrom"])
    test_chroms = set(mat.loc[mat.split == "test", "chrom"])
    assert train_chroms.isdisjoint(TEST_CHROMS | VAL_CHROMS), "LÄCKAGE i train!"
    assert val_chroms == VAL_CHROMS, f"Oväntad val-split: {val_chroms}"
    assert test_chroms == TEST_CHROMS, f"Oväntad test-split: {test_chroms}"

    out_dir = MAIN_PROCESSED if MAIN_PROCESSED.exists() else WORKTREE_PROCESSED
    out_parquet = out_dir / "matrix_300_repro.parquet"
    out_meta = out_dir / "matrix_300_repro.meta.json"

    mat.to_parquet(out_parquet, index=False)
    split_counts = mat.split.value_counts().to_dict()
    cons_counts = mat[~mat.is_closed_neg].split.value_counts().to_dict()
    neg_counts = mat[mat.is_closed_neg].split.value_counts().to_dict()
    meta = {
        "prereg_commit": PREREG,
        "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
        "genome_build": C.GENOME_BUILD,
        "contains_alphagenome_output": False,
        "populations": POPS_6,
        "peak_width": PEAK_WIDTH,
        "min_signal": MIN_SIGNAL,
        "val_chroms": sorted(VAL_CHROMS),
        "test_chroms": sorted(TEST_CHROMS),
        "n_windows_total": int(len(mat)),
        "n_consensus_windows": int((~mat.is_closed_neg).sum()),
        "n_closed_neg_windows": int(mat.is_closed_neg.sum()),
        "split_counts_total": {k: int(v) for k, v in split_counts.items()},
        "split_counts_consensus": {k: int(v) for k, v in cons_counts.items()},
        "split_counts_closed_neg": {k: int(v) for k, v in neg_counts.items()},
        "norm_constants_train_only": norm_consts,
        "n_exclusion_files_closed_neg": len(all_34),
        "sha256": hashlib.sha256(out_parquet.read_bytes()).hexdigest(),
    }
    out_meta.write_text(json.dumps(meta, indent=2) + "\n")

    # Symlänka in till worktrees data/processed om annan sökväg
    if out_dir != WORKTREE_PROCESSED:
        for fn in ("matrix_300_repro.parquet", "matrix_300_repro.meta.json"):
            dst = WORKTREE_PROCESSED / fn
            if dst.is_symlink() or dst.exists():
                dst.unlink()
            dst.symlink_to(out_dir / fn)

    verify_legacy_matrices_untouched(before_hashes)
    print(f"\nSparat: {out_parquet}\n       {out_meta}")
    print(f"Uppdelning totalt: {split_counts} (konsensus {cons_counts}, stängda {neg_counts})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
