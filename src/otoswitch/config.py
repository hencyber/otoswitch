"""Central constants for OtoSwitch. No value here may be duplicated in analysis code."""

from __future__ import annotations

from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
RAW = DATA / "raw"
CACHE = DATA / "interim" / "ag2_cache"
RESULTS = ROOT / "results"

GENOME_BUILD = "mm10"  # = GRCm38. Matches AlphaGenome (dna_model.py) and GSE150010.

# AG2 conditions, taken from results/supported_conditions_mouse.csv.
CONDITIONS = {
    # Target cell types. Both imputed_exploratory - the model's weakest confidence tier.
    "SC": "UBERON:0002227_CL:0002490",   # organ of Corti supporting cell
    "HC": "UBERON:0002227_CL:0000589",   # cochlear inner hair cell
    # Controls. Both imputed_supported, i.e. BETTER supported than cochlea.
    # This makes the control strict: if they beat cochlea on cochlear data, the model fails.
    "LIVER": "UBERON:0002107_CL:0000182",  # liver hepatocyte
    "BRAIN": "UBERON:0000955",             # brain
}

# Measured ground truth: population -> replicate files.
#
# TISSUE IS NOT INTERCHANGEABLE ACROSS POPULATIONS. Verified against GEO's
# `Sample_source_name` on 2026-11-30, after being used throughout the project unchecked:
#
#   P1SC    Cochlea   P1  supporting cells (Lfng-GFP)
#   P1HC    Cochlea   P1  hair cells
#   P21cSC  Cochlea   P21 supporting cells (Lfng-GFP)   <- "c" = cochlea
#   P21uSC  UTRICLE   P21 supporting cells (Lfng-GFP)   <- "u" = utricle, NOT "untreated"
#
# P21uSC is therefore a DIFFERENT ORGAN, not a second mature cochlear stage. This turns
# the P21cSC-vs-P21uSC arm into a tissue contrast, which is a stronger orthogonal
# control than two redundant ages — but it must not be described as an age comparison.
# See docs/decisions.md 2026-11-30.
MEASURED = {
    "P1SC": ["GSM4519366_P1SC_ATACseq_1.narrowPeak.gz",
             "GSM4519367_P1SC_ATACseq_2.narrowPeak.gz"],
    "P1HC": ["GSM4519349_P1HC_ATACseq_1.narrowPeak.gz",
             "GSM4519350_P1HC_ATACseq_2.narrowPeak.gz"],
    "P21cSC": ["GSM4519384_P21cSC_ATACseq_1.narrowPeak.gz",
               "GSM4519385_P21cSC_ATACseq_2.narrowPeak.gz"],
    "P21uSC": ["GSM4519388_P21uSC_ATACseq_1.narrowPeak.gz",
               "GSM4519389_P21uSC_ATACseq_2.narrowPeak.gz"],
}
# Tissue of origin per population, for reports that need to state it explicitly.
TISSUE = {"P1SC": "cochlea", "P1HC": "cochlea",
          "P21cSC": "cochlea", "P21uSC": "utricle"}
SERIES = "GSE150010"

# Analysis parameters. Fixed before the first run - see docs/ap1_analysplan.md.
BIN_SIZE = 128          # bp per analysis bin

# Window width. The analysis plan always specified "+/-500 kb around Atoh1", but the code
# ran SEQUENCE_LENGTH_100KB (131,072 bp = +/-65.5 kb). Of nine mapped Atoh1 enhancers,
# only Eh1 fell inside; both class 2 enhancers (Eh5, Eh7) lay 113 and 120 kb outside.
# 524,288 bp = +/-262 kb covers all nine. This aligns the code with the plan - the plan
# is unchanged, and no thresholds move.
WINDOW = 524_288        # AG2's SEQUENCE_LENGTH_500KB

# Margin for randomized window centers is kept FIXED and independent of WINDOW, so that
# centers do not shift when the window width changes.
RANDOM_MARGIN = 262_144
PSEUDOCOUNT = 1e-3      # for log-ratios after normalizing to mean 1
RANDOM_SEED = 20261122  # fixed seed for random windows and bootstrap
N_BOOTSTRAP = 1000

# Pre-specified genes (region set B). Coordinates from data/regions.json.
# Sox2 excluded: fetched coordinate (117 kb) is implausible and unverified.
GENES_B = ["Atoh1", "Pou4f3", "Gfi1", "Lfng"]

# Pre-specified inclusion rule: a bin is analyzed only if at least one of the two
# compared measured populations has signal > 0 there. Otherwise the log-ratio is pure noise.
MIN_MEASURED_SIGNAL = 0.0

# Canonical scoring (designspec_prereg.md section 11.1). The model is deterministic
# per device and batch split, but NOT batch-independent - cuDNN selects algorithms by
# tensor shape. A1 varied by 1.5e-2 across cuda/cpu x batch 8-512. Therefore locked,
# verified against reference_lock.json, and any run with another config aborts.
CANONICAL_DEVICE = "cuda"
CANONICAL_BATCH = 512
DELTA_JSON = DATA / "processed" / "delta.json"
