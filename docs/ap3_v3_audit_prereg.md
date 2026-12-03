# Pre-Registration: Audit of AP3 v3 (P21cSC and Sub-Threshold SOX2) and Biological Mapping of Persistent Mature Cochlear Supporting-Cell Enhancers

> *English translation of the original Swedish pre-registration (original timestamped commit preserved in git history). No thresholds, numbers, or criteria were modified.*

**Written:** 2026-12-02, prior to all production code and execution. **Committed separately prior to scripts and results (Rule 4).**
**Genome build:** `mm10` (`GRCm38`, `otoswitch.config.GENOME_BUILD`).
**Data-leakage rule (Rule 5):** Part 2 may ONLY touch `split == "train"` in `data/processed/peak_matrix_v2.parquet`. Chromosomes `chr6` (*Atoh1*) and `chr18` (*Pou4f3*), as well as the validation chromosomes `chr9` and `chr13`, are 100% excluded in Part 2 (hard `assert` in code).

---

## 1. Scientific Background and Objective

AP3 v3 (`results/ap3/urval_vatlabb_20261130-194343.csv`, 30 wet-lab candidates stratified across `n_sox ∈ {1, 2, 3}`; `results/ap3/godkanda_20261130-194323.csv`, 285 approved) was generated and filtered using the `SmallCNN` oracle (`results/planb/model_best.pt`, `POPS = ["P1SC", "P1HC", "P21cSC", "P21uSC"]`) on three target axes:

- `A1 = log2((P1SC + 0.01) / (P1HC + 0.01))` (neonatal SC-vs-HC selectivity),
- `A3` (separate exclusivity model P1SC vs P1HC),
- `A5 = P21uSC` (ceiling against *utricle* P21 SC),
- `ΔSOX` and `n_sox ∈ {1, 2, 3}` computed at the motif threshold `0.80 × max` for `SOX2_MA0143.5`.

Two critical blind spots remain in AP3 v3:

1. **Mature cochlear supporting cell (`P21cSC`) was never evaluated.** `P21cSC` is one of the oracle's four outputs, yet was included in neither the objective function nor filters D1–D9. A sequence optimized solely for high `P1SC/P1HC` selectivity and low `P21uSC` may have collapsed into a *neonatal, transient* program that closes by P21 — and thus be dead on arrival for adult or mature cochlear gene therapy (Rule 11).
2. **Sub-threshold SOX2 smuggling below `0.80 × max`.** The generator constrained `n_sox` at `0.80 × max` (`D9a: 1–3`). If the search instead packs degenerate SOX2 binding sites into `[0.65, 0.80) × max`, it circumvents `D9a` (copy number) and leaves part of `A1` unablated after `0.80` ablation.

In addition to auditing AP3 v3, Part 2 maps the natural sequence and chromatin grammar of **persistent mature cochlear SC enhancers** (`M_PERSIST`) compared with **neonatal transient SC enhancers** (`M_TRANSIENT`) on independent data (`train` chromosomes only).

---

## 2. Part 1 — Quantitative Audit of AP3 v3

### 2.1 Canonical Four-Channel Recomputation (`P1SC`, `P1HC`, `P21cSC`, `P21uSC`)

- **Model & embedding:** `results/planb/model_best.pt` (`SmallCNN`, `POPS = ["P1SC", "P1HC", "P21cSC", "P21uSC"]`), evaluated on `CANONICAL_DEVICE = "cuda"` and `CANONICAL_BATCH = 512` (`otoswitch.config`). All 300 bp cores are centrally embedded in the locked `chr19` flank (`fast_neutral`, `FULL = 1000`, `CORE = 300`, `neutral_flank` with `RANDOM_SEED = 20261122`, verified against `flank_sha256` in `reference_lock.json`).
- **Scale:** `expm1(clip(raw, 0, None))` per channel (same scale as `designref.py` and `generera.py`). In addition, `log2((P21cSC + 0.01) / (P21uSC + 0.01))` and `log2((P21cSC + 0.01) / (P1HC + 0.01))` are reported.
- **Cohorts scored identically (300 bp in fixed neutral flank):**
  1. The **30 wet-lab candidates** (`results/ap3/urval_vatlabb_20261130-194343.csv`, overall and per `stratum ∈ {1, 2, 3}`).
  2. All **285 approved candidates** (`results/ap3/godkanda_20261130-194323.csv`, overall and per `n_sox ∈ {1, 2, 3}`).
  3. The **4,378 natural Class 2 cores** (`data/processed/klass2_lika_toppar.bed` / `designref_cores.parquet`).
  4. **Natural `P21cSC`-selective cores:** Central 300 bp from all `M_PERSIST` windows defined in Part 2 (`split == "train"`, `chr6`/`chr18` excluded). Their median `P21cSC` on the `expm1` scale constitutes the **natural mature median**.
  5. **Sequence baselines (Rule 2):** GC-matched random sequences (`K-slump`) and dinucleotide-shuffled copies (`K-blandad`) of the 30 wet-lab candidates (using `dinuc_shuffle`, `n = 300`, `10` per candidate) to separate genuine sequence signal from background level.
- **Reported metrics:**
  - Median, p25, p75, mean, and SD for all four channels per cohort.
  - Fraction of candidates (of 30 and of 285) with `P21cSC < P21uSC`.
  - Fraction of candidates (of 30 and of 285) with `P21cSC` below the natural mature median (`median(P21cSC | M_PERSIST)`), and fraction below `median(P21cSC | klass 2)`.
  - Mann-Whitney U and bootstrap 95% CI (`N_BOOTSTRAP = 1000`) for the difference in `P21cSC` vs `M_PERSIST` and vs Class 2.

### 2.2 Sub-Threshold SOX2 Smuggling (`SOX2_MA0143.5`)

- **Motif & scoring:** `data/motifs/SOX2_MA0143.5.json` with `pwm_logodds` (`motivberoende.py`) and `motifscan.scan` (`device="cpu"`).
- **Threshold sweep:** `frac ∈ {0.85, 0.80, 0.75, 0.70, 0.65, 0.60}` × `max_score`, where `max_score = float(lo_sox.max(axis=0).sum())`.
- **Stratum-matched comparison (`h80 ∈ {1, 2, 3}`):**
  - For the 30 wet-lab candidates, all 285 approved candidates, and the 4,378 natural Class 2 cores, the number of SOX2 hits per sequence is computed at each threshold, stratified by copy number at `0.80 × max` (`h80 = 1, 2, 3`).
  - **Extra sub-threshold hits in `[0.65, 0.80) × max`:** A sequence is classified as carrying a sub-threshold hit if `n_hits(0.65) > n_hits(0.80)` (equivalent to at least one hit position satisfying `0.65 × max ≤ score < 0.80 × max`, after deduplication across strands per coordinate).
  - **Statistical test:** Two-sided Fisher's exact test (and odds ratio) per stratum `h80 ∈ {1, 2, 3}` and pooled/Cochran-Mantel-Haenszel between AP3 candidates (285 and 30, respectively) and natural Class 2 cores with the same `h80` copy number. As an additional sequence control, candidates are also compared against dinucleotide-shuffled copies with the same `h80` copy number.
- **Causal ablation of `[0.65, 0.80) × max`:**
  - For each sequence (30 wet-lab candidates, 285 approved, and natural Class 2 cores with `h80 ∈ {1, 2, 3}`), compute:
    - `A1_wt`: original `A1`.
    - `A1_abl80` (and `dSOX_80 = A1_wt - A1_abl80`): after ablating all SOX2 hits `≥ 0.80 × max` across `N_ABL = 5` deterministic `dinuc_fill` draws per sequence (identical to `designref.py`).
    - `A1_abl65` (and `dSOX_65 = A1_wt - A1_abl65`): after ablating all SOX2 hits `≥ 0.65 × max` across `N_ABL = 5` deterministic draws.
    - **Drop in residual `A1`:** `d_rest_A1 = A1_abl80 - A1_abl65 = dSOX_65 - dSOX_80`, plus fractional drop `(A1_abl80 - A1_abl65) / max(A1_abl80, 1e-6)` for sequences having extra hits in `[0.65, 0.80)`.
  - **Mandatory random ablation as control arm (Rule 2):** For each sequence with extra `[0.65, 0.80)` hits, an equal number of extra bases are ablated at random positions outside all SOX2 `0.65` hits (on top of the `0.80` ablation, across `N_ABL = 5` draws), yielding `d_rest_slump`. The difference `d_rest_A1 - d_rest_slump` is tested with paired Wilcoxon signed-rank and paired bootstrap (95% CI) to rule out that the drop merely reflects the number of altered bases.

---

## 3. Part 2 — Biological Mapping of Persistent Mature Cochlear SC Enhancers

### 3.1 Strict Train Isolation and Distal Filtering

- **Source:** `data/processed/peak_matrix_v2.parquet` (1,000 bp consensus windows in `mm10`).
- **Hard leakage barrier:** Filter directly on `split == "train"`. Then execute an unconditional `assert` that no rows belong to `chr6`, `chr18`, `chr9`, or `chr13` (and specifically zero `chr6`/`chr18` windows).
- **Distal filtering:** Load all transcript TSSs (strand-aware: `txStart` on `+`, `txEnd` on `-`, canonical chromosomes without `_`) from `data/raw/ucsc_mm10/ncbiRefSeqCurated.txt.gz`. Retain only windows where the distance from the nearest TSS to the entire window `[start, end)` is `> 2,000 bp` (i.e., no TSS lies in `[start - 2000, end + 2000]`).

### 3.2 Set Definitions on `train`

Reproducibly open in both replicates means that the 1,000 bp window `[start, end)` overlaps at least one called peak with `signalValue >= 2.0` (`MIN_SIGNAL` in `build_peak_matrix_v2.py`) in **both** replicate 1 and replicate 2:

- **`M_PERSIST`** (persistent/mature cochlear SC-selective distal enhancers):
  1. Reproducibly open in both `P21cSC` replicates (`GSM4519384_P21cSC_ATACseq_1.narrowPeak.gz` and `GSM4519385_P21cSC_ATACseq_2.narrowPeak.gz`).
  2. `P21cSC > 2.0` in `peak_matrix_v2.parquet`.
  3. `P1HC == 0.0`.
  4. `P21uSC < 0.5`.
  5. `log2((P21cSC + 1e-3) / (P21uSC + 1e-3)) > 1.0`.
  6. `BRAIN_P0_ATAC == 0.0` and `BRAIN_P0_H3K27ac == 0.0`.

- **`M_TRANSIENT`** (neonatal, transient cochlear SC enhancers):
  1. Reproducibly open in both `P1SC` replicates (`GSM4519366_P1SC_ATACseq_1.narrowPeak.gz` and `GSM4519367_P1SC_ATACseq_2.narrowPeak.gz`).
  2. `P1SC > 2.0` in `peak_matrix_v2.parquet`.
  3. `P1HC == 0.0`.
  4. Closed by P21: `P21cSC < 0.2`.

- **Control arms in Part 2 (Rule 2):**
  1. **GC-matched `M_TRANSIENT`:** For each `M_PERSIST` window, draw a unique `M_TRANSIENT` window without replacement within `|GC_persist - GC_transient| <= 0.02` (nearest available GC neighbor in case of ties; fixed seed `20261122`).
  2. **Unmatched `M_TRANSIENT`:** The entire `M_TRANSIENT` set (reported in parallel to expose GC confounding).
  3. **GC-matched distal random control:** Distal 1,000 bp windows on the same `train` chromosomes (excl. `chr6`/`chr18`/`chr9`/`chr13`, > 2 kb from all TSSs, < 10% N, not overlapping `M_PERSIST` or `M_TRANSIENT`), GC-matched 1:1 within `±0.02` against `M_PERSIST`.

### 3.3 The Four Comparison Axes

1. **JASPAR motifs (all 9 files in `data/motifs/`) & unbiased 6-mer enrichment:**
   - All 9 motif JSON files (`ATOH1_MA1467.2`, `ATOH1_MA1467.3`, `GFI1_MA0038.3`, `HES1_MA1099.3`, `HEY1_MA0823.1`, `IKZF2_MA2326.1`, `POU4F3_MA0791.2`, `SOX2_MA0143.5`, `TBX2_MA0688.2`) are scanned with `motifscan.scan` across the full 1,000 bp window and central 300 bp at `0.80 × max` and `0.65 × max`. Comparison of `M_PERSIST` vs GC-matched `M_TRANSIENT` (plus unmatched `M_TRANSIENT` and GC-matched random control) using Fisher's exact test (fraction with ≥ 1 hit), Mann-Whitney U (hit count), and Benjamini-Hochberg FDR.
   - **Unbiased 6-mer enrichment:** All `2,080` canonical (reverse-complement-collapsed) 6-mers are counted for occurrence per sequence (binary presence and total count) in both 1,000 bp and central 300 bp. Enrichment in `M_PERSIST` vs GC-matched `M_TRANSIENT` is tested with two-sided Fisher's exact test + BH-FDR (`q < 0.05`), plus permutation p-value (`1,000` label permutations) for the 10 strongest 6-mers.
2. **Histone marks in `data/raw/GSE150010_histones/`:**
   - Genome-normalized signal using `otoswitch.maturity.region_score` (max `signalValue` per 100 bp bin divided by the replicate's genome-wide mean, replicate mean) for:
     - `P21cSC_H3K4me1` vs `P21uSC_H3K4me1` (and `log2((P21cSC_H3K4me1 + 0.01)/(P21uSC_H3K4me1 + 0.01))`)
     - `P1SC_H3K27ac` vs `P1HC_H3K27ac`
     - `P1HC_H3K27me3` (and `P1SC_H3K27me3`)
     - Plus `P1SC_H3K4me1` and `P6SC_H3K4me1` as maturation context.
   - Comparison against GC-matched `M_TRANSIENT`, unmatched `M_TRANSIENT`, and random control with Mann-Whitney U and bootstrap 95% CI for the median difference.
3. **Independent P1→P8→P21 H3K4me1 `bigWig` retention and DMR overlap in Nguyen et al. (`GSE224563`):**
   - `bigWig` means for `P1SC`, `P8SC`, `P21SC` (and `P1HC` as control) scaled by each file's genome-wide `sumData / nBasesCovered` (identical to `Ext` in `scripts/replikering_h3k4me1.py`). Retention is measured as `log2((P21SC + 0.01) / (P1SC + 0.01))` (positive = retained/increasing H3K4me1 at P21) and `log2((P8SC + 0.01) / (P1SC + 0.01))`.
   - Overlap against all four DMR sets in `data/raw/GSE224563_dmr/` (`DMR_de_novo_SC-specific`, `DMR_de_novo_HC-specific`, `DMR_de_novo_common`, `DMR_pre-established`), tested against GC-matched `M_TRANSIENT` and GC-matched random control with Fisher's exact test.
4. **Nearest genes:**
   - For each window in `M_PERSIST` and `M_TRANSIENT`, identify the nearest RefSeq TSS (`name2` and distance in bp). Report the distance distribution (median, IQR) as well as the 25 most frequent nearest genes for `M_PERSIST` and `M_TRANSIENT` respectively, and the number of distinct genes.

---

## 4. Pre-Registered Criteria (with Failure Scenarios per Rule 13)

### `A1_P21_KOLLAPS` (Part 1 — P21cSC Collapse in AP3 v3)
- **Requirement (verification of the collapse hypothesis):** Among the 30 wet-lab candidates, `> 50%` have lower predicted `P21cSC` than `P21uSC` (`P21cSC < P21uSC`, one-sided exact binomial test `p < 0.05`) AND `> 50%` have lower `P21cSC` than the natural mature median (`median(P21cSC | M_PERSIST)`, one-sided binomial test `p < 0.05`), with the same direction in the 285 approved candidates.
- *This criterion fails if* the AP3 v3 candidates actually retain high `P21cSC` activity (≥ natural mature median and ≥ `P21uSC`). Biological reason: in that case, the D5 ceiling on `P21uSC` and selection on neonatal `P1SC/P1HC` are already sufficient to preserve mature cochlear accessibility, and the problem is limited to *P21uSC vs P21cSC* divergence in isolated constructs rather than a systematic neonatal collapse.

### `A2_SOX_SMUGGLING` (Part 1 — Sub-Threshold SOX2 Smuggling Below 0.80 × max)
- **Requirement:** The AP3 v3 candidates (285 approved) have a significantly higher fraction of sequences with extra SOX2 hits in `[0.65, 0.80) × max` than natural Class 2 cores with the same `h80` copy number (Fisher's exact test `p < 0.01` and OR `> 2.0` in at least two of three strata, or Cochran-Mantel-Haenszel `p < 0.01`), AND ablation of `[0.65, 0.80)` hits reduces residual `A1` significantly more than length-matched random ablation (`d_rest_A1 > d_rest_slump`, paired Wilcoxon `p < 0.01`).
- *This criterion fails if* either (a) the fraction of `[0.65, 0.80)` hits does not exceed natural cores with the same `h80` copy number — then D9a (the `0.80` threshold) was not a circumvented barrier but merely natural background frequency — or (b) ablation of the `[0.65, 0.80)` hits does not reduce residual `A1` more than an equal number of random bases — then the model does not read these weak sites causally anyway and they are functionally silent byproducts.

### `B1_MOTIV_SIGNATUR` (Part 2 — Sequence Grammar for M_PERSIST vs M_TRANSIENT)
- **Requirement:** At least one of the 9 JASPAR motifs or at least one canonical 6-mer is significantly enriched or depleted in `M_PERSIST` compared with **GC-matched `M_TRANSIENT`** at BH-FDR `q < 0.05` (and shows the same directional consistency against the GC-matched random control).
- *This criterion fails if* all motif and 6-mer differences vanish once `M_TRANSIENT` is GC-matched to `M_PERSIST`. Biological reason: ATAC peaks with different age profiles can differ strongly in GC content (e.g., CpG-rich vs AT-rich distal enhancers); without GC matching, any GC-driven sequence difference would be mistaken for transcription-factor grammar, and if no difference remains after GC matching, `M_PERSIST` has no demonstrable local sequence signature at the 300–1,000 bp scale.

### `B2_NGUYEN_RETENTION` (Part 2 — Independent External Epigenetic Retention)
- **Requirement:** On `train` chromosomes (zero `chr6`/`chr18`), `M_PERSIST` exhibits higher H3K4me1 retention in Nguyen et al. (`GSE224563`, `log2((P21SC + 0.01)/(P1SC + 0.01))`) than GC-matched `M_TRANSIENT` (one-sided Mann-Whitney U `p < 0.01`) AND higher overlap with at least one of the external SC-relevant DMR sets (`DMR_de_novo_SC-specific` or `DMR_pre-established`, Fisher's exact test `p < 0.01`).
- *This criterion fails if* the windows that are `P21cSC`-open in GSE150010 ATAC do not retain higher H3K4me1 or DMR overlap in Nguyen et al. (`GSE224563`) than neonatal transient `M_TRANSIENT` peaks. Biological reason: because `M_PERSIST` is defined solely from GSE150010 ATAC, biased selection against a batch-specific artifact in GSE150010 could produce falsely "persistent" peaks; if they do not replicate as H3K4me1-retained or DMR-enriched in a completely independent study, there is no cross-dataset-stable mature enhancer population from which to learn new design grammar.
