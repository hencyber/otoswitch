# Pre-Registration: Cross-Species Regenerative Supporting-Cell Cis-Grammar (`GSE273764`)

**Date:** 2026-12-04  
**Branch:** `swarm-fas4-regen-3acd1f0e`  
**Status:** Pre-registered BEFORE writing analysis code or inspecting `GSE273764` chromatin signal (Rule 4 & Rule 5).  
**Genome builds:** `danRer11` (GRCz11, *Danio rerio*) and `mm10` (GRCm38, *Mus musculus*).  
**AlphaGenome usage:** None (`contains_alphagenome_output: false`).

---

## 1. Data-Gate Verification (`GSE273764`)

NCBI GEO metadata and FTP file listings for **`GSE273764`** (*"Long-range Atoh1 enhancers maintain competency for hair cell regeneration in the inner ear"*, Tuo Shi et al., 2024, PMID `39671177`) were verified prior to pre-registration:

| Sample / Resource | Organism | Genome Build | Key Processed Files | Size | Included? |
|---|---|---|---|---:|---|
| `GSM8436609` (12 mpf adult inner ear, 10x Multiome) | *Danio rerio* | `danRer11` | `12mpf_SC_possorted_bam.bigwig`, `12mpf_HC_possorted_bam.bigwig`, `filtered_feature_bc_matrix.h5` | 77.7 MB | **Yes (primary)** |
| `GSM8436608` (14 dpf juvenile inner ear, 10x snATAC) | *Danio rerio* | `danRer11` | `14dpf_SC_possorted_bam.bigwig`, `14dpf_HC_possorted_bam.bigwig`, `filtered_peak_bc_matrix.h5` | 169.5 MB | **Yes (secondary)** |
| UCSC `danRer11.fa.gz` | *Danio rerio* | `danRer11` | Reference genome FASTA | 543.2 MB | **Yes** |
| `GSM8436610`/`GSM8436611` (adult saccule, 10x Multiome) | *Anolis carolinensis* | `AnoCar2.0v2` | Mixed `.h5` (32.4 MB) + raw fragments (2.84 GB); no SC/HC BigWigs | 2.88 GB | **Excluded** (no pre-annotated SC/HC tracks; avoids ad-hoc clustering drift per Rule 8) |

**Data-Gate Decision:** **PASS.** Total zebrafish + genome download is ~790 MB (well below the 3 GB cap; 70 GB free disk space), with explicit genome build (`danRer11`) and author-annotated pseudo-bulk ATAC BigWig tracks for both adult (12 mpf) and juvenile (14 dpf) supporting cells (SC) and hair cells (HC), plus exact CellRanger peak coordinates in the `.h5` matrices.

---

## 2. Scientific Question and Caveat

**Question:** Which transcription factor (TF) motif families—evaluated across the repository's JASPAR CORE PWM libraries (`data/motifs/` + `data/motifs_mogen/`, 34 unique PWM files representing 33 non-redundant TFs) and all 2,080 canonical 6-mers—are enriched in **regenerative adult vertebrate supporting-cell open chromatin (`GSE273764`, 12 mpf zebrafish `danRer11`)** relative to GC-matched and dinucleotide-shuffled controls, and how does that cis-regulatory grammar compare to:

1. **Mouse neonatal Class 2 enhancers (`MM_KLASS2`, `mm10`):** `data/processed/klass2_lika_toppar.bed` (`n = 4,378`), neonatal P1 SC-selective / HC-closed enhancers that decommission by P21 (`GSE150010`), and
2. **Mouse mature persistent supporting-cell enhancers (`MM_MPERSIST`, `mm10`):** distal `M_PERSIST` windows (`n = 591`, `train` split of `peak_matrix_v2.parquet`, zero windows on held-out `chr6`/`chr18`/`chr9`/`chr13`), previously shown to be enriched for nuclear-receptor (`AGGTCA`: `NR2F2`/`RORB`/`ESRRA`) and AP-1 TRE (`GACTCA`: `ATF3`) motifs and depleted for `SOX2`/`SOX9` (`docs/fas2_mogen_syntes.md`, `results/tf_mogen_20261202-143529.json`).

**Explicit Cross-Species Caveat:** Across ~450 million years of teleost–mammal divergence, non-coding enhancers rarely transfer by raw DNA sequence alignment or liftover. This analysis therefore tests **conserved TF motif grammar** (rank-order enrichment of JASPAR PWMs and canonical 6-mers over species-matched GC/dinucleotide baselines), **not** raw DNA sequence homology.

---

## 3. Peak Cohorts and Window Standardization

All regions are standardized to **300 bp cores** (`[mid - 150, mid + 150)`) centered on peak midpoints, matching the OtoSwitch enhancer design standard (Rule 11). Only canonical chromosomes are retained (`chr1`–`chr25` for `danRer11`; `chr1`–`chr19`, `chrX`, `chrY` for `mm10`), and any window out of chromosome bounds or containing `> 5%` `N` bases is excluded.

### 3.1 Zebrafish Cohorts (`danRer11`)
For both `GSM8436609` (12 mpf adult, primary) and `GSM8436608` (14 dpf juvenile, secondary):
1. Extract all CellRanger-called ATAC peak coordinates from the sample `.h5` file (`feature_type == "Peaks"` in `GSM8436609`; all peak features in `GSM8436608`).
2. Compute mean BigWig signal per peak in SC (`s_SC`) and HC (`s_HC`).
3. Normalize each track by its mean signal across all called peaks (`norm_SC = s_SC / mean(s_SC)`, `norm_HC = s_HC / mean(s_HC)`) to remove library-depth differences between SC and HC BigWigs.
4. Compute `log2FC_SC_vs_HC = log2((norm_SC + 0.1) / (norm_HC + 0.1))`.
5. Define cohorts (capped at top `5,000` peaks when larger, sorted by `log2FC` or `norm_SC`, to match mouse `klass2` scale):
   - **`ZF_12MPF_SC_SEL` (primary foreground):** `norm_SC >= 1.0` and `log2FC_SC_vs_HC >= 1.0` (≥2-fold SC-enriched over HC in adult zebrafish).
   - **`ZF_12MPF_SC_OPEN` (broad SC open chromatin):** top `5,000` peaks with `norm_SC >= 1.0` ranked by `norm_SC` (regardless of HC level).
   - **`ZF_12MPF_HC_SEL` (wrong-cell-type specificity control):** `norm_HC >= 1.0` and `log2FC_SC_vs_HC <= -1.0` (≥2-fold HC-enriched over SC in adult zebrafish).
   - **`ZF_14DPF_SC_SEL` and `ZF_14DPF_HC_SEL` (juvenile developmental comparison):** identical thresholds applied to `GSM8436608` (14 dpf).

### 3.2 Mouse Reference Cohorts (`mm10`)
- **`MM_KLASS2`:** `data/processed/klass2_lika_toppar.bed` (`n = 4,378` neonatal Class 2 enhancers, 300 bp centered cores).
- **`MM_MPERSIST`:** distal `M_PERSIST` windows (`n = 591`, `train` split of `peak_matrix_v2.parquet`, excluding held-out `chr6`/`chr18`/`chr9`/`chr13`, 300 bp centered cores), scored with the exact same 34-PWM + 2,080 canonical 6-mer pipeline for apples-to-apples comparison.

---

## 4. Motif Libraries, Scanning, and Mandatory Negative Controls (Rule 2)

- **PWM Library:** Union of `data/motifs/*.json` (9 files) and `data/motifs_mogen/*.json` (27 files; 2 shared: `GFI1_MA0038.3`, `SOX2_MA0143.5`) = **34 unique JASPAR CORE PWMs**. For rank-correlation statistics, the superseded `ATOH1_MA1467.2` is excluded so each of the **33 non-redundant TFs** contributes once (all 34 are logged in the JSON output).
- **PWM Thresholds:** Log-odds matrices with uniform 0.25 background and pseudocount 0.8 (matching `scripts/motivberoende.py` and `src/otoswitch/motifscan.py`). Primary threshold: `0.80 × max_score`; secondary sensitivity threshold: `0.70 × max_score` (to avoid zero-hit ties on long 15–18 bp dimeric PWMs, per `docs/tf_mogen_resultat.md`).
- **Canonical 6-mers:** All 2,080 canonical 6-mers via `otoswitch.kmers.counts` (presence/absence per 300 bp core).
- **Statistics:** Per-motif presence/absence (≥1 hit in 300 bp) tested via two-sided Fisher's exact test with Benjamini-Hochberg FDR correction across the 33 non-redundant PWMs (and separately across 2,080 canonical 6-mers). For cross-species correlations, smoothed `log2(OR)` uses Haldane-Anscombe `+0.5` continuity correction; raw Fisher ORs are reported alongside.
- **Three Mandatory Negative Controls (Rule 2):**
  1. **1:1 GC-matched genomic background (`GC_BG`):** Random 300 bp windows sampled from canonical chromosomes of the same genome build (`danRer11` for zebrafish, `mm10` for mouse), excluding all called ATAC peaks, matched 1:1 to foreground GC content within caliper `±0.02` (`seed = 42`). Controls for species-specific GC content (`danRer11` ~36.6% vs `mm10` ~41.7% GC).
  2. **Dinucleotide-preserving shuffled foreground (`DINUC_SHUF`):** Altschul-Erickson Eulerian-path dinucleotide shuffle of each foreground 300 bp sequence (`seed = 42`), preserving exact 1-mer and 2-mer (including CpG) frequencies.
  3. **Wrong-cell-type control (`ZF_12MPF_HC_SEL`):** Hair-cell-selective peaks from the exact same 12 mpf zebrafish inner ear library (`GSM8436609`), distinguishing SC-specific motif grammar from generic open chromatin or pan-otic accessibility.

---

## 5. Pre-Registered Criteria and Failure Scenarios (Rule 13)

### `RG0_DATA_QC` — Data Integrity and Cell-Type Purity Gate
- **Requirement:**
  1. `len(ZF_12MPF_SC_SEL) >= 200` and `len(ZF_12MPF_HC_SEL) >= 200` valid 300 bp windows on `danRer11`.
  2. GC matching achieves `|mean_GC(FG) - mean_GC(GC_BG)| <= 0.005` on every foreground/background pair.
  3. Positive biological sanity check: at least one canonical hair-cell master TF (`ATOH1_MA1467.3` or `POU4F3_MA0791.2`) is significantly enriched in `ZF_12MPF_HC_SEL` vs `ZF_12MPF_SC_SEL` (`OR > 1.20`, `BH-FDR < 0.05` at `0.80 × max`).
- **This criterion fails if** the deposited `GSM8436609` SC/HC BigWig tracks are swapped, corrupted, too sparse to yield ≥200 cell-type-selective peaks, or fail to recover canonical `ATOH1`/`POU4F3` enrichment in hair-cell-selective chromatin.

### `RG1_SC_ENRICHMENT` — Regenerative Adult Supporting-Cell Motif Grammar
- **Requirement:** In `ZF_12MPF_SC_SEL` (300 bp cores, `0.80 × max`), at least **3** of the 33 non-redundant JASPAR PWMs satisfy **all three** conditions simultaneously:
  1. `OR >= 1.30` and `BH-FDR < 0.05` vs `ZF_12MPF_GC_BG`,
  2. `OR >= 1.30` and `BH-FDR < 0.05` vs `ZF_12MPF_DINUC_SHUF`, and
  3. `OR > 1.0` vs `ZF_12MPF_HC_SEL` (SC-biased rather than HC-biased or generic open chromatin).
- **Baseline & directionality note (Rule 13 addendum):** `ZF_12MPF_SC_SEL` is constructed as `SC > HC`, so `SC_SEL` vs `HC_SEL` does not pre-determine any specific TF motif—generic open-chromatin motifs (e.g., promoter/CpG motifs) would show `OR ≈ 1.0`, whereas true SC-identity motifs show `OR > 1.0` and HC-identity motifs (`ATOH1`, `POU4F3`, `GFI1`) show `OR < 1.0`.
- **This criterion fails if** adult zebrafish SC-selective peaks show fewer than 3 JASPAR motifs enriched (`OR >= 1.30`, `FDR < 0.05`) over both GC-matched and dinucleotide-shuffled `danRer11` controls, or if all enriched motifs are equally or more enriched in `ZF_12MPF_HC_SEL` (indicating generic accessibility rather than supporting-cell grammar).

### `RG2_CROSS_SPECIES_CONCORDANCE` — Conserved TF Motif Grammar Across Zebrafish and Mouse
- **Requirement:** Across the 33 non-redundant JASPAR PWMs (using smoothed `log2(OR)` vs each species' own `GC_BG` at `0.70 × max`, with `0.80 × max` reported as sensitivity), compute Spearman rank correlations:
  - `rho_SC_K2 = spearmanr(ZF_12MPF_SC_SEL, MM_KLASS2)`
  - `rho_SC_MP = spearmanr(ZF_12MPF_SC_SEL, MM_MPERSIST)`
  - Wrong-cell-type control correlations: `rho_HC_K2 = spearmanr(ZF_12MPF_HC_SEL, MM_KLASS2)` and `rho_HC_MP = spearmanr(ZF_12MPF_HC_SEL, MM_MPERSIST)`.
  - **PASS:** `max(rho_SC_K2, rho_SC_MP) >= 0.40` with two-sided `p < 0.05` (and 1,000-permutation `p < 0.05`) **AND** for the best-matching mouse cohort `X ∈ {K2, MP}`, `rho_SC_X - rho_HC_X > 0.10` (proving cell-type-specific conservation rather than generic vertebrate ATAC / PWM-width correlation).
- **This criterion fails if** zebrafish adult SC motif enrichment ranks do not correlate with either mouse neonatal Class 2 or mouse mature `M_PERSIST` (`max(rho) < 0.40` or `p >= 0.05`), OR if zebrafish *hair-cell* peaks correlate nearly as strongly with mouse supporting-cell enhancers (`rho_SC_X - rho_HC_X <= 0.10`, showing that the correlation is driven by generic open chromatin or PWM-length bias rather than supporting-cell cis-grammar).

### `RG3_MATURE_GAP_MOTIFS` — Diagnostic of the Regenerative vs Non-Regenerative Mature Gap
- **Requirement:** Evaluate four pre-specified TF motif modules in `ZF_12MPF_SC_SEL` vs `ZF_12MPF_GC_BG` (and vs `ZF_12MPF_DINUC_SHUF`) at `0.80 × max` (plus canonical 6-mers `AGGTCA` and `GACTCA`):
  1. **SOX module:** `SOX2_MA0143.5`, `SOX9_MA0077.2`
  2. **Nuclear receptor (`AGGTCA`) module:** `NR2F2_MA1111.2`, `RORB_MA1150.2`, `ESRRA_MA0592.4`, 6-mer `AGGTCA`
  3. **AP-1 TRE (`GACTCA`) module:** `ATF3_MA1988.2`, 6-mer `GACTCA`
  4. **Notch / bHLH-repressor module:** `HES1_MA1099.3`, `HEY1_MA0823.1`
- **PASS:** At least one module member is significantly enriched in `ZF_12MPF_SC_SEL` (`OR >= 1.30`, `BH-FDR < 0.05` against both `GC_BG` and `DINUC_SHUF`) **AND** exhibits a clear quantitative divergence from mouse `MM_MPERSIST` (vs `MM_MPERSIST_GC_BG`) of `|log2(OR_ZF_12MPF) - log2(OR_MM_MPERSIST)| >= 0.50` (a ≥1.41-fold difference in enrichment odds ratio between regenerative adult zebrafish SCs and non-regenerative mature mouse SCs).
- **This criterion fails if** none of the four pre-specified modules is significantly enriched over GC-matched and dinucleotide-shuffled controls in adult zebrafish SCs, OR if all enriched modules have nearly identical enrichment in zebrafish adult SCs and mouse `M_PERSIST` (`|Δlog2(OR)| < 0.50`), providing no motif-level signature distinguishing regenerative adult SCs from non-regenerative mature mouse SCs.

---

## 6. Compute and Reproducibility (Rules 10, 14, 15)

- Raw downloads are stored under gitignored `data/raw/GSE273764/` with a SHA256 manifest (`data/raw/GSE273764/sha256_manifest.json`) and are never committed.
- PWM scanning uses `otoswitch.motifscan.scan` (vectorized PyTorch `conv1d`, verified bit-identical to `motivberoende.find_hits`), with device selection (`cuda` vs `cpu`) benchmarked and recorded in the provenance JSON (Rule 14).
- All tests in `tests/test_regen_grammar.py` are strictly hermetic using synthetic `tmp_path` fixtures and verified in a data-free `git ls-files | tar` tree (Rule 15).
- Output provenance JSON is saved to `results/regen_grammar_<timestamp>.json` containing `git_commit`, `timestamp_utc`, explicit `genome_builds` (`danRer11`, `mm10`), `contains_alphagenome_output: false`, SHA256 hashes of downloaded inputs, all control arms, and all criterion outcomes.
