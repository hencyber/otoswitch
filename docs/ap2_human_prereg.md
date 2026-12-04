# AP2: Human Cochlear Cross-Species Transfer (`E-MTAB-16331`) — Pre-Registration

**Status:** Pre-registered before writing analysis code or inspecting human ATAC differential counts (Rule 4, `METHODOLOGY.md`).
**Date:** 2026-12-04
**Genome build:** `GRCh38` (`hg38`, UCSC `hg38.fa` matching Cell Ranger ARC v2.0.0 `GRCh38` peak coordinates in `E-MTAB-16331`).
**AlphaGenome output used:** None (`contains_alphagenome_output: false`).

---

## 1. Scientific Question

> Does our mouse-trained 1 kb `planb` dilated CNN ensemble — trained exclusively on mouse (`mm10`) bulk cochlear ATAC-seq (`GSE150010`: P1SC, P1HC, P21cSC, P21uSC) with zero human training data and zero AlphaGenome output — transfer **zero-shot** to predict **human fetal cochlear Supporting Cell (SC) vs Hair Cell (HC) chromatin accessibility** (`GRCh38`, `E-MTAB-16331`, PCW 11/14/16)?

## 2. Explicit Binding Caveat (Developmental Stage)

`E-MTAB-16331` profiles human **fetal** cochleae at **11, 14, and 16 post-conceptual weeks (PCW)**.
PCW 11–16 is a **fetal, developmentally permissive** stage — it is **NOT** adult human cochlea.
Accordingly:
- This experiment tests **cross-species human sequence-grammar transfer** (mouse P1 SC vs HC sequence logic transferred to human fetal SC vs HC chromatin accessibility).
- This experiment does **NOT** test mature adult human epigenetic lock-in, adult class-2 enhancer decommissioning, or adult human AAV enhancer activity. Any positive result establishes conservation of the fetal/permissive SC-vs-HC regulatory code across ~90 Myr of mammalian divergence, not adult human efficacy.

---

## 3. Data-Gate Summary (Phase 1 — Verified)

EMBL-EBI BioStudies API (`https://www.ebi.ac.uk/biostudies/api/v1/studies/E-MTAB-16331`) confirms that `E-MTAB-16331` (*"A Human Fetal Cochlear Cell Atlas Reveals a Regulatory Blueprint for Spatial Patterning - sn-Multiome"*, 10x Genomics Chromium Next GEM Single Cell Multiome ATAC + Gene Expression, Cell Ranger ARC v2.0.0, `GRCh38`) provides three publicly downloadable processed `.h5` matrices totaling **350.8 MB**:

| File | Size (bytes) | Modality | Genome Build |
|---|---:|---|---|
| `PCW11_matrix.h5` | 164,336,150 | Paired snRNA-seq + snATAC-seq | `GRCh38` |
| `PCW14_matrix.h5` | 55,724,378 | Paired snRNA-seq + snATAC-seq | `GRCh38` |
| `PCW16_matrix.h5` | 130,744,024 | Paired snRNA-seq + snATAC-seq | `GRCh38` |

Schema inspection of `PCW14_matrix.h5` (strictly HDF5 structure and RNA marker gene counts; zero ATAC differential counts inspected) confirmed:
- 10,081 nuclei, 36,601 `Gene Expression` features, 47,791 `Peaks` (`GRCh38`, e.g. `chr1:9778-10680`).
- Canonical cochlear HC markers present in RNA: `ATOH1` (200 cells), `POU4F3` (121), `MYO7A` (227), `OTOF` (129), `GFI1` (72).
- Canonical cochlear SC/epithelial markers present in RNA: `SOX2` (1,651), `FGFR3` (749), `OTOG` (1,521), `TECTA` (1,706), `LFNG` (305), `HES1` (1,484), `HES5` (502), `GJB2` (1,121), `GJB6` (1,057), `EPCAM` (2,092).

Data-Gate status: **PASS**.

---

## 4. Model Specification (Locked)

We evaluate the three-seed ensemble of the mouse-trained 1 kb `planb` `SmallCNN` (`scripts/train_planb.py`, 0.97 M parameters, trained on `mm10` `GSE150010` excluding held-out `chr6`/`chr18`):
1. `results/planb/model_best.pt` (seed `20261122`)
2. `results/planb/seed20261123/model_best.pt` (seed `20261123`)
3. `results/planb/seed20261124/model_best.pt` (seed `20261124`)

For every 1,000 bp `GRCh38` window:
- Each checkpoint predicts both forward and reverse-complement strands; the two strands are averaged in `log1p` model output space, then transformed back to linear accessibility via `expm1(clip(y, 0, None))`.
- The ensemble prediction is the arithmetic mean across the 3 seeds in linear space for each of the 4 mouse populations (`P1SC`, `P1HC`, `P21cSC`, `P21uSC`).
- Primary predicted contrast: `pred_sc_vs_hc = log_ratio(p_P1SC, p_P1HC)` using `otoswitch.metrics.log_ratio` (mean-1 normalization + `PSEUDOCOUNT = 0.1`).

---

## 5. Zero-Leakage Cell-Type Annotation & Consensus Peak Construction (Rule 5 & Rule 8)

All cell-type assignments are derived **exclusively from the snRNA-seq modality**. The snATAC-seq modality is never inspected during QC, clustering, or SC/HC cluster selection.

### 5.1 Per-Timepoint RNA-Only Annotation
For each timepoint (`PCW11`, `PCW14`, `PCW16`) independently:
1. Filter nuclei: `n_genes_by_counts >= 200` and `total_rna_counts >= 500`.
2. Normalize total RNA counts per nucleus to `1e4` and apply `log1p`.
3. Select top 2,000 highly variable genes (Seurat flavor), compute 30 PCs, kNN graph (`n_neighbors=15`), and Leiden clustering (`resolution=1.0`, `random_state=20261122`).
4. For each Leiden cluster, compute mean `log1p` expression of:
   - `HC_MARKERS = ["ATOH1", "POU4F3", "MYO7A", "OTOF", "GFI1"]` (`hc_score` = mean across present genes)
   - `SC_MARKERS = ["SOX2", "FGFR3", "OTOG", "TECTA", "LFNG", "HES1", "HES5", "GJB2", "GJB6"]` (`sc_score` = mean across present genes)
   - `EPCAM` (sensory/cochlear epithelial gate)
5. Deterministic cluster classification:
   - **HC cluster**: `hc_score >= 0.30` AND at least 2 genes in `HC_MARKERS` have cluster mean `>= 0.20` AND `hc_score > sc_score`.
   - **SC cluster**: NOT an HC cluster, AND `EPCAM >= 0.20`, AND `SOX2 >= 0.30`, AND `sc_score >= 0.35`, AND `hc_score < 0.15`.
6. Minimum cell-count gate per timepoint: `n_HC >= 30` and `n_SC >= 100`. Timepoints failing this gate are logged and excluded from pooled consensus.
7. **Sensitivity check (cluster-free marker-gated nuclei)**: Independently verify transfer on nuclei selected purely by single-cell RNA markers (HC: `>= 2` HC markers with UMI `> 0` and `FGFR3 == 0` and `TECTA == 0`; SC: `EPCAM > 0`, `SOX2 > 0`, `(FGFR3 > 0 | TECTA > 0 | OTOG > 0)`, and zero UMI across all 5 `HC_MARKERS`).

### 5.2 Consensus `GRCh38` Peaks and Ground Truth
1. Retain peaks on standard chromosomes `chr1`–`chr22` and `chrX` (exclude `chrY`, `chrM`, unplaced/alt contigs).
2. For each passing timepoint, compute pseudobulk ATAC counts and CPM (`1e6 * count / total_counts_in_peaks`) for SC and HC nuclei.
3. **Primary peak set (merged non-overlapping consensus across passing timepoints)**:
   - Merge overlapping peak intervals across passing timepoints into non-overlapping `GRCh38` consensus intervals; map each timepoint's peak counts to its containing consensus interval and sum SC and HC counts across passing timepoints, then convert to pooled SC CPM and HC CPM.
   - Center a 1,000 bp window on each consensus peak midpoint (`mid = (start + end) // 2`, `[mid - 500, mid + 500)`). Exclude windows extending beyond chromosome bounds or containing `> 10%` `N` bases.
   - **Symmetric inclusion filter**: retain consensus peaks with `(sc_total_count + hc_total_count) >= 10` (filters peaks silent in both sensory lineages without biasing direction toward SC or HC).
   - Ground truth contrast: `meas_sc_vs_hc = log_ratio(sc_cpm, hc_cpm)` using `otoswitch.metrics.log_ratio`.
4. **Secondary replication**: Also report `H1_TRANSFER` and `H2_CONTROLS` independently on each passing timepoint (`PCW11`, `PCW14`, `PCW16`) using that timepoint's native Cell Ranger ARC peaks (`(sc_count + hc_count) >= 5`).

---

## 6. Pre-Registered Criteria (Rule 13)

All confidence intervals use 1,000 bootstrap resamples of peaks (`seed = 20261122`).

### `H1_TRANSFER`: Zero-Shot Cross-Species Directional Transfer
- **Metric**: Spearman $\rho$ between `planb` ensemble predicted `log_ratio(p_P1SC, p_P1HC)` and measured human fetal `log_ratio(sc_cpm, hc_cpm)` on the `GRCh38` consensus peak set.
- **Pass threshold**: $\rho \ge 0.20$ **AND** 95% bootstrap CI lower bound $> 0.15$.
- **Biological justification**: On held-out mouse chromosomes (`mm10` chr6/chr18, bulk FACS ATAC), `planb` achieves $\rho = 0.408$. Cross-species transfer across ~90 Myr of sequence divergence onto sparser snATAC pseudobulk is expected to attenuate correlation; $\rho \ge 0.20$ captures roughly half of within-species transfer and represents a clear, non-trivial conserved regulatory code.
- **Baseline / direction check (Rule 13 Addendum)**: The consensus peak filter (`sc_total_count + hc_total_count >= 10`) is completely symmetric between SC and HC and does not predetermine the sign of `log2(SC / HC)`.
- **This criterion fails if...** mouse-trained sequence weights fail to generalize to human cochlear enhancers (e.g., due to cis-regulatory motif turnover or snATAC sparsity drowning out cell-type specificity), resulting in $\rho < 0.20$ or a 95% CI lower bound $\le 0.15$.

### `H2_CONTROLS`: Specificity Over All Four Mandatory Negative Controls (Rule 2)
- **Control arms**:
  1. `control_naive_mean`: `norm(p_P1SC + p_P1HC)` (rules out generic open chromatin).
  2. `control_wrong_contrast`: `log_ratio(p_P21cSC, p_P21uSC)` (rules out non-SC/HC inner-ear contrast).
  3. `control_gc_content`: GC fraction of the 1,000 bp `GRCh38` window (rules out trivial nucleotide composition).
  4. `control_permuted_labels`: main prediction vs randomly permuted human `log_ratio(sc_cpm, hc_cpm)` (rules out pipeline/ranking artifacts).
- **Pass threshold**: Paired bootstrap (1,000 resamples over identical peak indices) of $\Delta\rho = \rho_{\text{main}} - |\rho_{\text{control}}|$ has **95% CI lower bound $> 0$** against **all four** control arms.
- **Biological justification**: In mouse AP1 (Test 4 and Plan B), general chromatin openness (`naive_mean`) alone reached $\rho = 0.335$ against SC/HC differences. A cross-species transfer claim is scientifically invalid unless the predicted SC-vs-HC contrast beats generic accessibility, wrong ear contrast, GC content, and permuted labels on the exact same human peaks.
- **This criterion fails if...** the correlation observed in `H1_TRANSFER` is explained by promoter/CpG openness, GC content, or generic inner-ear accessibility rather than SC-vs-HC specificity, causing the paired-bootstrap 95% CI of $\rho_{\text{main}} - |\rho_{\text{control}}|$ to touch or cross zero for any of the four controls.

### `H3_MOTIF_CONSERVATION`: Conserved Cochlear TF Motif Grammar in Human Peaks
- **Method**: Scan the 1,000 bp `GRCh38` consensus windows using `otoswitch.motifscan.scan` at `0.80 * max_score` with the repository's JASPAR CORE PWMs:
  - **SOX (SC-expected)**: `SOX2` (`data/motifs/SOX2_MA0143.5.json`), `SOX9` (`data/motifs_mogen/SOX9_MA0077.2.json`)
  - **NR (SC-expected)**: `NR2F1` (`data/motifs_mogen/NR2F1_MA1538.1.json`), `NR2F2` (`data/motifs_mogen/NR2F2_MA1111.2.json`), `ESRRB` (`data/motifs_mogen/ESRRB_MA0141.4.json`)
  - **AP-1 (tracked, fetal vs mature diagnostic)**: `FOS::JUN` (`data/motifs_mogen/FOS__JUN_MA1126.2.json`), `JUNB` (`data/motifs_mogen/JUNB_MA1140.3.json`)
  - **ATOH1 / HC (HC-expected)**: `ATOH1` (`data/motifs/ATOH1_MA1467.3.json`), plus secondary `POU4F3` (`data/motifs/POU4F3_MA0791.2.json`)
- **Comparison**: Top 10% SC-biased consensus peaks (`meas_sc_vs_hc >= p90`) vs top 10% HC-biased consensus peaks (`meas_sc_vs_hc <= p10`), using two-sided Fisher's exact test on motif presence (`>= 1` hit) with Benjamini-Hochberg FDR across all 9 tested motifs. Odds ratio `OR > 1` indicates SC enrichment; `OR < 1` indicates HC enrichment.
- **Pass threshold**: Both core lineage axes are conserved in human fetal peaks:
  1. At least one SOX motif (`SOX2` or `SOX9`) is enriched in SC-biased vs HC-biased peaks (`OR > 1.2`, FDR `< 0.01`), **AND**
  2. `ATOH1` is enriched in HC-biased vs SC-biased peaks (`OR < 0.83`, FDR `< 0.01`).
  - NR (`NR2F1`, `NR2F2`, `ESRRB`), AP-1 (`FOS::JUN`, `JUNB`), and `POU4F3` are reported alongside their exact ORs, FDRs, and Spearman correlations with `planb` predicted `log2(P1SC/P1HC)` on human peaks.
- **Biological justification**: SOX2/SOX9 and ATOH1 are the foundational opposing lineage determinants of cochlear supporting cells vs hair cells. If human fetal SC-vs-HC peaks are biologically authentic and share sequence grammar with mouse, SOX motifs must enrich in SC peaks and ATOH1 in HC peaks. AP-1 and NR enrichments additionally test whether adult-maturation TF motifs are already active in fetal PCW 11–16 SC or emerge later.
- **This criterion fails if...** human fetal SC-biased and HC-biased peaks fail to show conserved SOX enrichment in SC (`OR <= 1.2` or FDR `>= 0.01`) or ATOH1 enrichment in HC (`OR >= 0.83` or FDR `>= 0.01`), which would indicate either failed cell-type annotation or divergent human fetal motif usage.

---

## 7. Overall Verdict Rule

- **PASS**: `H1_TRANSFER`, `H2_CONTROLS`, and `H3_MOTIF_CONSERVATION` all pass.
- **PARTIAL**: `H3_MOTIF_CONSERVATION` passes (human peaks are biologically authentic) but `H1_TRANSFER` or `H2_CONTROLS` fails (mouse CNN does not transfer specifically enough).
- **FAIL**: `H1_TRANSFER` and `H3_MOTIF_CONSERVATION` fail.

No thresholds, marker sets, or inclusion filters may be modified after inspecting ATAC outcomes. Any exploratory follow-up will be explicitly labeled post-hoc.
