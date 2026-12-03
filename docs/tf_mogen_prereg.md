# Pre-registration: Triangulation of Mature Cochlear Supporting-Cell Transcription Factors (`M_PERSIST` on `train`)

> *English translation of the original Swedish pre-registration (original timestamped commit preserved in git history). No thresholds, numbers, or criteria were modified.*

**Written:** 2026-12-02, before motif retrieval, script code, and execution. **Committed separately before code and results (Rule 4).**
**Genome build:** `mm10` (`GRCm38`, `otoswitch.config.GENOME_BUILD`).
**Data-leakage rule (Rule 5):** Layer 1 uses SOLELY `split == "train"` in `data/processed/peak_matrix_v2.parquet`. Chromosomes `chr6` (*Atoh1*), `chr18` (*Pou4f3*), `chr9`, and `chr13` are 100% forbidden in selection and background controls (hard `assert` in code).

---

## 1. Scientific Background and Purpose

In `docs/ap3_v3_audit_resultat.md`, it was shown that distal mature cochlear supporting-cell enhancers (`M_PERSIST`, `n = 591` on `train`) have significantly **lower** SOX2 density than GC-matched neonatal transient supporting-cell enhancers (`M_TRANSIENT_GC`, OR = `0.63`, BH-FDR = `1.11e-03`) and are instead strongly enriched for canonical 6-mers corresponding to:

1. **Nuclear receptors** (`AGGTCA`, `27.2%` vs `13.6%`, OR = `2.39`, BH-FDR = `1.23e-05`),
2. **AP-1 / bZIP** (`GACTCA`, `23.0%` vs `12.5%`, OR = `2.08`, BH-FDR = `3.15e-03`; `AGTCAC`, `24.5%` vs `14.9%`, OR = `1.85`, BH-FDR = `1.37e-02`).

Because `data/motifs/` contains only the 9 original AP1/AP3 factors, nuclear receptors, AP-1 factors, and several mature supporting-cell candidates are absent. Moreover, a pure 6-mer or PWM hit alone cannot distinguish **which specific paralogs/isoforms** (e.g., `THRB` vs `RORA` vs `NR2F1` vs `ESRRB` for `AGGTCA`) are actually chromatin-active and transcriptionally expressed in mature cochlear supporting cells.

The purpose of this analysis is to agnostically **triangulate** each pre-specified candidate TF across three independent data layers:
1. **Layer 1 (`TF1_PWM`):** Motif enrichment in `M_PERSIST` 300 bp cores against GC-matched `M_TRANSIENT_GC` and `RANDOM_GC`.
2. **Layer 2 (`TF2_PROMOTOR`):** Chromatin activity at the TF gene's own RefSeq promoters (`± 2 kb` around TSS) in sorted supporting cells (`P6SC_H3K4me3`, `P21cSC_H3K4me1` in `GSE150010_histones`, and `P21_SC` `H3K4me1` and `CUTAC/H3K4me2` vs `P1_HC` in `GSE224563`).
3. **Layer 3 (`TF3_UTTRYCK`):** Actual mRNA expression in microdissected cochlear sensory epithelium at P1 and P7 (`GSE137299`, Kolla et al. 2020).

---

## 2. Assumptions and Candidate List (JASPAR CORE vertebrates)

### 2.1 Core Assumptions
1. **Genome build:** All genomic coordinates (`peak_matrix_v2.parquet`, `mm10.fa`, `ncbiRefSeqCurated.txt.gz`, `GSE150010_histones`, `GSE224563`) are in `mm10` (`GRCm38`).
2. **Dimer handling:** Heterodimers from JASPAR (e.g., `FOS::JUN`, `FOSL2::JUNB`) consist of two component genes (`A` and `B`, separated by `::`). In Layer 2 (promoter) and Layer 3 (mRNA expression), **both** component genes are required to meet the respective threshold; a dimer cannot be functionally active if one of its necessary subunits is absent.
3. **Ortholog mapping:** JASPAR `vertebrates` uses uppercase human/standardized symbols (e.g., `THRB`), whereas `mm10` RefSeq and `GSE137299` use mouse symbols (e.g., `Thrb`). Symbol matching is performed case-insensitively (`symbol.upper()`).
4. **Absence from normalized scRNA matrix:** If a gene is completely absent from the `GSE137299` P7 count matrix (filtered out due to low/zero detection by the original authors), its P7 expression is treated as `0.0` (`0%` positive cells), not as a missing value that yields a pass.
5. **P7 as closest available maturation timepoint in `GSE137299`:** Kolla et al. (2020) `GSE137299` covers P1 and P7 (not P21). P7 expression is therefore combined with P21 chromatin activity at the TF promoter (Layer 2) to cover both transcription at incipient maturation and maintained chromatin status at P21.

### 2.2 Pre-specified Candidate and Reference TFs (27 total)

Retrieved from JASPAR REST API (`https://jaspar.elixir.no/api/v1/matrix/`, `tax_group="vertebrates"`, `collection="CORE"`, `page_size=100`, exact name match `name.upper() == tf.upper()`, latest `matrix_id` version per TF):

| Family / Role | Candidate TFs | Count |
|---|---|---:|
| **Nuclear receptors (`AGGTCA`)** | `THRB`, `THRA`, `RORA`, `RORB`, `ESRRB`, `ESRRA`, `NR2F1`, `NR2F2`, `RXRA`, `RARA`, `RARB`, `NR1D1`, `NR4A1` | 13 |
| **AP-1 / bZIP (`GACTCA`/`AGTCAC`)** | `FOS::JUN`, `FOSL2::JUNB`, `JUNB`, `FOS`, `ATF3`, `BACH2` | 6 |
| **Other mature SC candidates & references** | `RFX1`, `RFX3`, `NFIB`, `NFIX`, `SOX9`, `PROX1`, `SOX2`, `GFI1` | 8 |
| **Total** | | **27** |

*(References: `SOX2` is expected to be depleted in `M_PERSIST` vs `M_TRANSIENT_GC` but expressed in SC; `GFI1` is a hair-cell-specific repressor and negative control for SC activators.)*

---

## 3. Datasets and Cohort Definition (`train` ONLY)

### 3.1 Layer 1 — Distal Enhancer Cohorts on `train`
Identical definition to Part 2 of `docs/ap3_v3_audit_prereg.md`:
- Source: `data/processed/peak_matrix_v2.parquet` filtered to `split == "train"`.
- Unconditional `assert` that `0` rows come from `chr6`, `chr18`, `chr9`, `chr13`.
- Distal filter: `tss_edge_dist > 2,000 bp` against all canonical RefSeq TSSs in `data/raw/ucsc_mm10/ncbiRefSeqCurated.txt.gz` (`_` in chromosome name excluded).
- **`M_PERSIST`:** Overlaps a called peak (`signalValue >= 2.0`) in both `P21cSC` replicates (`GSM4519384_P21cSC_ATACseq_1.narrowPeak.gz`, `GSM4519385_P21cSC_ATACseq_2.narrowPeak.gz`), plus `P21cSC > 2.0`, `P1HC == 0.0`, `P21uSC < 0.5`, `log2((P21cSC + 1e-3) / (P21uSC + 1e-3)) > 1.0`, `BRAIN_P0_ATAC == 0.0`, and `BRAIN_P0_H3K27ac == 0.0`.
- **`M_TRANSIENT`:** Overlaps a called peak (`signalValue >= 2.0`) in both `P1SC` replicates (`GSM4519366`, `GSM4519367`), plus `P1SC > 2.0`, `P1HC == 0.0`, `P21cSC < 0.2`.
- **Control arms (Rule 2):**
  1. **`M_TRANSIENT_GC`:** 1:1 GC matching without replacement from `M_TRANSIENT` within `|GC_full(persist) - GC_full(transient)| <= 0.02` (`RANDOM_SEED = 20261122`).
  2. **`RANDOM_GC`:** 1:1 GC matching within `± 0.02` from distal 1,000 bp random windows on the same `train` chromosomes (`> 2 kb` from TSS, `< 10%` N, non-overlapping `M_PERSIST` or `M_TRANSIENT`).
- Primary scanning scale: central **300 bp core** (`core`). Secondary context: full **1,000 bp window** (`full`).

### 3.2 Layer 2 — RefSeq Promoters (`± 2 kb` around TSS in `mm10`)
- For each gene (`name2` in `ncbiRefSeqCurated.txt.gz` on canonical chromosomes), a promoter window `[max(0, TSS - 2000), min(chrom_len, TSS + 2000))` is created per unique transcript TSS.
- The gene's promoter signal is defined as **`max` across all RefSeq TSSs of the gene** (so that alternative isoforms, e.g., *Thrb* TRβ1/TRβ2, are not diluted by inactive transcript starts).
- Signals are computed genome-normalized using existing project metrics:
  - `GSE150010_histones`: `FastHistoneScorer` / `otoswitch.maturity.region_score` (100 bp bins, max `signalValue` per bin divided by the replicate's genome-wide mean, replicate mean) for `P21cSC_H3K4me1` (`GSM4519386/387`), `P6SC_H3K4me3` (`GSM4519382/383`), plus context (`P1SC_H3K4me1`, `P21uSC_H3K4me1`).
  - `GSE224563`: `bigWig` mean normalized by `sumData / nBasesCovered` per replicate, replicate mean for `P21_SC H3K4me1` (`GSM7026030/031`), `P21_SC CUTAC/H3K4me2` (`GSM7026038/039`), `P1_HC H3K4me1` (`GSM7026016/017`), `P1_HC CUTAC/H3K4me2` (`GSM7026032/033`), plus `P1_SC` and `P8_SC` as time-series context.

### 3.3 Layer 3 — `GSE137299` (Kolla et al. 2020, P1 and P7)
- Raw files (`data/raw/GSE137299/`): `GSE137299_P1_Normalized_Counts.txt.gz` and `GSE137299_P7_Normalized_Counts.txt.gz` with `MANIFEST.json` (`genome_build: "mm10"`).
- Per-cell cell-type classification at P1 and P7 is based on `log1p`-transformed normalized counts:
  - `SC_score = mean(log1p(Sox2, Fgfr3, Prox1, Lfng))`, `n_SC_pos = count of {Sox2, Fgfr3, Prox1, Lfng} > 0`.
  - `HC_score = mean(log1p(Myo7a, Pou4f3, Otof))`, `n_HC_pos = count of {Myo7a, Pou4f3, Otof} > 0`.
  - **Supporting cell (`SC`):** `n_SC_pos >= 2`, `SC_score >= 0.5`, and `SC_score >= 2.0 * HC_score`.
  - **Hair cell (`HC`):** `n_HC_pos >= 2`, `HC_score >= 0.5`, and `HC_score >= 2.0 * SC_score`.

---

## 4. Pre-registered Criteria (with Failure Scenarios per Rule 13)

### 4.1 Quality Control — `T0_TSS_QC` (Replicate Concordance Across All RefSeq Promoters)
- **Requirement:** Across all canonical RefSeq genes, replicate 1 and replicate 2 exhibit Spearman correlation `r >= 0.50` for all primary promoter assays (`P21_SC H3K4me1`, `P21_SC CUTAC`, `P1_HC H3K4me1`, `P1_HC CUTAC`, `P21cSC_H3K4me1`, `P6SC_H3K4me3`), and housekeeping/SC reference promoters (`Actb`, `Sox2`, `Lfng`, `Fgfr3`) lie above the genome-wide promoter median.
- *This criterion fails if* one or both replicates in `GSE224563` or `GSE150010_histones` have low coverage or technical dropout at promoters such that replicate correlation falls below `0.50`. Biological/technical reason: `GSM7026038` (`P21_SC CUTAC rep1`) is a small `bigWig` file (`2.45 MB`), and if the promoter signal is noise-dominated, promoter comparisons between `P21_SC` and `P1_HC` could reflect coverage artifacts rather than genuine transcriptional activity.

### 4.2 Quality Control — `T0_SCRNA_QC` (Marker Separation SC vs HC in `GSE137299`)
- **Requirement:** At both P1 and P7, mean expression of SC markers (`Sox2`, `Fgfr3`, `Prox1`, `Lfng`) is at least `3.0×` higher in identified SC than in identified HC, AND mean expression of HC markers (`Myo7a`, `Pou4f3`, `Otof`) is at least `3.0×` higher in HC than in SC (and at least `50` SC cells are identified at P7).
- *This criterion fails if* supporting cells and hair cells in `GSE137299` are mixed due to ambient RNA, doublets, or too weak a threshold such that the marker ratio falls below `3.0×`. Biological reason: without a clean SC population at P7, expression measurements for candidate TFs would be contaminated by hair-cell or mesenchymal transcripts (e.g., giving false support to hair-cell factors such as `Gfi1`).

### 4.3 Layer 1 — `TF1_PWM` (Motif Enrichment in `M_PERSIST` 300 bp)
- **Requirement (per TF motif in `data/motifs_mogen/`):** Scanned with `pwm_logodds` + `motifscan.scan(..., device="cpu")` on `M_PERSIST` (`core`, 300 bp) against `M_TRANSIENT_GC` at **both** `0.80 × max` and `0.70 × max`:
  1. Two-sided Fisher's exact test with BH-FDR `< 0.05` (corrected across all retrieved motifs in `data/motifs_mogen/`) at both thresholds,
  2. `OR > 1.30` vs `M_TRANSIENT_GC` at both thresholds,
  3. Directional consistency vs `RANDOM_GC`: `persist_frac_ge1 > random_gc_frac_ge1` at both thresholds.
- *This criterion fails if* either (a) a motif only appears at a single loose threshold (`0.70`) as a false-positive hit without support at `0.80 × max`, or (b) `M_PERSIST` fails to beat `RANDOM_GC` (showing that enrichment over `M_TRANSIENT_GC` is actually due to `M_TRANSIENT_GC` being depleted rather than `M_PERSIST` being enriched), or (c) a high 6-mer signal (`AGGTCA`/`GACTCA`) turns out to stem from a different motif family not included among the 27 candidate matrices.

### 4.4 Layer 2 — `TF2_PROMOTOR` (Chromatin Activity at the TF Promoter in Sorted Mature SC)
- **Requirement (per TF; for dimer `A::B`, both component genes `A` and `B` must meet all conditions):**
  1. Active in sorted SC in `GSE150010_histones`: `P6SC_H3K4me3 > 0` and `P21cSC_H3K4me1 > 0`.
  2. Above the median of active SC promoters in `GSE224563` `P21_SC`: `P21_SC_H3K4me1 > median_aktiva(P21_SC_H3K4me1)` **and** `P21_SC_CUTAC > median_aktiva(P21_SC_CUTAC)`, where `median_aktiva` is computed over all RefSeq genes with `P6SC_H3K4me3 > 0`.
  3. Not lower in `P21_SC` than in `P1_HC`: `P21_SC_H3K4me1 >= P1_HC_H3K4me1` **and** `P21_SC_CUTAC >= P1_HC_CUTAC`.
- *This criterion fails if* a TF gene has a strong motif in `M_PERSIST` but its own promoter is chromatin-silent (`≤ median_aktiva`) in `P21_SC` or markedly more active in `P1_HC` than in `P21_SC` (as expected for hair-cell factors like `Gfi1`). Biological reason: many paralogs share nearly identical core motifs (e.g., `AGGTCA`-binding nuclear receptors); if a factor lacks an active chromatin signature at its own promoter in mature cochlear supporting cells, its motif hit in `M_PERSIST` cannot be attributed to that specific paralog.

### 4.5 Layer 3 — `TF3_UTTRYCK` (mRNA Expression in P7 Supporting Cells, `GSE137299`)
- **Requirement (per TF; for dimer `A::B`, both component genes must meet the requirement):** In identified P7 supporting cells (`P7-SC`), the gene satisfies at least one of the following:
  - Detected in `≥ 5.0%` of P7-SC (`count > 0`), **or**
  - Mean expression (`mean_expr`) above the `SC-genmedianen` (the median of `mean_expr` across all genes detected in `≥ 1%` of P7-SC).
  In addition, P1→P7 trend (`log2((P7_SC_mean + 0.01) / (P1_SC_mean + 0.01))`) and P7 `SC/HC` ratio are reported for each TF.
- *This criterion fails if* a candidate TF has an active promoter score in `mm10` (e.g., due to bivalent/poised H3K4me1 or an overlapping neighboring gene's promoter within `± 2 kb`) but lacks detectable mRNA expression in clean P7 supporting cells. Biological reason: chromatin marks at TSS can persist without productive transcription or be contaminated by nearby genes in `± 2 kb` windows; mRNA detection in P7-SC is required as independent transcriptional evidence.

### 4.6 Overall Classification and Program Criterion (`MOGEN_TF_TRIANGULERING`)
- **Classification per TF:**
  - **`VALIDERAD_MOGEN_AKTIVATOR`**: Meets `TF1_PWM` **and** `TF2_PROMOTOR` **and** `TF3_UTTRYCK` (3/3 layers).
  - **`DELVIS`**: Meets `1` or `2` of 3 layers.
  - **`EJ_STODD`**: Meets `0` of 3 layers.
- **Overall program criterion (`MOGEN_TF_TRIANGULERING`):**
  - At least **one** nuclear receptor or AP-1/bZIP candidate (of the first 19) is classified as `VALIDERAD_MOGEN_AKTIVATOR`, **and** the negative control `GFI1` is **not** classified as `VALIDERAD_MOGEN_AKTIVATOR`, **and** both QC controls (`T0_TSS_QC`, `T0_SCRNA_QC`) pass.
- *This criterion fails if* no nuclear receptor or AP-1 factor passes all three layers simultaneously — e.g., if `AGGTCA` enrichment is driven by factors lacking promoter activity/mRNA in mature SC, or if all AP-1 factors have lower promoter signal in `P21_SC` than in `P1_HC` — in which case no validated mature SC activator can be singled out among these 27 candidates from available datasets.
