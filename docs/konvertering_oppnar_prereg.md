# Pre-registration: What Actually Opens in Converting Supporting Cells (`tDC_CompE`)?

> *English translation of the original Swedish pre-registration (original timestamped commit preserved in git history). No thresholds, numbers, or criteria were modified.*

Written 2026-12-03, **before** any computation of opening regions in `GSE310785`. Genome build **mm10**. `chr6` and `chr18` are excluded entirely from all calculations (test-set budget, T6).

---

## 1. Background and Major Caveats

In `GSE310785` (`data/raw/gEAR_notch/annoterad_delmangd.h5ad` + four 10x multiome `.h5` files in `data/raw/GSE310785/`), the project's class 2 cores closed in the `139` converting Deiters' cells (`tDC_CompE`, the authors' `rDC` under Notch inhibition with CompE). The open design question is now whether there are instead **other** chromatin regions that *open* in `tDC_CompE` — and in particular whether there exists a **transient, self-shutting conversion class (`tDC_UNIK`)** that is open in `tDC_CompE` yet closed in both quiescent supporting cells (`SC_CompE`) and mature hair cells (`HC_CompE`), versus pure early hair-cell activators (`tDC_TILL_HC`) that remain open in hair cells.

Four major caveats apply regardless of outcome and must not be downplayed in interpretation:

1. **P0 explants, not adult supporting cells.** `GSE310785` consists of neonatal P0 cochlear explants. Nothing in this analysis proves that a region opening here can be opened in adult (P21+) supporting cells.
2. **Small cell count (`n = 139` `tDC_CompE`).** `CompE_rep1` contributes `57` and `CompE_rep2` contributes `82` converting cells. This yields limited scATAC depth and high sampling variance per individual 1,000 bp window. All discovery counts must therefore be evaluated against cell-label permutations with the exact same cell counts.
3. **Peak-anchored `1,000 bp` consensus windows (`peak_matrix.parquet`, `mm10`).** We aggregate `GSE310785` peaks onto the project's existing `505,637` consensus windows. Any completely novel *de novo* peaks lacking overlap with the consensus windows are not captured by this map.
4. **Hypothesis-generating mapping, not wet-lab proof.** The analysis yields a design consequence and a potential future candidate pool; it is not a validation of synthetic constructs. `orakel_300` remains `NO-GO`, and no AP3 generation is started here.

---

## 2. Input Data, Chromosome Budget, and Normalization

### 2.1 Input Data (All in `mm10`)
- Cell annotation: `data/raw/gEAR_notch/annoterad_delmangd.h5ad` (authors' cell types mapped as in `scripts/notch_p1p2.py`: `DC`, `PC`, `IPhC/BC` → `SC`; `IHC`, `OHC` → `HC`; `rDC` → `tDC`).
- 10x multiome (Peaks + Gene Expression): four `.h5` files in `data/raw/GSE310785/` (`DMSO_rep1`, `DMSO_rep2`, `CompE_rep1`, `CompE_rep2`).
- Consensus windows: `data/processed/peak_matrix.parquet` (`1,000 bp`, `mm10`).
- Genome sequence for GC content: `data/raw/genome/mm10.fa`.
- Cross-referencing data (never touched during classification, Rule 5):
  - `data/processed/klass2_lika_toppar.bed`
  - `data/raw/GSE150010_histones/GSM4519392_E17HC_ATOH1_CutnRun_1.narrowPeak.gz` and `GSM4519393_E17HC_ATOH1_CutnRun_2.narrowPeak.gz`
  - `data/processed/peak_matrix_v2.parquet` (`BRAIN_P0_ATAC`, `P21cSC`, `P21uSC`)
  - `data/processed/radata_matrix.parquet` (`P21cSC`, `P21uSC` continuous `bedcov` depth)
  - `data/raw/ucsc_mm10/ncbiRefSeqCurated.txt.gz` (RefSeq transcripts for TSS linkage)

### 2.2 Strict Chromosome Budget (T6) and Aggregation Modes
- `chr6` and `chr18` are **entirely** excluded (`~chrom.isin(["chr6", "chr18"])`) before normalization, filtering, classification, and permutation.
- Aggregation of CellRanger peaks to 1,000 bp windows is performed via `otoswitch.aggregera.aggregera` in both modes:
  - **Primary mode:** `max` (each peak goes to the window it overlaps most; total sum is preserved).
  - **Secondary mode (sensitivity check):** `alla` (each peak goes to all overlapping windows).
- All criteria (`K1–K4`) are evaluated primarily on `max`; `alla` is reported in full alongside it to show whether the assignment rule affects the outcome.

### 2.3 Normalization and Coverage Requirement
- **Populations:** `SC_DMSO`, `SC_CompE`, `HC_DMSO`, `HC_CompE`, `tDC_CompE` (pooled across their respective two replicates; `tDC_DMSO` with 5 cells is not used).
- **CPM normalization:** For each population `P`, `CPM(P) = 1e6 * count(P) / sum(count(P))` is computed across **all** non-excluded windows (`~chrom.isin(["chr6", "chr18"])`), so that the coverage filter does not alter the scale. The same CPM normalization is performed separately within `CompE_rep1` and `CompE_rep2` for the replicate check.
- **Pseudocount:** `p = 1.0` CPM (fixed before computation). With `~4.6 × 10^5` valid windows, mean CPM is `≈ 2.2`; `p = 1.0` CPM prevents single 0→1 counts across 139 cells from creating extreme log2 ratios without dampening genuine ≥2-fold changes at covered windows.
- **Coverage requirement (inclusion rule):** A window is included in the analysis if and only if the pooled raw peak count `tDC_CompE + SC_CompE ≥ 20` (same threshold as T3 in `notch_p1p2.py`).

---

## 3. Three Disjoint Region Classes

Among all valid windows (`~chrom.isin(["chr6", "chr18"])` and raw count `tDC_CompE + SC_CompE ≥ 20`), three strictly disjoint classes are defined. Let:
- `d_SC = log2((CPM(tDC_CompE) + p) / (CPM(SC_CompE) + p))`
- `d_HC = log2((CPM(tDC_CompE) + p) / (CPM(HC_CompE) + p))`
- `rep_upp = (CPM(tDC_rep1) > CPM(SC_rep1)) and (CPM(tDC_rep2) > CPM(SC_rep2))`
- `rep_ner = (CPM(tDC_rep1) < CPM(SC_rep1)) and (CPM(tDC_rep2) < CPM(SC_rep2))`

| Class | Biological interpretation | Exact rule |
|---|---|---|
| **`tDC_UNIK`** | Transient, self-shutting conversion element | `d_SC ≥ +1.0` AND `d_HC ≥ +0.5` AND `rep_upp` |
| **`tDC_TILL_HC`** | Early hair-cell activator (remains open in HC) | `d_SC ≥ +1.0` AND `d_HC < +0.5` AND `rep_upp` |
| **`tDC_STANG`** | Supporting-cell identity that closes upon conversion | `d_SC ≤ −1.0` AND `rep_ner` |

All other valid windows are labeled `OVRIG` (of which those with `|d_SC| < 0.25` form the control pool `tDC_OFORANDRAD`).

---

## 4. Mandatory Control Arms (Rule 2)

No figure is reported without these three control arms:

1. **Cell-label permutation (`N = 200` within `CompE_rep1` and `CompE_rep2`, seed `20261122`):**
   - Within each CompE replicate, cell labels are shuffled between `tDC_CompE` (`57` and `82` cells, respectively) and `SC_CompE` without replacement; `HC_CompE` is held fixed.
   - For each permutation `b = 1..200`, identical CPM normalization, replicate check, and classification are executed. We log the null distribution (median, 95th and 99th percentiles, max) for the number of windows with `d_SC ≥ +1.0` (`rep_upp`), `d_SC ≥ +2.0` (`rep_upp`), `tDC_UNIK`, `tDC_TILL_HC`, `tDC_STANG`, and the replicate correlation `rho(d_SC_rep1, d_SC_rep2)`.
   - Empirical p-value: `p_emp = (1 + #{perm ≥ obs}) / (N + 1)`.
2. **Drug control (`SC_CompE` vs `SC_DMSO`):**
   - For each class and control group, `d_drug = log2((CPM(SC_CompE) + p) / (CPM(SC_DMSO) + p))` is computed.
   - Purpose: test whether opening in `tDC_UNIK` and `tDC_TILL_HC` is specific to the converting cell or merely a general Notch-inhibitor effect occurring in all supporting cells.
3. **GC- and baseline-matched unchanged control (`tDC_OFORANDRAD`):**
   - From the pool of valid windows with `|d_SC| < 0.25`, 1:1 matching without replacement (in shuffled order, seed `20261122`) selects the nearest neighbor by standardized Euclidean distance in `(GC content, log2(CPM(SC_CompE) + p))` — separately for `tDC_UNIK`, `tDC_TILL_HC`, and `tDC_STANG` (as well as for the combined opening group `tDC_UNIK ∪ tDC_TILL_HC`).

---

## 5. Biological Cross-Referencing

All classes (`tDC_UNIK`, `tDC_TILL_HC`, `tDC_STANG`) are compared against their respective matched `tDC_OFORANDRAD` controls across:

1. **Class 2 cores (`klass2_lika_toppar.bed`):** fraction of overlapping windows (Fisher's exact test).
2. **ATOH1 binding (`E17HC_ATOH1_CutnRun`):** fraction overlapping at least one replicate (union) and both replicates (intersection) in `GSM4519392` and `GSM4519393` (Fisher's exact test).
3. **Brain background (`BRAIN_P0_ATAC` in `peak_matrix_v2.parquet`):** fraction with signal `> 0` and median signal, computed both via exact coordinate match and via maximally overlapping window in `peak_matrix_v2`.
4. **Mature supporting-cell state (`P21cSC`, `P21uSC`):** both peak-called signal from `peak_matrix_v2.parquet` and continuous `bedcov` base depth from `radata_matrix.parquet` (median and fraction `> 0`).
5. **Nearest RefSeq gene (`± 50 kb`) and scRNA expression in the exact same cells (`GSE310785` Gene Expression):**
   - Each window midpoint is linked to the nearest RefSeq TSS within `± 50 kb` on the same chromosome (`ncbiRefSeqCurated.txt.gz`).
   - scRNA UMI counts are summed per population (`tDC_CompE`, `SC_CompE`, `HC_CompE`, `SC_DMSO`) over the exact same barcodes, normalized to CPM (`1e6 * UMI / sum(UMI)`), and expression changes are defined as `rna_log2_tDC_SC = log2((RNA_CPM(tDC_CompE) + 1.0) / (RNA_CPM(SC_CompE) + 1.0))` and `rna_log2_tDC_HC = log2((RNA_CPM(tDC_CompE) + 1.0) / (RNA_CPM(HC_CompE) + 1.0))`.

---

## 6. Pre-registered Criteria (Rule 13)

All criteria are evaluated primarily in assignment mode **`max`** after excluding `chr6` and `chr18`.

### `K1_OVER_SLUMP` — Does chromatin opening in `tDC_CompE` beat sampling noise and drug effect? *(primary)*

- **What the definition already says:** With `139` `tDC_CompE` cells, pure binomial/Poisson sampling always produces some number of windows with `d_SC ≥ +1.0`. A high raw count is therefore meaningless without the permutation null.
- **Baseline:** Measured in the same `CompE` samples against `SC_CompE` (same chemical treatment), complemented by `SC_CompE` vs `SC_DMSO`.
- **Requirement:** For `n_oppnar = |tDC_UNIK| + |tDC_TILL_HC|`, all three sub-requirements must hold:
  1. Empirical permutation p `< 0.01` (`≤ 1` of `N = 200` permutations reaches `≥ n_oppnar`).
  2. `n_oppnar ≥ 2.0 × p95_perm(n_oppnar)` (at least twice as many opening windows as the 95th percentile of chance).
  3. Among opening windows, `median(d_SC) − median(d_drug) ≥ +0.5` (opening in `tDC_CompE` clearly exceeds general CompE impact in non-converting `SC_CompE`).
- **This criterion fails if** the 139 `tDC_CompE` cells do not yield a stronger opening signal than random subsamples of `SC_CompE`, or if opening is merely a nonspecific CompE effect in ordinary supporting cells. Then the data carry no reliable map of opening conversion elements.

### `K2_REPLIKAT` — Is the opening signal reproducible between `CompE_rep1` and `CompE_rep2`? *(primary)*

- **What the definition already says:** The class rules already require `rep_upp` (same sign in both replicates). Measuring sign concordance *within* the classes would therefore be circular. The replicate check is therefore measured **before** class filtering, across all valid windows (`≥ 20` counts).
- **Requirement:**
  1. The Spearman correlation `rho_rep` between `d_SC_rep1` and `d_SC_rep2` across all valid windows has a 95% bootstrap CI (`1,000` resamples) strictly `> 0` AND exceeds the 99th percentile of `rho_rep` under cell-label permutation (`N = 200`).
  2. The overlap between windows independently passing `d_SC_rep1 ≥ +1.0` and `d_SC_rep2 ≥ +1.0` has Fisher odds ratio `OR ≥ 2.0` and `p < 0.01`.
- **This criterion fails if** a single replicate (e.g., `CompE_rep2` with `82` cells) drives the entire pooled log2 ratio while the other replicate shows noise or the opposite direction. Then the region list is a replicate artifact, not a reproducible conversion signature.

### `K3_TRANSIENT_KLASS` — Does a genuine transient, self-shutting `tDC_UNIK` class exist? *(primary)*

- **What the definition already says:** `tDC_UNIK` requires `tDC_CompE` to be higher than *both* `SC_CompE` (`≥ +1.0`) and `HC_CompE` (`≥ +0.5`). A window that by pure chance gets high depth in the 139 `tDC_CompE` cells automatically becomes higher than both comparison groups simultaneously (regression to the mean). The permutation (shuffling `tDC` and `SC` while holding `HC` fixed) quantifies this exact false `tDC_UNIK` rate.
- **Requirement:**
  1. `|tDC_UNIK| ≥ 50` (minimum meaningful size for a distinct regulatory class).
  2. Empirical permutation p `< 0.01` against `N = 200` cell-label permutations.
  3. `|tDC_UNIK| ≥ 2.0 × p95_perm(tDC_UNIK)`.
- **This criterion fails if** the opening elements in `tDC_CompE` are in practice just early hair-cell activators (`tDC_TILL_HC`) that stay open in `HC_CompE`, while windows passing `tDC_UNIK` sit inside permutation noise. A negative outcome here is a valuable design finding: it means natural self-shutting conversion elements are absent in this system, and self-shutoff must instead be engineered synthetically (e.g., via hair-cell-specific repression).

### `K4_RNA_KOPPLING` — Is chromatin opening matched by higher gene expression in the exact same cells? *(secondary)*

- **What the definition already says:** Classification uses scATAC alone; the scRNA modality is completely separate from selection (Rule 5). At the same time, distal enhancers can act beyond `± 50 kb` or be transcriptionally silent (*poised*), making this criterion secondary yet biologically decisive for interpretation.
- **Requirement:** For all opening windows (`tDC_UNIK ∪ tDC_TILL_HC`) with a linked RefSeq gene within `± 50 kb` present in the GEX matrix, `rna_log2_tDC_SC` must be significantly higher than in the matched `tDC_OFORANDRAD` control (one-sided Mann–Whitney U test `p < 0.01` AND `median(opening) > median(control)`). The same comparison is reported descriptively separately for `tDC_UNIK`, `tDC_TILL_HC`, and `tDC_STANG`.
- **This criterion fails if** the opening ATAC windows have no transcriptional counterpart in nearby genes in the same cells — either due to a technical ATAC artifact in `tDC_CompE` or because chromatin opening at P0 does not drive mRNA levels at the nearest gene.

---

## 7. Outputs Produced

- `data/processed/konvertering_regioner.parquet` (+ `.meta.json`): table of all valid windows (excluding `chr6`/`chr18`, `tDC_CompE + SC_CompE ≥ 20` in primary mode `max`) with coordinates (`mm10`), CPM per population, replicate values, log2 ratios, class assignment (`tDC_UNIK`, `tDC_TILL_HC`, `tDC_STANG`, `OVRIG`), GC content, cross-reference columns (`ar_klass2`, `ar_atoh1_union`, `ar_atoh1_snitt`, `brain_p0_atac`, `p21csc_v2`, `p21usc_v2`, `p21csc_radata`, `p21usc_radata`), and nearest gene with scRNA change.
- `results/konvertering_oppnar_<stamp>.json`: full machine-readable report with `genome_build: "mm10"`, `contains_alphagenome_output: false`, `chr6_chr18_excluded: true`, all control arms, cross-references, and outcomes for `K1–K4` in both `max` and `alla`.
- `docs/konvertering_oppnar_resultat.md`: written report with all numbers synchronized against the JSON and a `## Decision Log`.
