# External Validation — Pre-Registration

> *English translation of the original Swedish pre-registration (original timestamped commit preserved in git history). No thresholds, numbers, or criteria were modified.*

**Locked by the commit that introduces this file, prior to any analysis of GSE157398.**

## Why This Is the Most Important Remaining Question

Everything we have shown rests on GSE150010: one lab, one protocol, one peak caller.
Chromosome-held splitting prevents sequence leakage but not batch or protocol effects. If the
model learned GSE150010's quirks rather than inner-ear biology, it will only show up here.

## The Dataset Is Genuinely External

| | GSE150010 (training) | GSE157398 (external test) |
|---|---|---|
| lab | Neil Segil, USC | Waldhaus / Wang; contact Rivera, Mass General Brigham |
| method | sorted populations, bulk ATAC | scATAC-seq, 1,367 cells, 106,254 peaks |
| age | P1 / P21 | P2 |
| build | mm10 | mm10 |

Different lab, different institution, different method. This is the strongest external validation
available for this tissue.

## The Problem: Cell Types Must Be Inferred

GEO provides peaks, barcodes, and matrix — **no cell-type annotation**. The mouse carries
`Fgfr3-iCre; Ai14; Atoh1-GFP`, i.e., genetic labeling of supporting and hair cells respectively,
but that information is not included in the files.

We must therefore split the cells ourselves. That is the weakest link of the analysis and must be
validated, not assumed.

### Splitting Rule, Fixed in Advance

Per cell, a score is computed as the sum of reads in peaks within ±5 kb of the TSS for:

- **Hair-cell markers (split):** *Atoh1*, *Pou4f3*
- **Supporting-cell markers (split):** *Sox2*, *Fgfr3*

Cells are sorted on the difference (HC score − SC score). The top third becomes the HC group, the
bottom third the SC group, and the middle third is discarded. Fixed tertile split, no threshold
tuning.

### Validation Step — Must Pass Before the Main Analysis Runs

Cell typing is validated on **independent markers not used for splitting**:

- The HC group must have higher accessibility at *Myo6*, *Myo7a*
- The SC group must have higher accessibility at *Lfng*, *Hes5*

Both directions must hold. If they do not, the cell typing is wrong, and **the main analysis is
not run** — instead it is reported that external validation could not be performed with this
method, not a negative result about the model.

### Exclusion to Avoid Circularity

All peaks within ±50 kb of *Atoh1*, *Pou4f3*, *Sox2*, *Fgfr3* are excluded from the main analysis.
Cells were split on these loci; measuring model accuracy there afterward would be circular.

## The Main Analysis

Pseudobulk per group (sum of reads per peak, normalized to mean 1). The model predicts per peak,
and the metric is the same as before: Spearman ρ between predicted log2(SC/HC) and measured
log2(SC/HC).

Same four control arms as always: naive mean activity, wrong contrast (P21c vs P21u), sequence GC,
permuted labels.

The model is the already-trained one — **no retraining, no fine-tuning** on these data. All three
seeds are evaluated, and mean with spread is reported.

## Criteria — Fixed Before Analysis

**External validation approved** requires all of:

1. The validation step above passes in both directions.
2. ρ ≥ **0.25** on the external dataset, mean across three seeds.
3. Beats all four control arms with non-overlapping 95% CIs.
4. All three seeds yield ρ > 0.

The 0.25 threshold is set **lower** than 0.35 on the internal test set, for three stated reasons:
scATAC pseudobulk is noisier than sorted bulk ATAC, cell typing is inferred rather than
genetically sorted, and P2 differs slightly from P1. A drop is expected. Requiring the same level
would be setting the test up to fail.

**Not approved** → the model does not generalize across experiments, and the primary result must
thereafter always be reported with that limitation. No retraining to rescue the number.

## What Must Not Be Done

- No adjustment of the splitting rule after viewing ρ.
- No retraining or fine-tuning on GSE157398.
- No exclusion of cells or peaks beyond what is stated above.
- The analysis is run **once**.
