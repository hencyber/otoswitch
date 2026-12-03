# AP1 — Pre-Registered Analysis Plan (v2)

> *English translation of the original Swedish pre-registration (original timestamped commit preserved in git history). No thresholds, numbers, or criteria were modified.*

**Status:** draft. Locked by commit prior to running the first prediction.
**Rule:** the thresholds below may not be changed after results have been viewed. The git history is the proof.

Version 1 was based on conditioning AG2 on mouse scRNA (P1 vs P21). That plan is invalid:
`cell_conditioning` is restricted to human, and AG2's only cochlear condition lacks an
age parameter. See `docs/decisions.md`. This version tests what the model can actually do.

---

## What We Know Before Starting

**AG2 has three cochlear conditions for mouse**, all marked `imputed_exploratory` for every
epigenomic track (the model's weakest confidence tier; only CAGE is `observed`):

| condition | cell type |
|---|---|
| `UBERON:0002227_CL:0002490` | organ of Corti **supporting cell** |
| `UBERON:0002227_CL:0000589` | cochlear **inner hair cell** |
| `UBERON:0000395` | cochlear ganglion (tissue) |

**Ground truth is in GSE150010** (mm10, sorted populations, 2 replicates per assay):
P1SC, P1HC, P21cSC, P21uSC. Same genome build as used by AG2.

**Human has zero inner-ear conditions** out of 2,799. That is the gap AP2 is meant to fill — and
the reason validation must take place in mouse.

---

## The Scientific Question

> Can AlphaGenome 2, whose cochlear predictions are marked `imputed_exploratory`, distinguish
> **supporting cell** from **hair cell** in adult-relevant cochlear chromatin in a way that matches
> measured ATAC — and is that difference specific to the cochlea?

No one has publicly answered this. The answer determines whether AP2 is meaningful.

---

## Test 1 (Primary): Cell-Type Axis SC vs HC

**Prediction:** `predict_interval(organism=MUS_MUSCULUS, condition=<SC|HC>,
requested_outputs=[ATAC, CHIP_HISTONE], interval=1 Mb)`. No measured data are fed in.

**Ground truth:** measured ATAC, P1SC vs P1HC (GSE150010).

**Primary metric — delta vs delta:**

> Spearman ρ between *predicted* log-ratio (SC/HC) and *measured* log-ratio (P1SC/P1HC),
> across pre-defined regions.

Level correlation (predicted vs measured absolute signal) is reported as a secondary metric. It is
inflated by promoters and CpG islands and may never be the headline.

**Secondary metric:** AUROC for classifying SC-specific vs HC-specific peaks.

### Three Region Sets, Reported Separately

| set | definition | bias |
|---|---|---|
| **A. Independent** | union of all ATAC peaks in both populations, tiled into 2 kb windows | none |
| **B. Pre-specified** | ±500 kb around *Atoh1*, *Pou4f3*, *Gfi1*, *Lfng* from `data/regions.json` | selected from literature, prior to results |
| **C. Ground-truth-defined** | the 1,000 most differential peaks between P1SC and P1HC | **selection uses ground truth** — always reported as such |

Set A is the primary result. C may never be presented without A alongside it.

## Test 2: Tissue Specificity (Cochlea vs Utricle)

AG2 has a condition for *cochlear* supporting cell, none for utricular. Ground truth exists for
both (P21cSC and P21uSC, same age, same assay).

**Hypothesis:** the prediction for cochlear supporting cell should correlate **better** with P21cSC
than with P21uSC.

This is the project's sharpest specificity test. A model that has only learned "generic
sensory-epithelium chromatin" will not pass it. Reported as the difference in ρ with bootstrap CI
across regions.

## Test 3 (Descriptive, Uncontrolled): Age

AG2 cannot be conditioned on age. We can only ask: does the model's single cochlear-SC prediction
resemble P1SC or P21cSC more? Reported as an observation, never as a test of whether the model
"understands maturation." May not be included in Go/No-Go.

---

## Mandatory Control Arms

No figure is reported without all four. Controls are run on the exact same regions and metrics.

| arm | what it rules out | expectation |
|---|---|---|
| **Wrong cell type:** condition = liver + brain | that the prediction is cell-type generic | clearly worse than cochlea |
| **Permuted labels:** ground-truth labels shuffled | background level from region structure | ρ ≈ 0 |
| **Naive baseline:** mean ATAC across all conditions | that we beat "guess the average" | clearly worse |
| **Sequence baseline:** GC content + distance to TSS | that we beat trivial sequence statistics | clearly worse |

Confidence intervals via bootstrap over regions, n = 1,000.

---

## Go / No-Go — Fixed Before Execution

**Go to AP2** requires all four:

1. **Test 1, set A:** delta-ρ ≥ **0.30**, lower 95% CI > 0.
2. **Test 1:** primary signal beats all four control arms with non-overlapping 95% CIs.
3. **Test 2:** ρ(cochlea) > ρ(utricle), 95% CI of the difference excludes 0.
4. **Direction:** sign is correct at the pre-specified genes in set B. A metric pointing in the
   wrong direction invalidates the result regardless of magnitude.

The threshold 0.30 is set lower than v1's 0.40 for an explicit reason: all cochlear tracks are
`imputed_exploratory`, and we compare across an age gap (the model's condition is ageless,
ground truth is P1). The threshold is fixed **before** data are viewed and will not be changed
afterward.

**No-Go → Plan B:** local CREsted model trained **solely on measured ATAC** (never on AG2's
output — see licensing terms in `decisions.md`). Published as a negative finding: the first public
quantification of AG2's domain boundary for the inner ear.

No third category. No "almost." No adjusted thresholds.

---

## Reproducibility

Every run writes `results/ap1_<timestamp>.json` containing: git commit, `alphagenome.__version__`,
genome build, condition strings, dataset ID and file checksums, region set and its size,
random seeds, all metrics per arm with CIs, and runtime. A run that cannot be reconstructed from
that file does not count as a result.

## Remaining Before Locking the Plan

1. ~~Confirm that `predict_interval` returns ATAC for these conditions.~~ **Done 2026-11-22:**
   the call succeeds. The 100 kb window is 131,072 bp, ATAC is returned at **1 bp resolution** with
   two tracks (ENCODE paired-ended and single-ended). The metadata carries `imputation_mode:
   imputed_exploratory`, so the confidence tier accompanies every result and can be logged
   automatically.
2. Class 2 enhancer coordinates from PNAS 2024, read from the primary source. Until then, set B is
   used as ±500 kb windows around gene bodies, not as "enhancers."
3. Review the two suspect coordinates (Sox2 mm10, POU4F3 hg38).
