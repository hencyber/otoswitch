# Plan B — Local Sequence Model, Plan, and Pre-registered Evaluation

> *English translation of the original Swedish pre-registration (original timestamped commit preserved in git history). No thresholds, numbers, or criteria were modified.*

**Locked by the commit introducing this file, before all training.**

## Why Plan B

The AG2 track yielded NO-GO on Test 1 (two runs, same criteria). Test 4 additionally closed
the hypothesis that the model would be useful specifically at regulatory elements.

Plan B was built in from the start: a small sequence model trained **solely on measured ATAC-seq**
from the inner ear — never on AG2 output. This is both a licensing requirement (NOTICE.md) and the only
scientifically meaningful approach: training on the model one intends to compare against is circular.

## The Question

> Can a small model trained directly on the inner ear's own ATAC-seq learn the
> cell-type-specific sequence code — that is, distinguish supporting cell from hair cell — better than
> AlphaGenome 2's zero-shot predictions?

AG2's ρ = 0.239 (Test 1, corrected window) is the reference level to beat.

## Data

Solely `data/raw/GSE150010/` — four sorted populations, two replicates each, mm10:
P1SC, P1HC, P21cSC, P21uSC. Plus the mm10 genome for sequence.

No AG2 output touches training at any step.

## Split — Determined in Advance

Chromosome-held split, not random across peaks. A random split leaks, because
nearby peaks share sequence context.

| split | chromosomes |
|---|---|
| train | all except below |
| validation | chr9, chr13 |
| **test** | **chr6, chr18** |

**chr6 carries Atoh1 and chr18 carries Pou4f3.** The test set thus contains the project's most important
loci, and the model never sees them during training. This is intentional: a model that only
works on genes it has already seen is worthless for AP3.

## Evaluation — Same Four Control Arms as AG2

This is the hard-won lesson of Test 4: within open regions, both naive activity and wrong
cell type can reach ρ = 0.3–0.4. Our own model must face the exact same scrutiny as AG2, on
the same bins, with the same metrics.

| arm | what it rules out |
|---|---|
| Main signal: predicted log2(SC/HC) | — |
| Naive mean activity | that the signal is merely "open chromatin" |
| Wrong cell type | that it is not cell-type-specific |
| Sequence GC | trivial nucleotide statistics |
| Permuted labels | pipeline noise |

## Criteria — Locked Before Training

A **successful model** requires all of:

1. ρ (delta vs delta, P1SC/P1HC) on the **test chromosomes** ≥ **0.35**.
2. Beats all four control arms with non-overlapping 95% CIs.
3. Beats AG2's 0.239 on the same regions, with non-overlapping CIs.
4. Correct direction at the nine PNAS-mapped Atoh1 enhancers (chr6 is in the test set).

The threshold 0.35 is set above AG2's 0.239 but below Test 1's original 0.30 requirement on an
untrained model — a model actually trained on the inner ear's own data must perform better
than a zero-shot model, otherwise it is not worth building upon.

**Failed model** → the project's computational track has reached its limit with open data. Then the
next step is to acquire more data (more inner-ear datasets, cross-species data), not to tune the model
until the number looks good.

## What Must NOT Be Done

- No training on AG2 output, at any stage.
- No thresholds adjusted after seeing outcomes.
- No model selection on the test set. Validation takes place on chr9/chr13; the test set is touched
  **once**, when the model is finished.
- No hyperparameter searches evaluated on test.

## Steps

1. Consensus peaks across the four populations; signal matrix per peak and population.
2. Sequence extraction around peak center, mm10.
3. Train CREsted model (or equivalent small CNN) on the training chromosomes.
4. Select model on the validation chromosomes.
5. **One** evaluation on chr6/chr18 with all control arms.
