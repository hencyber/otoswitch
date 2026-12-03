# Proper Permutation Test of the External Validation — Pre-Registration

> *English translation of the original Swedish pre-registration (original timestamped commit preserved in git history). No thresholds, numbers, or criteria were modified.*

**Locked by the commit that introduces this file.**

## Background and What I Already Know

The earlier robustness analysis (`ca535b5`) failed on a poorly constructed criterion: an absolute
ceiling on the null distribution rather than a comparison against it. The external validation was
therefore reclassified to *undecided*.

The diagnostics that followed rejected three alternative explanations:

| alternative explanation | ρ | observed |
|---|---|---|
| random cell split (20 draws) | mean +0.021, max +0.152 | +0.471 |
| read depth alone (deep vs shallow cells) | +0.069 | +0.471 |
| tied cells driving the signal | 0.462 without them | +0.471 with |

**Honesty about blinding:** I already know the outcome for random cell splitting at N = 20. That
test is therefore not blind, and its value here is primarily to provide a proper p-value instead
of an arbitrary ceiling.

**The genuinely untested hypothesis is null B below.** It has not been run, and I do not know what
it yields. That is the test that decides.

## Null Hypotheses

**Null A — random split (weak null).** Randomly split the 1,367 cells into two equal-sized groups.
N = 200 replicates, fixed seeds.

**Null B — random marker peaks (sharp null).** Repeat the *entire cell-typing procedure*, but with
randomly selected peaks instead of the marker peaks: 5 peaks instead of the 5 HC marker peaks, and
6 instead of the 6 SC marker peaks, matched on total read count within ±30%. N = 200.

Null B is the decisive test. It asks: **how often does an arbitrary pair of peak sets produce a
correlation as strong as the real markers?** If that happens often, we are measuring a property of
the procedure, not of biology.

## Metric and p-Value

ρ is computed as in the main analysis. For each null:

    p = (1 + count of null-ρ >= observed ρ) / (1 + N)

The same peak set and the same model predictions are used for all replicates, so differences come
solely from the cell split.

## Criteria — Fixed Before Computation

**The external validation regains status APPROVED** if all are met:

1. **p < 0.01 against null A** (random split).
2. **p < 0.01 against null B** (random marker peaks).
3. Observed ρ ≥ 0.25.
4. The read-depth control (+0.069) is less than half of observed ρ.

**Not met** → external validation remains *undecided*, and Plan B's primary result must be
reported as internally validated only. No additional round, no new null hypothesis afterward.

## What Must Not Be Done

- No adjustment of N, thresholds, or null hypotheses after viewing the result.
- Null B may not be swapped for a milder null if it fails.
- The test is run once.
