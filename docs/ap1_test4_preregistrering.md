# Test 4 — Pre-Registration

> *English translation of the original Swedish pre-registration (original timestamped commit preserved in git history). No thresholds, numbers, or criteria were modified.*

**Locked by the commit that introduces this file. Written before any number was computed.**

## Background

The re-run of Test 1 (`docs/ap1_resultat_v2.md`) yielded ρ = 0.239 — below the threshold of 0.30,
hence NO-GO. However, a post-hoc arm at the nine mapped Atoh1 enhancers yielded ρ = 0.737 across
70 bins.

That is a hypothesis, not a result: chosen post-hoc, a single locus, small n. Test 4 turns it into
a proper question.

## The Question

> Does AlphaGenome 2 predict the cell-type difference (supporting cell vs hair cell) **better at
> regulatory elements** than across the genome at large — and is that improvement cell-type
> specific, or merely an effect of regulatory elements being easier to predict?

## Region Stratification

ENCODE cCREs for mm10, retrieved from the UCSC track `encodeCcreCombined`. Independent of our
ground truth (GSE150010) and derived from tissues other than the inner ear.

Bins are split into two groups within the same twelve windows as Test 1:
- **cCRE bins:** overlap any cCRE
- **other bins:** do not

Subgroups are reported separately: `enhD` + `enhP` (enhancer-like) and `prom` + `K4m3`
(promoter-like). The enhancer arm is the one that matters for OtoSwitch — promoters are known to be
easy to predict.

## The Decisive Confound

**AlphaGenome 2 is trained on ENCODE data.** cCREs are derived from the same kind of measurements.
A higher correlation at cCREs could therefore simply mean that the model recognizes regions that
are reproducibly open across many cell types — not that it understands *which* cell type.

Therefore it is **not sufficient** for ρ to rise at cCREs. The naive arm (mean activity, without
cell-type information) must be computed on the exact same bins, and the primary signal must beat it
there. Otherwise we are only measuring "regulatory elements are easy."

This is the core of the test. Without it, Test 4 is meaningless.

## Metric

Primary: Spearman ρ between predicted log2(SC/HC) and measured log2(P1SC/P1HC), computed
separately per bin group. Δρ = ρ_cCRE − ρ_other, with bootstrap CI (n = 1,000) across bins.

## Criteria — Fixed in Advance

**Confirmed** requires all four:

1. ρ at **enhancer cCREs** (enhD + enhP) ≥ **0.40**.
2. Δρ (cCRE vs other) > 0 with 95% CI excluding zero.
3. At enhancer cCREs, the primary signal beats the **naive arm computed on the same bins**, with
   non-overlapping 95% CIs. *(The confound control. If this fails, the other three are worthless.)*
4. The wrong-cell-type control arm (liver/brain) does **not** rise as much at cCREs — its Δρ must
   be clearly smaller than that of the primary signal.

At least 100 bins are required in the enhancer group. Fewer than that: the test is reported as
infeasible, not as negative.

**Not confirmed** → the post-hoc finding ρ = 0.737 is written off as locus-specific noise, and
Plan B continues unchanged.

## What Test 4 Does Not Decide

Test 4 does **not** change Go/No-Go for AP2. That decision was made on Test 1's pre-registered
criteria and stands regardless of the outcome here. Test 4 answers a bounded question about *where*
in the genome the model works, which is useful for evaluating Plan B — not a second chance for the
AG2 track.

## Confirmatory Side Arm (Not Part of Criteria)

ρ at the nine PNAS-mapped Atoh1 enhancers, with n reported. A single locus; reported for
comparability with the post-hoc finding, never as evidence.
