# Results: The Random-Regions Arm — Peak Anchoring Flatters

**Pre-registration:** `docs/slumpregioner_prereg.md`, commit `aacc427`. Script committed before
the result.
**Run:** 2026-11-30. **Outcome: R1 FAILS.** R2 and R3 pass.

**Every ρ in the project must hereafter be reported with arm B alongside it.** That is
the pre-registration's own consequence of this outcome, not a post-hoc interpretation.

---

## 1. The Numbers

| arm | n | model | naive | GC | permuted |
|---|---|---|---|---|---|
| **A** peak-anchored | 37,204 | **+0.4048** [0.3961; 0.4135] | +0.3164 [0.3076; 0.3257] | +0.0694 | +0.0044 |
| **B** random, with signal | 4,185 | **+0.2991** [0.2702; 0.3273] | +0.2530 [0.2255; 0.2815] | +0.0455 | +0.0063 |
| **C** random, all | 20,000 | +0.0641 [0.0485; 0.0781] | +0.0441 [0.0279; 0.0602] | −0.0333 | −0.0054 |

| criterion | requirement | outcome |
|---|---|---|
| **R1** model beats naive in arm B, non-overlapping CI | +0.2702 vs +0.2815 | **FAIL** |
| **R2** arm C interpretable, zero fraction reported | **79.1%** zero in both populations | **PASS** |
| **R3** degradation quantified | **ρ(A) − ρ(B) = +0.1057** | **PASS** |

Arm A reproduces the previously reported numbers (0.408 vs 0.335), which is a
reproducibility check I did not plan but welcome.

## 2. Two Findings That Must Stand Together

### Peak Anchoring Flatters, and Measurably So

**One quarter of the correlation disappears** when windows are no longer chosen using the ground truth:
+0.4048 → +0.2991. That was precisely what the arm existed to measure, and the answer is not small.

The margin over the naive "where is chromatin open" arm is also **halved**: from +0.0884 to
+0.0461 (paired difference, see below).

### Yet the Model Is Not Merely an Openness Detector

R1 was formulated as non-overlapping **marginal** CIs. That is a weak test for two
correlations measured on the **same** windows, because they share noise. Paired bootstrap of the
difference — the same method the project uses for the AG2 comparison (+0.198 [+0.142; +0.251]) — yields:

| arm | paired difference model − naive | 95% CI | excludes zero |
|---|---|---|---|
| A peak-anchored | **+0.0884** | [+0.0803; +0.0963] | yes |
| **B random** | **+0.0461** | **[+0.0219; +0.0706]** | **yes** |
| C random, all | +0.0200 | [+0.0092; +0.0310] | yes |

**The model beats the naive arm even on windows not chosen from peaks.** The effect is
halved, but it is there, and it is unambiguous under the test suited to the data.

### R1 Remains FAILED

The pre-registration specified marginal CIs. That test failed. **Switching post hoc to paired bootstrap
and calling the criterion passed would be precisely what rule 4 exists to prevent**, and I do not do it.
The outcome stands at R1 = FAIL.

The diagnosis is therefore reported as a diagnosis, clearly separated from the outcome — yet it must be
reported, because writing *"the model does not beat naive outside peaks"* would be factually wrong.

This is the **eleventh time** in the project that a pre-registered criterion turned out to have chosen the wrong
measurement tool, and the time it matters most: the result is negative, and the temptation to
p-hack is at its greatest.

## 3. Arm C: 79.1% of the Genome Is Zero in Both Populations

ρ = +0.0641 for the model. With four fifths zeros, arm C largely measures the ability to
predict **absence** of signal, not cell-type selectivity. That was the expected outcome, and
R2 existed as an interpretation guard rather than a performance requirement: the number must not be reported without
the zero fraction alongside it.

The GC control is **negative** in arm C (−0.0333) but positive in A and B. Thus GC content predicts
cell-type contrast in the opposite direction once you leave open regions — one more reason
not to read arm C as a performance metric.

## 4. What This Means for AP3

**A candidate is by definition not peak-anchored.** The thirty candidates are scored in fixed
neutral flank, i.e., in a sequence context resembling arms B and C more than arm A.

This does not change a single number in `urval_v3_resultat.md` — candidates are ranked against one another,
and all thresholds are percentiles of natural cores measured the same way. However, it changes how
the **oracle's** strength must be described:

> The model predicts cell-type contrast with ρ ≈ 0.40 on peak-anchored windows and ρ ≈ 0.30 on
> random windows with signal, and beats a naive openness baseline by +0.088 and +0.046 respectively
> (paired bootstrap). The margin is real but halved outside peaks.

That formulation must replace every standalone "ρ = 0.43" in the project's summaries.

## 5. Limitations

1. **It tests region selection, not ground truth.** Item 1 (never seen raw data) and item 2 (no
   IDR between replicates) in `sjalvgranskning.md` remain untouched, and item 2 is now the highest-priority
   open item.
2. **Normalization is the critical detail.** Random windows are normalized using constants
   computed over the **consensus set**, not over themselves — otherwise the arms would be on different
   scales. The project has fallen into that trap once.
3. **4,185 windows in arm B** vs 37,204 in arm A. The CI is wider, which is part of the reason
   marginal CIs overlap.
4. **Random windows are not neutral.** The genome is dominated by non-regulatory sequence.

## Files

- `results/slumpregioner_20261130-201411.json`
- `results/slumpregioner_A_toppankrad.parquet`, `..._B_slump_med_signal.parquet`,
  `..._C_slump_allt.parquet` (per-window values, so diagnostics do not require a re-run)
- `scripts/slumpregioner.py`
