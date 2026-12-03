# Robustness Analysis of Cell Typing — Pre-registration

> *English translation of the original Swedish pre-registration (original timestamped commit preserved in git history). No thresholds, numbers, or criteria were modified.*

**Locked by the commit introducing this file, before all computation.**

## The Question

The external validation gave ρ = 0.459, but the HC direction in the cell-typing validation step
had only an 8% margin. Is the result an artifact of **how we split the cells**?

## The Missing Control

We have never run the most basic test: **what happens if the cells are split
randomly?**

If a random split of the same cells also yields ρ ≈ 0.45, we are not measuring cell type at all
— then we are measuring something present in the data regardless of how it is split, and the entire external
validation fails. This is the only test that can completely invalidate the result, and it
should have been run first.

## Analyses

**A. Random split (negative control).** Split the 1,367 cells randomly into two equal-sized
groups, 20 independent replicates with fixed seeds. Compute ρ as in the main analysis.

**B. Sensitivity to marker choice.** Repeat cell typing with:
1. *Atoh1* vs *Sox2* only
2. *Pou4f3* vs *Fgfr3* only
3. expanded panel: *Atoh1, Pou4f3, Myo6, Myo7a* vs *Sox2, Fgfr3, Lfng, Hes5*

Variant 3 uses the validation markers for splitting. This invalidates the validation step for
that particular variant and it is reported solely as a sensitivity metric, never as confirmation.

**C. Sensitivity to split fraction.** Top/bottom 20%, 33% (original), and 50%.

**D. Sensitivity to TSS window.** ±2 kb, ±5 kb (original), ±10 kb.

## Criteria — Locked Before Computation

**Result is robust** requires all of:

1. **Random split yields |ρ| < 0.10** in all 20 replicates.
2. ρ ≥ **0.25** across all variants under B, C, and D.
3. No variant yields ρ exceeding the original's 0.459 by more than 0.10 — a sharply
   higher value at some arbitrary setting would indicate that the metric is unstable,
   not that we found a better setting.

**Not robust** → the external validation must be reclassified from "approved" to "undecided", and
reports updated accordingly. No post-hoc rationalization of which variant is
the "right" one.

## What Must Not Be Done

- No setting is selected post hoc as the correct one.
- The original setting (±5 kb, thirds, four markers) remains the main analysis
  regardless of whether any variant yields a higher ρ.
- The analysis is run once.
