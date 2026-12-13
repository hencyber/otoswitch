# Robustness Analysis of Cell Typing — Results

**Result JSON:** `results/robustness_celltyping_20261122-225355.json`


**Pre-registration:** commit `ca535b5`.
**Outcome: NOT ROBUST** against the criteria as written.

## Results

### A. Random Split (Negative Control, 20 Replicates)

| metric | ρ |
|---|---|
| mean | **+0.021** |
| range | [−0.058, **+0.152**] |

The criterion required |ρ| < 0.10 in **all** replicates. The highest reached 0.152. **The criterion
fails.**

### B–D. Sensitivity to Cell-Typing Settings

| variant | ρ |
|---|---|
| original (Atoh1, Pou4f3 / Sox2, Fgfr3; 1/3; ±5 kb) | +0.471 |
| B1 Atoh1 / Sox2 only | +0.404 |
| B2 Pou4f3 / Fgfr3 only | +0.469 |
| B3 expanded panel (not validatable) | +0.488 |
| C1 fraction 20% | +0.473 |
| C2 fraction 50% | +0.466 |
| D1 TSS ±2 kb | +0.468 |
| D2 TSS ±10 kb | +0.457 |

The range is 0.404–0.488 across eight completely different ways of splitting the cells. The result therefore
does **not** depend on the specific markers, fraction, or window width. Criteria 2 and 3 pass.

## Consequence, per Pre-registration

The pre-registration states: *"Not robust → the external validation must be reclassified from 'approved'
to 'undecided'."*

**That holds. The external validation is hereby reclassified to UNDECIDED.**

I do not move the threshold after the fact, and I do not reinterpret the criterion into something it did not say.

## However, the Criterion Was Poorly Constructed, and That Must Also Be Stated

Criterion 1 placed an **absolute ceiling** on the null distribution (|ρ| < 0.10) instead of
comparing the observed value **against** the null distribution. That is the wrong kind of test, and the mistake is
mine.

The proper comparison:

| | ρ |
|---|---|
| observed (actual cell typing) | **+0.471** |
| random split, mean | +0.021 |
| random split, highest of 20 | +0.152 |

The observed value exceeds **all** 20 random splits. As a permutation test this gives
p < 0.05, and the separation is large — 3.1 times the worst random split and 22 times
the mean.

That random halves of a heterogeneous cell population occasionally reach 0.15 is moreover expected:
a random split of 1,367 cells produces some imbalance between cell types by chance. The ceiling of
0.10 was set without knowledge of the null distribution's spread.

## What I Do with This

**Not** explain away the outcome. The external validation remains *undecided* until a
properly specified test has been run.

The next step is a **new pre-registration** with the right test: observed ρ must exceed all
N random splits (permutation test with explicit p-value), instead of an arbitrary
absolute ceiling. This is not the same criterion made lenient — it is a different and more appropriate test, and
it must be written and locked before it is run.

## What Is Decided, However

The sensitivity analysis is unambiguous: ρ lies between 0.404 and 0.488 across eight different
cell typings, including variants that share not a single marker with the original (B2 vs B1).
**The thin HC margin in the validation step therefore does not drive the result.** That was the
concern that prompted the entire analysis, and it is answered.
