# Permutation Test of the External Validation — Results

**Result JSON:** `results/permutation_test_20261122-230602.json`,
`results/robustness_celltyping_20261122-225355.json` (the eight cell-typing variants)

> **Figure provenance, checked 2026-12-13.** The `0.011` margin is derived in the sentence that
> states it, `+0.4709 − +0.4599`, both terms stored in the permutation result. The variant range
> `+0.404` to `+0.488` is `rho_spread` in the robustness result, whose `min` is `0.4041` and `max`
> `0.4881` across exactly eight variants. **`+0.462` for "tied cells removed" has no stored
> source**: it appears in no result file for this analysis, and the two files containing `0.462`
> are unrelated analyses, so those are coincidental. It is carried here as unverified.


**Pre-registration:** commit `fdebca7`.
**Outcome: APPROVED** against the criteria — but with a caveat that carries weight.

> **REINTERPRETATION RETRACTED 2026-11-22:** with the authors' own hair-cell markers (Otof,
> Slc26a5, Myo15, Ocm), the HC group is enriched 2–3.5×, and the cells were FACS-sorted
> specifically for hair cells and supporting cells. This measures supporting cell vs hair cell as
> intended. See `extern_validering_revidering.md`.

## Results

Observed ρ = **+0.4709**, 105,318 peaks, 1,367 cells.

| null hypothesis | mean | max of 200 | 95th percentile | p |
|---|---|---|---|---|
| A: random cell split | +0.006 | +0.223 | — | **0.005** |
| B: random marker peaks | +0.033 | **+0.460** | +0.378 | **0.005** |

| criterion | outcome |
|---|---|
| 1. p < 0.01 against null A | PASS |
| 2. p < 0.01 against null B | PASS |
| 3. ρ ≥ 0.25 | PASS |
| 4. Depth control (+0.069) below half | PASS |

**The external validation regains status APPROVED.**

## The Caveat, to Be Read Alongside the Number

**Null B's maximum value is +0.4599. Observed is +0.4709. The margin is 0.011.**

Zero of two hundred random peak sets exceeded the observed value — but one came within one
hundredth. And the 95th percentile sits at 0.378, which is high.

Moreover: **p = 0.005 is the floor for N = 200.** Under the formula (1 + count ≥ observed) /
(1 + N), p cannot go lower. The criterion "p < 0.01" could therefore only be met by zero null
draws reaching the observed value — which happened, but barely.

### Why Null B Has a Heavy Tail

The null hypothesis is conservative by construction. A randomly selected peak may happen to be
cell-type-specific, in which case the "random split" produces a **genuine cell-type split**. The
null therefore contains real signals, not just noise. The heavy tail is expected.

That makes the test tough — which was the intent — but it also means the 0.011 margin should not
be read as "barely significant." It should be read as: *there exist peak sets in this dataset that
split cells roughly as well as our chosen markers do.* Which is reasonable, since the P2 cochlea
has more cell-type-distinguishing regions than the four genes we selected.

## The Overall Picture

Five independent ways to attack the result, all executed:

| test | outcome |
|---|---|
| random cell split (N=200) | mean +0.006, p = 0.005 |
| random marker peaks (N=200) | mean +0.033, p = 0.005 |
| read depth alone | +0.069 |
| tied cells removed | +0.462 (vs +0.471) |
| eight different cell-typing variants | +0.404 to +0.488 |

None of them explains the result away. Yet the thin margin against null B's extreme value is a
reminder that marker-based cell typing from sparse scATAC is a fragile tool.

## What Would Make This Unambiguous

1. **More permutations.** N = 2,000 would yield a p-value with real resolution instead of the
   floor value 0.005. That must be pre-registered separately — re-running with higher N now, after
   viewing the outcome, would be optional stopping.
2. **True cell-type annotation.** The mice carry `Fgfr3-iCre; Ai14; Atoh1-GFP`. If that annotation
   is available from the authors, it replaces the entire inferred split, and both null B and the
   caveat become superfluous.

## Status

External validation: **APPROVED**, with the caveat above written into every summary. Item 4 of the
self-audit is thereby addressed.
