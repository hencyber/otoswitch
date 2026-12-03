# Results: What Distinguishes Exclusive from Promiscuous Enhancers

**Pre-registration:** `docs/exklusivitet_motiv_prereg.md`, commit `9b15e63`.
**Run:** 2026-11-30. **Outcome: THE SIGNAL IS EXPLAINABLE** — 2 of 3 criteria pass.

---

## Summary

Exclusivity is **distal and CpG-poor**. Promiscuity is **promoter-proximal and CpG-rich**.

| metric | exclusive | promiscuous | median difference | p | outcome |
|---|---|---|---|---|---|
| SOX2 hits | 0.0000 | 0.0000 | +0.0000 | 1.0000 | **FAIL** |
| **CpG obs/exp** | **0.2111** | **0.3472** | **−0.1352** | **0.0010** | **PASS** |
| **log10 TSS distance** | **4.4681** | **3.2279** | **+0.6807** | **0.0010** | **PASS** |

679 GC-matched pairs, largest pairwise GC difference 0.004. GC can therefore not drive any of the
outcomes.

**Translated:** promiscuous strong enhancers lie a median of **1.7 kb** from a TSS. Exclusive ones
lie **29 kb** away. And the promiscuous ones are measurably richer in CpG at the same GC content —
i.e., CpG-island-like.

The hypothesis in the pre-registration is confirmed: what makes a strong cochlear region also open
in the brain is that it is a promoter, not a tissue-specific enhancer.

---

## M1 Failed, but Not for the Reason the Number Suggests

The median of SOX2 hits is **0 in both classes**, because roughly half of the regions lack any hit
at all. A median test on a zero-inflated count variable cannot detect a shift.

Rule 12 check using statistics suited to the data:

| metric | exclusive | promiscuous |
|---|---|---|
| mean SOX2 hits | **0.649** | 0.489 |
| fraction with ≥ 1 hit | **48.6%** | 37.8% |
| paired sign test, 390 non-tied pairs | exclusive had more in **237 (60.8%)** | p **< 0.0001** |

**SOX2 IS enriched in exclusive enhancers.** The direction is the pre-registered one, and the
effect is clear with a test that tolerates the zeros.

### Yet M1 Is and Remains a Failed Criterion

The pre-registration specified a median test. It failed. **Switching retroactively to a sign test
and calling the criterion passed would be precisely what Rule 4 exists to prevent**, and I will
not do it. The outcome stands at 2 of 3.

The diagnosis is therefore reported as a diagnosis, clearly separated from the outcome — yet it
must be reported, because writing *"SOX2 does not distinguish the classes"* would be factually
false.

---

## What It Means for Design

Before this test, the exclusivity score was a black box. Now there is a rule to optimize against,
and it has two parts:

| property | rule | established |
|---|---|---|
| **SC selectivity** | SOX grammar | ΔSOX +0.2572, 3.8× above background |
| **CNS exclusivity** | distal, CpG-poor | 29 kb vs 1.7 kb; CpG 0.21 vs 0.35 |

And an important nuance: **the properties are not independent.** M1's failure scenario anticipated
that an outcome without a SOX difference would mean selectivity and exclusivity had to be
optimized as two separate objectives. The diagnosis shows the opposite — SOX2 is enriched in both.
They point partially in the same direction, making the design problem easier than the worst case.

**Concrete design rule that follows:** a candidate should carry SOX grammar while simultaneously
looking distal and CpG-poor. Simply maximizing SOX without keeping CpG low risks a promoter-like
sequence — i.e., precisely the promiscuous class.

---

## Limitations

1. **Three predictions, not a genome-wide scan.** Hypothesis-driven. That CpG and TSS distance
   explain the signal does not mean they explain *all* of the 0.7723 AUROC.
2. **M1 was measured with the wrong statistic.** Seventh time in the project a pre-registered
   criterion measured the wrong thing — and the first time the error was the choice of *test
   statistic* rather than comparison, region, or unit.
3. **One motif for SOX.** `MA0143.5`. The paper's top-ranked is Sox3, which we do not have
   locally.
4. **Correlation, not causality.** That exclusive enhancers are distal does not mean distance
   causes exclusivity — both may follow from a third factor.
5. **One negative tissue.** Whole forebrain, throughout the project.
6. **679 pairs vs the previous run's 680.** A difference in RNG ordering during reconstruction.
   Not material, but noted.

## Files

- `results/exklusivitet_motiv_20261130-120235.json`
- `scripts/exklusivitet_motiv.py`
