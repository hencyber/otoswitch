# Results: Can the Model Distinguish Open Chromatin from Closed?

**Pre-registration:** `docs/bakgrundstest_prereg.md`, commit `330b4d6`.
**Run:** 2026-11-25. **Outcome: TOOL HOLDS.** All three criteria pass.

---

## Summary

| arm | AUROC | 95% CI |
|---|---|---|
| **the model** (predicted P1SC) | **0.9594** | [0.9562; 0.9627] |
| GC content | 0.7910 | [0.7837; 0.7984] |
| permuted labels | 0.4957 | — |

6,391 open vs 6,391 closed 1 kb windows on chr6 and chr18, the project's strictly held-out test
chromosomes.

**The model distinguishes open from closed at AUROC 0.96 — despite never having been trained on a
single closed region.** It beats GC content by a wide margin with non-overlapping intervals.

---

## Outcome Against Pre-Registration

| criterion | requirement | measured | outcome |
|---|---|---|---|
| **B1** beats GC content | non-overlapping CI | 0.9562 > 0.7984 | **PASS** |
| **B2** AUROC ≥ 0.70 | ≥ 0.70 | **0.9594** | **PASS** |
| **B3** existing ρ stands | 0.25–0.65 | **+0.5736** | **PASS** |

---

## What It Means for the Project's Goal

The goal is to regenerate hair cells. The path there runs through a synthetic enhancer, which
requires an oracle capable of evaluating an **engineered** sequence — a sequence not present in any
peak set.

Before this test, we did not know whether the model could do that. It was trained solely on peaks,
and the claim ρ = 0.4255 concerned relative signal *among* known elements. A ranker of already-known
peaks is unfit for design.

**Now we know it does more than that.** It has learned sequence grammar that generalizes to regions
it has never seen, from a class it was never trained on. That is the first prerequisite for AP3,
and it holds.

It is also the project's first clearly positive pre-registered outcome since testing of the
maturation axis began — and it applies to the tool, not the premise.

---

## Two Things Not to Overinterpret

### Random Genome Is an Easy Negative

The closed windows are randomly drawn mm10 regions with no overlap against any of **thirty**
measurement files (all ATAC, all histone marks, ATOH1 CUT&RUN; 164,466 merged intervals). That is a
strict definition of closed — but random genome is mostly repetitive and intergenic, with different
base composition. That GC content alone reaches 0.79 shows precisely that.

The hard task for design is a different one: distinguishing a sequence that **looks** like an
enhancer from one that functions. That is not tested here, and requires MPRA data.

**AUROC 0.96 on open vs closed is necessary, not sufficient.**

### B3 Came Out Higher Than the Reference, and That Is Not an Improvement

ρ = +0.5736 vs previously reported 0.4255. The difference lies in the region set: here consensus
P1SC peaks on chr6/chr18 centered to 1 kb, in the reference run a different set. That is a
partially easier set, not a better model.

The criterion was set as an *interval* (0.25–0.65) precisely to catch both drops and implausible
increases. +0.57 lies within it, which was the point: the sets are comparable. Citing +0.57 as the
project's result would be wrong — the standing number is still 0.4255 on the reference set.

---

## What This Closes

`docs/sjalvgranskning.md` had an open gap that was never numbered: the model had never encountered
a negative class. That gap is closed.

Still open in the same document: item 1 (we have never seen raw data), item 2 (replicate
concordance — partially addressed through the maturation axis concordance measurements), item 6
(evaluation regions chosen using ground truth), and item 7 (margin over the naive arm).

---

## Limitations

1. **No comparison with AlphaGenome 2.** AG2 calls on 12,782 windows cost quota and require their
   own pre-registration. The question here was whether *our* model is fit for design, not who is
   best. Flotoswitch reports 0.7614 for their `v1` vs AG2's 0.8581 on unselected tiles at two
   genes — different regions, different model version, and not a reference we use.
2. **Open/closed is not activity.** See above.
3. **The model was not trained for classification.** It was optimized on regression among peaks.
   That it nevertheless reaches 0.96 is a generalization finding, but AUROC is not the metric it
   was optimized against.
4. **One model, one seed.** The reference runs used three seeds; this test uses `model_best.pt`.
   Seed-to-seed variance on this metric is unmeasured.

## Files

- `results/bakgrundstest_20261125-011834.json`
- `scripts/bakgrundstest.py`
- `docs/bakgrundstest_prereg.md`
