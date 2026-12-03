# Results: The Model's SC Selectivity Is SOX-Driven

**Pre-registration:** `docs/motivberoende_prereg.md` (`fa292ec`) with addendum (`f293f60`).
**Run:** 2026-11-25. **Outcome: DESIGN RULE HOLDS.** All three criteria pass.

---

## Summary

| set | n | `d_sox` | `d_rand` | **difference** | 95% CI |
|---|---|---|---|---|---|
| **A class 2-like** | 2,018 | 0.2587 | 0.0073 | **+0.2572** | [+0.2247, +0.2892] |
| **B matched background** | 1,322 | 0.0636 | 0.0036 | **+0.0679** | — |

Disrupting SOX2 sites lowers the model's `log2(P1SC/P1HC)` by 0.26 units. Disrupting **the exact same number of bases elsewhere in the same sequence** lowers it by 0.007 — practically zero.

And the effect is **3.8× larger in class 2-like peaks than in matched non-class-2 peaks.**

---

## Outcome Against Pre-registration

| criterion | requirement | measured | outcome |
|---|---|---|---|
| **S1′** SOX dependence | median > 0, CI excludes zero | **+0.2572** [+0.2247, +0.2892] | **PASS** |
| **S2′** polarity | larger in A than in B | 0.2572 vs. 0.0679 | **PASS** |
| **S3′** floor | shuffle ≥ ΔSOX | **1.9688** vs. 0.2587 | **PASS** |

Dinucleotide shuffling lowers scores 7.6× more than SOX ablation. The floor works: the model reads sequence order, not just base composition.

---

## What This Means for the Goal

Three prerequisites for designing a synthetic enhancer have now been tested, each separately pre-registered:

| prerequisite | status | metric |
|---|---|---|
| Oracle beats the best public model on the right cell types | **holds** | +0.198 vs. AlphaGenome 2, validated in another lab |
| Oracle can score sequences outside known peaks | **holds** | AUROC 0.9594 open vs. closed |
| **Oracle's selectivity follows an explainable rule** | **holds** | SOX dependence +0.2572, 3.8× above background |

The third was the missing one, and it is decisive. Without it, every design candidate would be good *for unknown reasons* — and a candidate you cannot explain you cannot improve, debug, or defend.

**There is now a rule the model demonstrably follows, and it is the same one the literature points to:** SOX dominates class 2 peaks (PNAS 2024: Sox3 p = 1e-631, SOX motifs in over 60%), we verified enrichment ourselves (37.6% vs. 28.9%, p = 0.001), and now we know the model's prediction actually depends on them.

Design can build on SOX grammar and be explainable.

---

## The Original Design Was Not Evaluable — and Why That Is Recorded Here

The first run gave `NO-GO FOR MOTIVBASERAD DESIGN`. **That outcome was invalid.**

SOX2 hits per element: Eh5 **1**, Eh7 **0**, Eh1 **0**, Eh3 **1**. You cannot ablate a motif that is not there — at Eh7, ΔSOX is identical to WT by construction, and the 0% percentile is an artifact of that.

The cause is statistical: class 2 peaks have **0.64 SOX2 hits on average** and 46.2% have at least one. Choosing four elements and expecting ablatable motifs in all of them was a design error. The earlier SOX2 enrichment could be measured precisely because it aggregated across 4,378 peaks.

The addendum changed the **unit of analysis** from four elements to ~2,000 peaks, with a paired design where each peak is its own control. **No threshold was changed.** Both original and addendum are in git, in order, so the change is auditable.

This is the sixth time in the project a pre-registered criterion turned out to measure the wrong thing — and the first time the flaw was *too little data per unit* rather than the wrong comparison.

---

## The Four Canonical Elements — Illustration, Not Test

| element | class | SOX2 | WT | ΔSOX | drop |
|---|---|---|---|---|---|
| Eh5 | 2 | 1 | +3.448 | +3.154 | +0.295 |
| Eh7 | 2 | **0** | +2.586 | +2.586 | 0.000 |
| Eh1 | 1 | **0** | −0.522 | −0.522 | 0.000 |
| Eh3 | 1 | 1 | −0.541 | −0.718 | +0.177 |

Notably, the model gives Eh5 and Eh7 strongly positive SC selectivity (+3.4 and +2.6) and Eh1/Eh3 negative (−0.5) — **the same polarity as our H3K27ac measurement** (+3.55/+4.14 vs. −4.09/−8.84), and the same as ATOH1 CUT&RUN. Three independent measures of the same split.

Yet Eh7 has zero SOX2 hits and still retains +2.586. Its selectivity therefore comes from something other than SOX2 `MA0143.5` — which is completely consistent with the paper's top-ranked motif being **Sox3**, not Sox2, and the SOX family sharing the core motif `CCWTTGT`.

---

## Limitations

1. **The effect is modest in absolute terms.** 0.26 log2 units, not a collapse. Real enhancers have redundant grammar — multiple sites, multiple factors. Compare Flotoswitch reporting 3.48 → 0.39 on their *engineered* sequence: a designed sequence can depend completely on a single motif in a way a natural enhancer does not. That is not an objection to our number, but a reminder of what it measures.
2. **One motif, one matrix.** SOX2 `MA0143.5`. The paper's top-ranked motif is Sox3, which we do not have locally. A family-wide ablation would be stronger, and Eh7's zero hits show why.
3. **The model, not the cell.** SOX dependence in the model means the model learned to read SOX. That SOX is necessary in the cell has been shown in zebrafish for `eh7` (PNAS 2024, mutation of all SOX sites abolished GFP expression) — but not by us.
4. **One model, one seed.** `model_best.pt`. Seed variance is unmeasured.
5. **It does not test whether a designed sequence works.** That requires an MPRA or reporter.

## Files

- `results/motivberoende_v2_20261125-013009.json` (active)
- `results/motivberoende_20261125-012649.json` (original design, not evaluable)
- `scripts/motivberoende.py`, `scripts/motivberoende_v2.py`
