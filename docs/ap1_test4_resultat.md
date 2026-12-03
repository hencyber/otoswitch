# Test 4 — Results

**Run:** `results/ap1_test4_20261122-204031.json`
**Pre-registration:** commit `577d6f8`, written before computation.
**Outcome: NOT CONFIRMED.**

## Hypothesis

That AlphaGenome 2 would perform better on the cell-type difference at regulatory elements than
across the genome at large. The basis was the post-hoc finding ρ = 0.737 at the nine PNAS-mapped
Atoh1 enhancers.

## Results

n = 5,899 bins across eleven windows. cCRE stratification from ENCODE (`encodeCcreCombined`, mm10).

| group | n | primary signal | naive | wrong cell type |
|---|---|---|---|---|
| cCRE enhancer | 1,460 | **+0.206** [0.153–0.255] | +0.065 | −0.064 |
| cCRE promoter | 286 | +0.091 | **+0.297** | +0.269 |
| cCRE (all) | 1,842 | +0.193 | +0.078 | −0.036 |
| **other bins** | 4,057 | **+0.260** [0.229–0.290] | +0.276 | −0.147 |
| PNAS enhancers | 70 | +0.737 | −0.138 | **+0.416** |

Δρ (enhancer − other) = **−0.054**, CI [−0.115, +0.004].

| criterion | outcome |
|---|---|
| 1. ρ at enhancer cCREs ≥ 0.40 | **FAIL** (0.206) |
| 2. Δρ > 0, CI excludes zero | **FAIL** (−0.054) |
| 3. Beats naive arm on same bins | PASS |
| 4. Wrong cell type rises less | PASS |
| 5. n ≥ 100 | PASS |

## What It Means

**The hypothesis is falsified, not merely unconfirmed.** The model is not better at regulatory
elements — it is marginally *worse* (0.206 vs 0.260). The direction is wrong, not just weak.

At enhancer cCREs, the primary signal does clearly beat the naive arm (0.206 vs 0.065), so the
small signal present there *is* cell-type specific. But the level is low.

The promoter arm shows the opposite: there, the naive arm (0.297) is nearly three times stronger
than the primary signal (0.091), and wrong cell type (0.269) is nearly as strong. Promoters are
thus predicted by general activity, not cell type — exactly as the pre-registration anticipated and
the reason the enhancer arm was the one that counted.

## The Post-Hoc Finding Is Dismissed — and We Know Why

ρ = 0.737 at the 70 PNAS enhancer bins was reproduced. But the fourth control arm settles the
matter: at the **exact same bins**, the liver/brain prediction gives ρ = **+0.416**.

A prediction for completely the wrong tissue thus correlates strongly with measured
supporting-cell-vs-hair-cell at those bins. That is not cell-type understanding. It is a locus
where everything correlates — likely because the signal there is dominated by whether the region
is open at all.

Had we reported 0.737 as the finding, we would have published a number whose control arm was at
0.416. Criterion 4 was in the pre-registration precisely for this.

## Consequence

None. Test 4 was designed to be **unable** to alter Go/No-Go for AP2 — that decision was made on
Test 1's criteria and stands.

What Test 4 gives is that a tempting hypothesis is closed with data instead of lingering as
"interesting, should be followed up." Plan B continues unchanged.

## A Methodological Finding Gained

Per-bin correlation within open regions is a treacherous metric: both the naive arm and the
wrong-cell-type arm can reach 0.3–0.4 there. Evaluation of Plan B's CREsted model must use the
same four control arms — otherwise the same tempting numbers will return, this time for our own
model.
