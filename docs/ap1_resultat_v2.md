# AP1 Test 1 — Re-Run with Corrected Window

**Run:** `results/ap1_test1_20261122-203552.json`
**Outcome against the pre-registered criteria: still NO-GO.**

## What Changed — and What Did Not

Only one thing: window width went from 131,072 bp (±65.5 kb) to 524,288 bp (±262 kb).

This is **not** a post-hoc adjustment. The analysis plan had always stated "±500 kb around Atoh1";
the code ran ±65.5 kb. The PNAS supplements showed that eight of nine mapped Atoh1 enhancers lay
outside the window the code actually used, including both Class 2 enhancers. The code was corrected
to match the plan. **No thresholds have been touched.**

The centers of the random windows are now held fixed via `RANDOM_MARGIN`, independent of window
width.

## Results, Side by Side

| arm | ±65.5 kb | ±262 kb |
|---|---|---|
| **Primary signal SC vs HC** | +0.190 | **+0.239** |
| Control: naive mean activity | +0.163 | +0.175 |
| Control: wrong cell type | −0.066 | −0.116 |
| Control: sequence GC | +0.104 | +0.064 |
| Control: permuted labels | +0.010 | +0.010 |

n = 5,899 bins (vs 2,052).

| criterion | ±65.5 kb | ±262 kb |
|---|---|---|
| ρ ≥ 0.30 | FAIL (0.190) | **FAIL (0.239)** |
| CI excludes zero | PASS | PASS |
| Beats all control arms | FAIL | **PASS** |

**Outcome: NO-GO.** The primary metric lies below the pre-registered threshold. Two of three
criteria are not enough — that was the entire point of setting three.

## What Actually Improved

Per window, run 1 vs run 2:

| | ±65.5 kb | ±262 kb |
|---|---|---|
| median ρ | **+0.016** | **+0.192** |
| range | −0.350 … +0.414 | **+0.023 … +0.454** |
| negative windows | 5 of 11 | **0 of 11** |

In the first run, the random windows scattered symmetrically around zero, and the pooled signal
came mostly from differences *between* windows. Now **all eleven windows are positive**. The
earlier pattern was therefore largely an artifact of windows that were too narrow and too few bins
per window — not solely an absence of signal.

The model thus carries a weak but consistent cell-type signal that is now distinguishable from the
naive baseline (CI 0.213–0.264 vs 0.150–0.201, non-overlapping). It is still too weak to build AP2
on.

## Post-Hoc Finding — Hypothesis, Not Result

At the 70 bins overlapping the mapped Atoh1 enhancers, ρ = **+0.737** [0.607, 0.806].

That is the strongest signal we have seen, and it is tempting to make it the headline. It does not
qualify as a result, for three reasons:

1. **Post-hoc analysis.** The arm was not in the pre-registered plan. It was added after the
   enhancer coordinates became known.
2. **A single locus.** Only the Atoh1 window contains mapped enhancers. Atoh1 was already the
   outlier in run 1 (+0.414 vs median +0.016).
3. **n = 70 bins.** Small, and all from the same region.

It is, however, a good **hypothesis**: that the model is substantially better at genuine regulatory
elements than across the genome at large. That is testable — but must be pre-registered and run
across many loci before it can be called anything.

## Decision

Unchanged: **No-Go for AP2 on the AG2 track.** Plan B stands.

Two runs, same criteria, same conclusion. The second run fixed a genuine implementation bug and
yielded a clearly better result — but not good enough. That 0.239 < 0.30 is the entire difference
between a pre-registered decision and a post-hoc narrative.
