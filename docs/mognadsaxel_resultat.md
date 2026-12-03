# Results: The Maturation Axis Part 1 (Ground Truth)

**Pre-registration:** `docs/mognadsaxel_prereg.md`, commit `0b99a31`.
**Run:** 2026-11-23. **Outcome: NO-GO. Part 2 (the model) is not run.**

---

## Summary

The class 2 enhancers at *Atoh1* **do shut down** their H3K4me1 during maturation, and for `Eh7` this happens early — 91.5% of the drop is already complete by P6, just as the literature states.

However, the shutdown is **not specific**. A random region on chr6 with the same length, same TSS distance, and same H3K4me1 level at P1SC shuts down just as much. Eh5 lands at the 71st percentile of its own matched background distribution, Eh7 at the 90th — both below the pre-registered requirement of 95.

The entire supporting-cell genome loses H3K4me1 priming as the cell matures. Eh5 and Eh7 move along with that wave; they are not singled out by it.

---

## Outcome Against Pre-registration

| criterion | requirement | measured | outcome |
|---|---|---|---|
| **K1** class 2 closes, contrast group does not | both > 0 and difference ≥ 1.0 | +2.531 vs. +1.086, difference **+1.446** | **PASS** |
| **K2** above matched background | both > 95th percentile | Eh5 **46**, Eh7 **57** (decile-matched) | **FAIL** |
| **K3** P6 step carries the effect | at least one ≥ 50% by P6 | Eh5 42.6%, **Eh7 91.5%** | **PASS** |

**Go/No-Go per pre-registration:** K2 fails → **No-Go**. Part 2 is not run.

---

## Measurements

Genome-normalized H3K4me1 (each replicate scaled by its own mean `signalValue` across all peaks in the file), mm10, GSE150010.

### Target Group — Class 2

| region | P1SC | P6SC | P21cSC | P21uSC | log2 P1/P6 | log2 P1/P21c |
|---|---|---|---|---|---|---|
| Eh5 | 2.528 | 1.738 | 0.673 | 1.023 | +0.538 | +1.894 |
| Eh7 | 2.904 | 0.533 | 0.314 | 1.045 | +2.424 | +3.168 |

### Contrast Group — Should Not Close

| gene | P1SC | P6SC | P21cSC | log2 P1/P6 | log2 P1/P21c |
|---|---|---|---|---|---|
| Sox2 | 0.412 | 0.165 | 0.278 | +1.275 | +0.553 |
| Hes5 | 0.768 | 0.243 | 0.283 | +1.619 | +1.410 |
| Lfng | 3.942 | 1.740 | 4.599 | +1.175 | **−0.222** |
| Prox1 | 0.265 | 0.217 | 0.013 | +0.276 | **+3.607** |
| Fgfr3 | 0.364 | 0.093 | 0.166 | +1.865 | +1.086 |

**K1 passed, but weakly.** Only `Lfng` retains its priming through maturation. `Prox1` drops **+3.607** — more than Eh7. The criterion rests on the contrast group's *median*, and the median is rescued by three of five genes sitting in between. Had I set the criterion on max instead of median, K1 would have failed too. It is not a strong PASS, and must not be described as one.

### Broad Target Group — Dataset S4D

164 S4D genes on chr6/chr18, 2,593 unique P1SC peaks within ±200 kb:

- median log2(P1SC/P6SC) = **+0.893**
- median log2(P1SC/P21cSC) = **+0.866**
- fraction of peaks with log2(P1/P6) > 0.5: **64.3%**

The paper (PNAS 2024, main text, verified in our own copy) reports **82.5% (5,124 / 6,208)** of class 2-like peaks with log2FC < −0.5 between P1 and P6 — but on **ATAC accessibility**, not H3K4me1. Our 64.3% on H3K4me1 goes in the same direction with lower magnitude, on a different mark. The figure 82.5% has now been read from the primary source and is no longer secondhand.

That 64% of *all* P1SC peaks around these genes decline is simultaneously the very explanation for K2 failing: the background rate is so high that individual elements do not stand out.

### Control Arms

| arm | value | interpretation |
|---|---|---|
| permuted stage labels (n = 20) | mean −0.659, span [−3.03, +2.14] | observed +2.531 lies above all 20 — the measurement is **not noise** |
| orthogonal contrast P21cSC vs P21uSC | −0.597 and −1.703 | **not near zero** — but see correction below: this is cochlea vs. **utricle**, not two mature stages |
| naive baseline (S4D median) | +0.866 | Eh5 (+1.894) and Eh7 (+3.168) beat it, but not with margin against the spread |
| level dependence | Spearman(P1SC level, log2 drop) = −0.321 | weak; n = 7 regions, not interpretable |

The permutation arm is important: the shutdown is **real**. It is specificity that is missing, not the signal.

> **Correction 2026-11-30.** I described the orthogonal arm as "two mature stages." That is wrong.
> Verified against GEO's `Sample_source_name`: **`P21cSC` is cochlea, `P21uSC` is utricle** —
> `c` and `u` stand for organ, not treatment. The arm is therefore a **tissue contrast** at the
> same age, not an age comparison.
>
> That makes it a **stronger** orthogonal control than I thought: a different organ is a better
> "should not correlate" negative than two redundant ages. No outcome changes — the arm did its
> job — but the description was inaccurate, and the conclusion in the paragraph below applies to
> the difference between two organs, not between two ages.

That P21cSC and P21uSC differ by 0.6–1.7 log2 units at Eh5/Eh7 means that cochlear and utricular supporting cells differ substantially at these specific regions. Replicate concordance for P21uSC is also the lowest in the entire dataset (0.407).

---

## Rule 12: Is the Negative Outcome Real?

A false negative looks like a result and triggers no alarms. Before letting K2's FAIL stand, it was checked against the raw data — and **I found a flaw in my own pre-registration**.

K2 matches background on *decile* of P1SC level. Both target regions sit in the top decile, which is wide (0.10–2.49). The matched background therefore received median P1SC **0.40–0.49** vs. the targets' **2.53–2.90** — 5–6× weaker regions. Only 16% of the background lay within ±50% of the target's level. On weak signal, log2 ratios are unstable (pseudocount 0.01 makes 0.10 → 0.001 give +3.4), so background drops could have been inflated by the exact instability matching was meant to prevent.

Rerun with **caliber matching** (P1SC within ±25%, `scripts/maturity_part1_regel12.py`):

| region | target P1SC | background P1SC | observed | background median | percentile |
|---|---|---|---|---|---|
| Eh5 | 2.528 | 2.248 (n = 792) | +1.894 | +1.015 | **71.5** |
| Eh7 | 2.904 | 2.552 (n = 621) | +3.168 | +0.923 | **90.5** |

Now the background is genuinely matched. Percentiles rise — Eh7 from 57 to 90.5 — yet **both remain below 95**. The decile-matching flaw was real and did not change the outcome. **The negative result is verified.**

The asymmetry of this check is deliberate and stated in the script header: it may only **strengthen** a FAIL. Had caliber matching placed a target region above 95, the conclusion would have been "K2 is not evaluable as pre-registered, requires a new pre-registration" — not "K2 passes." Anything else would be post hoc rescue.

---

## What This Means

**Not** that the premise is wrong. This does not measure that.

What was shown: H3K4me1 at class 2 enhancers declines during maturation, early for Eh7, and it is not noise. What was not shown: that this decline is anything other than the general postnatal shutdown of the supporting cell's primed chromatin.

Three caveats that leave the question open rather than settled:

1. **n = 2.** The entire target group is Eh5 and Eh7. Two elements cannot carry a specificity test. That Eh7 lands at the 90.5th percentile in a two-element sample is indistinguishable from chance.
2. **Wrong mark for the question?** The paper's 82.5% applies to ATAC. H3K4me1 is priming, not activity — Tao et al. describe decommissioning as two-step, with H3K27 deacetylation as the second step. **H3K27ac exists in the data, but only for P1SC and P1HC**, not for P6 or P21. The maturation axis in H3K27ac therefore cannot be measured with what we have.
3. **The contrast group did not hold.** Four of five SC-identity genes also lose priming. The assumption that supporting-cell identity regions remain intact through maturation is not met in the data, and that was the assumption K1 rested on.

The third caveat is the same biology the clustering showed yesterday: accessibility and priming at supporting-cell genes do not separate what one hopes at these ages. Two independent analyses have now pointed to the same thing.

---

## What Is Not Done

No new threshold, no third matching variant, no reweighting of the contrast group to make K1 hold more strongly. The criteria were locked in `0b99a31` and the outcome stands.

A fourth attempt at the same question with the same data would be hunting for a formulation that passes. Moving forward requires either more class 2 elements (a genome-wide definition of class 2-like peaks, as the paper used, instead of two curated elements) or H3K27ac at P6 and P21 — data that do not exist in GSE150010. Both require their own pre-registration.

## Files

- `results/maturity_part1_20261123-230312.json` — pre-registered run
- `results/maturity_part1_regel12_20261123-230542.json` — Rule 12 check
- `scripts/maturity_axis_part1.py`, `scripts/maturity_part1_regel12.py`
- `src/otoswitch/maturity.py` — genome normalization

## A Note on Implementation

The pre-registration specified "Dataset S4D, TSS ±200 kb" without stating what *unit* is measured within the window. I chose P1SC peaks within the windows, since the paper's own unit is peaks (6,208 class 2-like peaks) and a 400 kb window as a whole is dominated by background. That choice was made **after** the pre-registration was committed, and it should be stated here rather than pass silently. It does not affect K1–K3, which are all decided on the curated regions.
