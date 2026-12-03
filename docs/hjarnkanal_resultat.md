# Results: Six-Channel Model with CNS

**Pre-registration:** `docs/hjarnkanal_prereg.md`, commit `2b4901f`.
**Run:** 2026-11-25. **Outcome: NO-GO.** C3 fails. **AP3 is not opened.**

---

## Summary

| criterion | requirement | measured | outcome |
|---|---|---|---|
| **C1** the brain channel works | beats all controls | ρ = **+0.5111** vs. naive 0.2371, GC 0.1814 | **PASS** |
| **C2** no degradation | within [0.3839, 0.4664] | **+0.4311** on the exact same 1,809 windows | **PASS** |
| **C3** control value reproduced | Eh5, Eh7 below p25 | **65.8th and 75.9th percentile** | **FAIL** |

The brain channel works well overall — and fails at the exact point where it must be trustworthy.

---

## C1 and C2: The Channel Works and Cost Nothing

| arm | ρ | 95% CI |
|---|---|---|
| **brain channel** | **+0.5111** | [+0.5026, +0.5188] |
| naive control | +0.2371 | [+0.2270, +0.2472] |
| GC control | +0.1814 | [+0.1721, +0.1910] |
| permutation control | +0.0030 | — |

48,945 held-out windows on chr6/chr18. All intervals non-overlapping.

And the cell-type axis is unharmed: **ρ = +0.4311** [+0.3931, +0.4744] on the exact 1,809 windows used by the reference. Six outputs and 26,000 extra training windows cost nothing.

The model has 975,238 parameters, trained for 12 epochs on **GPU** (RTX 4070 Laptop), best validation loss 0.25516 at epoch 8.

---

## C3: The Model Cannot Certify CNS Silence

| element | class | measured brain | predicted brain | percentile | log2(SC/brain) |
|---|---|---|---|---|---|
| **Eh5** | 2 | **0.0000** | 0.2393 | **65.8** | +3.918 |
| **Eh7** | 2 | **0.0000** | 0.4163 | **75.9** | +3.394 |
| Eh1 | 1 | 1.1332 | 3.7942 | 96.7 | −0.688 |
| Eh3 | 1 | 0.0000 | 0.8141 | 85.6 | −0.352 |

The class 2 enhancers measure **exact zero** in P0 brain. The model places them in the **upper half** of predicted brain accessibility.

### This Is Not a Threshold Artifact

I checked before letting the outcome stand:

- The model **can** predict low values: 14.5% of test windows receive exact 0, and p25 is at 0.0257.
- The channel **genuinely separates**: windows where measured brain is zero receive a predicted median of 0.0754; windows with signal receive 0.8749. An **11.6× separation**.
- However, only **30.5%** of measured-closed windows fall below p25 — the criterion is strict.
- **And it does not matter:** Eh5 and Eh7 lie at the 65.8th and 75.9th percentiles. Even a requirement of "below the median" would have failed.

The failure is therefore not that the threshold was too harsh, but that the model places these specific elements high.

### Why, and Why It Is Serious for AP3

The likely explanation: Eh5 and Eh7 are strong, open, SOX-rich regulatory elements. The model has learned that *this looks like an enhancer* — and enhancer-like sequence triggers signal in **every** tissue channel. It has not learned tissue-specific exclusion for them.

The fact that Eh1 receives the highest score of all four (96.7th percentile) and actually **is** the only element with measured brain signal (1.1332) shows that the channel is not blind. It has learned something real. But it cannot say *no*.

**This is the exact failure mode that makes AP3 indefensible.** A designed enhancer will be maximally enhancer-like — that is its entire purpose. If the model assigns high brain scores to strong elements even when they measure zero, it cannot certify that a candidate is CNS-silent. And a screen that cannot say no is not a screen.

---

## What Follows, According to the Pre-registration

> **No-Go:** C1 or C3 fails → CNS cannot be predicted with these data. Then AP3 must not be opened, and the next step is to find cochlea-adjacent negative tissue instead of whole forebrain.

**AP3 is not opened.** The stage-gate stands, now for a measured reason rather than a formal one.

The next step that would actually move the question: negative tissue that resembles the cochlea more closely than whole forebrain does. ENCODE P0 forebrain is whole tissue, dominated by neurons and glia, and differs from cochlear epithelium in more than just "not the target cell." A model that must learn *not active in CNS yet active in supporting cells* needs negatives that share epithelial context — otherwise it learns to distinguish brain from epithelium rather than CNS from target cell.

---

## What Was Still Gained

1. **The brain channel works overall** (ρ = 0.51, 11.6× separation). It is usable for ranking, not for certification.
2. **The cell-type axis is unchanged** (0.4311 vs. the reference's 0.4255). The six-channel model cost nothing, so it can replace the four-channel model without loss.
3. **We now know why AP3 must not be opened**, and it is a concrete, actionable reason — not merely a precautionary principle.

---

## Limitations

1. **Single seed.** `model_best.pt` from seed 20261122. Seed variance is unmeasured.
2. **Four elements.** C3 rests on Eh5/Eh7 plus two controls. An aggregate test across many measured-closed strong elements would be stronger — though the 30.5% figure above points in the same direction.
3. ***Stria vascularis* is still missing.** Rule 11 requires it as well.
4. **Damaged adult supporting cell is missing.** The first clause of Rule 11 remains unmeasured.

## Files

- `results/hjarnkanal_20261125-020647.json`
- `results/planb_v2/model_best.pt`, `training_history.json`
- `data/processed/peak_matrix_v2.parquet` (531,985 windows, sha256 in `.meta.json`)
- `scripts/build_peak_matrix_v2.py`, `scripts/train_planb_v2.py`, `scripts/eval_hjarnkanal.py`
