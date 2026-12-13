# Results: Tissue Exclusivity Is Predictable from Sequence

**Result JSON:** `results/exklusivitet_20261125-022124.json`

**Pre-registration:** `docs/exklusivitet_prereg.md`, commit `afa5d9f`.
**Run:** 2026-11-25. **Outcome: EXCLUSIVITY IS PREDICTABLE.** All three criteria pass.

---

## Summary

| arm | AUROC | 95% CI | information content |
|---|---|---|---|
| **sequence** | **0.8614** | [0.8482; 0.8747] | **0.3614** |
| GC content | 0.2168 | [0.1993; 0.2340] | 0.2832 |
| P1SC strength | 0.3807 | [0.3553; 0.4039] | 0.1193 |
| permuted | 0.5008 | [0.4772; 0.5258] | 0.0008 |

GC and strength lie **below** 0.5 — both predict promiscuity, not exclusivity. Therefore
information content, i.e., distance from 0.5, is compared.

| criterion | requirement | measured | outcome |
|---|---|---|---|
| **E1** sequence carries signal | ≥ 0.65, CI separated from GC and strength | **0.8614**, lower 0.8482 | **PASS** |
| **E2** Eh5/Eh7 classified correctly | above median | **89.7th** and **98.3rd** percentile | **PASS** |
| **E3** strength controlled out | \|ρ\| < 0.30 | **−0.2617** | **PASS** |

The comparison also holds strictly: sequence's lower CI bound 0.8482 exceeds GC's **upper**
information bound 0.8007 and strength's 0.6447.

---

## What This Solves

C3 failed because the regression model assigned Eh5/Eh7 high brain values. The diagnosis showed
why: strength predicts promiscuity, and the model applied that rule correctly.

**A classifier asked the question directly, with strength controlled out, finds them.** Eh5 at the
89.7th and Eh7 at the 98.3rd percentile — precisely the elements the regression model missed.

Practically for screening: **precision 0.659 at 50% sensitivity**, against a base rate of 0.292. A
2.3× lift. That means roughly two out of three of the candidates ranked highest by the classifier
are genuinely brain-closed, vs one out of three by guessing.

**AP3's safety arm is thus buildable in principle** — not by asking the regression model to say
no, but through a dedicated exclusivity classifier. That was the blocking question.

---

## The Most Important Objection: How Much Is Just GC?

**GC content alone yields information content 0.2832** — i.e., AUROC 0.7832 if the sign is
flipped. GC-rich predicts promiscuous.

The sequence model yields 0.3614. It **beats** GC with non-overlapping intervals, and the
difference is real. Still, a large part of the signal is compositional: *"exclusive"* is to a
substantial extent *"not GC-rich, not CpG-island-like."*

That has a concrete and uncomfortable consequence for design. An optimizer rewarded for
exclusivity can reach it by lowering GC content — without the sequence becoming CNS-silent in a
cell. **The model can be ranked against, but it can be fooled.**

Therefore: a design pipeline must hold GC content fixed (or match it to natural Class 2 enhancers)
and require the exclusivity score to rise *within* that constraint. Otherwise one is measuring
base composition and calling it safety.

> **Tested 2026-11-25** (`docs/gc_kontroll_resultat.md`). The objection did not hold. Under
> GC-matched evaluation (680 pairs, GC's own AUROC 0.4993 — coin flip), the sequence model retains
> **AUROC 0.7723** [0.7462; 0.7972]. GC explains 0.089 of the 0.8614, not the majority. Eh5 and
> Eh7 remain at the 85.0th and 96.7th percentiles among hundreds of peaks with nearly identical GC
> content.
>
> The conclusion therefore stands stronger than when it was written. The requirement for
> GC-matched comparison in the design pipeline remains — but now as a justified precaution, not as
> a rescue.

---

## Training Was Unstable, Yet the Result Is Robust

Validation loss across twelve epochs:

```
0.573  0.563  1.289  1.048  0.795  0.579  0.632  0.719  0.671  0.709  1.055  0.745
```

**Best epoch is 2.** Thereafter it oscillates between 0.56 and 1.29 while training loss drops
monotonically 0.54 → 0.22 — classic overfitting on 20,610 training windows.

That the result is nevertheless robust is shown by a smoke test with **one** epoch yielding AUROC
0.8707, vs the full run's 0.8614. **The signal is learned almost immediately, and further training
adds nothing.**

This is an honest caveat: the training recipe is not tuned, and I pre-registered twelve epochs
with best-checkpoint saving, which is what was run. However, the conclusion does not rest on a
lucky checkpoint choice.

---

## Limitations

1. **One negative tissue.** Whole forebrain. Exclusivity against brain is not exclusivity against
   everything, and Rule 11 also requires *stria vascularis* — which is not published as sorted
   data.
2. **Much of the signal is GC.** See above. That is the objection carrying the most weight.
3. **Classifier, not certifier.** 0.659 precision at 50% sensitivity is useful for ranking
   candidates, not for certifying that an individual sequence is safe.
4. **Correlation, not mechanism.** We know the signal exists, not what it is. A motif analysis of
   what distinguishes exclusive from promiscuous strong enhancers is the natural next step.
5. **One seed, one architecture.** Same CNN as Plan B, seed 20261122.
6. **No MPRA.** Like everything else in the project: the model can screen, not validate.

## Files

- `results/exklusivitet_20261125-022238.json`
- `results/exklusivitet/model_best.pt` (epoch 2)
- `scripts/exklusivitet.py`
