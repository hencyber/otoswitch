# Pre-Registration: Can the Model Distinguish Open Chromatin from Closed?

> *English translation of the original Swedish pre-registration (original timestamped commit preserved in git history). No thresholds, numbers, or criteria were modified.*

**Written:** 2026-11-25, prior to measurement. **Committed before the first run.**

---

## 1. The Gap

Plan B was trained on `data/processed/peak_matrix.parquet` — **peaks only**. The model has never
seen a closed region, and we have never evaluated it on one.

That makes our standing result narrower than it sounds. The claim

> Plan B ρ = 0.4255 vs AlphaGenome 2's 0.2279, paired difference +0.1976 [+0.1418; +0.2513]

concerns **relative signal among peaks**. It is conditioned on already knowing where the peaks are.
If the model cannot distinguish an open region from a closed one, it is not an accessibility
predictor but a ranker of already-known elements.

That is the first question a reviewer will ask, and it is unanswered. `sjalvgranskning.md` items 6
and 7 lie adjacent to it but do not cover it.

**And the question has practical importance for the project's goal.** If the model is to be used to
design a synthetic enhancer, it must be able to say that an *engineered* sequence is active — a
sequence not present in any peak set. If it can only rank among real peaks, it is unfit for design.
This test determines whether the tool holds up for what it is meant to be used for.

---

## 2. The Sets

Everything on **chr6 and chr18**, the project's strictly held-out test chromosomes. The model has
never trained on them.

**Open (positives):** reproducible P1SC ATAC consensus peaks per `consensus_reproducible`, with
genome-normalized signal ≥ the median — the same definition as in `ef05308`. Centered to 1,000 bp,
the model's input width.

**Closed (negatives):** 1,000 bp windows on the same chromosomes that **do not overlap any peak in
any of our GSE150010 files** — neither ATAC (P1SC, P1HC, P21cSC, P21uSC), histones (H3K4me1,
H3K27ac, H3K27me3, H3K4me3), nor ATOH1 CUT&RUN. That is, windows where none of twelve measurements
observed anything.

This is a stricter definition than "not a P1SC peak": a window that is open in hair cells but
closed in supporting cells is not closed chromatin, it is cell-type-specific chromatin, and calling
it negative would make the test easier than it should be.

Windows overlapping `chrN_random`/`chrUn` or containing > 10% `N` in mm10 are excluded. Equal
numbers of closed and open windows, drawn with seed `RANDOM_SEED = 20261122`.

---

## 3. Metric and Controls

The model's predicted **P1SC** level is used as the score. AUROC across open vs closed, with
95% CI from 1,000 bootstrap resamples of regions.

| arm | what it tests |
|---|---|
| **the model** (predicted P1SC) | primary signal |
| **GC content** | do we beat trivial sequence statistics? |
| **permuted labels** | pure background, should yield AUROC ≈ 0.5 |

The GC arm is the one that matters. GC content predicts open chromatin surprisingly well, and a
model that does not beat it has learned nothing beyond base composition.

---

## 4. Criteria

### B1 — The Model Beats GC Content

The model's AUROC must be higher than that of GC content, with **non-overlapping 95% CIs**.

*This criterion fails if* GC content is equally good. Then the model has not learned sequence
grammar beyond base composition, and its predictions on engineered sequences are no more
informative than counting G and C. That would be a serious setback for AP3, since design relies on
the model being able to evaluate novel sequences.

### B2 — AUROC at Least 0.70

Absolute threshold on the model's AUROC.

*This criterion fails if* the model lies near chance (0.5) despite beating GC. Then the difference
over GC is real but too small for the model to serve as an oracle. The 0.70 threshold is
deliberately set low: it is the level where a classifier begins to be practically useful, and we
want to know whether the model is *usable*, not whether it is excellent. Setting it higher would be
demanding something we did not train for — the model was trained on a regression objective among
peaks, not on open/closed classification.

### B3 — The Existing Result Still Stands

On the open set alone, the differential SC-vs-HC correlation must be **unchanged** within the
bootstrap CI compared with the `planb_eval` runs.

*This criterion fails if* the new region set yields a different ρ than previously reported. Then we
are not measuring the same thing as before, and B1/B2 cannot be related to the standing result.
This is a check that the sets are comparable, not a hypothesis.

### Outcomes

- **Tool holds:** B1, B2, and B3 pass. The model distinguishes open from closed better than
  sequence statistics, and the standing result holds. It can be used to evaluate engineered
  sequences, with the precision indicated by AUROC.
- **Narrower than we thought:** B1 passes but B2 fails → the model knows something, but too little.
  The claim must be qualified to "ranks among open regions."
- **No-Go for design:** B1 fails → the model does not beat GC content on open vs closed. Then it
  cannot be used as an oracle for synthetic sequences, and the prerequisite for AP3 is absent.

No thresholds are adjusted after the run.

---

## 5. What I Already Know

Flotoswitch's Test C1/C2 reports that their `SmallCNN v1` reached AUROC 0.7614 on unselected tiles
at *Atoh1* and *Pou4f3*, against AlphaGenome 2's 0.8581 — i.e., AG2 was better there. That is a
different model version, different regions, and a different selection, and their numbers are not
used as a reference. **However, the expectation is therefore that our model may land around
0.7–0.8**, and that should be stated here rather than pretending otherwise.

I have not computed any AUROC, in any variant, for our model.

---

## 6. What the Test Does Not Decide

1. **It does not compare against AlphaGenome 2.** AG2 calls on thousands of closed windows cost
   quota and require their own pre-registration. The question here is whether *our* model is fit
   for design, not who is best.
2. **Open/closed AUROC is not activity.** That the model can say "this looks like open chromatin"
   is necessary but not sufficient to evaluate a synthetic enhancer.
3. **The model was not trained for this.** It was optimized on regression among peaks. A weak
   outcome means it is unfit as a classifier — not necessarily that the architecture or data are
   wrong.

## 7. Reporting

JSON to `results/`: AUROC with CI for all three arms, number of open and closed windows, definition
of closed, B1–B3 with outcomes, the ρ comparison for B3, sha256 for model weights, genome build,
git commit, timestamp. Plus `docs/bakgrundstest_resultat.md`.
