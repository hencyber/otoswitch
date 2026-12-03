# Pre-registration: How Is a 200–350 bp Designed Sequence Scored?

> *English translation of the original Swedish pre-registration (original timestamped commit preserved in git history). No thresholds, numbers, or criteria were modified.*

**Written:** 2026-11-30, prior to measurement. **Committed before the first run.**

---

## 1. The Trap

Rule 11 specifies a candidate length of **200–350 bp**, so that the enhancer plus a minimal promoter fits within AAV's ~4.4 kb capacity. The model was trained on **1,000 bp**.

`train_planb.one_hot` always fills a (4 × 1000) matrix and leaves the remainder **all-zero** — the same encoding used for `N`. A 300 bp candidate is therefore scored as *"300 bp of sequence followed by 700 N"*.

Measured on real enhancers with known scores:

| element | full 1,000 bp | central 300 bp, zero-padded |
|---|---|---|
| **Eh5** | **+3.448** | **+0.348** |
| Eh7 | +2.586 | +1.086 |
| Eh1 | −0.522 | −0.592 |

**The signal collapses tenfold at Eh5.** Had the design pipeline been built on this, candidates would have been ranked by how much padding artifact they happened to survive, not by their content — and every score in AP3 would have been meaningless.

This is a prerequisite that must be resolved before the design specification is written, not after.

---

## 2. The Question

> Which embedding strategy allows a 300 bp core to be scored so that the result reflects the core, not the padding?

**Validation is built in:** for real enhancers we know the full 1,000 bp score. A useful strategy, applied to their central 300 bp, must reproduce a score that correlates with the full-length score.

---

## 3. The Strategies

All fill 1,000 bp with the core centered.

| strategy | flank |
|---|---|
| **zero-padding** | none — core first, remainder all-zero *(negative control, current behavior)* |
| **shuffled flank** | dinucleotide-preserving shuffle of the core itself, symmetrically |
| **tiling / repetition** | core repeated to 1,000 bp |
| **fixed neutral flank** | the same genomic flank for all candidates, from a region closed in all twelve GSE150010 measurements |

The fixed neutral flank is the only one that is identical across candidates, making scores comparable across them — but it risks contributing its own signal. Shuffled flank is composition-matched to the candidate but differs for each candidate. That trade-off is the entire reason to measure instead of choosing.

---

## 4. Set and Metric

**Set:** 400 strong SC-selective peaks drawn from the class 2-like set (`data/processed/klass2_lika_toppar.bed`) with seed `RANDOM_SEED = 20261122`, all on **chr6/chr18** — the model's held-out chromosomes.

**Reference:** the model's `log2(P1SC/P1HC)` on the full 1,000 bp window in which the peak sits.

**Metric per strategy:** Spearman ρ between the strategy's score on the central 300 bp core and the reference score, with 95% bootstrap CI (1,000 resamples).

---

## 5. Criteria

### I1 — zero-padding is inadequate

Zero-padding's ρ must be **lower** than at least one other strategy's, with non-overlapping CIs.

*This criterion fails if* zero-padding is as good as everything else. Then the problem I measured in Section 1 is not representative, and current behavior can be kept. Control criterion: it tests whether the trap is real across more than three elements.

### I2 — at least one strategy is usable

The best strategy's ρ must be **≥ 0.70** with lower CI bound above 0.60.

*This criterion fails if* no strategy reaches that bar. Then the model cannot score short sequences at all in a way that reflects their content, and **AP3 cannot use this model for candidate scoring.** The alternative is retraining at 300 bp, which is a separate effort. The 0.70 threshold is set so that ranking is largely preserved — a design pipeline needs to rank accurately, not reproduce absolute numbers.

### I3 — the strategy does not destroy polarity

For the best strategy, `Eh5` and `Eh7` must yield **positive** `log2(P1SC/P1HC)` and `Eh1` and `Eh3` **negative**, on their central 300 bp.

*This criterion fails if* the signs flip at the four elements for which we have independently measured polarity (H3K27ac +3.55/+4.14 vs. −4.09/−8.84; ATOH1 CUT&RUN bound vs. zero). A strategy with high correlation but the wrong sign at the canonical elements is unacceptable.

### Outcomes

- **Scoring resolved:** I1, I2, and I3 pass. The winning strategy is locked for all AP3 scoring, and the design specification can be written.
- **Partial:** I2 passes but I3 fails → correlation exists, but polarity is unreliable at the elements that matter most.
- **No-Go:** I2 fails → the model cannot score 300 bp. Retraining at candidate length is required before AP3.

No thresholds are adjusted after the run. **The strategy is chosen on I2 alone** — highest ρ wins — so that the choice cannot be steered by the I3 outcome afterward.

---

## 6. What I Already Know

The three numbers in Section 1, measured on Eh5, Eh7, and Eh1. I do **not** know how any strategy behaves across 400 peaks, and I have not computed any correlation.

I also note that a quick check with an arbitrary genomic flank gave Eh5 +3.845 (vs. the reference's +3.448) but Eh7 +1.598 (vs. +2.586) — showing that flank choice matters. That flank is not one of the strategies above, as it was candidate-specific and arbitrarily chosen.

## 7. What the Test Does Not Decide

1. **It tests cores from real enhancers, not designed sequences.** A designed sequence may behave differently. This is the best validation available without an MPRA.
2. **1,000 bp is the model's training length, not a biological truth.** That a strategy preserves ranking means it preserves *the model's* assessment.
3. **None of the strategies is the construct context.** A real AAV cassette has a minimal promoter, ITRs, and WPRE flanking the enhancer. The model has never seen vector sequence, and scoring in that context would be extrapolation.
