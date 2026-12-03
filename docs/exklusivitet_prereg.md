# Pre-Registration: Is Tissue Exclusivity Predictable from Sequence?

> *English translation of the original Swedish pre-registration (original timestamped commit preserved in git history). No thresholds, numbers, or criteria were modified.*

**Written:** 2026-11-25, prior to measurement. **Committed before the first run.**

---

## 1. The Diagnosis That Changed the Question

The CNS channel failed on C3: Eh5 and Eh7 measure exact zero in P0 brain yet are predicted at the
65.8th and 75.9th percentiles. The pre-registration stated the next step as *"negative tissue
sharing epithelial context with the cochlea."*

**That diagnosis was wrong, and that became clear upon inspection.** Measured data on chr6/chr18:

| P1SC strength | n | fraction with brain = 0 |
|---|---|---|
| p50–p75 | 7,545 | 85.1% |
| p75–p90 | 7,509 | 75.0% |
| p90–p95 | 2,467 | 53.6% |
| p95–p99 | 1,966 | **32.3%** |
| p99–p100 | 490 | **21.0%** |

**The stronger a cochlear peak is, the more likely it is to also be open in the brain.** Among the
strongest 5%, only 30.1% are brain-closed.

The model is therefore not underfitting. It has learned a **real statistical relationship**:
strength predicts promiscuity. That it assigns Eh5/Eh7 high brain values is that rule applied —
and Eh5/Eh7 (P1SC percentile 99.4 and 99.6, brain = 0) belong to the exception.

More negative tissue of the same kind will not fix that. The problem is not that brain is a poor
negative, but that **tissue exclusivity is the rare case among strong enhancers.**

---

## 2. The Question, Properly Posed

> Among **strong** cochlear enhancers — can sequence distinguish those that are brain-closed from
> those that are brain-open?

That is the CNS certification problem properly formulated. Previously we asked the model something
it was never trained for: to say no for a single strong element. Now the question is posed
directly, as a classification.

**Why this decides AP3.** A designed enhancer is optimized for high SC activity and will therefore
resemble the strong majority — which is mostly promiscuous. If exclusivity cannot be predicted
from sequence, the safety arm in Rule 11 cannot be built from these data at all, regardless of how
many negative tissues we add. If it can be predicted, a concrete path exists: design for
exclusivity, not just for activity.

---

## 3. The Sets

All windows in `peak_matrix_v2.parquet` with **P1SC above the 95th percentile** — the strong
cochlear peaks, where the question is sharp.

- **Exclusive (positives):** measured `BRAIN_P0_ATAC == 0` **and** `BRAIN_P0_H3K27ac == 0`
- **Promiscuous (negatives):** measured `BRAIN_P0_ATAC > 0`

Both classes require the same P1SC strength, so strength is controlled out — that is the exact
confound that felled C3.

**Chromosome split is unchanged:** training on `train`, evaluation solely on `test` (chr6, chr18).
Eh5 and Eh7 lie in the test set and never enter training.

---

## 4. Method

A sequence-only classifier, same architecture as Plan B (dilated CNN, 1 kb input) but with one
output and binary cross-entropy. Same seed `20261122`, at most 12 epochs, best validation loss
saved.

**Comparison arms**, mandatory per Rule 2:

| arm | what it tests |
|---|---|
| sequence classifier | primary signal |
| GC content | do we beat trivial sequence statistics? |
| P1SC strength | do we beat "stronger peak = more promiscuous," i.e., the rule that felled C3? |
| permuted labels | pure background |

**The P1SC arm is the important one.** It is the rule the model already knows. If sequence does
not beat it, we have nothing new.

---

## 5. Criteria

### E1 — Sequence Carries the Signal

AUROC on the test set must be **≥ 0.65**, with 95% bootstrap CI (1,000 resamples) that **does not
overlap** the GC arm's or the P1SC arm's.

*This criterion fails if* exclusivity cannot be read from sequence better than from base
composition or peak strength. Then CNS silence is not a sequence property in these data, and AP3's
safety arm cannot be built from them — regardless of how much negative tissue is added. The 0.65
threshold is deliberately set low: the question is whether the signal **exists**, not whether it
is strong.

### E2 — Eh5 and Eh7 Are Classified Correctly

Both must receive an exclusivity score **above the median** of the test set.

*This criterion fails if* the two canonical elements are missed. They are verified brain-closed
(0.0000 in both ATAC and H3K27ac), extremely strong (percentiles 99.4 and 99.6), and therefore
precisely the kind of sequence a design would aim for. A classifier that misses them is unfit for
purpose, however good its overall AUROC may be.

### E3 — Strength Is Controlled Out

The correlation between the exclusivity score and P1SC strength in the test set must be **weaker
than 0.30 in absolute value**.

*This criterion fails if* the classifier has merely learned to predict strength again. Then it is
not an exclusivity detector but a rewrite of the relationship that caused the C3 failure.

### Outcomes

- **Exclusivity is predictable:** E1, E2, and E3 pass. A sequence signal for tissue exclusivity
  exists, it finds the canonical elements, and it is not strength in disguise. Then a concrete
  path to AP3's safety arm exists.
- **Partial:** E1 passes, but E2 or E3 fails → signal exists but is unfit for purpose.
- **No-Go:** E1 fails → CNS silence is not a sequence property in these data. **Then AP3's safety
  arm must not be built on sequence prediction**, and the project must either find data of another
  kind or accept that CNS risk must be measured experimentally.

No thresholds are adjusted after the run.

---

## 6. What I Already Know

The diagnosis in Section 1 is measured and known: strength predicts promiscuity, and exclusivity
is the minority. I do **not** know whether sequence carries any exclusivity signal beyond strength
— no classifier has been trained, no AUROC computed.

Flotoswitch has no corresponding test, so there is no external expectation here.

---

## 7. What the Test Does Not Decide

1. **One negative tissue.** Whole forebrain. Exclusivity against brain is not exclusivity against
   everything, and Rule 11 also requires *stria vascularis*.
2. **Correlation, not mechanism.** If the classifier finds a signal, we do not know which one.
3. **It does not test a designed sequence.** Like everything else in the project, that requires
   MPRA.
4. **Class imbalance.** Around 30% positives. AUROC is robust to it, but precision at high
   sensitivity is reported separately because that is what matters for screening.
