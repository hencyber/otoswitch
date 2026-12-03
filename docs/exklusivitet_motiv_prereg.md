# Pre-Registration: What Distinguishes Exclusive from Promiscuous Enhancers?

> *English translation of the original Swedish pre-registration (original timestamped commit preserved in git history). No thresholds, numbers, or criteria were modified.*

**Written:** 2026-11-30, prior to measurement. **Committed before the first run.**

---

## 1. The Gap

The exclusivity classifier reaches AUROC 0.8614, and **0.7723 when GC is held constant**
(`docs/gc_kontroll_resultat.md`). We thus know that something beyond base composition separates
brain-closed from brain-open strong cochlear enhancers.

**We do not know what.**

This is the same gap that the SOX test (`fa292ec`) closed for cell-type selectivity. There we went
from "the model is accurate" to "the model follows a rule we can name" — and that is what made
design defensible. The exclusivity score now stands where selectivity stood before the SOX test:
useful, but unexplained.

For the project's goal, this matters. A safety screen you cannot explain cannot be debugged, and a
candidate receiving a high exclusivity score for an unknown reason is not a candidate you can
defend before a wet lab.

---

## 2. The Hypotheses

Promiscuous elements are open in both cochlea and brain. The most common reason a region is open
in nearly all tissues is that it is **promoter-proximal and CpG-island-like**. Exclusive elements
should instead look like **tissue-specific distal enhancers**.

Three predictions follow, each measurable with data we have:

| prediction | direction | rationale |
|---|---|---|
| SOX2 motif | **more** in exclusive | SOX dominates Class 2 (PNAS 2024: Sox3 p = 1e-631), and the model's SC selectivity is SOX-dependent (+0.2572) |
| CpG observed/expected | **less** in exclusive | CpG islands drive ubiquitous accessibility; the obs/exp ratio is independent of GC by construction |
| distance to nearest TSS | **greater** in exclusive | promoter-proximal regions are open in more tissues than distal enhancers |

**Everything is measured on the GC-matched pairs** from `47199c7` (680 pairs, GC's own AUROC
0.4993). GC can therefore not drive any of the outcomes — that is the entire reason to reuse that
set instead of the full test set.

---

## 3. Method

**Set:** the 680 GC-matched pairs, exclusive vs promiscuous, reconstructed deterministically with
the same seed (`RANDOM_SEED = 20261122`) and the same tolerance (±0.005).

**Paired analysis.** Each pair contributes one difference, and each pair has by construction the
same GC content and the same P1SC strength class. The test is a permutation test on the median
difference with 1,000 resamples of which member of the pair is labeled exclusive.

**Metrics per region:**

- **SOX2:** number of hits for `MA0143.5`, log-odds ≥ 80% of max, both strands — same setting as
  in the SOX test
- **CpG obs/exp:** `(count CpG × length) / (count C × count G)`
- **TSS distance:** to nearest TSS in `ncbiRefSeqCurated` (mm10), strand-aware, log10

---

## 4. Criteria

### M1 — SOX2 Is Enriched in Exclusive Enhancers

The median difference in SOX2 hits (exclusive minus promiscuous) must be **> 0**, permutation test
**p < 0.01**.

*This criterion fails if* SOX2 is equally common in both classes. Then exclusivity is not linked
to the trans-code that makes Class 2 Class 2, and the two properties — being
supporting-cell-selective and being brain-closed — are independent. Design must then optimize them
as two separate objectives instead of one.

### M2 — CpG Content Is Lower in Exclusive Enhancers

The median difference in CpG obs/exp must be **< 0**, permutation test **p < 0.01**.

*This criterion fails if* CpG content is equal. Then promiscuity is not promoter-like, and the
hypothesis in Section 2 is wrong. That would be informative: it would mean the brain-open strong
enhancers are genuine enhancers in both tissues rather than promoters, and that exclusivity is
something harder than "avoid CpG islands."

### M3 — Exclusive Enhancers Lie Farther from TSS

The median difference in log10(TSS distance) must be **> 0**, permutation test **p < 0.01**.

*This criterion fails if* the distance is equal. Same interpretation as M2: promiscuity is then
not promoter proximity.

### Outcomes

- **The signal is explainable:** at least two of M1–M3 pass. The exclusivity score can be
  described in biological terms, and design gets a rule to optimize against.
- **Partial:** one criterion passes. Reported as a partial explanation.
- **Unexplained:** none passes. Then the classifier carries a signal we cannot name, and it must
  be used as a black box with that explicitly stated — not as a rule.

No thresholds are adjusted after the run. **The directions are locked here**, so an outcome in the
opposite direction counts as a failure and not as a finding.

---

## 5. What I Already Know

That the classifier retains AUROC 0.7723 under GC matching, and that the model's SC selectivity is
SOX-dependent. I have **not** measured SOX2, CpG, or TSS distance in either of the two classes.

The hypotheses in Section 2 are literature-driven, not data-driven: ubiquitous accessibility of
CpG islands is established knowledge, not something I read from these data.

## 6. What the Test Does Not Decide

1. **Three predictions, not a genome-wide scan.** This is hypothesis-driven. A negative outcome
   means *these three* do not explain the signal, not that it is unexplainable — a broad motif
   scan would be the next step.
2. **One motif for SOX.** `MA0143.5`. The paper's top-ranked is Sox3, which we do not have
   locally.
3. **Correlation, not causality.** That exclusive enhancers have more SOX2 does not mean SOX2
   causes exclusivity.
4. **One negative tissue.** Whole forebrain, as throughout.
