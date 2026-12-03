# Pre-registration: The Random-Regions Arm

> *English translation of the original Swedish pre-registration (original timestamped commit preserved in git history). No thresholds, numbers, or criteria were modified.*

**Written:** 2026-11-30, before measurement. **Committed before the first run.**

Addresses item 6 of `docs/sjalvgranskning.md`, open since 2026-11-22. My own
priority table lists cost "hours" and credibility lift "medium" — and it is the only
open item that can be run in an evening.

---

## 1. The Problem, Verbatim from the Self-Audit

> The consensus windows were built from peaks in *all* samples, including the test chromosomes, and we
> only evaluate where there is measured signal. The model never saw test sequences or
> test labels during training — that is clean. But **where** we measure is determined by the ground truth.

All reported correlations in the project — ρ = +0.4311 internally, +0.459 externally, and the
thin margin 0.408 vs naive 0.335 — are measured on **peak-anchored** windows. None of them tells us
what the model does across the genome as a whole.

This can be flattering for two reasons: peak-anchored windows are enriched for regulatory elements
where the model is trained to do well, and the inclusion rule `MIN_MEASURED_SIGNAL` excludes
windows where both compared populations are zero — i.e., precisely the windows where a model is most likely
to be wrong.

## 2. The Question

> How much of the model's reported cell-type capability depends on the evaluation windows having been chosen
> using the ground truth?

## 3. The Arms

All measurements on **chr6 and chr18**, the project's held-out test chromosomes, with the same
window width (1,000 bp) and the same metric: Spearman ρ between predicted and measured
`log2(P1SC/P1HC)`.

| arm | window selection | measured signal |
|---|---|---|
| **A peak-anchored** *(current practice)* | consensus windows from the peak matrix | at least one population > 0 |
| **B random, with signal** | random genomic windows | at least one population > 0 |
| **C random, all** | random genomic windows | **no filtering** |

For each arm, the mandatory controls are also run (rule 2):

| control | construction |
|---|---|
| naive | mean across populations, same windows |
| GC | GC content of the sequence |
| permuted | measured labels permuted |

**Number of windows:** 20,000 random non-overlapping windows per arm, drawn with
`RANDOM_SEED = 20261122` from chr6+chr18 excluding N-blocks, without regard to peaks. Arm A takes
all available test windows from the matrix (48,945 total, of which the chr6/chr18 subset).

## 4. Criteria

### R1 — The Model Beats Naive Even Without Peak Anchoring

In arm **B**, the model's ρ must exceed the naive arm's with non-overlapping 95% bootstrap CIs.

*This criterion fails if* the margin over naive disappears when windows are no longer chosen
from peaks. Then a substantial portion of the reported cell-type capability is an effect of
region selection, and **every ρ in the project must be reported with arm B alongside it.** Biological
reason: an oracle intended to score *designed* sequences must work on sequences that were not
picked because they are already open — AP3 candidates are by definition not peak-anchored.

### R2 — Arm C Is Interpretable or Explained

In arm **C**, the fraction of windows where both populations are zero must be reported, and ρ stated with
that fraction alongside it.

*This criterion fails if* arm C is so dominated by zeros that ρ becomes a measure of
zero detection rather than cell-type selectivity. That is the expected outcome, and must
then be stated plainly rather than reporting ρ without context. The criterion is an
interpretation guard, not a performance requirement.

### R3 — Degradation Is Quantified

The difference ρ(A) − ρ(B) must be reported with a bootstrap CI.

*This criterion fails if* the difference cannot be estimated, for example because the arms have
too few shared windows. Then the comparison has not been made and no conclusion may be drawn.

### Outcome

- **Holds:** R1 passes → the model's cell-type capability is not an artifact of region selection, and
  ρ(A) − ρ(B) quantifies how much peak anchoring flatters the number.
- **Fails:** R1 fails → a substantial portion of the project's reported capability depends on where we
  measured. That is **not** a No-Go for AP3 per se, but it must appear in every summary and in
  every report containing the candidate list.

No thresholds are adjusted after execution.

## 5. What I Already Know

The peak-anchored numbers: ρ = +0.4311 internally on 1,809 windows, +0.5111 for the brain channel on 48,945,
+0.459 externally, naive 0.335 vs model's 0.408 on the full test set. I have **not** measured
anything on random windows, and I do not know what fraction of the genome is zero in both
populations.

## 6. What the Test Does Not Decide

1. **It tests region selection, not ground truth.** Items 1 and 2 of the self-audit — that we have never
   seen raw data and never measured replicate agreement — remain untouched.
2. **It does not test the AP3 candidates.** They are scored in fixed neutral flank, not in genomic
   windows.
3. **Random windows are not neutral.** The genome is dominated by non-regulatory sequence, so
   arm C largely measures the ability to predict absence of signal.
