# Pre-registration: Selection for the Wet Lab

> *English translation of the original Swedish pre-registration (original timestamped commit preserved in git history). No thresholds, numbers, or criteria were modified.*

**Written:** 2026-11-30, before any selection. **Committed before execution.**

Run 2 yielded 290 qualified candidates (`docs/ap3_generering_v2_resultat.md`). The
pre-registered top list ranks them by exclusivity margin and is and remains
the run's primary outcome. This document locks a **complementary** list: the one that would actually
be sent to a wet lab.

---

## 1. Why a Different List Than the Top List

The top list's 50 candidates have SOX2 copy numbers 1 / 12 / 37 in strata 1 / 2 / 3. Across all 290
qualified candidates, the distribution is 6 / 55 / 229. Ranking by margin alone therefore yields **37 of 50
candidates at maximum copy number** — a list with almost a single design degree.

That is a problem for a wet lab for two reasons:

1. **No dose-response information.** If every construct has three sites, it is impossible to tell whether
   activity depends on copy number or on the rest of the sequence. A series across 1, 2, and 3 sites
   answers that question with the same number of constructs.
2. **Copy number is the most suspect parameter.** Candidates sit at the 99.9th percentile
   of natural copy number (`ap3_generering_v2_resultat.md` section 3), and saturation turned out to
   be a property of the objective function, not a requirement of the criteria: candidates with **one**
   site pass D2′ in 100% of cases. Testing only the saturated end would spend lab time on
   the one thing we already know is extreme.

## 2. The Selection Rule

**Target: 30 candidates.** Within rule 11's range of 20–50, and three even strata of 10.

| step | rule |
|---|---|
| 1 | Stratify by SOX2 copy number: **1**, **2**, **3**. Qualified candidates (`qualified`) only. |
| 2 | From each stratum: **min(10, available)**, ranked by **exclusivity margin** (A3 − median of GC neighbors), descending. |
| 3 | Any shortfall is filled from the **largest** stratum, in the same ranking order, to 30 total. |
| 4 | Ties in margin are broken by: higher ΔSOX, then lower A5, then sequence sha256 (determinism). |

Margin is the same metric used to rank the pre-registered top list. **No new
ranking metric is introduced**, and no threshold is changed: all 30 are candidates that have already passed
D1–D9 with the committed `reference_lock.json`.

## 3. What Is Reported

Per candidate: sequence, stratum, rank within stratum, all arms (A1, A3, A3 margin, A4, A5,
ΔSOX, copy number, motif coverage, repeat), which GC neighbor set D3 was evaluated against, and
the GFI1 variant. Plus stratum sizes before selection.

## 4. Criteria

### U1 — All Three Strata Are Represented

Each stratum must contribute **at least 3** candidates.

*This criterion fails if* stratum 1 is too small — it has only 6 qualified candidates, and if fewer
than 3 of them survive ranking, there is no dose-response series to deliver. Then the list must be
reported as two-stratum, **without** backfilling with additional 3-site candidates to reach 30.
Biological reason: a series without the lower end does not answer the copy-number question, and hiding that
with more constructs at the upper end would be selling a dose-response series that is not one.

### U2 — Selection Does Not Measurably Lower Quality

The median margin among the 30 must be **at least 80%** of the median margin in the pre-registered
top-30.

*This criterion fails if* stratification forces in candidates that are noticeably worse on
the metric we actually rank by. Then the price of the dose-response is too high, and the choice between the
two lists is one to present openly rather than decide here. The 80% threshold is set
so that a modest quality loss is accepted — the gain from stratification is information, not
score — while a collapse does not pass unnoticed.

### U3 — Every Row Is Independently Validated

Every candidate in the list must pass a **recomputation from the sequence** against the locked thresholds: all
arms are recomputed from scratch and compared with the saved values.

*This criterion fails if* a saved number cannot be reproduced from the sequence. Then
something is wrong in the artifact chain — wrong row, wrong column, truncated sequence — and the list is not
deliverable no matter how good the numbers look. This is the only check that catches an error between
the run and the file, and it is needed: earlier runs initially saved only the top list's 50 sequences, so
240 of 290 qualified candidates' sequences were no longer on disk.

## 5. What the List Is Not

Section 1.2 of `designspec_prereg.md` and section 6 of `ap3_generering_v2_resultat.md` apply
unchanged: no channel for damaged adult supporting cell, no *stria vascularis*, no silencing
in hair cell, no functional transcription, no vector context, and every candidate sits at
the A1 ceiling boundary.

Stratification makes the list **more informative**, not more validated. Thirty in silico hypotheses
are still thirty in silico hypotheses.

---

## 6. Addendum 2026-11-30: U3 Failed as Impossible, U3′ Replaces It

**U3 stands as FAILED in the record.** This section adds a new criterion; it does
not retract the old one.

### What Happened

U3 required every row to recompute from the sequence with deviation **≤ 1 · 10⁻⁵**. Two runs
failed it. After fixing a bug in the check (it seeded the ΔSOX ablation from the old
shared stream, yielding a deviation of 1.16), the outcome stands as follows:

| arm | deviation | δ, measured | ratio |
|---|---|---|---|
| A1 | 5.53 · 10⁻³ | 1.47 · 10⁻² | **0.38×** |
| A3 | 1.45 · 10⁻⁴ | 4.56 · 10⁻⁴ | **0.32×** |
| A5 | 7.10 · 10⁻⁴ | 1.52 · 10⁻² | **0.05×** |
| ΔSOX | 3.71 · 10⁻³ | 3.78 · 10⁻³ | **0.98×** |
| GC, copy number, coverage, repeat | **0** | — | exact |

Every model-based arm reproduces **within** its independently measured precision. However, U3's
tolerance of 1 · 10⁻⁵ is **0.0007× δ** for A1 — i.e., a reproducibility requirement one thousand times
finer than the model's own numerical precision.

**U3 was not a strict requirement. It was an impossible requirement.** No implementation can satisfy it,
because the limit lies far below measurement noise. It is the same defect D8 had: a threshold set
without comparing against measurement precision. The tenth time in the project a pre-registered criterion
turns out to measure the wrong thing.

### U3′ — Recomputation Within Measurement Precision

Every candidate must pass recomputation from the sequence with deviation **≤ δ** per arm, where δ are the
values stored in `reference_lock.json`. Sequence-based metrics (GC, copy number, motif coverage,
repeat) require **exact** equality, with zero tolerance.

*This criterion fails if* a saved number deviates by more than the hardware's own precision — then
something is wrong in the artifact chain, which was U3's entire intent. It still catches wrong row, wrong
column, and truncated sequence, and it caught a real bug: the ΔSOX deviation of 1.16 was
the check using a different ablation definition than the run.

**That this is a relaxed tolerance after a failure must be stated without euphemism.** Three
things make it defensible, and they are for a reader to judge, not me:

1. δ was measured on **natural reference cores**, never on candidates, and locked in
   `reference_lock.json` (commit `c1eabc8`) **before** the run now being evaluated.
2. U3's 1 · 10⁻⁵ was written before δ was measured. It was a guess about precision, not a requirement grounded
   in a measurement.
3. U3′ still requires reproducibility to the **hardware limit**, and exactness for everything
   computed from sequence. That is stricter than it sounds: ΔSOX sits at 0.98× δ, i.e., just
   inside.

Had U3′ been set looser than δ, the objection would be warranted. It still is against the
order of events itself, and therefore U3's failure remains in the record.
