# Results: Wet-Lab Selection — and a Finding That Halts Delivery

**Result JSON:** `results/urval_20261130-180404.json`, `results/urval_proveniens_20261213-015053.json` (per-stratum figures, reproduced)
**Source, tracked:** `results/ap3/godkanda_20261130-180317.csv` (290 qualified candidates)

> **Figure provenance, verified 2026-12-13.** The per-stratum table below reports medians of the
> *selected* candidates, which the result JSON did not store; they went to stdout only. All six
> figures reproduce exactly from the tracked source CSV by replaying the pre-registered ordering
> (`margin`, `dsox`, `a5`, `seq_sha`), where `margin = a3 - a3_need`: stratum 1 gives `n = 6`,
> `+0.0539`, `+5.0609`; stratum 2 `n = 10`, `+0.0746`, `+5.0565`; stratum 3 `n = 14`, `+0.0781`,
> `+5.0578`; and the overall median `0.074828` equals the stored `median_margin_selection` to six
> decimals. `scripts/urval.py` now stores them for future runs, and
> `scripts/verifiera_urval_proveniens.py` stores the reproduction of this one, checking it
> against the original on four fields.


**Pre-registration:** `docs/urval_prereg.md`, commit `8f71663`. Selection script committed `54d131a`,
before any candidate list existed to inspect.
**Run:** 2026-11-30. **Outcome: NOT DELIVERABLE.** U1 and U2 pass, **U3 fails.**

**The list must not be sent.** And the reason is bigger than the selection.

---

## 1. The Selection Itself Worked

| stratum | count | margin median | A1 median |
|---|---|---|---|
| 1 site | **6** (all qualified) | +0.0539 | +5.0609 |
| 2 sites | **10** | +0.0746 | +5.0565 |
| 3 sites | **14** (10 + 4 backfill) | +0.0781 | +5.0578 |

| criterion | requirement | measured | outcome |
|---|---|---|---|
| **U1** all strata ≥ 3 | 3 | 6 / 10 / 14 | **PASS** |
| **U2** quality preserved | ≥ 80% of top-30 | **100.0%** (0.0748 vs 0.0748) | **PASS** |
| **U3** every row recomputed | deviation ≤ 1e-5 | **see below** | **FAIL** |

U2 passed at 100.0% — stratification cost nothing measurable in margin. The dose-response series
across copy numbers 1/2/3 was thus available for free.

---

## 2. U3 Failed, and the Diagnosis Is More Serious Than the Criterion

| arm | max deviation from saved value |
|---|---|
| GC, copy number, motif coverage, repeat | **0** |
| A3 | 1.4 · 10⁻⁴ |
| A5 | 7.5 · 10⁻⁴ |
| **A1** | **1.0 · 10⁻²** |
| **ΔSOX** | **8.8 · 10⁻¹** |

Everything computed **from sequence** matches exactly. Everything passing through the **model** deviates.

### Cause 1: The Model's Output Depends on Which Other Sequences Share the Batch

| comparison | max deviation in A1 |
|---|---|
| same call twice | **0** |
| cuda, batch 512 vs batch 30 | **0** |
| cuda, batch 512 vs batch 8 | 7.2 · 10⁻⁴ |
| cuda vs cpu | 3.9 · 10⁻³ |
| saved value vs my recomputation | 1.0 · 10⁻² |

The model is **deterministic** for a given device and batch partition — calling it twice gives
bit-identical results. However, it is **not** batch-independent: cuDNN selects algorithm and
reduction order based on tensor shape, so a sequence gets different outputs depending on how many other
sequences are scored alongside it.

Spread across six configurations (cuda/cpu × batch 8/64/256/512), measured on all 290 qualified:

| arm | median | p95 | **max** |
|---|---|---|---|
| **A1** | 3.0 · 10⁻³ | 6.6 · 10⁻³ | **1.1 · 10⁻²** |
| A3 | 1.4 · 10⁻⁴ | 1.8 · 10⁻⁴ | 2.1 · 10⁻⁴ |
| A5 | 2.0 · 10⁻⁴ | 6.3 · 10⁻⁴ | 9.8 · 10⁻⁴ |

### And That Collides with D8

D8's ceiling is **+5.062261**. Candidates' margin to the ceiling:

| | |
|---|---|
| median | **4.97 · 10⁻³** |
| minimum | 1.19 · 10⁻⁵ |
| **fraction whose margin is smaller than their own numerical spread** | **39.3%** |

**For 114 of 290 candidates, D8 is decided by which device and batch size happened to score
them.** That is not an outcome. It is a coin flip to four decimal places.

That this arose is a direct consequence of the objective function pushing A1 against the ceiling: when search
optimizes *to* a boundary, every candidate lands in the immediate neighborhood of that boundary, and then
measurement precision must be much finer than the margin. It is not.

### Cause 2: ΔSOX Is Not a Property of the Candidate

ΔSOX deviates by **0.88** — four orders of magnitude more than A1. The reason is not numerical.

`generera.dsox()` draws the ablation fillers from **a shared random stream** in list order. A
candidate at index 7 of 400 receives different filler sequences than if it is index 7 of 30.
ΔSOX is therefore a property of *the candidate plus the list it happened to sit in*, not of the candidate.

This is the same class of error I fixed earlier the same day — back then the conditional
median shifted by 9% because the RNG state changed, and I addressed it by
averaging five draws. **Averaging made the number more stable but not order-independent**,
and I did not check the latter.

---

## 3. What This Means for the 290 Candidates

Their **sequence-based** properties hold: GC, copy number, motif coverage, and internal repeat
match exactly, so D4, D9a, D9b, and D9c are untouched.

Their **model-based** properties have a measurement precision that was never compared against
the threshold margins:

| criterion | threshold | typical margin | numerical spread | robust? |
|---|---|---|---|---|
| D1 floor | +1.691 | ≈ +3.37 | 1.1 · 10⁻² | **yes** |
| D3 margin | GC neighbors' median | +0.075 | 2.1 · 10⁻⁴ | **yes** |
| D5 ceiling | +0.606 | ≈ 0.31 | 9.8 · 10⁻⁴ | **yes** |
| **D8 ceiling** | **+5.062** | **+0.005** | **1.1 · 10⁻²** | **NO** |
| **D2′ floor** | **+0.868** | ≈ +2.3 | **order-dependent** | **NO** |

Three of five criteria have margins a thousandfold above noise. **D8 and D2′ do not**, and they
therefore cannot support a delivery.

---

## 4. What I Do Not Do

I do **not** lower D8's ceiling to create margin, and I do **not** adjust U3's tolerance so
that the run passes. Both would have made the list deliverable on paper, and both would have been
precisely what rule 4 exists to prevent.

Nor do I deliver the 30 candidates with a footnote. A list where 39% of rows have a
coin flip in a safety criterion is not a list with a caveat — it is the wrong kind of artifact.

## 5. What Is Required, and Why It Is a Tightening

Three changes, all pre-registered in `docs/designspec_prereg.md` section 11 before any new
run:

1. **Canonical scoring.** Device and batch size are locked and recorded in
   `reference_lock.json`. A run using anything else aborts.
2. **D11, margin requirement.** A threshold outcome counts only when the value lies at least **δ** from
   the threshold, where δ is the measured numerical spread for that arm. Candidates within ±δ
   are reported as **indeterminate**, not qualified.
3. **ΔSOX becomes a property of the sequence.** Ablation fillers are seeded from the sequence's own
   sha256, making the value independent of list order and size.

Items 2 and 3 make the requirements **stricter**, not looser. The consequence is expected and should be stated in
advance: because the objective pushes A1 toward the ceiling, a margin requirement will render a large share
of current candidates indeterminate, and search must instead aim **inside** the ceiling
with margin. The number of qualified candidates will fall.

## 6. The Lesson

Rule 13 requires every criterion to have a concrete failure scenario — that it measures the right
thing. **It says nothing about measurement needing to be precise enough for the threshold to
mean anything.** D8 measures the right thing, in the right direction, with a biologically motivated ceiling. And
yet 39% of outcomes were noise, because search pushed candidates to a boundary whose
margin is smaller than measurement noise.

A criterion therefore needs two things, not one: a failure scenario, **and** a margin
larger than measurement precision. I never checked the second until a
validation check forced me to.

U3 existed to catch "an error between the run and the file". It caught something completely different and
far more important. That is the argument for writing validation criteria even when you are certain
they will pass.

## Files

- `results/urval_20261130-180404.json` (outcome: NOT DELIVERABLE)
- `results/ap3/urval_vatlabb_20261130-180404.csv` (the list, **must not be used**)
- `results/ap3/godkanda_20261130-180317.csv` (all 290 with sequence)
- `scripts/urval.py`
