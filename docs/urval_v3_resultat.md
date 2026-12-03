# Results: Wet-Lab Selection Under D11′ (2δ)

**Pre-registrations:** `docs/designspec_prereg.md` section 12 (`5e4a67e`), implemented in
`b82447d`. Selection rule `docs/urval_prereg.md` (`8f71663`) with U3′ in section 6.
**Run:** 2026-11-30. **Outcome: DELIVERABLE.** U1, U2, and U3′ pass.

**This supersedes the list from run 3.** The reason is in section 4 and is not cosmetic.

---

## 1. The Outcome

| | run 3 (1 δ, δ over 400) | **run 4 (2 δ, δ over 4,378)** |
|---|---|---|
| qualified | 311 | **285** |
| indeterminate | 21 | **29** |
| flagged | 65 | 87 |
| A1 median | +5.0424 | **+5.0136** |
| **margin to A1 threshold** | 1.35 × δ(400) | **2.22 × δ, minimum 2.00 ×** |
| fraction within 2 δ of threshold | 86.2% | **0.0%** |
| control arms qualified | 0 / 800 | 1 / 800 |
| qualified per stratum (1/2/3) | 3 / 59 / 249 | **8 / 46 / 231** |

The stricter requirement cost **26 candidates** out of 311 — not half, and not the No-Go I
flagged as possible. And it gave something unexpected back: **stratum 1 grew from 3 to 8
qualified.** A lower A1 ceiling makes it easier to reach the criteria with a single SOX site, so
the dose-response series' weak end became its strongest improvement.

## 2. The Selection

| stratum | count | margin median | A1 median |
|---|---|---|---|
| 1 site | **8** | +0.0531 | +5.0115 |
| 2 sites | **10** | +0.0723 | +5.0133 |
| 3 sites | **12** (10 + 2 backfill) | +0.0826 | +5.0160 |

| criterion | requirement | measured | outcome |
|---|---|---|---|
| **U1** all strata ≥ 3 | 3 | **8** / 10 / 12 | **PASS**, no longer on the floor |
| **U2** quality preserved | ≥ 80% of top-30 | **97.0%** | **PASS** |
| **U3′** recomputation within δ | per arm | max 0.58 × δ | **PASS** |

U2 became 97.0% instead of 100.0% — stratification now costs something measurable, because
stratum 1 contributes eight candidates whose margin is lower. That is the price of a genuine
dose-response series, and it is small.

**U3′, every row recomputed from its sequence:**

| arm | deviation | tolerance (δ) | ratio |
|---|---|---|---|
| A1 | 9.84 · 10⁻³ | 2.19 · 10⁻² | 0.45× |
| A3 | 1.50 · 10⁻⁴ | 5.53 · 10⁻⁴ | 0.27× |
| A5 | 1.01 · 10⁻³ | 1.63 · 10⁻² | 0.06× |
| ΔSOX | 6.71 · 10⁻³ | 1.16 · 10⁻² | 0.58× |
| GC, copy number, coverage, repeat | **0** | exact | — |

## 3. The Objection That Drove This Round Is Addressed

| | run 3 | run 4 |
|---|---|---|
| margin to A1 threshold, median | 1.35 × δ(400) | **2.22 × δ** |
| same, minimum | 1.00 × δ(400) | **2.00 × δ** |
| fraction within 1 δ | 0% | **0%** |
| fraction within 2 δ | 86.2% | **0.0%** |

No candidate lies within 2 δ of the threshold anymore, and the minimum margin is exactly 2 δ.

**However, the pattern repeats, and that must be stated:** 94.4% lie within 3 δ. Search always goes to
the boundary, wherever it is placed — that is what an optimizer does. Raising to 3 δ or 4 δ merely moves
the wall again and costs A1 each time, without making the margin better justified.

The principled stopping point is not "as far away as possible" but **a margin that is
justified by a measurement**, and 2δ now is: δ is the max across the entire natural core set, and
the factor of 2 corresponds to the sampling variance of a max statistic. Further iterations would be numbers
without new reasons.

## 4. Why the List from Run 3 Is Superseded

Run 3 passed its criteria and was reported as DELIVERABLE. Measured against the **correct**
δ (2.190 · 10⁻², over 4,378 cores), its margins look as follows:

| | vs δ(400), which applied then | **vs δ(4,378), which is right** |
|---|---|---|
| median | 1.35× | **0.91×** |
| minimum | 1.00× | **0.67×** |

**Run 3's candidates thus lay inside the noise band despite passing D8.** They passed against
a δ that underestimated the spread by 1.49×. The outcome was not miscalculated — it was calculated
correctly against a wrong number.

This is the seventh time today a result turned out to rest on a quantity I had not checked
thoroughly enough, and the only thing that caught it was measuring δ's sample-size dependence **before**
raising the margin rather than after. Had I simply set 2 × δ(400), the ΔSOX margin would have been
7.56 · 10⁻³ against an actual spread of 1.16 · 10⁻² — still inside the noise, in the arm
where underestimation was largest.

## 5. Caveats That Accompany the List

1. **Candidates sit on the new hard constraint** (minimum margin exactly 2 δ, 94.4% within
   3 δ). The wall has been moved and justified, not abolished.
2. **The GFI1 arm still shows nothing** (cost +0.001 in A1; position is chosen as the
   most neutral of 29 tested). The question of hair-cell-specific silencing is unanswered and cannot
   be answered with this model.
3. **One of 400 shuffled control sequences qualified** (0.25%), versus candidates'
   71.3%. D6 passes by two orders of magnitude, but it is not zero.
4. **Section 1.2 of `designspec_prereg.md` applies unchanged:** no channel for damaged adult
   supporting cell, no *stria vascularis*, no functional transcription, no vector context,
   mm10 only, oracle trained on neonatal sorted cochlear cells.

**Thirty in silico hypotheses across three motif copy numbers, every row recomputed from its sequence within a
measured precision, with at least double measurement margin to every model-based threshold. Not thirty
validated constructs.**

## Files

- `results/urval_20261130-194343.json` (DELIVERABLE)
- `results/ap3/urval_vatlabb_20261130-194343.csv` — **the list**
- `results/ap3_generering_20261130-194323.json`, `results/ap3/godkanda_20261130-194323.csv`
- `results/matprecision_20261130-192942.json` (δ over 4,378 cores)
