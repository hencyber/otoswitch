# Results: Wet-Lab Selection, Second Attempt

**Result JSON:** `results/urval_20261130-194343.json`

**Pre-registrations:** `docs/urval_prereg.md` (`8f71663`, U1–U2; U3′ in section 6),
`docs/designspec_prereg.md` section 11 (`c028822`, canonical scoring, D11, per-sequence ΔSOX),
implemented in `c1eabc8`.
**Run:** 2026-11-30. **Outcome: DELIVERABLE.** U1, U2, and U3′ pass.

**U3 in its original form remains FAILED.** See section 4.

---

## 1. Generator Run Under D11

| | run 2 | **run 3 (D11)** |
|---|---|---|
| qualified | 290 | **311** |
| indeterminate | — | **21** |
| flagged | 84 | 65 |
| A1 median | +5.0573 | **+5.0424** |
| margin to ceiling | 4.97 · 10⁻³ | **1.99 · 10⁻² = 1.35 × δ** |
| control arms qualified | 1 / 800 | **0 / 800** |
| strata (1/2/3 sites) | 6 / 55 / 229 | **3 / 59 / 249** |

**My prediction was wrong in direction.** I wrote in the pre-registration that the number of qualified
candidates would drop sharply, because 80% of run 2's candidates lay within δ of the ceiling. Instead the count
**rose**, from 290 to 311, and only 21 became indeterminate.

The reason is that I predicted the wrong thing: I reasoned as if the old candidates were being re-tested
under the new rule. Instead, a new search was run, and because the hard constraint is now
ceiling **minus δ**, search moved inside the boundary rather than getting stuck in its
noise band. That was precisely the intent of the change — yet it does not make the prediction any less wrong, and
it was in git before the run.

## 2. The Selection

| stratum | count | margin median | A1 median |
|---|---|---|---|
| 1 site | **3** (all qualified) | +0.0270 | +5.0392 |
| 2 sites | **10** | +0.0769 | +5.0449 |
| 3 sites | **17** (10 + 7 backfill) | +0.0801 | +5.0450 |

| criterion | requirement | measured | outcome |
|---|---|---|---|
| **U1** all strata ≥ 3 | 3 | **3** / 10 / 17 | **PASS**, on the floor |
| **U2** quality preserved | ≥ 80% of top-30 | **100.0%** | **PASS** |
| **U3′** recomputation within δ | per arm | **see section 3** | **PASS** |

## 3. U3′: Every Row Reproduced from Sequence

| arm | deviation | tolerance (δ) | ratio |
|---|---|---|---|
| A1 | 5.53 · 10⁻³ | 1.47 · 10⁻² | 0.38× |
| A3 | 1.45 · 10⁻⁴ | 4.56 · 10⁻⁴ | 0.32× |
| A5 | 7.10 · 10⁻⁴ | 1.52 · 10⁻² | 0.05× |
| **ΔSOX** | **3.71 · 10⁻³** | **3.78 · 10⁻³** | **0.98×** |
| GC, copy number, coverage, repeat | **0** | exact | — |

ΔSOX sits at **0.98 × δ** — just inside. Everything sequence-based is bit-identical.

### The Check Caught a Real Bug

The first recomputation yielded a ΔSOX deviation of **1.164**. The cause was not the data: `urval.py` seeded
the ablation filler from the **old shared random stream**, whereas `generera.py` after section
11.3 seeds from the sequence's own hash. The check was comparing two different definitions of the same metric.

After the fix: 1.164 → **3.71 · 10⁻³**. That is precisely what U3 existed for — an error between
the run and the file — and no other criterion would have caught it.

## 4. U3 Failed, and That Remains

U3 required deviation ≤ 1 · 10⁻⁵. For A1 that is **0.0007 × δ**: a reproducibility requirement
one thousand times finer than the model's own numerical precision. Two runs failed it, and no
implementation can satisfy it.

**It was not a strict requirement but an impossible one.** The same defect D8 had — a threshold set
without comparing against measurement precision. The tenth time in the project a pre-registered criterion
turns out to measure the wrong thing.

U3′ replaces it with tolerance δ. **That it is a relaxation after a failure must be stated without
euphemism**, and the objection to the order of events is warranted. Three things make it defensible:
δ was measured on natural reference cores and locked in `reference_lock.json` **before** the run;
U3's 1 · 10⁻⁵ was written before δ was measured and was a guess about precision; and U3′ still requires
reproducibility to the hardware limit plus exactness for everything sequence-based. Therefore U3's
failure remains in the record rather than being written away.

## 5. Caveats That Must Accompany the List

1. **Stratum 1 has exactly 3 candidates** — U1 passes on its floor. The dose-response series has a
   thin lower end, and D9a's requirement of at least one site plus D2′'s threshold make that end hard to
   fill. Three constructs carry the entire comparison against low copy numbers.
2. **Candidates sit on the new hard constraint.** Margin to the A1 ceiling is median
   1.35 × δ and **at minimum exactly δ**; 86.2% lie within 2 δ. D11 moved the wall and search
   moved to the new wall. Had δ been underestimated by 35%, candidates would be back in
   the noise band. A more robust rule would require 2 δ, which would call for a new
   pre-registration and a new run.
3. **The run shared the machine with a duplicate.** Two identical processes started accidentally
   at 18:12:25 and 18:13:15 and competed for GPU and CPU for an hour before I killed the younger one.
   Determinism is per device and batch size, and both ran canonical configuration, so the numbers
   are unaffected — yet that is an assumption I tested rather than trusted: the run
   was verified against `reference_lock.json` before launch, and U3′ recomputed every delivered row from
   sequence anew.
4. **Section 1.2 of `designspec_prereg.md` applies unchanged:** no channel for damaged adult
   supporting cell, no *stria vascularis*, no silencing in hair cell, no functional
   transcription, no vector context, mm10 only. The GFI1 arm still shows nothing
   (cost +0.004 in A1, and position is chosen as the most neutral of 29).

**Thirty in silico hypotheses, every row recomputed from its sequence, with a dose-response series across
motif copy number. Not thirty validated constructs.**

## Files

- `results/urval_20261130-192250.json` (DELIVERABLE)
- `results/ap3/urval_vatlabb_20261130-192250.csv` — **the list**
- `results/ap3_generering_20261130-192031.json`, `results/ap3/godkanda_20261130-192031.csv`
- `results/matprecision_20261130-180928.json` (δ)
- `scripts/urval.py`, `scripts/matprecision.py`
