# Pre-Registration: The Generator

> *English translation of the original Swedish pre-registration (original timestamped commit preserved in git history). No thresholds, numbers, or criteria were modified.*

**Written:** 2026-11-30, prior to the first run. **Committed before generation.**

Criteria D0–D7 and their thresholds are already locked (`docs/designspec_prereg.md`,
`docs/designref_resultat.md`). This document locks **the search**: where candidates come from, how
they are modified, what is optimized, how much compute may be used, and what is reported if the
outcome is poor.

The reason this must be pre-registered separately: thresholds cannot be moved, but a generator can
be re-run indefinitely with more iterations, more starting points, or a different objective
function until something passes. **That would be moving the goalpost in the time domain.**

---

## 1. Starting Points

Two families, both 300 bp, equal numbers of each. No candidate starts from a natural enhancer
sequence.

| family | construction | why |
|---|---|---|
| **R** random | i.i.d. bases at natural median GC (0.487) | no natural information at all |
| **B** shuffled | dinucleotide shuffle of a natural Class 2 core | natural composition, destroyed grammar |

Family B's cores are drawn from the **genome-wide** Class 2-like peaks, not from chr6/chr18, so
that starting points do not come from the same chromosomes on which the reference is measured.

**Why not start directly from natural enhancers:** then candidates would be lightly edited natural
sequences, and high scores would measure how much natural sequence was preserved, not design.
Dinucleotide shuffling preserves composition while destroying order — and we *know* the model
reads order (shuffling drops 7.6× more than SOX ablation, `motivberoende_resultat.md`).

## 2. Operators

Per step, `K = 8` variants of the current sequence are generated. Each variant receives one random
move:

| move | probability | description |
|---|---|---|
| point mutation | 0.80 | 1–3 bases replaced at random positions |
| SOX insertion | 0.15 | SOX2 consensus (`MA0143.5`, 7 bp) written at a random position |
| segment shuffle | 0.05 | a 20–40 bp segment is dinucleotide-shuffled |

Length is kept **strictly 300 bp** at every step. No indels.

**SOX insertion is a design move, not a shortcut around D2′.** Inserting a site guarantees
Condition 1 (at least one hit) but not Condition 2: ΔSOX must exceed +0.868, which requires the
oracle to actually rely on the site *in the sequence context surrounding it*. An inserted site in
the wrong context yields ΔSOX ≈ 0 and fails.

## 3. Objective Function

Greedy hill climbing on

```
J = A1  −  w_gc · outside_corridor(GC)  −  w_u · excess(A5)  −  w_e · deficit(A3)
```

where penalties are zero inside the feasible region and grow linearly outside:

| term | weight | zero when |
|---|---|---|
| GC corridor | `w_gc = 20` | GC ∈ [0.443; 0.517] |
| utricle | `w_u = 2` | A5 ≤ +0.606 |
| exclusivity | `w_e = 4` | A3 ≥ median of GC neighbors |

Weights are set so that **a corridor violation always costs more than A1 can reasonably gain**
(A1's entire interquartile range is 2.4 units; a GC violation of 0.05 costs 1.0 and grows). This
is a deliberate choice of *lexicographic* character: the search must not be allowed to buy
selectivity with a boundary violation. Weights are not touched after the run.

ΔSOX is **not** included in the objective function. It is evaluated only afterward, as a criterion.
Reason: ΔSOX costs five extra model calls per sequence, and optimizing directly against it would
turn D2′ into a tautology instead of a test of whether the design turned out SOX-dependent.

## 4. Budget — Locked

| | |
|---|---|
| starting points | **400** (200 family R, 200 family B) |
| steps per starting point | **250** |
| variants per step | **8** |
| model calls, total | ≈ 800,000 oracle + 800,000 exclusivity |
| seed | `RANDOM_SEED = 20261122` |

**One run. If the outcome is poor, it is reported as poor.** More starting points, more steps, or
a different objective function is a new test and requires a new pre-registration — as the design
specification's "Partial" outcome already states.

## 5. Control Arms (D6)

Constructed in the same run, never in a separate one:

| arm | construction | n |
|---|---|---|
| **K-blandad** | each final candidate dinucleotide-shuffled | = number of candidates |
| **K-slump** | 300 bp i.i.d. at candidates' median GC, never optimized | = number of candidates |
| **K-naturlig** | natural cores from the reference | 4,378 / 463 |

K-blandad and K-slump pass through the **exact same** filter, including ΔSOX ablation.

D6 requires their pass rate to be below **1/10** of the candidates' pass rate.

*This criterion fails if* random sequences pass at the same rate as optimized ones. Then the
filter measures something trivial and the shortlist is noise with a ranking.

## 6. The GFI1 Arm

Half of the final candidates receive a GFI1 site (`MA0038.3`) inserted **after** optimization, at
the position that reduces A1 the least. Both variants are scored and reported.

**Insertion occurs afterward rather than during optimization**, because otherwise the objective
function would learn to neutralize the site — and a neutralized repressor site is precisely what
we do not want.

No threshold (D7). GFI1 sites occur in 0.66% of natural Class 2 cores, so there is no natural
comparison distribution. The "with and without" pair exists so the wet lab can test the mechanism,
not because we claim it works.

## 7. What Is Reported Regardless of Outcome

1. Number of candidates passing D1–D5, and per criterion how many failed on it.
2. Same numbers for K-blandad and K-slump.
3. Flagged candidates: those whose outcome differs between held-out and genome-wide reference are
   **not** counted as approved, per the specification.
4. The shortlist, 20–50 candidates, with all six arms per candidate and with the GFI1 pair.
5. If fewer than 20 pass: the count, without expanding the search.

## 8. What the Generator Is Not

It optimizes against a model. The model's known weaknesses are the candidates' known weaknesses:
the oracle is trained on **neonatal** sorted cochlear cells, the exclusivity arm knows **one**
negative tissue (whole forebrain), no arm sees *stria vascularis*, damaged adult supporting cell,
or functional transcription, and no sequence has been measured in a cell.

A high score means the sequence looks right **to this model**. It is a hypothesis to test, not a
construct that works.

---

## 3.1 Addendum 2026-11-30: Ceiling in the Objective Function

**Written after the dry run, prior to the production run.** The dry run (8 starting points, 20
steps) drove A1 to +10.6 — above the highest score of any natural Class 2 core (+9.56). See
`designspec_prereg.md` Section 9, which introduces criterion D8.

The objective function becomes

```
J = A1 − w_gc·outside_corridor(GC) − w_u·excess(A5) − w_e·deficit(A3) − w_hi·excess(A1 above p95)
```

with `w_hi = 2` — the same weight as the utricle arm. Other weights unchanged.

A greedy search against an unbounded target necessarily enters the model's extrapolation regime.
Discovering that in a dry run is what dry runs exist for (Rule 10); running the full budget with
an unbounded target and then explaining away the shortlist would have been the opposite.

The budget in Section 4 is unchanged: 400 starting points, 250 steps, 8 variants, one run.

---

## 3.2 Addendum 2026-11-30: Hard Constraints and New Objective Function

**Written after the first production run, prior to the second.** See `designspec_prereg.md`
Section 10 (D9, D10).

### Hard Constraints

A variant is rejected outright if it violates any of:

| constraint | bound |
|---|---|
| A1 ceiling (D8) | ≤ +5.062 |
| GC corridor (D4) | 0.443 – 0.517 |
| SOX2 copy number (D9a) | 1 – 3 |
| motif coverage (D9b) | ≤ 0.0813 |
| internal repeat (D9c) | ≤ 28 bp |

A starting point that does not satisfy the constraints retains its infeasible status until a
feasible move is found; the search then moves toward the feasible region via penalty, and within
it via the objective function below. Starting points that never become feasible are reported as
such.

### Objective Function

```
J = min(A1, A1_ceiling) + w_m·(A3 − median of GC neighbors) − w_u·excess(A5) − w_s·distance_to_feasible
```

with `w_m = 4`, `w_u = 2`, `w_s = 20`.

`min(A1, ceiling)` saturates at the ceiling, whereupon the only remaining gain lies in the
exclusivity margin. That is deliberate: in the first run, A1 was saturated with sd 0.0004 across
400 candidates, so the metric carried no information to rank on. ΔSOX is still **not** included in
the objective function — it is evaluated afterward, as a criterion, so that D2′ remains a test.

### Budget — Unchanged

400 starting points, 250 steps, 8 variants, **one run**. Same budget as the first, so that the two
runs are comparable. If the outcome is worse, it is reported as worse.

---

## 3.3 Addendum 2026-11-30: Aim Inside the Ceiling

**Written after U3's outcome, prior to the next run.** See `designspec_prereg.md` Section 11.

The A1 ceiling becomes `T["D8"] - 2 * delta_a1` (Section 12) in the hard constraints, and the
objective function's saturation point is moved there. The search must thus stop one measured
measurement precision **inside** the boundary, not on it.

The other hard constraints (GC corridor, D9a–c) concern sequence properties that are computed
exactly and need no margin — U3 showed zero deviation for all four.

D5's ceiling and D1's and D2′'s floors receive the same margin requirement via D11, but they have
margins thousandfold above δ and are not expected to bite.

The budget is unchanged: 400 starting points, 250 steps, 8 variants, one run.
