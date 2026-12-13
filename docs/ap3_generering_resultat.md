# Results: AP3, Generation and Filtering of 300 bp Candidates

**Result JSON:** `results/ap3_generering_20261130-130643.json`, `results/ap3_generering_20261130-194323.json`

**Pre-registrations:** `docs/designspec_prereg.md` (`29c09c8`, criteria D0–D8),
`docs/generator_prereg.md` (`b892f27`, the search). D8 added in `6698758` after the dry run,
prior to the actual run.

**Run:** 2026-11-30, once, with the locked budget of 400 starting points × 250 steps × 8 variants.

**Pre-registered outcome: GO.** 173 candidates approved, D6 passes.

**My assessment: the shortlist must not be sent to the wet lab.** The criteria passed. The criteria
were incomplete. Ninth time in this project.

---

## 1. The Pre-Registered Outcome

| arm | n | D1 | D2′ | D3 | D4 | D5 | D8 | pass | flagged | **approved** |
|---|---|---|---|---|---|---|---|---|---|---|
| **candidate** | 400 | 400 | 396 | 388 | 399 | 400 | 214 | 205 | 181 | **173** |
| K-blandad | 400 | 18 | 13 | 124 | 273 | 394 | 400 | 0 | 0 | **0** |
| K-slump | 400 | 0 | 1 | 0 | 327 | 227 | 400 | 0 | 0 | **0** |

**D6 passes with margin:** the control arms' approval rate is **0.0000** against the requirement
< 0.0043. Dinucleotide shuffling of an approved candidate destroys it — only 18 of 400 even clear
D1. Random sequences at the same GC content clear zero. The filter measures something residing in
sequence order, not composition.

**Flagged: 181 of 400.** The specification's rule that any criterion whose outcome differs between
the held-out and genome-wide reference disqualifies the candidate did real work — it removed 32
candidates that would otherwise have passed. That the proportion is so high reflects the search
pushing several arms against their boundary values, where small differences between the two
references become decisive.

**The shortlist is 50 independent sequences.** Pairwise identity: median **0.2500**, max 0.3600 —
exactly what independent 300 bp sequences yield. No pair above 0.80. 50 of 50 unique. The greedy
search thus did not converge to a single solution in 50 copies.

---

## 2. Why the List Still Does Not Hold Up

### Candidates carry five SOX sites. No natural Class 2 core carries more than three.

| | candidates (top 50) | natural Class 2 cores |
|---|---|---|
| SOX2 sites per core, median | **5.0** | 0.0 |
| maximum | **13** | **3** |
| mean | 5.30 | 0.27 |
| p95 among those with ≥ 1 | — | 2.0 |

Thirteen sites is 91 out of 300 bases of pure consensus sequence. **That is a motif stack, not an
enhancer.** D2′ required SOX dependence above the conditional median of natural cores; it said
nothing about how many copies could be used, and a greedy search optimizing high selectivity
naturally discovers that more copies yield more.

### The Control That Changed My First Conclusion

My first suspicion was that ΔSOX was an artifact metric: ablating five sites alters 35 bp, ablating
one alters 7, and more altered sequence produces a larger difference regardless of what is altered.
If that were the explanation, D2′ would have passed for the wrong reason.

`motivberoende.py` already had the right control — a delta-random arm altering **the same number of
bases at positions outside the sites**. I omitted it in the generator. Run post-hoc
(`scripts/dsox_kontroll.py`):

| | ΔSOX | Δ-random | difference | **ΔSOX / Δ-random** |
|---|---|---|---|---|
| candidates (5 sites, 35 bp) | +4.674 | +1.147 | +3.587 | **4.1×** |
| natural (1 site, 7 bp) | +0.896 | +0.216 | +0.669 | **4.2×** |

**Per site, candidates behave like natural enhancers.** The ratio against delta-random is 4.1 and
4.2 respectively — virtually identical. Base count thus explains *part* of ΔSOX (1.147 of 4.674)
but not the excess. My suspicion did not hold.

That makes the critique sharper, not weaker: the problem is not that the measurement is spurious,
but that the candidates lie **outside the natural distribution in copy number**. And that is a
requirement that was never pre-registered.

### A1 Is Saturated and Carries No Information

| arm | median across top 50 | sd | range |
|---|---|---|---|
| **A1** | **+5.0620** | **0.0004** | 0.0015 |
| A3 | +0.8161 | 0.0121 | 0.0508 |
| A4 (GC) | +0.4867 | 0.0203 | 0.0667 |
| A5 | +0.2487 | 0.1688 | 0.5906 |
| ΔSOX | +4.6407 | 1.1355 | 5.0309 |

D8's ceiling is +5.062. All 400 candidates sit on it, to four decimal places. The search reached
the bound within 25 of 250 steps and stayed there.

That was the intent of D8 — but the consequence is that **A1 no longer differentiates candidates**.
Ranking therefore rests entirely on the exclusivity margin (A3 minus the median of GC neighbors),
which spans 0.05 units. A shortlist ranked across such a narrow interval is a weak ordering, even
if every candidate in it satisfies the criteria.

### D8 Did Not Hold as Steering, Only as a Filter

Only **214 of 400** candidates landed below the ceiling. The penalty weight `w_hi = 2` was too weak
to keep the search inside; it only kept it *near*. As a filter, D8 worked (the 186 above the
ceiling are excluded), but as steering the ceiling should have been a hard projection, not a
penalty.

---

## 3. The GFI1 Arm Shows Nothing, and That Is Expected

| | A1 median |
|---|---|
| top 50 without site | +5.062 |
| same 50 with GFI1 site inserted | +5.061 |

The cost is **0.001**. However, the insertion position was chosen as the one out of 29 tested that
lay closest to the original A1 — i.e., the most neutral. That the result was neutral is therefore a
consequence of the selection rule, not a finding.

**The scientific question — does the model predict hair-cell-specific silencing from a GFI1 site?
— remains unanswered**, and cannot be answered with this model: its hair-cell channel is
P1HC *accessibility*, not repression. Moreover, sites occur in only 0.66% of natural Class 2 cores,
so there is no comparison distribution.

The arm shows that a site can be inserted without disrupting A1. Nothing more. The "with and
without" pair exists so the wet lab can test the mechanism, not because we claim it works.

---

## 4. What Is Missing from the Criterion Set

D1–D8 check scores, composition, and tissue contrasts. They do **not** check that the candidate
looks like an enhancer. Two requirements are needed, and neither can be added to this run — the
budget is locked to one run, and new thresholds require a new pre-registration:

| | requirement | rationale |
|---|---|---|
| **D9** motif copy number | number of SOX2 sites within the natural interval (≤ 3, p95 = 2 among those with ≥ 1) | five to thirteen copies is a motif stack; no measured Class 2 enhancer looks like that |
| **D10** hard bound instead of penalty | A1 ceiling as a projection, not a penalty term | 186 of 400 exceeded the ceiling during search; A1 became saturated and lost its discriminating power |

*D9 fails if* a candidate needs more copies than any natural enhancer has to reach the threshold —
then the design depends on a construct biology does not exhibit, and the model prediction
extrapolates in grammar even when the score lies within the interval.

**The lesson is the same as eight times before, but at a new level:** D8 stopped extrapolation in
*score*. It did not stop extrapolation in *sequence*. A ceiling on the output does not prevent a
model from being reached via a path no biology takes.

---

## 5. What Actually Stands After the Run

1. **The filter discriminates.** D6 passes as cleanly as it can: 0 of 800 control sequences
   approved vs 173 of 400 candidates.
2. **The pipeline works mechanically.** Thresholds are read from the reference, the flank is
   verified against the reference's sha256 before scoring, both references are evaluated, and the
   flag rule bites.
3. **The search finds many solutions, not one.** 50 independent sequences at 0.25 pairwise
   identity.
4. **Per site, the candidates' SOX dependence is natural-like** (4.1× vs delta-random, natural
   4.2×).

This is a working design pipeline with an incomplete specification. It is not 50 hypotheses for the
wet lab.

## 6. Limitations That Apply Regardless

Section 1.2 of `designspec_prereg.md` in full: no channel for damaged adult supporting cell, no
measurement of *stria vascularis*, no silencing in hair cell, no functional activity, no vector
context, mm10 only. The candidates are scored by a model trained on **neonatal** sorted cochlear
cells.

## Files

- `results/ap3_generering_20261130-131410.json`
- `results/ap3/topplista_20261130-131410.csv`, `topplista_gfi1_20261130-131410.csv`,
  `alla_20261130-131410.parquet`
- `results/dsox_kontroll_20261130-131703.json`
- `scripts/generera.py`, `scripts/topplista_diversitet.py`, `scripts/dsox_kontroll.py`
