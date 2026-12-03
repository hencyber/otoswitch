# Results: AP3, Second Run — with D9 and D10

**Pre-registrations:** `docs/designspec_prereg.md` Section 10 (D9, D10) and
`docs/generator_prereg.md` Section 3.2, both in commit `0ea5a87`, written before the run.

**Run:** 2026-11-30, once, same budget as the first: 400 starting points × 250 steps × 8 variants.

**Outcome: GO.** 290 candidates approved, D6 passes. **The motif stack is gone** — and every
binding constraint is saturated.

---

## 1. The Outcome, and Comparison with the First Run

| | run 1 | **run 2** |
|---|---|---|
| approved | 173 | **290** |
| SOX2 sites, median | **5** (max 13) | **3** (max 3) |
| motif coverage | ≥ 0.12 | **0.0700** (ceiling 0.0813) |
| longest repeat | — | **8 bp** (ceiling 28; natural median 8) |
| A1 | +5.0620, sd **0.0004** | +5.0573, sd **0.0074** |
| A3 margin | 0.05 range | **median +0.0553** |
| flagged | 181 | **84** |
| control arms approved | 0 / 800 | **1 / 800** |

| arm | n | D1 | D2′ | D3 | D4 | D5 | D8 | D9a | D9b | D9c | pass | flag | **appr** |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| **candidate** | 400 | 400 | 397 | 393 | 389 | 400 | 381 | 400 | 400 | 400 | 360 | 84 | **290** |
| K-blandad | 400 | 12 | 9 | 224 | 281 | 392 | 400 | 63 | 398 | 400 | 1 | 0 | **1** |
| K-slump | 400 | 0 | 1 | 0 | 330 | 225 | 400 | 53 | 400 | 400 | 0 | 0 | **0** |

**D6 passes:** the control arms' rate is 0.0025 against the requirement < 0.0725. One of 400
shuffled sequences qualified — worth noting, though two orders of magnitude below the candidates'
72.5%.

**Hard constraints worked as steering.** At initialization, 22 of 400 starting points were
feasible; after 25 steps, 317, and the search then stayed around 370–378. Compare the first run,
where a penalty with weight 2 left 186 of 400 above the A1 ceiling.

---

## 2. The Motif Stack Is Gone — and the Control Confirms It

| | SOX sites | ablated bases | ΔSOX | Δ-random | **ratio** |
|---|---|---|---|---|---|
| run 1 | 5 (max 13) | 35 bp | +4.674 | +1.147 | 4.1× |
| **run 2** | **3 (max 3)** | **21 bp** | **+3.415** | +0.936 | **3.65×** |
| natural | 1 (max 3) | 7 bp | +0.896 | +0.216 | **4.16×** |

The candidates' SOX specificity per base is now **slightly lower** than that of natural cores
(3.65× vs 4.16×). That is precisely what one wants to see: the dependence is natural-like, not
inflated, and lies within the natural form constraint.

The shortlist is still 50 independent sequences: pairwise identity median **0.2533**, max 0.3433,
no pair above 0.80, 50 of 50 unique.

---

## 3. The Objection That Remains: Everything Is Saturated

| constraint | ceiling | candidate median | saturated? |
|---|---|---|---|
| A1 (D8) | +5.0620 | +5.0573, sd 0.0074 | **yes** |
| SOX copy number (D9a) | 3 | **3** (229 of 290 approved) | **yes** |
| motif coverage (D9b) | 0.0813 | 0.0700 | nearly, as a consequence of D9a |
| repeat (D9c) | 28 bp | 8 bp | **no** (natural median is also 8) |
| GC corridor (D4) | 0.443–0.517 | 0.4817 | no |

**The search always goes to the boundary.** The candidates are as extreme as the rules allow: A1 at
the ceiling, copy number at the ceiling. Natural cores have 0 sites at the median and only 1% have
two or more — the candidates thus sit at the 99.9th percentile of natural copy number. Formally
inside the envelope, in its outermost corner.

That is an inherent property of optimizing against a model with hard bounds, and it must appear in
every report that includes the list. D9c and D4 are not saturated, showing that saturation is not
universal but arises wherever the objective function has something to gain.

### The Ceiling of Three Sites Is Not Necessary

| SOX sites | candidates | D2′ passes | ΔSOX median |
|---|---|---|---|
| **1** | 7 | **7 (100%)** | **+1.778** |
| 2 | 76 | 75 (98.7%) | +2.635 |
| 3 | 317 | 315 (99.4%) | +3.842 |

**Candidates with a single site pass D2′ without exception**, with ΔSOX twice the threshold of
+0.868. Saturation at three is therefore not a requirement of biology or of the criteria — it is a
consequence of the objective function having no reason to stop earlier.

Among the 290 approved candidates, there are **6 with one site and 55 with two**. Stratified
selection across copy number would give the wet lab a dose-response series instead of 50 variants
of the same design intensity. **That selection is not performed here**, because the ranking was
pre-registered on the exclusivity margin: changing the selection rule after viewing the outcome is
precisely what Rule 4 exists to prevent. That requires its own pre-registration.

### A1 Still Carries Almost No Information

sd 0.0074 vs 0.0004 in the first run — better, but A1 still does not differentiate candidates in
practice. Ranking rests on the exclusivity margin, median **+0.0553** with sd 0.0157. That is a
real spread, unlike the first run's 0.05 range, but it remains a narrow interval in which to rank
290 candidates.

---

## 4. The GFI1 Arm: Unchanged Nothing

A1 median +5.057 without site, +5.058 with. The insertion position is chosen as the most neutral of
29 tested, so the outcome follows from the selection rule and is not a finding. The question of
hair-cell-specific silencing remains unanswered and cannot be answered with this model: its
hair-cell channel is P1HC *accessibility*, not repression.

---

## 5. What Now Actually Exists

A ranked list of 50 candidates, out of 290 approved, that:

- are SC-selective above the natural median (D1) without exceeding the natural p95 (D8),
- have 1–3 SOX2 sites, i.e., within what was observed in 4,378 natural cores (D9a),
- have motif coverage and internal repeat length within natural p99 (D9b, D9c),
- have SOX dependence above the natural conditional median, measured with a Δ-random control (D2′),
- are CNS-exclusive above GC-matched natural neighbors (D3),
- are no more utricularly open than natural enhancers (D5),
- lie within the natural GC corridor (D4),
- and pass all of this against control arms yielding 1 of 800 (D6).

**That is what AP3 was meant to produce: 20–50 testable hypotheses for the wet lab.**

## 6. What the List Is Not

Section 1.2 of `designspec_prereg.md` applies unchanged: no channel for **damaged adult supporting
cell** (the oracle is trained on neonatal sorted cochlear cells), no measurement of ***stria
vascularis***, no silencing in hair cell, no functional transcription, no vector context, mm10
only.

Plus the saturation in Section 3: every candidate sits at the boundary of what is permitted in A1
and copy number.

A candidate that passes everything is a sequence that **this model** judges to be SC-selective,
SOX-dependent, CNS-exclusive, and natural-like in form. None of them has been measured in a cell.

## Files

- `results/ap3_generering_20261130-144823.json`
- `results/ap3/topplista_20261130-144823.csv`, `topplista_gfi1_20261130-144823.csv`,
  `alla_20261130-144823.parquet`
- `results/dsox_kontroll_20261130-144848.json`
