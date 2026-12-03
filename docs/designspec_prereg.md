# Pre-Registration: AP3 Design Specification

> *English translation of the original Swedish pre-registration (original timestamped commit preserved in git history). No thresholds, numbers, or criteria were modified.*

**Written:** 2026-11-30, prior to any generated candidate. **Committed before the first run.**

This is the specification for how a 200–350 bp candidate sequence is scored, filtered, and ranked
— and what counts as Go vs No-Go for the shortlist of 20–50 hypotheses (Rule 11). No thresholds
are set after any candidate has been viewed.

---

## 1. What Is Solved, and What Is Not

### Solved, Each Pre-Registered

| prerequisite | metric | commit |
|---|---|---|
| The oracle beats the best public model on the right cell types | paired difference **+0.198** [+0.142; +0.251] vs AlphaGenome 2; ρ = **+0.459** in another lab | `planb_resultat.md`, `extern_validering_resultat.md` |
| The oracle evaluates sequences outside known peaks | AUROC **0.9594** open vs closed | `bakgrundstest_resultat.md` |
| The oracle's selectivity follows an explainable rule | ΔSOX **+0.2572**, 3.8× above background | `motivberoende_resultat.md` |
| CNS exclusivity is predictable from sequence | AUROC **0.8614**; **0.7723** GC-matched | `exklusivitet_resultat.md`, `gc_kontroll_resultat.md` |
| Exclusivity is explainable, not a black box | distal 29 kb vs 1.7 kb; CpG 0.21 vs 0.35 | `exklusivitet_motiv_resultat.md` |
| A 300 bp core can be scored | fixed neutral flank, ρ = **0.8219** | `inbaddning_resultat.md` |

### Not Solved — and Therefore Not Screened

This section is the most important part of the specification. Everything below is outside what the
candidate list can speak to, and must appear in every report that includes the list.

1. **Damaged adult supporting cell does not exist as a channel.** The model's SC channel is
   **P1SC** — neonatal, undamaged. `P21cSC` exists, but as a mature *undamaged* cochlear state.
   This means the activity arm extrapolates across **both age and injury state**. That is the
   project's single largest data gap (`experiment_som_saknas.md`), and cannot be bypassed by
   analysis.
2. ***Stria vascularis* is not screened at all.** Rule 11 requires zero tolerance there. We have no
   measurement. Candidates are therefore untested against one of the two requirements of the design
   logic.
3. **The silencing mechanism itself is not established.** The premise of the maturation axis — that
   Class 2 enhancers close measurably upon maturation — failed in **five** tests, three marks, and
   two datasets (`mognadsaxel_syntes.md`). The GFI1 site (`MA0038.3`) is built in as a
   literature-based hypothesis and scored **solely as motif presence**, never as verified
   silencing. The name "self-silencing" describes intent, not a measured result.
4. **No functional activity is measured.** The oracle predicts accessibility and cell-type
   selectivity, not transcriptional output. No MPRA exists.
5. **No construct context.** The model has never seen a minimal promoter, ITR, or WPRE.
6. **mm10 only.** Human translation is AP2 and has not been done (Rule 1).

**The candidates are in-silico hypotheses for the wet lab. They are not validated constructs.**

---

## 2. Scoring — Locked, Not Chosen Post-Hoc

From `inbaddning_resultat.md` (commit `53ab98d`), verbatim and binding:

1. **Fixed neutral flank.** The same chr19 flank for every candidate, closed in all twelve
   GSE150010 measurements. The core is centered in 1,000 bp.
2. **Candidates are ranked against each other**, never against genomic full-length values.
3. **Thresholds are set on the candidate distribution**, not on numbers borrowed from genomic
   measurements.

**Clarifying addendum, as item 2 requires:** the comparison set is **natural Class 2-like cores
scored in the exact same way** — central 300 bp, same flank, same checkpoint. That is the same
scale, and thus a permissible reference. Their full-length values are not.

Magnitude is compressed: Eh5 gives +1.855 at 300 bp vs +3.448 at full length. A candidate at +1.9
is not "worse than Eh5."

### The Reference Set Is Computed Before Generation

`scripts/designref.py` computes, in **one** run with no candidate involved, the distribution for
all arm metrics across the natural Class 2-like cores in `data/processed/klass2_lika_toppar.bed`
(4,378 peaks, sha256 `d2c845d1c06112f5…`, verified 2026-11-30 — see Section 2.1), on
**chr6/chr18**: **463 peaks**, the model's held-out chromosomes. The distribution is written to
`data/processed/designref.json` (which the filter reads; `data/` is never committed, Rule 10)
**and** to a timestamped copy in `results/`, which is committed. That copy is the proof that the
thresholds were fixed before any candidate existed.

**Why the held-out chromosomes, even though they yield n = 463.** The reference is the floor
candidates must beat. Had the floor been computed on training chromosomes, it would reflect the
model's own memorized values, and every candidate would have been compared against an inflated
reference. The price is a thinner n.

**And therefore a sensitivity check, pre-registered here:** all thresholds are *also* computed
genome-wide (n = 4,378) and both are reported. **If a criterion's outcome differs between the two
references, it is flagged per candidate and the candidate is not counted as approved.** The reason
is concrete: a chromosome restriction that was not pre-registered made the representation metric
unstable (arm A varied from +0.091 to −0.098 across four configurations, `representationstest`),
and that test was withdrawn. The same restriction is justified here but equally thin, and must
therefore be checked rather than assumed.

The thresholds below are stated as **percentiles of that set** and are thus locked now, before the
numerical values exist. That is deliberate: a percentile cannot be adjusted afterward without the
diff showing it.

### 2.1 Correction: Peak Set sha256

Three earlier documents (`replikering_h3k4me1_resultat.md`, `dmr_anrikning_prereg.md`,
`experiment_som_saknas.md`) cite sha256 `d2d0036444b77568…`. That is the hash of an **older
version** of the file, from the replication run on 2026-11-24 00:26. The file was regenerated the
same day at 10:43 and has since had `d2c845d1c06112f5…`, as confirmed by all subsequent result
JSONs. Checked directly against the file on 2026-11-30. The earlier documents describe runs that
actually used the version they cite and are not edited retroactively; this specification uses the
verified current hash.

---

## 3. The Arms

All metrics are computed on the candidate's central core in the fixed neutral flank, using
**`results/planb/model_best.pt`** — `POPS = [P1SC, P1HC, P21cSC, P21uSC]` — and the exclusivity
classifier in `results/exklusivitet/model_best.pt`.

> **Correction 2026-11-30, prior to the first reference run.** The first version of this section
> called `results/planb/model_best.pt` the "six-channel model" and listed six populations. That is
> wrong: the six-channel model resides at `results/planb_v2/model_best.pt`, and the path listed
> here is the **four-channel model**.
>
> **The four-channel model is and remains the one used**, and the error was in the description, not
> in the choice. The reasons, now stated explicitly:
> 1. The entire embedding validation (ρ = 0.8219, polarity at the four elements) was measured on
>    **that** checkpoint. Scoring with another would mean using an unmeasured meter.
> 2. It contains all channels needed by any arm: A1 requires P1SC and P1HC, A5 requires P21uSC.
> 3. No arm uses the brain channels. The CNS arm goes through the exclusivity classifier, because
>    C3 failed — as Section 6 already established.
>
> That the error was caught by inspecting `POPS` in the source code before running, rather than
> because a number looked strange afterward, is the reason Rule 6 exists.

| arm | metric | what it tests |
|---|---|---|
| **A1 activity/selectivity** | `log2(P1SC/P1HC)` | open in supporting cell, not in hair cell |
| **A2 SOX dependence** | ΔSOX = score − score after ablation of SOX2 sites | does the prediction rely on SC grammar? |
| **A3 CNS exclusivity** | exclusivity classifier score | CNS silence, GC-controlled |
| **A4 GC corridor** | GC content | closes the shortcut in A3 |
| **A5 utricular off-target** | predicted `P21uSC` | another sensory organ, same cell type |
| **A6 GFI1 site** | number of `MA0038.3` hits above threshold | silencing hypothesis, reported |

### A5 Is an Arm We Did Not Know We Had

`P21uSC` is **utricle**, not a second mature cochlear stage. Verified against GEO's
`Sample_source_name` on 2026-11-30 after eight days with the wrong label (commit `95a660b`).

That makes the channel the **closest negative the project has**: same cell type, same marker
(Lfng-GFP), same age, different organ. Whole forebrain is a distant negative by comparison. A
candidate active in utricular supporting cells is a vestibular side-effect risk — and that risk
would not have been in the specification had the abbreviation not been verified.

### Negative Control Arms (Rule 2, Mandatory)

| control | construction |
|---|---|
| **K-blandad** | each candidate dinucleotide-shuffled, run through the entire filter |
| **K-slump** | 300 bp random sequence at the candidates' median GC, equal count to candidates |
| **K-naturlig** | natural Class 2-like cores, same filter — the floor to beat |

No figure in the shortlist is reported without all three.

---

## 4. Criteria

Each criterion carries a concrete failure scenario (Rule 13) and a biological rationale.

### D0 — Scoring Is Intact at Run Time

Eh5 and Eh7 must yield **positive**, and Eh1 and Eh3 **negative**, `log2(P1SC/P1HC)` on their
central 300 bp in the flank used.

*This criterion fails if* the checkpoint, flank, or `one_hot` changed between `53ab98d` and the
generation run such that polarity flips — and the entire shortlist is then ranked by a different
meter than the one validated. **Regression check, run first, aborts on failure.** Biological
rationale: these four elements have independently measured polarity (H3K27ac +3.55/+4.14 vs
−4.09/−8.84; ATOH1 CUT&RUN bound vs zero).

### D1 — SC Selectivity Above Natural Floor

The candidate's `log2(P1SC/P1HC)` must exceed the **median** of K-naturlig.

*This criterion fails if* candidates fall below natural enhancers we can already find in the
genome. Then design has nothing to contribute: the right recommendation to the wet lab is to clone
Eh5, not a synthetic sequence. Biological rationale: SC selectivity is the entire
transdifferentiation logic — an enhancer also active in hair cells provides no directionality.

### D2 — SOX Dependence, Not Unexplained High Score

The candidate's ΔSOX must lie above the **25th percentile** of K-naturlig's ΔSOX.

*This criterion fails if* candidates achieve a high A1 score without the prediction relying on SOX
sites. Then the score comes from something the model reads that we cannot name — likely
composition — and the candidate is impossible to troubleshoot or defend in a lab. A high score for
an unknown reason is not a finding. Biological rationale: SOX2 is the master factor of supporting
cells and is expressed in adult SC; ΔSOX is 3.8× larger in Class 2-like peaks than in matched
background.

### D3 — CNS Exclusivity at Matched GC

The candidate's exclusivity score must exceed the **median** among the K-naturlig cores whose GC
content lies within **±0.02** of the candidate's.

**Pre-registered rule when the neighbor set becomes thin:** if a candidate has fewer than **50** GC
neighbors in the chr6/chr18 reference, its D3 is evaluated against the **genome-wide** GC-matched
set instead, and the choice is logged per candidate. The rule is deterministic and fixed in advance
precisely because otherwise it would become a knob to turn after seeing the outcome.

*This criterion fails if* candidates win exclusivity score by lowering GC content. That is a
**measured**, not merely suspected, shortcut: GC explains 0.089 of exclusivity's AUROC (0.8614
unmatched vs 0.7723 GC-matched), and GC content alone gives information content 0.2832. An
optimizer rewarded for exclusivity can reach it without the sequence becoming CNS-silent in a cell.
Biological rationale: promiscuous strong regions are promoter-proximal (1.7 kb) and CpG-rich;
exclusive ones are distal (29 kb) and CpG-poor. The requirement enforces the latter without
allowing pure base composition as a shortcut.

### D4 — GC Within Natural Corridor

The candidate's GC content must lie within the **interquartile range** of K-naturlig.

*This criterion fails if* an optimizer drives toward extreme AT-richness to maximize D3 and lands
outside the composition of any measured enhancer. D3 alone closes the shortcut *relatively*; D4
closes it *absolutely*. Biological rationale: extremely AT-rich 300 bp fragments are not functional
enhancers in any measured dataset, and AAV packaging and synthesis also become unreliable.

### D5 — No Worse Than Natural in Utricle

The candidate's predicted `P21uSC` must **not** exceed the **75th percentile** of K-naturlig.

*This criterion fails if* candidates gain high cochlear SC score by becoming generically
"supporting-cell open" — i.e., open in utricular SC as well. Then the gain in A1 is not cochlear
specificity but cell-type-generic openness, and the construct would turn on in the vestibular
apparatus. Biological rationale: utricular supporting cells share cell type and marker with the
target cell but reside in an organ where transdifferentiation causes balance disruption, not
hearing. The threshold is "no worse than the natural enhancers pointed to by the literature" — a
stricter requirement would be a guess, since we have not measured what Class 2 enhancers do in the
utricle.

### D6 — The Filter Is Selective (Control Criterion)

The pass rate of K-blandad and K-slump through D1–D5 must be **< 1/10** of the candidates' pass
rate.

*This criterion fails if* random sequences pass at the same rate as designed ones. Then the filter
is not measuring content but something trivial, and the shortlist is noise with a ranking. This is
the criterion that decides whether the list is worth forwarding — and it can only fail, never
confirm: passing shows that the filter discriminates, not that the candidates work.

### D7 — GFI1 Site Is Reported, Does Not Gate

The number of GFI1 hits is reported per candidate. **No threshold.**

*This criterion cannot fail, and that is why it is not a gate:* we have no measurement linking GFI1
site count to silencing in hair cells. The maturation axis premise failed in five tests. Gating on
an unestablished motif requirement would build the project's weakest hypothesis into a hard filter
— and then report candidates as "self-silencing" on our own authority. It is reported so the wet
lab can choose to test with and without.

---

## 5. Go / No-Go

**Go:** D0 passes, **≥ 20** candidates pass D1–D5, and D6 passes. Then a shortlist of 20–50
hypotheses (Rule 11) exists to report, with all arms and all controls per candidate.

**Partial:** D0 and D6 pass, but fewer than 20 candidates qualify. Then those that exist are
reported, with the count explicit, and **without** expanding the search space or lowering
thresholds in the same run. Changing generation after an outcome is a new test and requires a new
pre-registration.

**No-Go:** D6 fails → the filter is not selective and **no list is reported**. Or D0 fails → the
scorer is not the validated one, and no value in the run is interpretable.

No thresholds are adjusted after the run. The percentiles in Section 4 are final.

---

## 6. What I Already Know

The tabulated metrics in Section 1, from six pre-registered runs. I have **not** computed the
reference distribution in Section 2, and I have **not** generated or scored a single candidate
sequence. None of the numerical values of the thresholds is known at the time of this commit.

I know that C3 failed (`hjarnkanal_resultat.md`): the regression model placed Eh5 and Eh7 at the
65.8th and 75.9th percentiles of predicted brain accessibility despite measured **exact zero**.
Therefore the CNS arm in this specification goes through the exclusivity classifier (A3), **not**
through the brain channel's regression values. That is the same question asked in a way shown to
work, not a workaround for a negative outcome — and D3's matched-GC requirement exists precisely
because that method has a measured weakness.

## 7. What the Specification Does Not Decide

Section 1.2 in full. In brief: a candidate passing D1–D6 is a sequence that a model, validated on
neonatal sorted cochlear cells, judges to be SC-selective, SOX-dependent, distal in character, and
CNS-exclusive — without damaged adult supporting cell, *stria vascularis*, silencing in hair cell,
transcriptional activity, or vector context ever having been measured.

It is a hypothesis worth testing in the wet lab. It is not a therapeutic, and the list must not be
described as a solution.

---

## 8. Addendum 2026-11-30: D2 Becomes D2′

**Written after the reference run, prior to any generated candidate.** No candidate sequence
exists, and none has been scored. `scripts/designref.py` touches only natural enhancers.

### What the Reference Run Showed

D2 required ΔSOX above the **25th percentile** of natural cores' ΔSOX. That percentile is
**0.000** — and so are the median and 75th percentile.

The reason is zero-inflation, not absence of signal: **24.0%** of 300 bp cores have a SOX2 hit at
80% of max score. For the remaining 76.0%, ablation is by definition a no-op, and ΔSOX is exactly
zero. A percentile of a distribution that is three-quarters zeros carries no information about
magnitude.

Checked against raw data before the conclusion was allowed to stand (Rule 12): hit fraction is
47.6% at 65% of max score and 27.2% at 80% (500 random cores), vs 75.8% and 47.6% across the full
1,000 bp window. The zeros are therefore real — a short core simply contains a site less often —
and not an overly strict threshold.

**This is the eighth time in the project a pre-registered criterion turned out to measure the wrong
thing, and the second time the error was zero-inflation.** M1 in `exklusivitet_motiv_resultat.md`
failed on exactly this: a median test on a count variable where both medians were zero.

### D2′ — SOX Dependence, Measured on the Cores Where It Can Be Measured

A candidate must

1. have **at least one** SOX2 hit (`MA0143.5`, 80% of max score) in its core, and
2. have ΔSOX above the **median among natural cores that have at least one hit** — **+0.868**
   (held-out reference, n = 102; genome-wide +0.892, n = 1,051).

ΔSOX is averaged over **five independent ablation fills** per core. With a single draw, the
conditional median shifted between +0.797 and +0.876 merely because the RNG state changed — 9%
Monte Carlo noise on a number meant to be a threshold. The spread across draws is 0.0724 per core,
so five draws give ≈ 0.032 on the mean. Discovered and fixed before generation.

*This criterion fails if* candidates achieve a high A1 score without the prediction relying on SOX
sites — unchanged from D2. Biological rationale unchanged.

Condition 1 is not a new requirement, but what makes Condition 2 defined: without a hit there is no
ΔSOX to compare. Writing it as two clauses rather than one does not hide that it is stricter than
"above p25 of everything" — it is, and that is intentional.

### Why This Is Not Moving the Goalpost

What matters is chronological order, and it is verifiable in git: the reference run scores **only
natural enhancers**, and its output (`data/processed/designref.json`) contains not a single
candidate. Discovering that a percentile is degenerate before the candidates it is meant to judge
have been created is precisely what Rule 13 requires — the criterion was drawn in the wrong place,
not moved afterward.

Had this been discovered after generation, the situation would be different, and D2 would have
remained failed, as M1 does.

### D7 Remains Without Threshold — Now With a Measurement Behind It

GFI1 sites (`MA0038.3`) occur in **0.7%** of natural Class 2 cores at 80% of max score, and in
**2.4%** at the permissive threshold of 65%. Checked across five thresholds; it is not an
artifact.

The motif on which the entire self-silencing idea is built is thus practically absent from the
natural enhancers we are trying to emulate. A candidate with an inserted GFI1 site therefore has
**no natural comparison distribution at all** — which is the final reason D7 may not gate. It is
reported as a count, without reference, and without claim of function.

---

## 9. Addendum 2026-11-30: D8 — The Candidate Must Lie Within the Natural Distribution

**Written after the generator dry run, prior to the actual run.** The dry run was a bug hunt on
eight starting points and twenty steps (Rule 10). No candidate from it is reported, and no number
from it is used.

### What the Dry Run Showed

Greedy hill climbing drove A1 to **+10.6** in twenty steps. Compare the natural Class 2 cores:

| | held-out | genome-wide |
|---|---|---|
| median | +1.691 | +1.807 |
| p75 | +3.025 | +3.089 |
| **p95** | **+5.062** | +5.197 |
| p99 | +6.823 | +7.934 |
| **max** | **+9.560** | +10.408 |

**+10.6 exceeds the highest score of any natural Class 2 core.** D1 was formulated as a floor
without a ceiling, and a greedy search against an unbounded target necessarily enters the model's
extrapolation regime — where none of its validations were performed. AUROC 0.9594, ρ = +0.459
externally, and ΔSOX +0.2572 were all measured *within* the natural distribution.

An unbounded target also renders D1 meaningless: every candidate clears a floor of +1.691 by a
sixfold margin, and the shortlist is then ranked by how far out of distribution each sequence
traveled.

### D8 — Ceiling at Natural p95

The candidate's A1 must be **≤ +5.062** (held-out reference; genome-wide +5.197).

*This criterion fails if* a candidate wins by leaving the region where the oracle has been measured
— a sequence at A1 +10.6 against a natural maximum of +9.56 is not a stronger enhancer, it is an
artifact exploiting a model outside its validity. The ceiling is set at p95 rather than the
maximum, because 5% of real Class 2 cores lie above it: the threshold is reachable by biology, not
by extrapolation.

Biological rationale: `log2(P1SC/P1HC)` is a ratio of two measured accessibility levels. Values far
above what any measured enhancer reaches correspond to no observed chromatin structure — they
correspond to driving the model's activations where no training data exist.

### Consequence for the Generator's Objective Function

The objective function receives a penalty term above p95 with the same weight as the utricle arm
(see `generator_prereg.md` Section 3.1). The search should climb **to the top of the natural
interval**, not past it.

**This is a tightening, not a relaxation.** The number of candidates that can pass decreases.

---

## 10. Addendum 2026-11-30: D9 and D10 — The Candidate Must Look Like an Enhancer

**Written after the first production generator run** (`docs/ap3_generering_resultat.md`, commit
`66cb1fe`), **prior to the second.** The first run is reported in full with its pre-registered
outcome (GO, 173 approved) and its disqualifying diagnosis. No threshold in D1–D8 is changed here;
D9 and D10 are **added**, making the requirement stricter.

### What the First Run Showed

| | candidates | natural Class 2 cores |
|---|---|---|
| SOX2 sites, median | **5** | 0 |
| SOX2 sites, max | **13** | **3** |
| motif coverage (8 factors) | ≥ 0.12 | median 0.020, p99 **0.081** |
| longest internal repeat | — | median 8 bp, p99 **28 bp** |

D8 placed a ceiling on the **score**. Candidates stayed below it — and got there by stacking five
to thirteen copies of the SOX2 consensus, which no measured Class 2 enhancer does. **A ceiling on
the output does not prevent a model from being reached via a path no biology takes.**

The delta-random control (`scripts/dsox_kontroll.py`) simultaneously showed that dependence *per
site* is natural-like: the ΔSOX/Δ-random ratio is 4.1× for candidates and 4.2× for natural cores.
The problem is therefore not that the measurement is spurious, but that the candidates lie outside
the natural distribution in **sequence form**. D1–D8 only measure model output.

### D9 — Within Natural Sequence Form

Three sub-requirements, all measured on the candidate's 300 bp core.

**D9a — motif copy number.** Number of SOX2 sites (`MA0143.5`, 80% of max score) must be **1–3**.
The upper bound is the **largest number observed in any of 4,378 natural Class 2 cores**.

*This criterion fails if* a candidate needs more copies than any natural enhancer has to reach D1
and D2′. Then the design depends on a construct biology does not exhibit, and the model
extrapolates in grammar even when its score lies within the interval. Biological rationale:
enhancer strength is not linear in the number of binding sites — it depends on spacing, phasing,
and cooperation among different factors. A stack of identical sites is the construct most likely to
be overestimated by a model and least likely to behave as predicted in a cell.

**D9b — motif coverage.** The fraction of bases covered by any consensus hit among the project's
eight factors (ATOH1, GFI1, HES1, HEY1, IKZF2, POU4F3, SOX2, TBX2) must be **≤ 0.0813** (held-out
p99; genome-wide 0.0833).

*This criterion fails if* the search circumvents D9a by stacking a **different** motif instead. D9a
closes one door; D9b closes the room. Biological rationale: natural Class 2 cores have 2.0%
coverage at the median and 43% of them have no consensus hit at all — an enhancer is mostly
non-consensus.

**D9c — internal repeat.** The longest substring occurring at least twice in the core must be
**≤ 28 bp** (held-out p99; genome-wide 30 bp).

*This criterion fails if* the search stacks a repeat that is not any known motif — i.e., exploits
the model with a pattern our eight matrices do not see. Biological rationale: long exact internal
repeats are rare in measured enhancers (median 8 bp) and are also practically problematic: they
recombine during AAV production.

**Why p99 and not p95 for D9b and D9c.** At p95, the two references differ noticeably (coverage
0.053 vs 0.060; repeat 14 vs 15 bp), and the criterion becomes a knife-edge where the flag rule
triggers on almost every candidate — as D8 did, with 181 flagged out of 400. At p99, the
references lie within 2% of each other. Moreover, p95 coverage (0.053) would be *inconsistent* with
D9a: three allowed SOX sites are 21 of 300 bases, i.e., 0.070.

### D10 — The Ceiling as a Hard Bound, Not a Penalty

The A1 ceiling (D8), GC corridor (D4), and D9a–c apply as **hard constraints during search**: a
variant violating any of them is rejected rather than penalized.

*This criterion fails if* a penalty term turns out to suffice — i.e., if almost all variants land
inside anyway. The first run settled that question: **186 of 400 lay above the A1 ceiling** when it
was a penalty with weight 2. That kept the search *near* the bound, not inside it.

The consequence for the objective function is described in `generator_prereg.md` Section 3.2. In
brief: once A1 is hard-bounded, additional A1 is worthless, and the search should instead maximize
the exclusivity margin. In the first run, A1 was saturated at the ceiling with sd 0.0004 across all
400 candidates — the metric carried no information, and ranking rested on a margin spanning 0.05
units.

### Go / No-Go, Unchanged in Form

Go still requires D0, ≥ 20 approved candidates, and D6. **The requirements are now stricter, so a
worse outcome is expected.** If the count falls below 20, it is reported, and the search space is
not expanded in the same run.

**The likely outcome should be stated in advance:** D2′ requires ΔSOX > +0.868 with **at most
three** sites, whereas natural cores with 1–3 sites have +0.868 as their conditional median. About
half of real Class 2 enhancers would thus fail D2′ under D9a's ceiling. That candidates pass it is
not self-evident, and a No-Go here is a valid result if synthetic design cannot outperform biology
within biology's own form constraint.

---

## 11. Addendum 2026-11-30: Canonical Scoring, D11 Margin Requirement, Per-Sequence ΔSOX

**Written after U3 felled the selection** (`docs/urval_resultat.md`, commit `d28521b`), **prior to
any new run.** No threshold in D1–D10 is changed. D11 is added, and two measurement definitions are
tightened. All three make the requirements stricter.

### What U3 Showed

The model is deterministic per device and batching, but **not independent of the batch** — cuDNN
selects algorithms based on tensor shape. Spread of A1 across cuda/cpu × batch 8/64/256/512:
median 3.0 · 10⁻³, p95 6.6 · 10⁻³, max **1.1 · 10⁻²**.

D8's ceiling is +5.062 261 and the candidates' margin to it is median 4.97 · 10⁻³.

| | fraction of the 290 approved |
|---|---|
| margin smaller than the candidate's **own** spread | **39.3%** (114) |
| margin smaller than the **worst measured** spread | **80.0%** (232) |

For them, D8 is decided by which device and batch size happened to score them.

### 11.1 Canonical Scoring

Device and batch size are locked, written into `reference_lock.json`, and verified on every run. A
run with a different device or batch size **aborts**.

*This criterion fails if* a result depends on where it was run. Then no figure in the project is
comparable between two runs, and the reproducibility check I performed earlier the same day was a
coincidence rather than proof — it happened to use the same configuration.

### 11.2 D11 — Margin Requirement

A threshold outcome counts **only** when the value lies at least **δ** from the threshold.
Candidates within ±δ are reported as **indeterminate** — neither approved nor rejected.

δ is measured by `scripts/matprecision.py` as the **largest** spread per arm across cuda/cpu ×
batch 8/64/256/512, and is measured on the **natural reference cores**, never on candidates. The
reason is that otherwise δ could be chosen based on how the candidates happened to fall. δ is
committed in the lock.

*This criterion fails if* δ turns out to be so large that almost all candidates become
indeterminate. Then the model's measurement precision is insufficient for the thresholds we set,
and the conclusion is that **the model cannot decide the question** — not that the thresholds
should be moved. That would be a valid No-Go.

Biological rationale: an enhancer whose classification flips with the compute environment is not a
biological observation. A ceiling on activity exists to prevent extrapolation; a ceiling only met
within measurement noise prevents nothing.

### 11.3 ΔSOX Becomes a Property of the Sequence

Ablation fills are seeded from **the sequence's own sha256** rather than a shared random stream.
ΔSOX then becomes independent of list order and size.

*This criterion fails if* ΔSOX after the change still differs between a run on 400 and one on 30
candidates. Then the order dependence resides somewhere other than the random stream, and D2′
cannot be used.

**This changes the ΔSOX values, and hence A2′'s conditional median — i.e., D2′'s threshold.** The
lock must therefore be updated deliberately with `--update-lock`, and the new threshold reported.
This is a *redefinition of the metric*, not a post-hoc threshold adjustment: the old definition
gave different numbers for the same sequence depending on which list it sat in, and was therefore
not a definition.

### 11.4 Consequence for the Generator

The objective function must aim **inside** the A1 ceiling by at least δ margin, not at the ceiling.
See `generator_prereg.md` Section 3.3.

**The expected outcome should be stated in advance:** 80% of the current candidates lie within δ of
the ceiling. A margin requirement will therefore render most of them indeterminate, and the new
search must settle for lower A1. The number of approved candidates will drop, likely sharply. That
is the price for every remaining row meaning something.

---

## 12. Addendum 2026-11-30: D11′ — Margin Becomes 2δ, and δ Is Measured on the Full Set

**Written after δ itself was validated, prior to the next run.** No threshold in D1–D10 is changed.
D11 is tightened.

### Why D11 Was Not Enough

Candidates in run 3 sat **on** the hard constraint: the margin to the A1 ceiling was at minimum
exactly δ, and 86.2% lay within 2δ. I noted the objection in `ap3_generering_v2_resultat.md` and
proposed 2δ. **Before implementing it, I tested whether δ itself was well estimated — and it was
not.**

δ was a **maximum over 400** natural cores. A maximum grows by construction with sample size.
Measured across all **4,378** cores × six configurations:

| arm | δ (n = 400) | **δ (n = 4,378)** | underestimation | typical 400-max |
|---|---|---|---|---|
| A1 | 1.469 · 10⁻² | **2.190 · 10⁻²** | **1.49×** | 1.169 · 10⁻² |
| A3 | 4.559 · 10⁻⁴ | **5.533 · 10⁻⁴** | 1.21× | 4.816 · 10⁻⁴ |
| A5 | 1.520 · 10⁻² | **1.630 · 10⁻²** | 1.07× | 7.689 · 10⁻³ |
| **ΔSOX** | 3.782 · 10⁻³ | **1.155 · 10⁻²** | **3.05×** | 5.245 · 10⁻³ |

Subsampling analysis (500 draws of 400 from the full spread distribution) shows that a *typical*
400-sample yields roughly **half** the full max for A1 and ΔSOX, while p95 of the 400-sample maxes
hits the full max.

**And the guess I was about to make would have been insufficient:**

| arm | 2 × δ(400) | δ(4,378) | sufficient? |
|---|---|---|---|
| A1 | 2.938 · 10⁻² | 2.190 · 10⁻² | yes |
| A3 | 9.118 · 10⁻⁴ | 5.533 · 10⁻⁴ | yes |
| A5 | 3.040 · 10⁻² | 1.630 · 10⁻² | yes |
| **ΔSOX** | **7.564 · 10⁻³** | **1.155 · 10⁻²** | **NO** |

Taking 2δ on the old δ would thus have given a margin **smaller than the actual spread** for ΔSOX.
That is why this was measured rather than chosen.

### D11′

1. **δ is defined as the max over the entire natural core set** (4,378) × six configurations
   (cuda/cpu × batch 8/64/256/512). Still never measured on candidates.
2. **The margin requirement is 2δ**, not δ.

*This criterion fails if* 2δ renders almost all candidates indeterminate. Then the model's
measurement precision is insufficient for the thresholds we set, and the conclusion is that **the
model cannot decide the question** — not that the thresholds should be moved. That would be a valid
No-Go.

The rationale for the factor of 2 is **measured, not chosen**: the max statistic's own sampling
spread is roughly a factor of 2 (a typical 400-sample yields half the full max), and my first
estimate was off by 1.07–3.05×. A factor of 2 on the **full** max covers another step of the same
magnitude. Moreover, the candidate distribution is not the natural one, and that difference is not
measurable until the candidates exist — the margin must therefore carry more than an exact point
estimate.

### Expected Consequence

The A1 ceiling in the hard constraints becomes **+5.0623 − 2 × 2.190 · 10⁻² = +5.0185**, i.e.,
0.044 lower than in run 3. D2′'s floor becomes +0.868 + 2 × 1.155 · 10⁻² = **+0.891**; candidate
ΔSOX sat at median 3.1, so this is not expected to bite. A3 and A5 have margins thousandfold above
their δ.

The number of approved candidates may drop, and **U3′'s tolerance simultaneously becomes more
generous** because it is δ — which should be stated plainly: run 3's measured ΔSOX deviation
3.71 · 10⁻³ sat at 0.98 × δ(400) but only 0.32 × δ(4,378). U3′ thus becomes easier to pass from the
same measurement that makes D11 stricter. That is not a contradiction — it is the same number used
in two directions — but it is a reason not to read U3′ as strong evidence.
