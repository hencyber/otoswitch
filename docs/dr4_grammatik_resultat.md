# Result: `DR4_GRAMMAR` — does retinal damage grammar resemble cochlear supporting-cell grammar?

**Date:** 2026-12-13
**Pre-registration:** `docs/skaderespons_glia_prereg.md`, criterion `DR4_GRAMMAR`, as scoped by
the fourth amendment (§11) and with the threshold defect recorded in the fifth (§12).
**Result JSON:** `results/dr4_grammatik_20261212-233834.json`
**Genome build:** `mm10`/`GRCm38`. **AlphaGenome output:** none.

## Verdict: FAIL, robustly. The correlation that exists is not damage-specific.

The criterion required `rho >= 0.40` against the better-matching cochlear cohort, with permutation
`p < 0.05`, and a margin of `> 0.10` over a baseline-matched non-induced comparison set. At the
pre-registered primary threshold it returns `rho = +0.1611` with a margin of `-0.1747`.

**The margin fails at every threshold and every length, in all eight like-for-like comparisons:**

| Length | Threshold | Cochlear cohort | `DR1` rho | Non-induced rho | Margin |
|---|---|---|---:|---:|---:|
| 500 bp | 0.80 | `MM_KLASS2` | +0.1549 | +0.2147 | `-0.0599` |
| 500 bp | 0.80 | `MM_MPERSIST` | +0.1611 | +0.3358 | `-0.1747` |
| 300 bp | 0.80 | `MM_KLASS2` | +0.2532 | +0.3217 | `-0.0685` |
| 300 bp | 0.80 | `MM_MPERSIST` | +0.2296 | +0.3399 | `-0.1103` |
| 500 bp | 0.70 | `MM_KLASS2` | +0.2983 | +0.3286 | `-0.0303` |
| 500 bp | 0.70 | `MM_MPERSIST` | +0.2809 | +0.2047 | `+0.0762` |
| 300 bp | 0.70 | `MM_KLASS2` | **+0.5752** | **+0.5446** | `+0.0307` |
| 300 bp | 0.70 | `MM_MPERSIST` | +0.3904 | +0.5309 | `-0.1404` |

Six of eight margins are negative. The two positive ones, `+0.0307` and `+0.0762`, are both below
the required `+0.10`.

## The finding behind the failure

There **is** real motif-grammar correlation between mouse Müller glia distal open chromatin and
mouse cochlear supporting-cell enhancers. At 300 bp and `0.70 × max`, `DR1` reaches
`rho = +0.5752` against `MM_KLASS2` with permutation `p = 0.0000`, which is higher than the
`rho = +0.5474` that `docs/regen_grammar_prereg.md` recorded for regenerative adult zebrafish
supporting cells against the same cohort, and higher than the two cochlear cohorts' own agreement
with each other.

**But baseline-matched non-induced Müller glia regions reach `rho = +0.5446` on the same
comparison.** The similarity is a property of Müller glia distal open chromatin in general, not of
damage-responsive elements in particular. Damage-responsiveness adds `+0.0307`.

This separates two claims that are easy to conflate:

- That cochlear supporting cells and retinal Müller glia share regulatory logic: **consistent with
  what is measured here**, and the effect size is substantial.
- That retinal *damage-responsive* elements carry cochlear supporting-cell grammar beyond what
  glial open chromatin carries anyway: **not supported**. This is what `DR4` tested and what fails.

Dr Tao's reasoning was about the first. This analysis does not contradict it. What it does not
support is the step from there to selecting damage-responsive elements on grammar grounds.

## A correction to our own interim reading

An interim report of this analysis described the `0.70` arm as "a signal that beats the control and
exceeds the method's internal ceiling". That was computed against a 500 bp control while the
foreground was 300 bp, because the fourth amendment added a 300 bp sensitivity arm for the retinal
set and omitted it for the comparison set. With the control at matched length the margin collapses
from an apparent `+0.247` to `+0.0307`.

The `0.70` figure was explicitly withheld from the verdict at the time, on the grounds that the
threshold choice had become visible only after the numbers. That reasoning was right, and the
like-for-like fix then showed the result would not have survived promotion anyway.

## The threshold defect is now moot for the verdict

The fifth amendment (§12) records that `0.80 × max` is mechanistically defective for this
comparison: ten of 33 `MM_MPERSIST` motifs have zero hits on both sides, the full vector holds only
19 unique values with a largest tied block of 12, and the eight motifs lost between `0.70` and
`0.80` include `NFIB`, the central finding of the paper behind this deposit. Two genuine cochlear
cohorts correlate at only `rho = +0.2816` at `0.80`, below the `0.40` the criterion demands, so the
primary threshold could not have been met by its own positive control.

All of that stands as a methodological finding. **It no longer changes any verdict**, because the
margin fails at `0.70` as well once the control is matched. The threshold question still needs
settling before any future grammar comparison in this project, on the mechanical criterion
proposed in §12 and tested on data not used here.

## Method and controls

- Cohorts: `DR1` (25,023 regions, 500 bp as deposited and 300 bp centred cores) and a non-induced
  comparison set of 3,980 regions, 796 drawn from each of five baseline quintiles of `DR1`'s own
  control-coverage distribution, without replacement (prereg §11.3).
- GC-matched background per cohort at that cohort's own length, 1:1, caliper `±0.02`, seed 42.
  Achieved `|dGC|` was `0.00000` for three cohorts and `0.00001` for the fourth, against a
  requirement of `<= 0.005`.
- Cochlear cohorts `MM_KLASS2` (4,378) and `MM_MPERSIST` (591) read from
  `results/regen_grammar_20261204-013936.json` rather than recomputed. Before reuse the PWM key
  set was verified identical (34 unique, 33 non-redundant, same superseded entry), and the stored
  cohorts were verified to be `mm10`, 300 bp cores, GC-matched 1:1 background with `|dGC|` of
  `0.0020` and `0.00001`.
- 1,000 motif-label permutations per correlation, seed 42.
- Device chosen by measurement, not assumption: CPU at `0.74 s` per 256 sequences against CUDA at
  `1.46 s`, because the convolution is small enough that launch overhead dominates (Rule 14, and
  the same effect METHODOLOGY already records for 300 bp scanning). Fixed before the run.

## Provenance

Pre-registration `711206d`, amendments `fe36a38`, `c5c254e`, `135634b`, `ed4a443`, and the fifth
amendment committed with this result. `scripts/dr4_grammatik.py` was written after §11 and run
after §11; §12 was written after the run and changes no verdict.
