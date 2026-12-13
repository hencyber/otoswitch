# Result: `DR4_GRAMMAR` — does retinal damage grammar resemble cochlear supporting-cell grammar?

**Date:** 2026-12-13
**Pre-registration:** `docs/skaderespons_glia_prereg.md`, criterion `DR4_GRAMMAR`, scoped by the
fourth amendment (§11), with the threshold defect recorded in the fifth (§12).
**Result JSON:** `results/dr4_grammatik_20261212-233834.json`,
`results/dr4_matchad_n_20261213-011349.json` (margins at matched cohort size, with CIs) and
`results/kohortstorlekstest_20261213-005847.json` (the subsampling test) and
`results/metodtak_20261213-011505.json` (the two cochlear cohorts against each other).
Both recomputations were re-run from committed scripts and reproduced every figure exactly,
the scripts being deterministic at seed 42.
**Genome build:** `mm10`/`GRCm38`. **AlphaGenome output:** none.

> **This document has been corrected twice.** An earlier version reported `DR3`-style FAIL
> reasoning that was wrong, and a later version reported margins measured across unequal cohort
> sizes. Both superseded versions remain in the git history. The verdict has been FAIL throughout.

## Verdict: FAIL, on the `rho >= 0.40` requirement, robustly

`DR4` is a conjunction: `rho >= 0.40` **and** `p < 0.05` **and** permutation `p < 0.05` **and** a
margin of `> 0.10` over the baseline-matched non-induced set. All four must hold.

At the pre-registered primary threshold (`0.80 × max`, §4.2) the `rho` requirement fails on its
own, at both cohort sizes, so the verdict does not depend on the margins at all:

| Cohort | `rho` at full n (25,023) | `rho` at matched n (3,980) | required |
|---|---:|---:|---:|
| vs `MM_KLASS2`, 500 bp | `+0.1549` (`p = 0.39`) | `+0.1538` `[+0.0751; +0.2324]` | `>= 0.40` |
| vs `MM_MPERSIST`, 500 bp | `+0.1611` (`p = 0.37`) | `+0.3301` `[+0.2479; +0.4124]` | `>= 0.40` |

## Cohort size dominates this statistic

The `DR1` foreground holds 25,023 regions and the control 3,980, a 6.3-fold difference. A
subsampling test shows that size, not biology, drives most of the correlation. Same foreground,
same comparison, same threshold, only n changed:

| n | `rho` vs `MM_KLASS2` (300 bp, `0.70`) |
|---:|---|
| 25,023 | `+0.5752` |
| 4,995 | `+0.4732`, `+0.4428`, `+0.3179` → mean `+0.4113` |
| 591 | `-0.0294`, `-0.0478`, `+0.0319` → mean `-0.0151` |

At 591 regions, the size of `MM_MPERSIST`, the correlation is indistinguishable from zero. Any
margin measured across unequal n therefore measures size. The pre-registration required the
comparison set to be GC-matched and baseline-matched; it never said size-matched, and that gap is
now closed by METHODOLOGY rule 16.3 and enforced by `otoswitch.jamfor`.

## Margins at matched cohort size, 12 independent draws

Foreground subsampled to the control's 3,980 regions, 12 draws, 95 % CI on the mean:

| Length | Threshold | Cochlear cohort | `DR1` (matched n) | Control | Margin |
|---|---|---|---:|---:|---:|
| 500 bp | 0.80 | `MM_KLASS2` | `+0.1538` `[+0.075; +0.232]` | `+0.2147` | `-0.0610` |
| 500 bp | 0.80 | `MM_MPERSIST` | `+0.3301` `[+0.248; +0.412]` | `+0.3358` | `-0.0057` |
| 300 bp | 0.80 | `MM_KLASS2` | `+0.2114` `[+0.116; +0.307]` | `+0.3217` | `-0.1103` |
| 300 bp | 0.80 | `MM_MPERSIST` | `+0.2733` `[+0.181; +0.365]` | `+0.3399` | `-0.0666` |
| 500 bp | 0.70 | `MM_KLASS2` | `+0.3132` `[+0.259; +0.367]` | `+0.3286` | `-0.0155` |
| 500 bp | 0.70 | `MM_MPERSIST` | **`+0.4012`** `[+0.329; +0.473]` | `+0.2047` | **`+0.1965`** |
| 300 bp | 0.70 | `MM_KLASS2` | `+0.3642` `[+0.275; +0.454]` | `+0.5446` | `-0.1803` |
| 300 bp | 0.70 | `MM_MPERSIST` | `+0.3332` `[+0.239; +0.427]` | `+0.5309` | `-0.1977` |

**Seven of eight margins are negative.** The control equals or beats the foreground almost
everywhere.

### The one cell that dissents, reported rather than buried

`500 bp / 0.70 / MM_MPERSIST` gives `rho = +0.4012` and a margin of `+0.1965`, which would satisfy
both numeric conditions. It is not treated as a pass, for four reasons stated together:

1. It sits at `0.70 × max`, the **sensitivity** threshold, not the pre-registered primary.
2. Its CI, `[+0.329; +0.473]`, straddles the `0.40` threshold, so `rho >= 0.40` is not established.
3. It is one of eight comparisons; one marginal positive among eight is unremarkable.
4. The matched-length comparison for the same cohort, `300 bp / 0.70 / MM_MPERSIST`, gives a margin
   of `-0.1977`. The cochlear cohorts are 300 bp, so that is the like-for-like length, and it points
   the other way.

### The statistic is noisy at this cohort size

Individual draws range widely even at n = 3,980: one cell spans `-0.106` to `+0.689` across its 12
draws. Standard errors on the means are `0.04` to `0.09`. Any single-draw figure from this analysis
should be read as approximate, and that includes the figures in the table above.

## What is and is not established

**Established:** there is motif-grammar correlation between mouse Müller glia distal open chromatin
and mouse cochlear supporting-cell enhancers. At matched n it runs from roughly `+0.15` to `+0.40`
depending on cohort, length and threshold, and the baseline-matched non-induced set reaches the
same range or higher.

**Not established, and withdrawn from an earlier version of this document:**

- That `rho = +0.5752` is "higher than the `+0.5474` recorded for regenerative adult zebrafish
  supporting cells". At the zebrafish cohort's own size of 4,995, this foreground gives a mean of
  `+0.4113`, which is **lower**. The apparent advantage was cohort size.
- That it is "higher than the two cochlear cohorts' own agreement with each other" (`+0.3741`).
  `MM_MPERSIST` holds 591 regions, where this statistic reads about zero, so that number is itself
  heavily attenuated and the comparison was meaningless.
- That "damage-responsiveness adds `+0.0307`". At matched n the same cell gives `-0.1803`: the
  non-induced control is ahead.

**Untested:** whether cochlear supporting cells and Müller glia share regulatory logic in the
broader sense Dr Tao proposed. A correlation exists in both the induced and non-induced sets, so
nothing here contradicts his reasoning. What fails is the narrower claim `DR4` was written to test,
that *damage-responsive* elements carry that grammar beyond what glial open chromatin carries
anyway.

## Method and controls

- Cochlear cohorts `MM_KLASS2` (4,378) and `MM_MPERSIST` (591) read from
  `results/regen_grammar_20261204-013936.json`. Before reuse the PWM key set was verified identical
  (34 unique, 33 non-redundant, same superseded entry) and the stored cohorts verified as `mm10`,
  300 bp cores, GC-matched 1:1 background with `|dGC|` of `0.0020` and `0.00001`.
- GC-matched background per cohort at its own length, 1:1, caliper `±0.02`, seed 42. Achieved
  `|dGC|` was `0.00000` for three cohorts and `0.00001` for the fourth, against a requirement of
  `<= 0.005`.
- Non-induced comparison set: 3,980 regions, 796 from each of five baseline quintiles of `DR1`'s own
  control-coverage distribution, without replacement (prereg §11.3).
- Motif-label permutations per correlation: `N_PERM = 1000` in `scripts/dr4_grammatik.py`, which
  is the committed script constant and is stored in result JSONs written after this run. 12
  independent subsamples for the matched-n margins; seed 42 throughout.
- Device chosen by measurement: CPU at `0.74 s` per 256 sequences against CUDA at `1.46 s`, the
  convolution being small enough that launch overhead dominates (Rule 14). Fixed before the run.
