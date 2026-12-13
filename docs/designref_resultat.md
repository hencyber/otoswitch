# Results: Reference Distribution for AP3's Design Filter

**Result JSON:** `results/designref_20261130-124156.json`, `results/designref_20261130-130050.json`

**Pre-registration:** `docs/designspec_prereg.md`, commit `29c09c8`.
**Run:** 2026-11-30. **Outcome: THE THRESHOLDS ARE NUMBERS.** One criterion had to be rewritten, one
blocking finding turned out to be a misreading, and one zero turned out to be real.

**No candidate sequence exists. Nothing in this run has scored a candidate.**

---

## Summary

| arm | held-out (n = 463) | genome-wide (n = 4,378) |
|---|---|---|
| | p25 / median / p75 | p25 / median / p75 |
| **A1** selectivity `log2(P1SC/P1HC)` | +0.586 / **+1.691** / +3.025 | +0.622 / +1.807 / +3.089 |
| A2 ΔSOX, all cores | 0.000 / **0.000** / 0.000 | 0.000 / 0.000 / 0.000 |
| **A2′** ΔSOX, cores with SOX site | +0.492 / **+0.868** / +1.438 | +0.431 / +0.892 / +1.585 |
| **A3** exclusivity | +0.730 / **+0.773** / +0.800 | +0.720 / +0.769 / +0.800 |
| **A4** GC | 0.443 / **0.480** / 0.517 | 0.450 / 0.487 / 0.523 |
| **A5** predicted `P21uSC` | +0.190 / **+0.310** / +0.606 | +0.202 / +0.348 / +0.703 |
| A6 GFI1 hits | 0 / **0** / 0 | 0 / 0 / 0 |

The thresholds in the design specification are therefore:

| criterion | threshold | value (held-out reference) |
|---|---|---|
| **D1** | A1 > median | **> +1.691** |
| **D2′** | ≥ 1 SOX site **and** ΔSOX > conditional median | **> +0.868** |
| **D3** | A3 > median among GC neighbors | per candidate, median ≈ +0.773 |
| **D4** | GC within IQR | **0.443 – 0.517** |
| **D5** | A5 ≤ p75 | **≤ +0.606** |
| D6 | control arms' pass rate < 1/10 of candidates' | at run time |
| D7 | reported, does not gate | — |

---

## The Sensitivity Check Held

The pre-registered concern was that n = 463 on held-out chromosomes would make the percentiles
unstable — the same trap that felled the representation test. It did not hold:

| arm | held-out median | genome-wide median | deviation |
|---|---|---|---|
| A1 | +1.691 | +1.807 | 6.4% |
| A3 | +0.773 | +0.769 | 0.5% |
| A4 | 0.480 | 0.487 | 1.4% |
| A2′ | +0.868 | +0.892 | 2.8% |
| **A5** | **+0.310** | **+0.348** | **11.0%** |

A5 is the most divergent, and its p75 differs most of all: **+0.606 vs +0.703** — a difference of
0.097, i.e., 14% of the genome-wide value. The held-out reference is the stricter one. The
specification requires that any criterion whose outcome differs between references is flagged and
that the candidate is not counted as approved — that rule will do real work specifically on D5.

**GC neighbors are sufficient:** median 98 neighbors within ±0.02 in the held-out set. 18.0% of
cores have fewer than 50 and are evaluated genome-wide, per the pre-registered rule.

---

## The Blocking Finding That Wasn't One

The dry run gave `ρ(300 bp core, full-length) = 0.3608` for the exclusivity score. The oracle's
corresponding requirement (I2) was ρ ≥ 0.70. Taken at face value, that meant **D3 was unusable and
AP3 could not be screened for CNS silence** — precisely the issue that once blocked the project.

Instead, I measured the matter directly (`scripts/a3_vid_300bp.py`), on the classifier's own
held-out test set:

| arm | AUROC | 95% CI |
|---|---|---|
| full-length 1,000 bp | **0.8614** | [0.8477; 0.8744] |
| **core 300 bp** | **0.7827** | [0.7665; 0.7997] |
| control: GC on core | 0.2922 | [0.2722; 0.3121] |
| control: permuted labels | 0.5010 | — |

**The classifier discriminates at 300 bp.** The loss relative to full-length is 0.0787, and the
lower CI bound 0.7665 lies far above both 0.60 and the information content of the GC control. That
the full-length arm reproduces the published figure **0.8614 exactly** is also a reproducibility
check I had not planned but gladly accept.

ρ against full-length was 0.7519 on this set, vs 0.5520 on Class 2-like peaks. The difference is
range restriction: the Class 2 set is already selected on strength, and a correlation within a
narrowed distribution drops even when the signal is unchanged. **This is the same mistake I
corrected myself on once before in the project**, and I came close to making it again — with a
negative outcome that would have halted AP3.

The lesson is Rule 12 with the opposite sign: a *negative* metric on a **proxy** must not condemn
a tool when the direct measurement exists and is cheap.

---

## The Zeros: One Real, One Understandable

Two arms reported a median of zero. Both were checked against raw data across five motif thresholds
before being allowed to mean anything. The sweep was done on 500 random cores; the fraction across
the full set is 24.0% for SOX2 and 0.66% for GFI1 at 80% of max score.

| motif | width | fraction of cores with ≥ 1 hit (300 bp) | same over 1,000 bp |
|---|---|---|---|
| SOX2 `MA0143.5` | 7 bp | 27.2% at 80% of max; **52.6%** at 65% | 47.6% / 75.8% |
| GFI1 `MA0038.3` | 11 bp | **0.8%** at 80%; **2.0%** at 65% | 2.0% / 7.4% |

**The SOX2 zero is zero-inflation.** The signal exists, but in a quarter of cores. That makes D2's
percentile degenerate and forced the addition of D2′ (`designspec_prereg.md` Section 8) — the
eighth time in the project a pre-registered criterion measured the wrong thing, and the second time
the error was specifically zero-inflation.

**The GFI1 zero is real.** Sites occur in under 1% of cores, and under 3% even at the permissive
threshold. The motif on which the entire self-silencing idea rests is practically absent from the
natural enhancers we are trying to emulate.

This is a negative finding about the project's central mechanism, and it belongs reported as such.
It does not mean an inserted GFI1 site cannot work — it means **there is no natural comparison
distribution to weigh it against**, and therefore no basis for a threshold. D7 reports the count,
without reference and without a claim of function. That conclusion became stronger, not weaker,
from being measured.

---

## A Threshold That Moved for No Reason

The first version of A2′ used **one** ablation fill per core. When I moved flank fetching to its
own random generator — a change that does not touch ablation — the conditional median moved from
**+0.876 to +0.797**. Nothing in the measurement had changed except what state the random generator
happened to be in.

That is a 9% shift in a number meant to be a threshold, caused by whichever random sequence
replaced the SOX site.

ΔSOX is now computed as the mean of **five** independent fills. The spread across draws is
**0.0724** per core, so the mean has ≈ 0.032 — and the median over n = 102 is considerably more
stable than that. The final value is **+0.868**, close to the original, but now for a reason
rather than by chance.

`motivberoende.py` used 200 control draws for the same kind of measurement. That I started with a
single draw here was pure oversight, and it only showed up because an unrelated change shifted the
number.

**Lesson:** a number that changes when you touch something that should not affect it is not a
number you can place a threshold on. That holds even when the first number happens to be almost
right.

## Limitations

1. **The reference is natural enhancer cores, not designed sequences.** That a candidate beats the
   median means it beats natural 300 bp cores scored identically — nothing more.
2. **A5's two references differ by 16% at p75.** D5 is the threshold resting on the thinnest ground,
   and the flag rule will hit it.
3. **A3 is measured at 300 bp but in a neutral flank**, not in construct context. This is the same
   limitation carried by all scoring.
4. **A2′ is measured on 24.0% of cores.** The conditional median +0.868 is robust in itself
   (n = 102 held-out), but it describes a subset, not all Class 2 enhancers.
5. **Section 1.2 of the specification applies unchanged:** damaged adult supporting cell, *stria
   vascularis*, silencing in hair cell, functional activity, and vector context remain unmeasured.

## Files

- `data/processed/designref.json` (the distribution read by the filter)
- `results/designref_20261130-130253.json`
- `results/a3_vid_300bp_20261130-123958.json`
- `scripts/designref.py`, `scripts/a3_vid_300bp.py`
