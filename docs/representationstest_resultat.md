# Results: The Representation Test

**Result JSON:** `results/representationstest_20261124-110445.json`, `results/representationstest_20261124-110532.json`, `results/representationstest_20261124-111239.json`

**Pre-registration:** `docs/representationstest_prereg.md`, commit `5ef6bdf`.
**Run:** 2026-11-24. **Outcome: PARTIAL EXPLANATION.**

---

## Summary

Signal representation amplifies the effect, but explains only **16%** of the gap.

| arm | class 2 | background | difference |
|---|---|---|---|
| **A continuous** (bigWig mean) | −0.0198 | +0.0282 | **−0.0481** |
| **B peak-like** (thresholded, max per bin) | +0.0513 | +0.1309 | **−0.0796** |
| GSE150010 (narrowPeak) as reference | | | **−0.248** |

Thresholding amplifies the magnitude **1.65×**. Reaching −0.248 would have required 5.2× amplification.

**This corrects the project's own guess.** `docs/replikering_h3k4me1_resultat.md` and
`decisions.md` had stated that the magnitude drop was "most likely" an artifact of GSE150010's peak calls.
Measured: representation accounts for roughly one sixth. **The rest — approximately 84% — lies in lab,
protocol, or the P6 vs P8 age difference.**

---

## Outcome Against Pre-registration

| criterion | requirement | measured | outcome |
|---|---|---|---|
| **P1** threshold hits target | within ±20% of 4.79 / 4.06% | **exact** in all four files | **PASS** |
| **R1** representation amplifies | \|B\| > \|A\| | 0.0796 vs 0.0481 | **PASS** |
| **R2** amplification suffices | \|B\| in [0.131; 0.524] | **0.0796** | **FAIL** |

Per pre-registration: P1 and R1 pass, R2 fails → **partial explanation**, and the fraction of
the gap covered by representation must be reported. It is 16%.

### Thresholds

| stage | file | threshold | achieved fraction | target |
|---|---|---|---|---|
| P1SC | rep1 / rep2 | 35.39 / 28.75 | 4.79% | 4.79% |
| P8SC | rep1 / rep2 | 35.31 / 37.24 | 4.06% | 4.06% |

The target fractions are GSE150010's own H3K4me1 peak coverage, measured and locked in the pre-registration.

---

## The Built-In Control That Makes the Result Credible

**Arm A gives −0.0481. The replication gave −0.0481.** Same data, same regions, same
caliber matching — and the exact same answer to four decimal places.

This is not a coincidence but the test's anchor point: arm A *is* the replication measurement, re-run
through a different code path. That it matches shows the pipeline is correct and that arm B's deviation
comes from representation and nothing else.

**Without that control, the result would have been worthless**, and that is not a hindsight
formulation. See below.

---

## Four Runs, Four Answers — and How I Knew Which One Applied

During development, different configurations gave completely different numbers:

| configuration | n peaks | arm A | arm B | outcome |
|---|---|---|---|---|
| chr6+chr18, every fourth peak | 116 | −0.098 | −0.271 | R2 PASS, 115% of gap |
| chr6+chr18, all | 463 | −0.002 | −0.050 | R2 FAIL, 20% |
| genome-wide, every tenth | 438 | **+0.091** | +0.011 | R1 FAIL, −51% |
| **genome-wide, all** | **4,378** | **−0.048** | **−0.080** | **R2 FAIL, 16%** |

Point estimates span from +0.09 to −0.27, and arm A flips sign. At n in the hundreds,
a median difference of 0.05 is simply not estimable — CIs overlapped throughout
(arm A at n=463: −0.002 with lower bound −0.148).

**The only way to determine which row applied was that arm A had to reproduce
the replication's −0.0481.** Only the last row does. Without a pre-specified anchor point,
I could have picked any of the four and rationalized it afterward — which is
precisely what pre-registration discipline exists to prevent.

### A Deviation I Made and Reverted

The first two rows restrict the analysis to chr6+chr18. I did that during debugging, to
match calibrating the thresholds on those chromosomes. **That restriction was not in the
pre-registration**, and it cut n from 4,378 to 463.

The fix was to calibrate the thresholds genome-wide instead — the target fractions (4.79% and
4.06%) are what is locked, and only the domain now matches the pre-registered region set.

---

## What It Means

**Our −0.248 was not predominantly a measurement artifact.** That is the key conclusion, and it
goes against what the project's documents had assumed.

Measuring on peak calls — where signal is zero across ~95% of the genome — amplifies the effect by
1.65×. Real, but modest. The remaining 84% of the difference between −0.248 and −0.048 must
come from something else:

1. **Lab and protocol.** CUT&RUN (Tao) vs CUT&Tag (Nguyen), different sorting, different depth.
2. **Age.** P6 vs P8. The literature places class 2 closure between P1 and P6, so P8
   lies past the window — yet then the effect should be *larger*, not smaller.

The test cannot distinguish them. That requires the same mark at the same age in two labs, which does not
exist.

**Consequence for how the replication should be read:** the outcome stands (*partially replicated* — direction
holds, magnitude does not), but the explanation for the magnitude drop is no longer "peak calling". It is
open, and the two datasets genuinely disagree on magnitude.

---

## Limitations

1. **No separation of lab and age.** See above.
2. **Thresholding is an approximation of peak calling**, not peak calling. MACS2 uses local
   background and statistical significance, not a global percentile. Matching genome coverage is
   the closest one gets without re-running peak calling.
3. **Which representation is "right" is not tested.** Continuous coverage is closer to
   raw data and preferable, but the test only measures how much the choice matters — not whether −0.248
   or −0.048 is the true biological answer. That requires reads, which do not exist for P6.
4. **No pre-registered outcome is changed.** M1, M2, R1–R3 stand. This is a methodological analysis.

## Files

- `results/representationstest_20261124-111909.json` (the authoritative run)
- `scripts/representationstest.py`
- `docs/representationstest_prereg.md`
