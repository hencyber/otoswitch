# Pre-registration: Does Signal Representation Explain the Replication's Magnitude Drop?

> *English translation of the original Swedish pre-registration (original timestamped commit preserved in git history). No thresholds, numbers, or criteria were modified.*

**Written:** 2026-11-24, before measurement. **Committed before the first run.**

---

## 1. The Open Question

The replication (`a982bb0`) yielded: **the direction replicates, the magnitude does not.**

| | difference class 2 vs matched background |
|---|---|
| GSE150010, log2(P1SC/P6SC) | **−0.248** |
| GSE224563, log2(P1SC/P8SC) | **−0.048** |

R2 required the magnitude to lie within [0.131; 0.524]. It landed 2.7× below.

The project's documents state that this is "most likely" an artifact of GSE150010's peak calls. **That
is a guess.** This analysis turns it into a measurement.

---

## 2. The Hypothesis, and Why It Is Plausible

The two measurements differ in three ways: lab/protocol, age (P6 vs P8), and **how the signal
is represented**.

The third is not a minor detail:

- GSE150010's H3K4me1 exists only as `.narrowPeak`. Our `_profile` gives **zero** in every bin without
  a called peak. Peaks cover **4.79%** of chr6+chr18 at P1SC and **4.06%** at P6SC —
  meaning the signal is zero across **~95% of the genome**.
- GSE224563's H3K4me1 exists as bigWig, with continuous coverage everywhere.

A log2 ratio between two almost-everywhere-zero profiles behaves completely differently from one between two
continuous profiles. Where a region loses its peak call completely, the ratio hits the pseudocount ceiling;
where coverage merely dips slightly, continuous signal yields a modest ratio.

**Hypothesis:** representation, not biology, carries the majority of the difference between −0.248 and
−0.048.

---

## 3. Design: Hold Everything Else Constant

The entire test runs **within GSE224563**, so lab, protocol, sorting, and ages are identical
between the two arms. The only thing that varies is the representation.

| arm | signal |
|---|---|
| **A continuous** | bigWig mean over the region (already run: −0.048) |
| **B peak-like** | bigWig thresholded so everything below the threshold is set to zero, then max per 100 bp bin — the same operation `_profile` performs on narrowPeak |

**The threshold is chosen to match GSE150010's peak coverage**, per stage, not to obtain an
outcome: it is set as the percentile of the file's own distribution where the genome fraction above threshold is
**4.79% for P1SC** and **4.06% for P8SC** (measured from GSE150010's P1SC and
P6SC peaks respectively, `docs/representationstest_prereg.md` section 2). This is a data-driven matching with
a pre-specified target.

Regions, background, caliber matching, and pseudocount are unchanged from `a982bb0`.
The class 2 set is the one in `data/processed/klass2_lika_toppar.bed`.

---

## 4. Criteria

### P1 — Threshold Hits Its Target

The fraction of chr6+chr18 above threshold must lie within **±20%** of the target fraction in both stages
(i.e., 3.83–5.75% for P1SC and 3.25–4.87% for P8SC).

*This criterion fails if* the distribution does not allow a matching threshold — for example,
if bigWig values are so concentrated that the fraction jumps past the interval. Then the
two representations are not compared on equal terms, and R1/R2 are uninterpretable.

### R1 — Representation Amplifies the Effect

The magnitude in arm B must be **larger** than in arm A: |diff_B| > |diff_A|.

*This criterion fails if* thresholding does not change the magnitude. Then representation is not
the explanation, and the difference between −0.248 and −0.048 must be due to lab, protocol, or
the P6 vs P8 age difference. That would be an equally useful answer — it would mean our
original finding was a genuine but lab-specific observation rather than a measurement artifact.

### R2 — Amplification Suffices to Explain the Drop

Arm B's magnitude must reach **into** the original R2 window [0.131; 0.524].

*This criterion fails if* thresholding amplifies the effect but not enough — say to
−0.09. Then representation is a **partial explanation**, and the rest lies in lab, protocol, or
age. That is the most likely outcome of the three, and must be reported as a
partial explanation rather than as an answer.

### Outcome

- **Representation explains the drop:** P1, R1, and R2 pass. Our −0.248 was then essentially
  a consequence of measuring on peak calls, and the `sjalvgranskning.md` item on
  "peak calls instead of reads" is thus not a theoretical objection but a quantified
  source of error.
- **Partial explanation:** P1 and R1 pass, R2 fails. Reported with the fraction of the gap
  covered by representation.
- **Representation does not explain the drop:** R1 fails. Then our original finding stands as a
  genuine lab-specific observation, and the explanation must be sought in protocol or age.
- **Uninterpretable:** P1 fails.

No thresholds are adjusted after execution. The percentile targets 4.79% and 4.06% are measured prior to this
pre-registration and locked here.

---

## 5. What the Test Cannot Decide

1. **It does not separate lab from age.** If R2 fails, we know representation is only a
   partial explanation, but not whether the rest is protocol or P6 vs P8.
2. **It does not validate which representation is "right".** Continuous coverage is
   closer to raw data and therefore preferable, but the test only measures how much the choice matters — not
   which of −0.248 and −0.048 is the true biological answer. That question requires reads,
   which do not exist for P6.
3. **It does not change any pre-registered outcome.** M1, M2, R1–R3 stand as they are. This is a
   methodological analysis of why they look the way they do.

## 6. Reporting

JSON to `results/`: medians and differences of both arms, chosen threshold and achieved
genome fraction per stage, all three criteria, region counts, sha256 of the peak set, genome build,
git commit, timestamp. Plus `docs/representationstest_resultat.md`.
