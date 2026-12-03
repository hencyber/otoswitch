# Pre-registration: Replication of the H3K4me1 Result in GSE224563

> *English translation of the original Swedish pre-registration (original timestamped commit preserved in git history). No thresholds, numbers, or criteria were modified.*

**Written:** 2026-11-24, before measurement. **Committed before the first run.**

---

## 1. What Is Being Replicated

The genome-wide class 2 analysis produced an unexpected outcome: class 2-like peaks lose **less**
H3K4me1 between P1 and P6 than matched background.

| set | n | median log2(P1SC/P6SC) |
|---|---|---|
| class 2-like | 4,567 | +0.443 |
| caliber-matched background | 4,212 | +0.705 |
| **difference** | | **−0.262** (p = 1.0000 one-sided against hypothesis) |

*Source: `results/klass2_genomtackande_20261123-232520.json`, pre-registration `ef05308`.*

This rests on a single dataset (GSE150010, Tao et al.) and on the authors' peak calls. Two
explanations remain open:

1. **Real biology.** Class 2 enhancers retain their priming while accessibility closes —
   consistent with a two-step model.
2. **Artifact of GSE150010.** Peak calling, depth differences, or sorting in that particular study.

GSE224563 (Nguyen et al., *PNAS* 2023) distinguishes them: **different lab, different protocol** (CUT&Tag
vs CUT&RUN), independent sorting, same mark, same genome build (mm10), three ages (P1, P8, P21).

---

## 2. Predicted Direction — This Is the Strength of the Test

**Prediction, locked now:** the difference (class 2-like minus matched background) in
log2(P1SC/P8SC) H3K4me1 is **negative**.

It is unusual for this project to have a direction predicted before measurement. A
replication test with a predicted direction is stronger than any single analysis we have run so far:
it cannot be rescued by a post-hoc interpretation, because both outcomes are defined in advance.

If the difference turns out **positive**, our original result is not replicated, and the class 2 set —
which is defined from GSE150010's ATAC — becomes suspect. It would also imply that every
future analysis using that set inherits the problem, including the scATAC track.

---

## 3. Data and Reproducibility Ceiling

Downloaded and QC'd: `docs/externa_data_mognadsaxeln.md` section 7,
`results/qc_gse224563_*.json`. 16/16 sha256 OK, 16/16 mm10 chromosome lengths verified against
chr1 = 195,471,971.

Replicate concordance (chr6+chr18, 1 kb bins), which sets the ceiling:

| arm | concordance | used |
|---|---|---|
| P1SC H3K4me1 | **0.633** | yes |
| P8SC H3K4me1 | **0.673** | yes |
| P21SC H3K4me1 | **0.684** | yes |
| P1HC H3K4me1 | **0.677** | yes, positive control |
| all four CUTAC arms | 0.125–0.169, **negative correlation in the strongest bins** | **no** |

CUTAC is excluded. It was the accessibility arm that motivated fetching the data, and it fails on
reproducibility, not biology. The decision was made in the QC step, prior to this pre-registration, and
is documented there.

Our own GSE150010 numbers for the same mark: 0.629 / 0.560 / 0.563 / 0.407. The ceilings are therefore
comparable — if anything slightly higher in GSE224563.

---

## 4. Method

**The peak set is unchanged.** The same class 2-like set as in `ef05308`, reconstructed from the same
locked conditions (reproducible in both P1SC ATAC replicates; within 200 kb of a Dataset
S4D gene's TSS; genome-normalized P1SC signal ≥ median; log2((P1SC+golv)/(P1HC+golv)) ≥ 0.585).
The definition is deterministic, so the set is identical. It is exported to file and its
sha256 logged, so that both analyses demonstrably used the exact same peaks.

**The background is rebuilt on GSE224563's own H3K4me1**, caliber-matched ±25% on P1SC level in
*this* dataset. Reusing GSE150010's background levels would have mixed two datasets in the same
matching.

**Signal:** bigWig mean over the peak, each replicate scaled by its own genome-wide
mean. The files are already ~1x-normalized (mean 5.9–6.1 across all 16), so scaling is
near identity — but it is still applied, to match the operation in `maturity.py`.

**Metric:** `log2((tidigt + 0.01) / (sent + 0.01))`, median per set, difference between sets,
permutation test with 1,000 shuffles of group labels.

**Ages:** P8 is primary (closest to GSE150010's P6 and the literature's P1→P6 window). P21
is reported secondarily.

---

## 5. Criteria

### P1 — Positive Control: Cell Typing Agrees Between Datasets

Class 2-like peaks must have **higher** H3K4me1 in P1SC than in P1HC in GSE224563 (median of
log2(P1SC/P1HC) > 0).

*This criterion fails if* the set is not SC-enriched in the new dataset. Class 2-like
peaks were defined as SC-selective in GSE150010's ATAC; if they are not SC-enriched in
GSE224563's H3K4me1, the two studies sort different cells, or
SC selectivity does not transfer from ATAC to H3K4me1. In either case R1 and R2 are uninterpretable, and
the analysis stops here.

### R1 — Direction Replicates

The difference (class 2-like minus matched background) in log2(P1SC/P8SC) must be **negative**, with
permutation test **p < 0.01** in that direction.

*This criterion fails if* the difference is positive or indistinguishable from zero. Then
our result was specific to GSE150010 — peak calling, depth, or sorting in that particular study — and
not a property of class 2-like peaks. That is a completely plausible outcome: our metric rested on
others' peak calls without IDR, which stands as an open weakness in `sjalvgranskning.md`.

### R2 — Order of Magnitude Matches

The absolute value of the difference must lie between **0.131 and 0.524** log2 units, i.e., within a
factor of 2 of our −0.262 in either direction.

*This criterion fails if* the direction replicates but the effect is one tenth as large —
say −0.02. Then the sign matches while the magnitude does not, and calling it the same phenomenon would be
leaning on a p-value instead of an effect. It also fails if the effect is five
times larger, which would point to something other than class 2 status driving the difference in the
new dataset.

### R3 — Gene Association Behaves as Before

Class 2-like peaks must have **higher** median log2(P1SC/P8SC) than the control set > 500 kb from
any S4D TSS, as in the original M3 (+0.106, p = 0.001).

*This criterion fails if* distant SC-selective peaks drop as much or more. Then
M3 does not replicate either, and proximity to an early hair-cell gene adds nothing in either
dataset.

### Outcome

- **Replicated:** P1, R1, R2, and R3 pass.
- **Partial:** P1 and R1 pass, R2 or R3 fails → direction holds but not magnitude
  or specificity. Reported as such.
- **Not replicated:** R1 fails → our original result is dataset-specific. Then the class
  2 set's validity must be reconsidered before it is used again, including the scATAC track.
- **Uninterpretable:** P1 fails → analysis stops, no outcome on R1–R3 is reported.

No thresholds are adjusted after execution.

---

## 6. Reporting

JSON to `results/`: peak set sha256 and count, all four criteria, medians and
permutation distributions, replicate concordance, file sha256s, genome build, git commit,
timestamp. Plus `docs/replikering_h3k4me1_resultat.md` with the outcome, including any criteria
that fail.
