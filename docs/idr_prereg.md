# Pre-registration: Replicate Concordance (Self-Audit Item 2)

> *English translation of the original Swedish pre-registration (original timestamped commit preserved in git history). No thresholds, numbers, or criteria were modified.*

Written 2026-12-01, **before** any run against the GSE150010 replicates. The git timestamp is proof that the thresholds below were not moved afterward (Project Rule 4).

Item 2 in `docs/sjalvgranskning.md`: *"We normalized and took the mean without ever measuring whether the replicates agree on which regions are open."* The action listed there was IDR (Irreproducible Discovery Rate) between replicates. This plan tests whether IDR is applicable at all to the data we have, and then measures what item 2 actually asks: **do the model's results rest on regions seen by only a single replicate?**

Genome build: **mm10** throughout. All eight narrowPeak files, sha256 in `data/raw/GSE150010/MANIFEST.json`.

---

## 1. What Is Already Measured About the Input Data, Prior to This Plan

These are facts about the *input data*, not the outcome, and they motivate the structure of the plan. They were measured on 2026-12-01 before any criterion was written.

| sample | n peaks | unique signalValue | largest tie group |
|---|---|---|---|
| GSM4519349 P1HC rep1 | 112,658 | 58 | 28.9% |
| GSM4519350 P1HC rep2 | 419,011 | 58 | **48.6%** |
| GSM4519366 P1SC rep1 | 174,997 | 164 | 15.5% |
| GSM4519367 P1SC rep2 | 141,370 | 165 | 21.9% |
| GSM4519384 P21cSC rep1 | 78,738 | 62 | 35.4% |
| GSM4519385 P21cSC rep2 | 83,001 | 84 | 25.7% |
| GSM4519388 P21uSC rep1 | 130,838 | 196 | 18.0% |
| GSM4519389 P21uSC rep2 | 211,151 | 120 | 27.4% |

Two things follow:

1. **The replicate discrepancy is larger than item 2 claimed.** Item 2 wrote "19% difference" using P1SC as an example. P1HC differs by **3.7×** (112,658 vs. 419,011) and P21uSC by 1.6×. The 19% figure was the least alarming of the four cases.
2. **The ranking column has almost no resolution.** `signalValue`, `pValue`, and `qValue` have the exact same number of unique values in every file — they are deterministic functions of one another. The values lie on an integer lattice (2.87204 · k/4 in P1HC), meaning the signal is an integer read count times a constant. In P1HC rep2, 203,662 of 419,011 peaks share **one and the same** value.

IDR's model is a bivariate rank distribution. The authors' own documentation requires that the lists are *not* pre-thresholded and that they cover the full spectrum from signal to noise. Our lists are both pre-thresholded (the authors' peak calls) and rank-resolved into 58–196 steps. That is a reason to suspect that IDR cannot be applied — but **suspicion is not a result**, and Project Rule 12 requires that a negative outcome be verified just as rigorously as a positive one. Hence Section 2.

## 2. The Tool Is Validated Against Known Truth Before Being Applied

Implementation: `idr` 2.0.3 (Li, Brown, Huang & Bickel 2011), nboley/idr, built in an isolated environment outside the project's `.venv`. One edit was required for it to start at all on numpy ≥ 1.24: `dtype=numpy.int` → `dtype=int` on two lines (`idr/idr.py:293–294`). `numpy.int` *was* the built-in `int`; the change is semantically identical, and numpy's own error message says so. Not assuming it is harmless anyway is the entire point of V1.

**V1 — the tool works.** Synthetic data: 5,000 reproducible regions with correlated signal in both replicates, 5,000 noise regions per replicate with independent signal, continuous scores with no ties. At IDR ≤ 0.05, recall must be ≥ 0.90 and precision ≥ 0.90 against known ground truth.

> *This criterion fails if* the numpy edit or the build silently broke EM convergence, causing `idr` to return formally valid but meaningless IDR values. Then there is no validated IDR implementation, and **no IDR figure may be reported at all** — neither for synthetic nor for real data.

Margin: precision 0.90 should be compared against 0.50, which is what "call everything reproducible" yields in a 50/50 mixture. The margin is 0.40 against a binomial standard error of ≈ 0.005 at n = 10,000, i.e. eighty standard errors. The criterion cannot fail on Monte Carlo noise.

**V2 — the fork, decided before running on real data.** The same synthetic ground truth, but the scores are quantized to 58 levels — the resolution of the worst GSE150010 file. If precision or recall then drops below 0.70, IDR is declared **inapplicable** to GSE150010, and the overlap metric (I1) becomes the primary reproducibility metric. In that case, IDR values on real data may be reported as a diagnostic, never as a gate.

> *This criterion fails if* quantization proves harmless, i.e., ≥ 0.70. Then there is no excuse for a substitute metric: the IDR run on real data stands as primary, and the overlap metric is demoted to a diagnostic.

The 0.70 threshold is not mathematical: at precision 0.70, nearly a third of all reproducibility calls are wrong, and a ground truth filtered on such calls is not cleaner than the unfiltered one — only differently biased. No downstream step survives that.

The fork is decided on synthetic data, where we know the truth, and **not** on how the real IDR values happen to turn out. That is the difference between choosing a method and choosing a result.

## 3. Replicate Concordance per Population

**I1 — overlap against chance level.** Per population: the fraction of peaks in the *smaller* replicate that overlap at least 1 bp of a peak in the other. Null distribution: 10 draws where the other replicate's peaks are shuffled within the same chromosome preserving the length distribution. Reported as observed fraction, null mean, and ratio.

Criterion: ratio ≥ 2.0 **and** observed fraction above the maximum of the 10 null draws, in all four populations.

> *This criterion fails if* the peaks are so dense that random overlap is already close to observed — P1HC rep2's 419,011 peaks cover a substantial fraction of the genome, in which case the metric cannot distinguish concordance from density. The outcome is then that the metric is unusable for that population, and it is reported as such rather than as a number.

**I2 — how much of the ground truth rests on a single replicate.** Descriptive, no threshold: the fraction of the 505,637 consensus windows where a population's signal comes from only one of its two replicates. The mechanism that makes this important is concrete: `build_peak_matrix.py` normalizes each replicate to mean 1 and takes the **mean**. A window with a peak in only one replicate therefore receives half the value instead of zero — it does not disappear, it is attenuated.

## 4. Primary Criterion: Does the Result Rest on a Single Replicate?

Three ground-truth sets on the test chromosomes chr6 and chr18, same contrast and same code as `eval_planb.py` (Project Rule 14.4: the measurement implementation is not changed):

| set | inclusion rule |
|---|---|
| **T0** as published | P1SC > 0 or P1HC > 0 in the replicate mean |
| **T1** reproducible | both replicates have a peak in at least one of P1SC, P1HC |
| **T2** strict | no single-replicate call in either population |

The model is **not retrained** in this run. This is a measurement of ground-truth stability using the existing model (`results/planb/model_best.pt`), not a new model claim.

**I0 — reproduction gate.** ρ on T0 must reproduce the previously reported value for seed 20261122 (+0.4084) within 0.002. *Fails if* my reimplementation of the inclusion rule or window selection is not the one that produced the published number; then the three arms do not measure what they purport to measure and nothing downstream holds.

**I3 — primary criterion.**

(a) ρ(T1) ≥ ρ(T0) − 0.05 **and** ρ(T2) ≥ ρ(T0) − 0.05.

(b) On T1 and T2, the **paired** bootstrap of ρ(model) − ρ(naive) must exclude zero.

> *This criterion fails if* the model's performance partly came from peaks seen by only one replicate: cleaning the ground truth then drops ρ by more than 0.05. That is five times the seed variation (sd 0.009, `sjalvgranskning.md` item 3) and therefore cannot be run noise.

Biological justification for 0.05 and for the criterion itself: a peak seen by only one replicate is roughly as likely to be a PCR duplicate, a mapping artifact, or a depth difference as a true regulatory element. A model that predicts such windows is predicting the experiment, not chromatin — and an oracle for engineered sequences must predict chromatin.

Using a **paired** bootstrap in (b) rather than non-overlapping marginal CIs is the lesson from R1 (`slumpregioner_resultat.md`): for two correlations measured on the same windows, marginal CIs are the wrong test tool because they share noise. That lesson is applied here **before** the run, not after.

**I4 — diagnostic, no threshold.** ρ on the complement: windows whose support consists of single-replicate calls. If performance there is roughly similar to T2, then "irreproducible" peaks are more likely under-detected real sites than noise. If it collapses, T0 was diluted. This is an interpretive aid and is reported without pass/fail.

## 5. Go / No-Go

- **I3 (a) and (b) passed:** the ground truth is stable enough that the reported numbers stand, and item 2 is closed with a measurement instead of an objection.
- **I3 (a) fails:** the main numbers must be re-reported on the reproducible ground truth, and the model must be retrained on it. Retraining is **not** performed in this run — it is declared here as the binding consequence, so that the outcome cannot be reinterpreted into a less inconvenient action afterward.
- **I3 (b) fails:** the model does not beat the naive arm on clean ground truth, and every ρ report in the project must carry that fact.

## 6. Scope and What This Does Not Do

- Everything is measured on **the authors' peak calls**. ENCODE's IDR protocol requires pseudoreplicates and relaxed thresholds from raw reads; without raw data we cannot compute `rescue ratio` or `self-consistency ratio`. Item 1 of the self-audit (recomputing coverage from raw data) is the only thing that cures this, and it remains open.
- I3 is measured on peak-anchored windows. Under the binding consequence of R1 (`slumpregioner_resultat.md`), every ρ must carry the random-region arm alongside it; the degradation outside peaks (+0.1057) applies **on top of** what is measured here. A combined measurement — reproducible ground truth *and* random regions — is outside this run, because the random-region arm does not have per-replicate resolution in its current form, and that is stated here rather than discovered as a gap afterward.
- A negative outcome is a valid outcome (Project Rule 1).
