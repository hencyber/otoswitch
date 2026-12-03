# AP1 Test 1 — Results

**Run:** `results/ap1_test1_20261122-194216.json`
**Outcome against pre-registered criteria: NO-GO.**

The criteria were locked in commit 9105a04, prior to the run. Nothing below has been adjusted
afterward.

## Results

12 windows of 131,072 bp each (4 pre-specified genes + 8 random with fixed seed), 2,052 bins with
measured signal, 44 API calls. Primary metric: Spearman ρ between predicted log2(SC/HC) and
measured log2(P1SC/P1HC).

| arm | ρ | 95% CI |
|---|---|---|
| **Primary signal SC vs HC** | **+0.190** | [+0.145, +0.234] |
| Control: naive mean activity | +0.163 | [+0.119, +0.208] |
| Control: sequence GC | +0.104 | [+0.057, +0.149] |
| Control: wrong cell type (liver/brain) | −0.066 | [−0.107, −0.027] |
| Control: permuted labels | +0.010 | — |

| criterion | outcome |
|---|---|
| ρ ≥ 0.30 | **FAIL** (0.190) |
| CI excludes zero | PASS |
| Beats all control arms | **FAIL** |

## Interpretation

**The naive control explains nearly the entire signal.** "Mean activity" — the sum of the two
predicted profiles, without any cell-type information at all — yields ρ = 0.163 against the
primary signal's 0.190. The confidence intervals overlap heavily. The model thus knows *where
chromatin is open in the cochlea in general*, but in practice does not distinguish supporting cell
from hair cell.

GC content alone yields 0.104. Just over half of the reported signal is trivial sequence statistics.

The permutation arm sits at 0.010, showing that the pipeline does not generate spurious correlation
on its own.

## What Would Have Become a False Breakthrough

The dry run used **only the Atoh1 window**. There, ρ = **+0.414** — above threshold, with a CI
excluding zero. Had we stopped there, or chosen the locus after looking, the result would have been
"AlphaGenome 2 predicts supporting-cell chromatin at Atoh1" with a nice figure.

Per window, the results look like this:

| window | set | ρ |
|---|---|---|
| Atoh1 | B | **+0.414** |
| Gfi1 | B | +0.119 |
| Pou4f3 | B | +0.063 |
| Lfng | B | +0.016 |
| random:2 | A | +0.328 |
| random:6 | A | +0.024 |
| random:5 | A | −0.027 |
| random:1 | A | −0.052 |
| random:7 | A | −0.086 |
| random:3 | A | −0.152 |
| random:4 | A | −0.350 |

**Per-window median: +0.016.** The random windows scatter symmetrically around zero. Atoh1 is an
outlier, not a representative window.

The pooled ρ of 0.190 therefore comes largely from differences *between* windows, not from
predictive ability *within* windows. (The per-window median is a post-hoc diagnostic, not a
pre-registered metric, and is reported as such — but it points in the same direction as the primary
metric.)

## What the Result Does Not Say

- It does **not** say that AlphaGenome 2 is a bad model. It says that its `imputed_exploratory`
  predictions for cochlea do not carry cell-type resolution — which is precisely what DeepMind's
  own label warns about.
- It does **not** say that the enhancer design idea is wrong. It says that it cannot rest on AG2's
  zero-shot imputation of the inner ear.
- It does not test maturation. AG2's cochlear condition lacks age, and ground truth is P1.

### Known Weaknesses in the Test

1. 12 windows are few. More would tighten the CI, but the per-window spread does not suggest the
   direction would change.
2. Ground truth is bulk narrowPeak binned to 128 bp — coarse relative to the model's 1 bp
   resolution.
3. The age gap (ageless condition vs P1 ground truth) disadvantages the model. This was known and
   documented prior to the run, and is one reason the threshold was set to 0.30 rather than 0.40.

## Post-Run Check Against Primary Source (2026-11-22, evening)

After the run, AlphaGenome's official documentation was read. It does not change the numbers, but
changes how they should be interpreted.

`imputed_exploratory` is defined by DeepMind as: *"Not measured here, and the condition's
measured assays do not reliably constrain this readout. Performance in this regime is not
benchmarked and can be poor or systematically misleading."*
(<https://www.alphagenomedocs.com/user_guides/imputation.html>)

The documentation's own example filter excludes exploratory tracks entirely. Our cochlear
conditions have no measured accessibility or expression track — only CAGE is `observed` — and CAGE
does not support accessibility imputation according to the rule table. Therefore ATAC is
exploratory.

**The result is therefore precisely what the provider predicts.** That makes the contribution
clearer, not weaker: we have quantified what "can be poor" means in a concrete tissue where no
measurement exists, with control arms showing that the apparent signal does not survive a naive
baseline.

One correction affecting the analysis plan but not this result: Class 1/2 enhancers are defined in
**zebrafish**, not mouse, and in mouse Class 2 closes between P1 and P6 — not P1 to P21. See
`docs/decisions.md`. Test 1 compared cell type at P1 and is unaffected.

## Decision

Pre-registered outcome: **No-Go for AP2 on the AG2 track.** Plan B is activated — a local CREsted
model trained solely on measured ATAC (never on AG2 output, see licensing terms).

This is a useful finding, not a failure: as far as we have been able to determine, it is the first
public quantification of AlphaGenome 2's domain boundary for the inner ear, with control arms
showing *why* the apparent signal does not hold up.
