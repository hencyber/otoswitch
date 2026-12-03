# Pre-registration: Retraining Against the Continuous Ground Truth

> *English translation of the original Swedish pre-registration (original timestamped commit preserved in git history). No thresholds, numbers, or criteria were modified.*

Written 2026-12-03, **before** a single training run. Genome build **mm10**.
`chr6`/`chr18` are touched by **no** criterion and are not included in any training.

---

## 1. The Question

`docs/radata_resultat.md` showed that the existing model predicts our own,
read-based ground truth **better** than the `narrowPeak`-based one it was trained on: `ρ = +0.4442`
versus `+0.3973`, paired drop `−0.0470` [−0.0541; −0.0400].

> Does a model trained on the continuous ground truth yield a better predictor than an identical model
> trained on the `signalValue` ground truth?

## 2. The Premise Is Already Measured — and Held for the Right Reason

`scripts/radata_malkvalitet.py`, `results/radata_malkvalitet_20261203-092623.json`.
No threshold, no verdict; a premise check prior to this pre-registration.

The objection was that `R3`'s gain could lie in the **easy** part of the signal: raw coverage
is dominated by promoters and background, and a model could become better at saying "promoters are
open" and worse at what is cell-type-specific. That is project rule 2 and rule 3 in the same question.

The gain (`ρ` against our ground truth minus `ρ` against theirs), by stratum on `chr13`/`chr9`:

| stratum | n | theirs | ours | gain [95% CI] |
|---|---:|---:|---:|---|
| all | 38,234 | +0.3973 | +0.4442 | +0.0469 [+0.0411; +0.0534] |
| **promoter-proximal (≤ 2 kb)** | 3,779 | +0.3265 | +0.3454 | **+0.0185 [−0.0073; +0.0439]** |
| distal (> 10 kb) | 28,441 | +0.3970 | +0.4564 | +0.0593 [+0.0504; +0.0671] |
| cell-type-specific (\|theirs\| ≥ 1) | 31,991 | +0.3718 | +0.4331 | +0.0610 [+0.0538; +0.0691] |
| **distal AND specific** | 24,982 | +0.3780 | +0.4472 | **+0.0692 [+0.0607; +0.0778]** |
| weak contrast (\|theirs\| < 0.5) | 3,827 | +0.0805 | +0.2520 | +0.1723 [+0.1301; +0.2088] |

The gain is **not** significant at promoters and is **largest** distally and in
cell-type-specific regions. The feared explanation is thus disproved by measurement.

Largest of all is the gain where their quantization destroyed the most information: at weak
contrast, `ρ` rises from `0.0805` to `0.2520`.

**One variant was tested and rejected before pre-registration:** locally background-corrected
coverage (`signalValue`'s virtue without its quantization) gave `ρ = +0.4229`, i.e., **worse** than
raw coverage (`+0.4442`). It is not pursued further. Pairwise agreement between
ground-truth variants: raw vs background-corrected `+0.8937`, raw vs theirs `+0.7444`,
background-corrected vs theirs `+0.6691`.

## 3. The Setup — Two Arms Differing in Exactly One Thing

| | `A_deras` | `B_vart` |
|---|---|---|
| target | `data/processed/peak_matrix.parquet` | `data/processed/radata_matrix.parquet` |
| architecture | `SmallCNN` (974,724 parameters) | same |
| hyperparameters | 12 epochs, batch 128, `AdamW` `lr 1e-3`, `wd 1e-2`, cosine | same |
| training windows | `train` **minus `chr3`/`chr16`** | same window set |
| checkpoint selection | lowest `val` loss on `chr13`/`chr9` | same |
| seeds | 3 | 3 |

**`A_deras` is not the frozen `planb` model.** It is retrained here under the exact same conditions
as `B_vart`, because comparing against a model trained on a different window set would be the exact
confounding that invalidated the classifier experiment (`docs/klassificerare_resultat.md`:
the arms differed `84×` in training budget). The frozen model is reported as background, never
as an arm.

### 3.1 The Held-Out Set: `chr3` + `chr16`

Chosen by a **predetermined rule that cannot depend on the outcome**: among all pairs of
training autosomes, the pair whose combined window count is closest to the existing
test set's size. This yields `chr3` + `chr16` = `46,570` windows versus the test set's `46,382`,
difference `188`. Next closest was `chr4`+`chr19` (`46,633`).

These chromosomes have never been used as a held-out set in the project. **`chr6`/`chr18` are not
touched**, and the test-set budget remains at two uses after this run.

### 3.2 Scale Control — and What Still Differs Despite It

The target is `log1p(values)` with `MSE` loss. Our coverage values are on a different scale than
their `signalValue`, so without intervention the comparison would have measured normalization rather than target.

**Measure 1, scale factor.** Our values are multiplied by
`k = median(theirs > 0) / median(ours > 0) = 1.0566 / 16.8442 = 0.062725`, computed on
`train` windows. The evaluated metric (`log_ratio`) normalizes each profile to mean
`1` first, so `k` affects **training** but not evaluation.

**Measure 2, winsorization at `p99.9` per population**, computed on `train`. The reason is measured:
`410` windows per population (`0.100%`) lie `100`–`9,400×` above the median — `P1SC` has a max of
`198,436` versus median `21` — and such windows contribute a disproportionate share of an
`MSE` loss, whereas `signalValue` is implicitly capped by MACS2's local `lambda`.
The intervention is small: the `log1p` distribution's sd goes from `0.471` to `0.468`.

**What still differs despite this, and is not normalized away** (rule 13: everything that differs between
arms must be written down):

1. `log1p` mean `0.837` (ours) vs `0.409` (theirs), sd `0.468` vs `0.630`. Their larger
   spread comes from `61.6%` of windows sitting at exact zero. **That is the property
   being tested** and therefore must not be normalized away.
2. Our target is continuous; theirs has `804`–`4,828` levels per population.
3. Our target carries alignment background signal; theirs is background-corrected by MACS2.

## 4. Criteria

### `O1` — Does `B_vart` Beat `A_deras` on an **Independent** Dataset? *(primary)*

Circularity must be avoided: if the arms are evaluated against our ground truth, `B` has an advantage by
construction, and against their ground truth, `A` does. The primary criterion is therefore measured on **GSE157398**
(Waldhaus/Wang, different lab, scATAC), from which **neither** arm's target is derived, restricted
to peaks on `chr3`/`chr16`.

**Requirement:** paired bootstrap of `ρ(B, GSE157398) − ρ(A, GSE157398)` across shared peaks must have a
95% CI that **positively excludes zero**, **and** all three `B` seeds must exceed all three
`A` seeds (9 of 9 pairwise comparisons).

**Resolution is calculated before the threshold** (lesson from `docs/avgorbarhet_resultat.md`):
`8,809` peaks on `chr3`/`chr16`, which at `ρ ≈ 0.45` gives `SE ≈ 0.0085` and a marginal
CI width around `0.033`. The paired CI will be narrower, since the arms share peaks.
The criterion is therefore decidable for effects down to a couple of hundredths.

**No absolute threshold on effect size is set.** The premise measured the quality of the *ground truth*
(`+0.0469` to `+0.0692`), not what changing the *training target* yields. Transferring that number to
a different experiment would be a guess with authority.

> *This criterion fails if* the continuous ground truth is a better **evaluation target**
> but not a better **training target** — for example, if its background signal teaches the model
> general accessibility that does not transfer to another lab's cell typing. Then the
> existing model remains, and `radata_matrix.parquet` is used solely as an
> evaluation ground truth alongside the old one.

### `O2` — The Control Arms *(mandatory, project rule 2)*

For **each** arm, on GSE157398 and on `chr3`/`chr16`: the main signal `log2(P1SC/P1HC)` must beat
naive mean activity, GC content, permuted labels, and wrong contrast (`P21cSC/P21uSC`) by
paired bootstrap.

> *This criterion fails if* one arm beats the other without beating its own controls. Then
> we are comparing two openness detectors, and `O1`'s outcome says nothing about cell-type specificity.

### `O3` — Does the Gain Hold Against Both Ground Truths? *(secondary)*

On `chr3`/`chr16`, all four combinations: `ρ(A, theirs)`, `ρ(A, ours)`, `ρ(B, theirs)`,
`ρ(B, ours)`. A genuinely better model should beat the other **against both ground truths**, not just against its
own.

> *This criterion fails if* each arm only wins against its own ground truth. Then `O1` measures
> home-field advantage and nothing about chromatin.

### `O4` — Seed Spread *(diagnostic, no threshold)*

The spread among the three seeds per arm is reported. Item 3 of the project self-audit established
that one seed is not enough; three is the minimum and the spread must stand alongside the mean.

## 5. What Is Not Changed by This Run

- **`orakel_300` remains `NO-GO`.** That question concerns the 300 bp ensemble and is not touched here.
- **`chr6`/`chr18` are untouched.** The budget remains at two uses.
- **No candidate generation is started** (project rule 1), regardless of outcome.
- **The 30 candidates are not re-scored** in this run. If the oracle changes,
  `designref`, `D1`–`D11`, and selection must be recomputed, which is a separate effort with its own
  pre-registration.
- Nothing is claimed about adult cells.

A negative outcome is a valid outcome. If `O1` fails, the message is that the continuous
ground truth is good enough to **measure** with but not to **train** on, and that is worth knowing.

---

## Correction 2026-12-03, Before First Training Run

Section 3.2 specifies `k = 0.062725` and `410` winsorized windows per population. Both numbers
were computed before the held-out set was chosen, i.e., on the entire `train` split.

What binds is the **rule** — "computed on `train`" — and `train` for this experiment is
`train` **minus** `chr3`/`chr16`, `363,110` windows. Computing the cutoffs on the held-out
windows would be project rule 5's leakage in the target transform, and a test in
`tests/test_traningsmal.py` locks in that this does not occur.

The numbers actually used, computed on the `363,110` training windows:

| | value |
|---|---|
| `k` | **0.062549** |
| winsor cutoff `P1SC` | 773.9 (`552` windows above) |
| winsor cutoff `P1HC` | 365.1 (`489`) |
| winsor cutoff `P21cSC` | 234.9 (`480`) |
| winsor cutoff `P21uSC` | 373.1 (`501`) |

No threshold and no criterion are changed. Window sets: `train 363,110`,
`val 49,575` (`chr13`/`chr9`), held-out `46,570` (`chr3`/`chr16`).
