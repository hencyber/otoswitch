# Pre-registration: Was `O1`'s Failure My Own Intervention?

> *English translation of the original Swedish pre-registration (original timestamped commit preserved in git history). No thresholds, numbers, or criteria were modified.*

Written 2026-12-03, **before** a single training run in this round. Genome build **mm10**. `chr6`/`chr18` are touched by **no** criterion and are not part of any training. `chr3`/`chr16` are spent as a held-out set and are **not** used as such here.

---

## 1. Why This Run Is Being Done

`docs/omtraning_resultat.md`: `O1` failed, and `B_vart` was worse than `A_deras` across the lab boundary (`−0.0226` [−0.0331, −0.0125]). Both explanations I tested post hoc were refuted.

Three candidates were left **untested**, and one of them is an intervention **I introduced myself**:

> `B` was winsorized at `p99.9`; `A` received no intervention. The rationale was that `signalValue` is implicitly bounded and the intervention touches `0.1%` of windows, but the asymmetry is real.

As long as that remains untested, the conclusion *"the continuous ground truth is good for measuring but not for training on"* rests partly on my own asymmetry. That is unacceptable to leave standing.

The second candidate was **motivated by the failure**: background-corrected coverage. It was once rejected because it was a worse *evaluation target* (`ρ = +0.4229` vs. `+0.4442`), but `O1` showed that evaluation targets and training targets are distinct questions, so that number says nothing about its value as a training target.

## 2. The Setup — a Factorial Design

Four arms, identical in everything except the target. Three seeds each, `12` training runs.

| arm | target | intervention |
|---|---|---|
| `A_deras` | `peak_matrix.parquet` (`signalValue`) | none |
| `B_winsor` | our own coverage | scale `k_B`, winsorization `p99.9` |
| `C_rat` | our own coverage | scale `k_C`, **no** winsorization |
| `D_bgkorr` | locally background-corrected coverage | scale `k_D`, **no** winsorization |

The design isolates three things individually:

- **`C` vs. `B`** isolates **winsorization** — i.e., my own asymmetry.
- **`C` vs. `A`** is the clean ground-truth comparison, with no intervention on either side.
- **`D` vs. `C`** isolates **background correction**.

The scale factor per arm sets the target's median to `A`'s, computed on training windows. It is needed so that the `MSE` loss is comparable and does **not** affect the evaluation metric, because `log_ratio` normalizes each profile to mean `1`.

**Background correction** is a rolling median over `±10` windows (`±10 kb`) per chromosome, with a floor at `1%` of the global median (`src/otoswitch/bakgrund.py`, 32 tests against a slow reference). Median rather than mean, so a strong peak does not lift its own background. Measured after correction: median exact `1.0`, `p99.9` between `13.4` and `32.9`, max `2,500`–`10,868` — i.e., a tail structure comparable to raw coverage, which is why `C` and `D` are both run **without** winsorization.

### 2.1 The Held-Out Set: `chr4` + `chr19`

Same predetermined rule as last time: among all pairs of training autosomes, the pair whose combined window count is closest to the existing test set's size — now with `chr3` and `chr16` **excluded**, since they are spent.

`chr4` + `chr19` = `46,633` windows vs. the test set's `46,382`, deviation `251`. Next closest was `chr10`+`chr14` (`46,953`).

Window counts: train `363,047`, val `49,575` (`chr13`/`chr9`), held-out `46,633`. `chr3`/`chr16` are back in **training** — they are not the held-out set here, and they are not used for any evaluation.

**No comparisons are made across run boundaries.** This round's `A_deras` is the reference, not last round's, because the training sets differ. Last round's numbers are cited as background, never as an arm.

## 3. Criteria

The primary criteria are measured on **GSE157398** (Waldhaus/Wang, different lab, scATAC), from which no arm's target is derived, restricted to peaks on `chr4`/`chr19`.

**Resolution is computed before the thresholds:** `10,314` peaks, which at `ρ ≈ 0.45` gives `SE ≈ 0.0079` and a marginal CI width around `0.031`. The paired CI will be narrower — in `O1` it measured `0.0206` at `8,714` peaks. The criteria are therefore decidable for effects down to a couple of hundredths, and the effect to be decided (`O1`'s `0.0226`) lies above that.

### `P1` — was winsorization the cause? *(primary)*

**Requirement:** paired bootstrap of `ρ(C_rat) − ρ(A_deras)`.

- **CI excludes zero positively** → our own coverage **is** a better training target, and `O1`'s failure was caused by my intervention. Then `docs/omtraning_resultat.md` and `decisions.md` must be corrected, and the conclusion *"good for measuring but not for training on"* retracted.
- **CI includes zero, or excludes it negatively** → `O1`'s conclusion stands, and it is **not** explained by winsorization. The asymmetry is then struck from the list of untested candidates.

> *This criterion fails if* winsorization was innocent and the drop has another, still unknown cause. Then I have ruled out one of three candidates, which is a valid and useful outcome — though not an explanation.

### `P2` — winsorization's own effect *(primary)*

**Requirement:** paired bootstrap of `ρ(C_rat) − ρ(B_winsor)`. This is the direct measurement of what my intervention did, independent of how `C` stands against `A`.

> *This criterion fails if* winsorization has no measurable effect. Then it was a harmless intervention, and `P1`'s outcome is entirely about the ground truth.

### `P3` — effect of background correction *(primary)*

**Requirement:** paired bootstrap of `ρ(D_bgkorr) − ρ(C_rat)`, and of `ρ(D_bgkorr) − ρ(A_deras)`.

The hypothesis motivated by `O1` is that MACS2's local correction removes a lab-specific component. If it holds, `D` should transfer better than `C`.

> *This criterion fails if* background correction does not help transfer. Then "lab-specific background" is not the explanation for `O1`, and the third candidate — peak anchoring — remains as the only untested one.

### `P4` — control arms *(mandatory, Project Rule 2)*

For **each** arm, on GSE157398: the main signal `log2(P1SC/P1HC)` must beat naive mean activity, GC content, permuted labels, and wrong contrast (`P21cSC/P21uSC`) by paired bootstrap.

> *This criterion fails if* an arm wins without beating its own controls. Then openness detectors are being compared and `P1`–`P3` say nothing about cell-type specificity.

### `P5` — seed spread *(diagnostic, no threshold)*

Spread per arm is reported. `O4` measured `sd 0.0022` for `A` and `0.0070` for `B`; if an arm's spread approaches the effect to be decided, that criterion is undecidable and must be declared so.

## 4. Secondary, Without Criterion

On the held-out windows (`chr4`/`chr19`), each arm is reported against **both** ground truths, as in `O3`. No threshold: `O3` already showed that a coverage-trained arm wins within the dataset, and re-measuring it adds no new information. Reported for completeness.

## 5. What Does Not Change

- **`orakel_300` remains `NO-GO`.**
- **`chr6`/`chr18` are untouched** and the budget remains at two uses after this run.
- **The 30 candidates are not rescored**, regardless of outcome. Changing the oracle requires its own pre-registration for `designref`, `D1`–`D11`, and selection.
- Nothing is said about adult cells.
- **`chr4`/`chr19` are spent as a held-out set after this run** and may not be reused as such.

A negative outcome on all three primary criteria is a valid outcome: it means that `O1`'s failure stems neither from my intervention nor from lab-specific background, and that the only remaining named candidate is peak anchoring.
