# Pre-registration: Is the Objective the Bottleneck — and Does the Model Beat k-mer Composition at All?

> *English translation of the original Swedish pre-registration (original timestamped commit preserved in git history). No thresholds, numbers, or criteria were modified.*

Written 2026-12-02, **before** any run. Genome build **mm10**. `chr6` and `chr18` are not touched at any stage. `chr9`/`chr13` (`val`) is not used as a criterion (`docs/klassificerare_prereg.md` Section 3: minimum detectable difference there is `+0.100`).

This plan does not replace `docs/klassificerare_prereg.md`. `K1` and `K2` stand as **FAIL**.

---

## 1. Why a New Setup Is Needed

The previous run compared a classifier trained on `≈ 2,400` windows against an ensemble trained on `199,956`. The difference `−0.0873` was therefore uninterpretable: the arms differed in training budget, not only in objective (`docs/klassificerare_resultat.md` Section 2).

The same run, however, produced a finding that does **not** depend on budget: the classifier reached `AUROC = 0.5792` on dinucleotide-shuffled sequences while GC alone yields `0.5008`. The discriminating information is thus predominantly k-mer composition, not arrangement. That raises a question more important than the original one: **does the deep model add anything at all beyond k-mer counting?**

## 2. Arms — and Everything That Differs Between Them

The lesson from the previous run, applied: differences are listed exhaustively, not just the one intended to be tested.

| arm | pretraining | task windows | update steps | architecture | objective |
|---|---:|---:|---:|---|---|
| **A** frozen ensemble | 199,956 | 0 | 0 | `SmallCNN300`, 6 outputs | `log1p` regression |
| **A′** fine-tuned regression | 199,956 | ≈ 2,400/fold | `S` | `SmallCNN300`, 6 outputs | `log1p` regression |
| **B** fine-tuned classification | 199,956 | ≈ 2,400/fold | `S` | `SmallCNN300`, 1 output | `BCEWithLogitsLoss` |
| **C** k-mer regression | 0 | ≈ 2,400/fold | — | linear on 2,080 canonical 6-mers | `BCEWithLogitsLoss` |
| **D** from scratch | 0 | ≈ 2,400/fold | `S` | `SmallCNN300`, 1 output | `BCEWithLogitsLoss` |

`D` has already been run (`AUROC = 0.6947`) and is recomputed here only if folds change; it is included for comparison, not as a criterion.

**`A′` vs. `B` differs in exactly one thing: the objective.** Same pretrained weights, same windows, same number of update steps `S`, same learning rate, same weight decay, same RC augmentation (`RC_PROB`), same folds, same seed, same device. Only the output layer and loss function are swapped. `A′`'s targets for these windows already exist in the matrix — the closed negatives have valid zeros across all six channels (measured 2026-12-02: `andel_valid = 1.000`, `andel > 0 = 0.000` for all channels, `n = 30,000`).

`A′` is scored on `pred_P21cSC`, just like `A`.

**Sets and folds:** identical to `klassificerare_prereg.md` — `O3`'s construction on `train`, `530` positives vs. `2,646` GC-matched negatives, `4` chromosome-held folds (`135/131/131/133` positives), greedy deterministic assignment. Everything is measured out-of-fold.

**`C` in detail:** canonical 6-mers (a 6-mer and its reverse complement counted together: `(4⁶ + 4³)/2 = 2,080` features), counted across the `295` positions in each `300 bp` window, `log1p`-transformed and standardized using mean and standard deviation **computed solely on the fold's training split**. Logistic regression with `L2`, regularization strength selected via `3`-fold cross-validation **within** the fold's training split over the fixed grid `C ∈ {0.01, 0.1, 1, 10}`. No tuning takes place on the held-out fold.

The choice `k = 6` is not arbitrary: `B1_MOTIV_SIGNATUR` in `docs/ap3_v3_audit_resultat.md` found that the difference between persistent and transient cores is carried by 6-mer frequencies (`AGGTCA`, `GACTCA`, `FDR < 0.05`). `C` thus tests the exact representation identified by the project's own measurement.

**Control arms** on the same out-of-fold set: GC alone, permuted labels, dinucleotide-shuffled sequence. The first two must sit at `0.50`; if they do not, matching or folds are broken and nothing else in the run holds.

## 3. Resolution — Computed Before the Thresholds

Hanley-McNeil `SE` at `n = 530/2,646` and `AUROC ≈ 0.78` is `0.0124`. For a **paired** difference on the same windows, conservatively calculated as if the predictions were independent, `SE(difference) = 0.0175` and the 80% power threshold is **`+0.0491`**; at correlation `0.5` the threshold is `+0.0347`. Two models on the same sequences are positively correlated, so the true resolution lies between these values.

Both thresholds below are set to `0.05`, i.e., above the conservative bound.

## 4. Criteria

### `T1` — was the objective the bottleneck? *(primary)*

**Requirement:** `AUROC(B) − AUROC(A′)`, paired on the same out-of-fold windows, must have a 95% confidence interval excluding zero **and** point estimate `≥ +0.05`.

> *This criterion fails if* changing only the objective — everything else identical — does not lift separation. Then six-channel regression is not what is holding `pred_P21cSC` down, and the next explanation to test is architecture or sequence length.

Why `+0.05`: a smaller improvement leaves `AUROC` below `0.83` and thus still below `O3`'s `0.85` requirement. A difference that cannot move the gate is not a path forward.

### `T2` — does the deep model beat k-mer composition? *(primary, and the one that can change project direction)*

**Requirement:** `AUROC(best deep arm) − AUROC(C)`, paired, must have a 95% CI excluding zero **and** point estimate `≥ +0.05`. Best deep arm is defined as whichever of `A`, `A′`, `B` has the highest out-of-fold `AUROC` — the selection is made on the arms' own outcomes, not on the difference against `C`, and favors the deep side.

> *This criterion fails if* a linear model on 2,080 k-mer counts reaches as far as a network with `874,182` parameters pretrained on `199,956` windows. Then the deep model adds nothing beyond composition on this task, and the `300 bp` oracle track is not a modeling question but a data question.

Biological reason this is not a formality: an enhancer is defined by which factors bind and how they are positioned relative to one another. If the discrimination carries no arrangement information beyond composition, there is nothing for a sequence model to learn that a frequency table does not already capture — and then no architecture can rescue `O3`.

## 5. Interpretation, Fixed in Advance

| `T1` | `T2` | conclusion |
|---|---|---|
| PASS | PASS | The objective was the bottleneck and deep modeling adds value. A new oracle with a separate classification head is justified; `O3` is retested in a **new** pre-registration. |
| FAIL | PASS | The objective was not the bottleneck, but the sequence carries more than composition. Architecture and sequence length remain — a separate experiment is required. |
| PASS | FAIL | Contradictory: switching the objective helps, yet no deep arm beats k-mers. Reported as such; most likely a sign that both sit near the k-mer ceiling. |
| FAIL | FAIL | **The ceiling is the task, not the model.** `300 bp` around these windows carries no more than k-mer composition. The next step is not a new architecture but new data (`docs/experiment_som_saknas.md`). |

`orakel_300` remains **NO-GO** regardless of outcome. No candidate generation is started on any outcome (Project Rule 1). A negative `T2` is the most informative outcome, pointing away from modeling.

**Single run.** Hyperparameters, folds, seeds, and `S` are locked in code and committed before the run. No thresholds are changed after seeing the outcome.
