# Pre-registration: Is the `K_slump` Ceiling the Objective or the Sequence?

> *English translation of the original Swedish pre-registration (original timestamped commit preserved in git history). No thresholds, numbers, or criteria were modified.*

Written 2026-12-02, **before** any training run. The git timestamp is proof that the thresholds below were not moved afterward (Project Rule 4).

Genome build: **mm10**. `chr6` and `chr18` are not touched at any stage. `chr9` and `chr13` (`val`) are used only as non-decisive confirmation, for reasons calculated in Section 3.

---

## 1. The Question

`docs/diagnos_kslump_resultat.md` showed that the six-seed ensemble `SmallCNN300` reaches `AUROC = 0.7819` [0.758, 0.806] on `M_PERSIST` vs. GC-matched closed sequence **on windows it was trained on**. The requirement in `O3` is `0.85`. The ceiling therefore already holds on the training data — it is not overfitting.

Three explanations remained: the architecture, the objective (target variable), or that `300 bp` of sequence does not carry the distinction.

**This experiment separates the objective from the other two, not all three from each other.** The architecture is held **identical** (`SmallCNN300`), and only the output head and loss are changed: from six-channel regression on `log1p` signal to a single-channel binary classifier with `BCEWithLogitsLoss` on the exact discrimination `O3` measures. That is the only difference.

- If it lifts the ceiling → the obstacle was the **objective**. `P21cSC` is open in only `21.9%` of valid training windows yet has median `3.163` among open windows vs. `1.178` for `P1SC` (measured 2026-12-02). A six-channel regression loss is then dominated by zeros.
- If it does not lift the ceiling → the obstacle lies in the **architecture or the sequence**, and those two remain confounded after this experiment. That is stated here in advance rather than discovered as a gap afterward.

## 2. Setup

**Sets.** Exact `O3` construction (`select_m_persist_test` + `match_by_gc`, `5:1`, GC caliper `±0.02`, distal `> 2 kb` from TSS), mirrored on `train`. Measured 2026-12-02: **530 positives** and **2,646 GC-matched negatives**, with positives distributed across `16` chromosomes (min `5` on `chrX`, median `30`, max `82` on `chr2`).

**Chromosome-held folds.** `4` folds. Chromosomes are sorted descending by number of positives and greedily assigned to the fold currently having the fewest positives — deterministic, no seed. A sequence is scored only by the model whose fold it was **not** part of. The out-of-fold predictions cover all `530` positives and `2,646` negatives.

**Comparison arm.** `SmallCNN300` ensemble's `pred_P21cSC` on the **same** windows. That comparison is paired; marginal CIs for two AUROCs on the same windows are the wrong test tool (`R1`'s lesson, applied in advance).

**Control arms**, all on the same out-of-fold set:
- **GC alone.** The sets are GC-matched, so this must lie at `0.50`. If it does not, matching is broken and nothing else in the run holds.
- **Permuted labels.** Must lie at `0.50`.
- **Dinucleotide-shuffled sequences** with preserved labels. If AUROC does not drop toward `0.50`, the classifier is reading base composition rather than sequence order.

**Device.** `cuda`, the same device the ensemble was trained and evaluated on (Rule 14.4).

**Single run.** No thresholds are changed after seeing the outcome. Architecture, learning rate, number of epochs, and early stopping are locked in code before the run and committed.

## 3. Resolution — Computed Before the Thresholds

Hanley-McNeil standard error, validated against simulation in `tests/test_avgorbarhet.py`:

| set | n pos/neg | SE at AUROC 0.78 | minimum detectable difference (80% power) |
|---|---:|---:|---:|
| **`train`, out-of-fold** | 530/2,646 | 0.0124 | **+0.0347** |
| `val` (chr9, chr13) | 64/320 | 0.0357 | **+0.1000** |

For the **paired** difference against the ensemble on the same windows, conservatively calculated as if the predictions were *independent* (`r = 0`), `SE = 0.0175` and the 80% power threshold is **`+0.0491`**. Two models on the same sequences are in practice positively correlated, so the actual resolution is better: at `r = 0.5` the threshold is `+0.0347`.

**Consequence, decided here:** `val` can **not** carry a criterion. The minimum detectable difference there is `+0.100` — larger than the entire effect the experiment is looking for. `val` is reported as confirmation, without pass/fail. Invoking `val` afterward to rescue or fail an outcome would be using a metric that cannot decide the question.

## 4. Criteria

### `K1` — paired improvement over the ensemble *(primary)*

**Requirement:** on the out-of-fold set, `AUROC(klassificerare) − AUROC(ensemble)` must have a paired 95% confidence interval excluding zero **and** a point estimate `≥ +0.05`.

> *This criterion fails if* a model whose loss function **is** the task, with the same architecture, same sequences, and same sets, does not outperform the six-channel regressor. Then the objective was not the bottleneck.

The `+0.05` margin sits just above the conservative 80% power threshold `+0.0491` (independent predictions) and clearly above `+0.0347` at moderate correlation. The criterion is therefore testable at the `n` actually available — unlike `O1 Arm B` and `O3 vs_BRAIN_open`.

Why `+0.05` and not less: an improvement below `0.05` leaves AUROC below `0.83` and thus still below `O3`'s `0.85` requirement. A difference that cannot move the gate is not a path forward, however statistically significant it may be.

### `K2` — absolute level *(secondary)*

**Requirement:** out-of-fold `AUROC ≥ 0.85` with lower 95% bound `> 0.82`.

> *This criterion fails if* the classifier improves measurably yet still falls short of `O3`'s requirement. Then the objective is **one** bottleneck but not the only one, and a future oracle version needs more than a change of loss function.

At `AUROC = 0.85` and `n = 530/2,646`, `SE = 0.0108`, so the lower bound lands at `0.829`. The `> 0.82` requirement is therefore achievable right at `0.85` and not an impossibility of the sort `U3` turned out to be.

## 5. Interpretation, Fixed in Advance

| outcome | conclusion |
|---|---|
| `K1` and `K2` | The objective was the obstacle. A new oracle version with a separate classification head for `P21cSC` is justified, and `O3` may be retested in a **new** pre-registration. |
| `K1` but not `K2` | The objective is a bottleneck but not the only one. Architecture and sequence length remain confounded explanations and require a separate experiment. |
| neither `K1` nor `K2` | With an objective that **is** the task, the same data, and the same architecture, no improvement is achieved. This argues that `300 bp` of sequence does not carry the distinction — though architecture is not ruled out (Section 1). The next step is then not a new model but new data (`docs/experiment_som_saknas.md`). |

**This is not a retest of `O3`.** `orakel_300` remains `NO-GO` regardless of the outcome here. No candidate generation is started on any outcome (Project Rule 1). A positive `K1` is information about *where* the failure sits, not an approved oracle.

A negative outcome is a valid outcome (Project Rule 1), and a negative `K1` is the most informative of the three — it would point away from modeling and toward wet-lab data.
