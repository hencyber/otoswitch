# Diagnosis: Is the `K_slump` Separation a Ceiling or Overfitting?

**Result JSON:** `results/diagnos_kslump_20261202-160305.json`

Written 2026-12-02. **Diagnosis, not criterion.** No threshold is tested, no outcome is changed, no
pre-registration is required: `orakel_300` remains `NO-GO`. The purpose is to know *what* to fix
before anything is pre-registered. Pre-registering an intervention without knowing the mechanism
would be guessing.

Script: `scripts/diagnos_kslump.py`. chr6 and chr18 are not touched — the test figure is read from
the already-saved `results/orakel_300_eval_20261202-150245.json`.

## Setup

Same set construction as `O3` (`select_m_persist_test` + GC-matched `match_by_gc`, `5:1`, GC
caliper `±0.02`, distal `> 2 kb` from TSS), mirrored on `train` and `val`. Same three seeds, same
`cuda`, same `pred_P21cSC` channel.

Three points give the answer. If the model performs far better on windows it has **seen**, it is
overfitting, and the remedy is regularization or more data. If all three lie close together, it is
a ceiling, and regularization will not help.

## Outcome

| set | n pos/neg | AUROC | 95% CI (Hanley-McNeil) |
|---|---:|---:|---|
| **`train`** — the model has seen these | 530/2,646 | **0.7819** | [0.758; **0.806**] |
| `val` — unseen, never entered the gate | 64/320 | 0.7519 | [0.679; 0.824] |
| `test` — chr6/chr18, the measured outcome | 46/230 | 0.7474 | [0.661; 0.833] |

Range: **`0.0345`**. Per seed on `train`: `0.8015` / `0.7525` / `0.7515`.

Both controls behave as expected:

- **GC alone:** `0.5008` (train) and `0.5000` (val). GC matching works — the separation cannot come
  from base composition.
- **Measured `P21cSC`:** `1.0000` in both. The sets are the intended ones, by construction. This
  says nothing about the model, only that we are measuring the right thing.

## Conclusion

> **The model does not reach `0.85` even on the sequences it was trained on.**

> **CORRECTION 2026-12-02** (`docs/mal_vs_komposition_resultat.md` Section 3): the wording above is
> misleading and the "ceiling" conclusion was too broad. The model had seen these windows **with a
> regression objective**, but was never trained on *this discrimination*. When the same pre-trained
> weights are fine-tuned on the task, AUROC rises to **`0.8548`** — above `0.85`. The ceiling was
> therefore a property of the **frozen** model, not of the architecture and not of the sequence.
> The list "what this rules out" below therefore does not hold as written: it ruled out
> interventions on the wrong grounds. What the measurement actually showed remains — the gap
> between seen and unseen is small, so there is no overfitting.

The train arm's upper confidence bound is `0.806`, i.e., below the requirement. With `n = 530`,
that point is well resolved (`SE = 0.0124`); the `0.85` requirement lies `5.5` standard errors
above the measured value. The gap between seen and unseen is `0.0345` — smaller than the `val`
arm's own half-confidence-interval.

It is **not** overfitting. It is a ceiling.

### What This Rules Out

The following interventions cannot lift a ceiling that already applies on the training data, and
therefore should not be done:

- stronger regularization, earlier stopping, smaller model
- more GC-matched negatives of the same kind
- larger random-window pool (`Arm B`'s `≈ 126,000` windows per `avgorbarhet_resultat.md`)
- more seeds in the ensemble

### What Remains, and How to Distinguish Them

Three explanations remain, and they are **not** interchangeable guesses — they can be distinguished
by measurement:

1. **The architecture.** `SmallCNN300` lacks the capacity to represent the distinction.
2. **The target variable.** `P21cSC` is the sparsest channel in the 300 bp matrix: open in only
   `21.9%` of valid training windows, yet with median `3.163` among open windows vs `1.178` for
   `P1SC`. A regression loss across six channels is then dominated by zeros, and the channel learns
   near-zero everywhere.
3. **The sequence.** `300 bp` simply does not carry the distinction.

**Next experiment distinguishing (1)+(2) from (3):** train a dedicated binary classifier directly on
this discrimination (`M_PERSIST` vs GC-matched closed, `train` only), and measure on `val`. If it
clearly beats `0.78`, the obstacle is the target variable or the six-task architecture, not the
sequence — and then there is a path forward. If it does not reach that either, with the same input
and an objective that is literally the task, then the `300 bp` sequence itself is insufficient, and
no oracle architecture saves AP3 without new data (`docs/experiment_som_saknas.md`).

That experiment must be pre-registered before it is run, with resolution calculated in advance per
`docs/avgorbarhet_resultat.md` Section 4.
