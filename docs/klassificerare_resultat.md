# Results: The Classifier Experiment — Both Criteria Failed, and the Interpretation Does Not Hold

Pre-registration `1d5aea5` (`docs/klassificerare_prereg.md`), script committed `82fccfb` before the run, result `results/klassificerare_20261202-161342.json`. Genome build mm10. `chr6`/`chr18` untouched.

## 1. Outcome

| arm | n pos/neg | AUROC | 95% CI |
|---|---:|---:|---|
| **classifier** (out-of-fold, 4 chromosome-held folds) | 530/2,646 | **0.6947** | [0.6703, 0.7181] |
| ensemble `pred_P21cSC` (same windows) | 530/2,646 | 0.7819 | — |
| **paired difference** | | **−0.0873** | **[−0.1136, −0.0610]** |

| criterion | requirement | outcome | status |
|---|---|---|---|
| `K1` paired improvement | `≥ +0.05` and CI excludes zero | `−0.0873` [−0.1136, −0.0610] | **FAIL** |
| `K2` absolute level | `AUROC ≥ 0.85`, lower CI `> 0.82` | `0.6947` [0.6703, …] | **FAIL** |

The classifier thus became **worse** than the six-channel regressor, and the difference is unambiguous in that direction.

Control arms:

| control | AUROC | expected | |
|---|---:|---|---|
| GC alone | 0.5008 | ≈ 0.50 | ✓ matching holds |
| permuted labels | 0.5050 | ≈ 0.50 | ✓ |
| **dinucleotide-shuffled sequence** | **0.5792** | should drop toward 0.50 | **✗ does not** |

`val` (confirmation, not a criterion, `n = 64/320`): `AUROC = 0.7034`.

## 2. The Pre-registered Interpretation Does Not Hold — and That Is My Fault

Section 5 of the pre-registration states that a failure on both `K1` and `K2` *"argues that 300 bp of sequence does not carry the distinction."* **That conclusion does not follow**, and I wrote the pre-registration the same day.

The comparison is not fair. The ensemble was trained on **199,956** windows (`results/orakel_300/seed20261122/training_history.json`). The classifier was trained on `≈ 2,400` windows per fold — a factor of **84**. That a model with 84 times less training data performs worse is not a verdict on the objective. It is a verdict on training-set size.

The pre-registration locked architecture, datasets, folds, and thresholds, but **not the training budget**, and the comparison arm therefore had an advantage unrelated to the question being asked.

This is the same error type documented eleven times earlier in the project, and the fourth where the flaw is *a comparison whose two arms differ in more than what is being tested*. The fact that this lesson had been written down in `docs/avgorbarhet_resultat.md` that same morning did not prevent it. The missing routine was simple: **list everything that differs between the arms, not just what is intended to differ.**

`K1` and `K2` stand as **FAIL**. They were tested as written, and are not renamed. What falls away is the interpretation, not the outcome.

## 3. What Does Stand

**The signal is predominantly compositional, not grammatical.** The classifier reaches `AUROC = 0.5792` on dinucleotide-shuffled sequences. An exact dinucleotide shuffle preserves dinucleotide composition while destroying all order. Because GC alone sits at `0.5008`, the discriminating information is essentially k-mer composition beyond GC — not motif arrangement.

That claim is **not** sensitive to the training budget: it is an internal comparison within the same model, on the same sequences. Out of the classifier's `0.6947`, `0.5792` resides in composition.

This aligns with `B1_MOTIV_SIGNATUR` in `ap3_v3_audit_resultat.md`, which found that the difference between persistent and transient cores is carried by 6-mer frequencies (`AGGTCA`, `GACTCA`). Frequencies, not syntax.

## 4. The Experiment That Actually Separates the Objective from the Rest

The right design holds **pretraining identical** and changes only the objective:

- **Arm 1:** the pretrained six-channel `SmallCNN300`, frozen, scored on `pred_P21cSC` — exactly as in this run.
- **Arm 2:** **the same pretrained weights**, with a new single-channel head fine-tuned on the same discrimination, out-of-fold on the same folds.

Both arms have then seen the same 199,956 windows. The only remaining difference is the objective, which was the whole question. The difference from this run is not "add more n until it flips" — it is removing a confound that makes the outcome uninterpretable, and criteria `K1`/`K2` remain failed regardless of what that run yields.

That experiment requires a **new** pre-registration in which the list of everything that differs between the arms is written out explicitly: pretraining, training set, architecture, augmentation, number of epochs, learning rate — and only the objective may differ.
