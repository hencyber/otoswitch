# Pre-Registration: Does the Fine-Tuning Gain Generalize to Other Negative Classes?

> *English translation of the original Swedish pre-registration (original timestamped commit preserved in git history). No thresholds, numbers, or criteria were modified.*

Written 2026-12-02, **prior to** any run. Genome build **mm10**. `chr6` and `chr18` are **not**
touched — that is part of the point (Section 1).

---

## 1. Why This Specific Question, and Why Not the Test Set

`docs/mal_vs_komposition_resultat.md` showed that task-specific fine-tuning lifts `AUROC` from
`0.7819` to `0.8548` out-of-fold on the training chromosomes — above `O3`'s requirement. The
obvious temptation is to immediately test a fine-tuned model on `chr6`/`chr18`.

**That would be the wrong step, for two reasons.**

*First:* `chr6`/`chr18` has already carried the `AP1` evaluation and the `orakel_300` gate. A
third test erodes the set's status as independent, and that cost should not be paid for a model
whose properties we do not yet know.

*Second, and more importantly:* fine-tuning taught the model to separate `M_PERSIST` from
**GC-matched closed DNA**. That is one contrast. AP3's generator optimizes against the oracle and
systematically exploits whatever the oracle happened to learn — that is precisely what
`A2_SOX_SMUGGLING` showed when it found hidden `[0.65; 0.80)` hits beneath `D9a`'s ceiling. An
oracle that has only learned "open vs closed" is an openness detector, and a generator optimizing
against it will produce open sequences without maturation specificity.

The question that decides usability is therefore **not** whether the gain holds on new
chromosomes, but whether it holds against **negative classes other than the one it was trained
against**. That question can be answered entirely within the training chromosomes.

## 2. Setup

Arms `A` (frozen pre-trained ensemble) and `A′` (same weights fine-tuned on `M_PERSIST` vs
`K_slump`) are reconstructed exactly as in `mal_vs_komposition.py`: same folds, same seeds, same
steps, same augmentation. `A′` is fine-tuned **solely** against `K_slump` — none of the other
negative classes enters any training.

Both arms then score, out-of-fold, the same `530` positives against four negative classes:

| negative class | n | seen in fine-tuning | what it tests |
|---|---:|---|---|
| `K_slump` GC-matched closed | 2,646 | **yes** | reference: the gain already measured |
| **`M_TRANSIENT`** GC-matched, neonatally open / closed when mature | 483 | no | **the biologically decisive confound** |
| `K_blandad` dinucleotide-shuffled copies | 2,650 | no | is the gain arrangement or composition |
| `BRAIN_open` CNS-open windows | 36,375 | no | CNS exclusivity (`O3`'s fourth sub-requirement failed here) |

Negatives are assigned to folds by chromosome in the same way as positives; `K_blandad` inherits
its parent's fold. A sequence is always scored by a model that was not trained on its chromosome.

**Check:** the gain against `K_slump` must reproduce `+0.0729 ± 0.01`. If it does not, the
reconstruction is broken and nothing else in the run holds.

## 3. Resolution — Calculated Before the Thresholds

Hanley-McNeil `SE` at `AUROC ≈ 0.82`, `n_pos = 530`:

| negative class | n neg | `SE(AUROC)` | 80% power, `r = 0` | 80% power, `r = 0.8` |
|---|---:|---:|---:|---:|
| `K_slump` | 2,646 | 0.0116 | 0.0459 | 0.0205 |
| `M_TRANSIENT` | 483 | 0.0131 | 0.0520 | 0.0233 |
| `K_blandad` | 2,650 | 0.0116 | 0.0459 | 0.0205 |
| `BRAIN_open` | 36,375 | 0.0112 | 0.0445 | 0.0199 |

`A` and `A′` share body and pre-training, so the correlation between their predictions is high
(`A′` vs `B` was measured at `0.86`). The paired bootstrap handles the correlation itself; the
table indicates where the boundary lies in the two limiting cases.

## 4. Criteria

### `G1` — Does the Gain Hold Against the Biologically Decisive Confound? *(primary)*

**Requirement:** paired gain `AUROC(A′) − AUROC(A)` against `M_TRANSIENT` must have 95% CI
excluding zero **and** point estimate `≥ +0.0365`.

> *This criterion fails if* fine-tuning essentially taught the model to separate open from closed.
> `M_TRANSIENT` is **open** — in neonatal supporting cells — yet **closed upon maturation**. An
> openness detector gets no help there. Then the fine-tuned model is not a better oracle for AP3,
> however good it looks against closed DNA.

The threshold `+0.0365` is half of the measured gain against the trained class (`+0.0729`). The
rationale is not mathematical but practical: a gain that loses more than half its value the moment
the negative class is switched is by definition contrast-specific, and a generator optimizing
against such an oracle optimizes against the contrast, not against the biology.

At `r = 0.8`, the 80% power threshold lies at `0.0233`, i.e., below the threshold; at `r = 0`, at
`0.0520`, i.e., above. The criterion is therefore testable if the correlation is as high as the
measured `0.86`, and it will be reported explicitly if it turns out lower.

### `G2` — Does CNS Exclusivity Not Degrade *(secondary)*

**Requirement:** paired gain against `BRAIN_open` must have 95% CI excluding zero **positively**.

> *This criterion fails if* fine-tuning against closed DNA makes the model worse at distinguishing
> mature cochlear enhancers from CNS-open regions. That would be a direct threat to AP3's
> requirement of zero activity in CNS, and would mean the gain against `K_slump` was bought at the
> expense of exclusivity.

### `G3` — Arrangement or Composition *(descriptive, no threshold)*

The gain against `K_blandad` is reported with CI, without pass/fail. `K_blandad` preserves
dinucleotide composition while destroying order; a large gain there argues that fine-tuning
sharpened composition sensitivity rather than arrangement sensitivity. Declared descriptive
because no threshold can be biologically justified in advance.

## 5. Interpretation, Fixed in Advance

| `G1` | `G2` | conclusion |
|---|---|---|
| PASS | PASS | Fine-tuning learned something that generalizes across negative classes. **Then**, and only then, is a pre-registered test on `chr6`/`chr18` justified — with disclosure that it is the third use. |
| PASS | FAIL | The gain is real against the maturation confound but bought at the expense of CNS exclusivity. Unusable for AP3 without a separate CNS barrier. |
| FAIL | — | Fine-tuning is contrast-specific: an openness detector. `0.8548` is then not progress toward a design oracle, and the test set must **not** be spent on it. |

`orakel_300` remains **NO-GO** regardless of outcome. No candidate generation is started (Project
Rule 1). A negative `G1` is the most informative outcome: it would show that the path forward does
not go through further fine-tuning of the same oracle.

**One run.** Folds, seeds, steps, and thresholds are locked in code and committed prior to running.
