# Results: Fine-Tuning Is Contrast-Specific — and Destroys the Decisive Distinction

Pre-registration `7328a9a` (`docs/generalisering_prereg.md`), script committed `176317f` prior to
execution, result `results/generalisering_20261202-164748.json`. Genome build mm10.
**`chr6`/`chr18` were not touched**, which was the entire point.

## 1. Outcome

`A` = frozen pre-trained ensemble. `A′` = same weights fine-tuned on `M_PERSIST` vs `K_slump`, and
nothing else. Both score `pred_P21cSC`, out-of-fold, on the same `530` positives.

| negative class | seen in fine-tuning | `A` frozen | `A′` | **gain** | 95% CI | r |
|---|---|---:|---:|---:|---|---:|
| `K_slump` GC-matched closed | **yes** | 0.7819 | 0.8548 | **+0.0728** | [+0.0543; +0.0921] | 0.586 |
| **`M_TRANSIENT`** neonatally open, closed when mature | no | 0.6856 | **0.5063** | **−0.1793** | [−0.2147; −0.1451] | 0.452 |
| `K_blandad` dinucleotide-shuffled | no | 0.8084 | 0.8142 | +0.0058 | [−0.0139; +0.0248] | 0.619 |
| `BRAIN_open` CNS-open | no | **0.2644** | 0.6683 | +0.4039 | [+0.3836; +0.4235] | 0.231 |

**Reconstruction check:** the gain against `K_slump` was `+0.0728` vs expected `+0.0729`
(tolerance `0.01`). The setup thus reproduces the earlier measurement exactly, so the comparisons
below rest on the same model.

| criterion | requirement | outcome | status |
|---|---|---|---|
| `G1` holds against `M_TRANSIENT` | `≥ +0.0365`, CI excludes zero | **`−0.1793`** [−0.2147; −0.1451] | **FAIL** |
| `G2` CNS exclusivity not worse | CI excludes zero positively | `+0.4039` [+0.3836; +0.4235] | **PASS** |
| `G3` arrangement vs composition | descriptive | `+0.0058` [−0.0139; +0.0248] | — |

## 2. `G1` Failed Worse Than the Failure Scenario Predicted

The pre-registration anticipated that the gain might **fail to appear** against `M_TRANSIENT`. It
did not fail to appear — it **inverted**. The frozen model separates mature persistent from
neonatally transient enhancers at `AUROC = 0.6856`. After fine-tuning, the same capability is
`0.5063`, i.e., a coin flip.

That is the only distinction that matters for the project. `M_TRANSIENT` sequences **are** open —
in neonatal supporting cells — yet closed upon maturation. That is precisely the confound a design
oracle must resolve, and fine-tuning erased the ability to make it.

At the same time, fine-tuning adds nothing against dinucleotide-shuffled copies (`+0.0058`, CI
includes zero). The gain against `K_slump` is therefore neither arrangement sensitivity nor
maturation specificity. It lies along a coarser axis — "sequence resembling open chromatin" vs
"closed genomic background" — and that axis drowned out the maturation axis.

**`0.8548` was not progress toward a design oracle.** It was a better openness detector.

## 3. A New Finding About the Frozen Model: `AUROC = 0.2644` Against CNS

The frozen six-channel model ranks `BRAIN_open` windows **higher** on `pred_P21cSC` than genuine
mature cochlear enhancers, in `73.6%` of pairs. That is not a weakness — it is the wrong direction.

**This does not contradict `O3`'s fourth sub-requirement** (`AUROC = 0.6343` on test), and the two
numbers must not be pitted against each other: `O3` measured the contrast
`log2((pred_P21cSC + 0.01) / (pred_BRAIN_P0_ATAC + 0.01))`, whereas the table above measures
`pred_P21cSC` alone. Different statistics on different sets. That the `BRAIN` channel rescues the
ranking, however, means that the `P21cSC` channel **on its own** carries no CNS exclusivity at
all — and a generator optimizing a function of `pred_P21cSC` must therefore carry an explicit CNS
barrier rather than relying on the channel.

Fine-tuning lifted that number to `0.6683` (`G2` PASS), but from a starting point worse than
chance.

## 4. What This Saved

Section 5 of the pre-registration stated in advance: on `G1` FAIL, the test set must **not** be
spent. That is now the binding consequence.

Had the next step instead been the obvious one — testing the fine-tuned model on `chr6`/`chr18` —
we would very likely have obtained a number near or above `0.85` on the `K_slump` contrast, called
it progress, and expended the third use of the held-out set on a model that is **worse** on the
project's actual question. That false conclusion cost nothing, because the cheaper question was
asked first.

## 5. What Is Now Known

- Fine-tuning against closed DNA yields `+0.073` on the trained contrast, `+0.006` against
  shuffled copies, and `−0.179` on the maturation confound. The gain is contrast-specific.
- The frozen model's `pred_P21cSC` carries **negative** CNS exclusivity (`0.2644`), which is only
  masked by the `BRAIN` channel in `O3`'s contrast metric.
- Against `M_TRANSIENT`, the frozen model is **better** (`0.6856`) than the fine-tuned one
  (`0.5063`). This is the first time a measurement in the project argues that **less** training on
  an adjacent task is better.
- `orakel_300` remains `NO-GO`. No candidate generation is started (Project Rule 1).

**The path forward does not go through further fine-tuning of this oracle.** Every attempt to lift
`K_slump` separation has so far cost maturation specificity. What is missing is not a better loss
function or more negatives, but measurement data distinguishing mature from neonatal states in the
same cell type — which is precisely what `docs/experiment_som_saknas.md` specifies.
