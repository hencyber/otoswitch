# Results: The Objective Was Not the Bottleneck — Fine-Tuning Was

**Result JSON:** `results/mal_vs_komposition_20261202-163035.json`

Pre-registration `d9a6a82` (`docs/mal_vs_komposition_prereg.md`), script committed `bd49288` and `9beb961` before the run, result `results/mal_vs_komposition_20261202-163022.json`. Genome build mm10. `chr6`/`chr18` **untouched**.

## 1. Outcome

All out-of-fold across `530` positives and `2,646` GC-matched negatives on `train`, `4` chromosome-held folds.

| arm | pretraining | task windows | objective | AUROC | 95% CI |
|---|---:|---:|---|---:|---|
| `A` frozen ensemble | 199,956 | 0 | regression | 0.7819 | [0.7610, 0.8016] |
| **`A′` fine-tuned** | 199,956 | ≈2,400 | **regression** | **0.8548** | [0.8367, 0.8716] |
| **`B` fine-tuned** | 199,956 | ≈2,400 | **binary** | **0.8548** | [0.8363, 0.8716] |
| `C` k-mer | 0 | ≈2,400 | binary | 0.7448 | [0.7220, 0.7671] |
| `D` from scratch | 0 | ≈2,400 | binary | 0.6947 | — |

| criterion | requirement | outcome | status |
|---|---|---|---|
| `T1` was objective the bottleneck | `B − A′ ≥ +0.05`, CI excludes zero | **`−0.0000`** [−0.0083, +0.0086] | **FAIL** |
| `T2` deep beats k-mer | `≥ +0.05`, CI excludes zero | **`+0.1100`** [+0.0864, +0.1326] | **PASS** |

Controls: GC `0.5008`, permuted labels `0.5225`, k-mer on dinucleotide-shuffled sequence `0.5491`.

## 2. `T1`: The Objective Makes Literally Zero Difference — and That Is Verified, Not Assumed

A difference of `−0.0000` is precisely the kind of number that usually means two arms accidentally became the same model. That was checked (Rule 12) by rerunning fold 0 with a single seed and comparing the score vectors:

| | A′ | B |
|---|---|---|
| score range | `−0.4507` … `3.9949` | `−10.5683` … `14.5814` |
| identical values | no | |
| Spearman between arms | **0.8577** | |
| AUROC on fold | 0.8136 | 0.8122 |

The models are thus genuinely different — different scales, different internal rankings (`ρ = 0.86`) — yet they **rank equally well**. With the same pretraining, same windows, same steps, and same augmentation, switching from six-channel regression to a binary objective adds nothing.

The hypothesis that `P21cSC` channel sparsity (open in `21.9%` of windows) was holding down separation therefore receives **no support**.

## 3. What Neither Criterion Targeted, and What Matters Most

**Fine-tuning lifted `0.7819` → `0.8548`.** That is `+0.0729`, with both objectives, and it sits above `O3`'s `0.85` requirement.

My earlier diagnosis (`docs/diagnos_kslump_resultat.md`) called `0.78` a **ceiling** and ruled out a series of actions on that basis. That conclusion was too broad, and the phrasing *"the model does not reach 0.85 even on the sequences it was trained on"* was misleading: the model had seen those windows **with a regression objective**, but had never been trained on *this discrimination*. The ceiling was a property of the **frozen** pretrained model, not of the architecture and not of the sequence. The correction has been added to that document.

What remains standing from that diagnosis is what it actually measured: the gap between seen and unseen was small (`train` `0.7819`, `val` `0.7519`, `test` `0.7474`), i.e., no overfitting.

## 4. What `0.8548` Does **Not** Mean

> **This is not a passed `O3`.** `orakel_300` remains `NO-GO`.

`0.8548` is out-of-fold on the **training chromosomes**. The fine-tuned model has never been evaluated on `chr6`/`chr18`. Nothing here supports that the number holds there.

The project's own measurement shows it cannot be assumed to do so: the frozen model dropped from `0.7819` on train to `0.7474` on test, a drop of `0.0345`. An equally large drop from `0.8548` lands at `≈ 0.82` — below the requirement. That is an **illustration of uncertainty, not a prediction**: the drop could be larger or smaller, and the only way to know is to measure.

## 5. Test-Set Budget

`chr6`/`chr18` have now carried the `AP1` evaluation and the `orakel_300` gate. Every new test there erodes the set's status as independent. A future evaluation of a fine-tuned model is possible, but must disclose that it is the third time the same held-out chromosomes are used, and pre-register how that is weighed. This is not a formality: a held-out set tested enough times is no longer held out.

## 6. What Is Now Known, and What Is Not

**Known:**
- The objective is not the bottleneck (`T1`, verified that the arms differ).
- The sequence carries more than k-mer composition: `+0.1100` [+0.0864, +0.1326] (`T2`). Out of the k-mer arm's `0.7448`, `0.5491` lies in pure dinucleotide composition.
- Task-specific fine-tuning lifts separation by `+0.0729` on the training chromosomes, independent of objective.
- Pretraining matters greatly: `D` (from scratch, `0.6947`) vs. `B` (pretrained + fine-tuned, `0.8548`) is `+0.16` on the same windows and same task data.

**Not known:**
- Whether fine-tuning generalizes to `chr6`/`chr18`.
- Whether architecture or sequence length limits anything, since the ceiling turned out to be freezing rather than either of them.
