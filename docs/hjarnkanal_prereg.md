# Pre-registration: Model with CNS Channel

> *English translation of the original Swedish pre-registration (original timestamped commit preserved in git history). No thresholds, numbers, or criteria were modified.*

**Written:** 2026-11-25, prior to measurement. **Committed before the first run.**

---

## 1. Why This, and Why It Is the AP3 Gate

The goal of the project is to regenerate hair cells. Rule 11 states the AP3 design logic:

> high activity in damaged adult supporting cells, active shut-off in hair cells via GFI1 repressor motifs,
> **zero activity in CNS and *stria vascularis***

**Our model cannot predict CNS.** It has four outputs — P1SC, P1HC, P21cSC, P21uSC. Opening the AP3 gate now would mean generating candidates that we cannot screen for the most dangerous failure mode: an enhancer that is active in the brain. An AAV delivered intracochlearly reaches the CNS, and CNS activity is not a design weakness — it is what stops a gene therapy.

The tool is otherwise ready. Three prerequisites have been tested and hold:

| prerequisite | metric |
|---|---|
| beats the best public model on the right cell types | +0.198 vs. AlphaGenome 2 |
| scores sequences outside known peaks | AUROC 0.9594 |
| follows an interpretable rule | SOX dependence +0.2572, 3.8× above background |

The fourth — **can it say no to the brain?** — is missing, and it is what makes AP3 defensible.

---

## 2. The Control Value, Self-Measured

ENCODE P0 mouse brain (`ENCSR310MLB` ATAC, `ENCSR094TTT` H3K27ac, mm10, sha256-verified), genome-normalized, self-measured:

| region | class | brain ATAC | brain H3K27ac |
|---|---|---|---|
| **Eh5** | 2 | **0.0000** | **0.0000** |
| **Eh7** | 2 | **0.0000** | **0.0000** |
| Eh3 | 1 | 0.0000 | 0.0000 |
| Eh1 | 1 | 1.1332 | 0.0000 |
| *Sox2 TSS (positive control)* | — | *1.8321* | *2.0611* |

The class 2 enhancers are **completely closed in P0 brain**. The positive control confirms that the zeros are real zeros and not a loading error — without it, "everything is zero" could have meant that I failed to parse the files.

That is the control value a brain channel must be able to reproduce.

---

## 3. What Changes in Training

**Not just an extra label.** The consensus set must also include **brain-open regions**, otherwise the model never sees a window that is open in brain and closed in cochlea — and cannot learn the difference. Merely attaching a brain column to the existing 505,637 cochlear windows would teach the model brain signal *conditioned on the region already being a cochlear peak*.

Changes:

1. `config.MEASURED` is extended with `BRAIN_P0_ATAC` (ENCFF198WWJ, ENCFF552XOK) and
   `BRAIN_P0_H3K27ac` (ENCFF676TSV, ENCFF792TCD).
2. The consensus set is rebuilt with brain peak summits included, using the same `PEAK_WIDTH = 1000` and
   `MIN_SIGNAL = 2.0`.
3. The model has **six** outputs instead of four.
4. **The chromosome split is unchanged:** chr6 and chr18 are held out, as in `008ab04`. They carry
   *Atoh1* and *Pou4f3* and must never be seen during training. Same seed, `20261122`.

The old model (`results/planb/model_best.pt`) is **not touched**. The new one is saved separately, so that all previously reported numbers remain reproducible.

---

## 4. Criteria

### C1 — the brain channel works

On held-out chr6/chr18, the model's predicted `BRAIN_P0_ATAC` must correlate with measured signal (Spearman ρ) and **beat all three control arms** with non-overlapping 95% CIs: naive mean activity, GC content, and permuted labels.

*This criterion fails if* the brain channel is no better than guessing the mean. Then CNS prediction is useless, and AP3 cannot screen for off-target activity. That would be a completely plausible outcome: the brain peaks come from a different lab, a different platform, and whole tissue rather than sorted cells.

### C2 — no degradation of what already works

The existing SC-vs-HC correlation on the reference set must lie **within** the previous bootstrap interval [0.3839, 0.4664] (from `planb_headtohead`).

*This criterion fails if* six outputs and a broader consensus set degrade the cell-type axis. Then we have bought CNS prediction at the expense of the project's only standing result, and the price is too high. In that case, the model must not replace the old one.

### C3 — the control value is reproduced

Both `Eh5` and `Eh7` must be predicted **brain-closed**: predicted `BRAIN_P0_ATAC` below the **25th percentile** of all windows in the test set, and predicted `log2(P1SC / BRAIN_P0_ATAC)` **> 0** at both.

*This criterion fails if* the model predicts brain activity at elements whose measured value is exactly zero. Then it cannot rule out CNS activity for a candidate, which is the entire point. The 25th percentile is set low deliberately — the requirement is that the model places them among the least brain-accessible windows, not that it hits exact zero, since a regression model on a log1p scale rarely does.

### Outcomes

- **CNS gate passed:** C1, C2, and C3 pass. The model can screen candidates for CNS off-target activity, and AP3's design logic can be executed in full. Then — and only then — is the stage-gate for AP3 genuinely passable.
- **Partial:** C1 and C3 pass but C2 fails → CNS prediction works but costs the cell-type axis. Two models are then used side by side, the old one for selectivity and the new one for off-target screening, and this must be stated in every report.
- **No-Go:** C1 or C3 fails → CNS cannot be predicted with these data. Then AP3 must not be opened, and the next step is to find cochlea-adjacent negative tissue instead of whole forebrain.

No thresholds are adjusted after the run.

---

## 5. What I Already Know

Flotoswitch trained an 8-channel `v2` and 12-channel `v3` with a brain channel and reports `P1SC_ATAC vs BRAIN_P0_ATAC` ensemble ρ = +0.5603 on chr6/chr18. **That is not a reference**: different architecture, different channels, pre-registration and results in the same commit, and their code now partially builds on ours (`docs/granskning_flotoswitch_v050.md`).

However, it means that **the expectation is that C1 passes**, and that should be stated. I have not trained any model with a brain channel and have not computed any correlation.

---

## 6. What This Does Not Solve

1. ***Stria vascularis* is missing.** Rule 11 requires zero activity there as well. We have no stria data, and as far as we know it has not been published as sorted ATAC. CNS is the half that can be done now.
2. **Whole forebrain is not the entire CNS.** ENCODE P0 forebrain is one tissue, not the whole brain.
3. **Damaged adult supporting cell is still missing.** The first clause of Rule 11. We have P21cSC/P21uSC, not an injury model.
4. **No MPRA.** The model can screen, not validate.

## 7. Reporting

JSON to `results/`: ρ with CI for all six channels and three control arms, C1–C3 with outcomes, C2's comparison against [0.3839, 0.4664], predicted values at Eh1/Eh3/Eh5/Eh7, number of windows per split, sha256 for matrix and model weights, genome build, git commit, timestamp. Plus `docs/hjarnkanal_resultat.md`.
