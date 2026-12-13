# QC: Is GSE224563 Coverage Suitable as a Training Target for Maturation?

**Result JSON:** `results/qc_mognadsmal_20261202-170013.json`


Written 2026-12-02. **Premise check, no criterion.** No threshold is tested, no verdict is
decided. Script: `scripts/qc_mognadsmal.py`. Training chromosomes only. mm10 verified from
the bigWig header (`chr1 = 195,471,971`).

The question: `pred_P21cSC` is currently trained against GSE150010's peak calls — `58` quantization levels,
`48.6%` of peaks at a single value, open in `21.9%` of windows. GSE224563 has continuous
coverage for supporting cells at P1, P8, and P21. **Can it replace the target?**

## 1. Outcome: No, Not for Accessibility

Spearman between the two replicates, `4,000` random windows from `train`:

| sample | all windows | **consensus windows only** | of which both replicates `> 0` |
|---|---:|---:|---:|
| `P1_SC_H3K4me1` | 0.7570 | 0.7143 | 2,993 / 4,000 |
| `P21_SC_H3K4me1` | 0.7564 | 0.7478 | 2,485 / 4,000 |
| `P1_SC_CUTAC` | 0.5446 | 0.5710 | 1,511 / 4,000 |
| **`P21_SC_CUTAC`** | **0.2546** | **0.2667** | **296 / 4,000** |

`P21_SC_CUTAC` is the exact sample the project needs: accessibility in **mature** cochlear
supporting cells. Its two replicates agree on rank order at `ρ = 0.27`, and only
`7.4%` of consensus windows have signal in both.

**This cannot be normalized away.** Spearman is rank-based and thus scale-invariant;
depth and library differences do not affect it. Restricting to windows where both
replicates have signal makes it even **worse** (`0.2185`), not better.

## 2. Independent Confirmation from Another Angle

`docs/tf_mogen_resultat.md` failed `T0_TSS_QC` on this exact sample:
**`P21SC_CUTAC` replicate `r = 0.4167 < 0.50`**, whereas the other five assays sat at
`0.8335–0.9731`. That measurement was made over promoters, this one over 300 bp windows, and both
point to the same sample. Two independent measurements, same conclusion.

## 3. What Does Hold — and Why It Does Not Save the Idea

`H3K4me1` is replicate-stable (`0.71–0.75`). However, its link to the project's existing metrics
points in the wrong direction:

| | vs `P21cSC` | vs `P1SC` |
|---|---:|---:|
| `P21_SC_H3K4me1` | +0.2148 | **+0.4020** |
| `P21_SC_CUTAC` | +0.4161 | +0.2948 |

`H3K4me1` at P21 correlates **better with the neonatal** ATAC signal than with the mature one.
This is expected for a priming mark — H3K4me1 marks enhancers that are poised or
previously active, not necessarily open now — but it makes it unsuitable as a target for a
*maturation-specific* accessibility model. The sample that has the right link (`CUTAC`, +0.4161)
is the one that does not hold together between replicates.

Moreover, raw coverage `log2(P21/P1)` has median `−7.69` in CUTAC, which is a
depth difference rather than a biological contrast. That could have been normalized away; the replicate noise
could not.

## 4. What This Means, and What It Does Not Mean

**Means:** the path "replace the target variable with continuous coverage" is closed for
accessibility at maturation, given currently available public data. This is not a modeling question that
a better loss function solves.

**Does not mean** that earlier results using GSE224563 fall. `O4_EXT_MOGNAD`
(`ρ = +0.1733`) and `B2_NGUYEN_RETENTION` (`log2(P21SC/P1SC) = +1.0262` vs `−0.6423`,
`p = 3.19e-52`) used **`H3K4me1`**, i.e., the replicate-stable mark. They stand.

**The cost not paid:** GSE224563 remains an independent validation set, because
it never became training data. The premise check took fifteen minutes; building a matrix, target, and
training against `P21_SC_CUTAC` would have taken days and produced a model trained on something whose
own replicates agree at `ρ = 0.22`.

## 5. Consequence

There is no remaining public dataset carrying maturation-specific **accessibility** in
cochlear supporting cells with sufficient replicate quality. This is the same conclusion that
`docs/experiment_som_saknas.md` reached from the literature side, now corroborated by our own
measurement on the files that actually exist.

The next step is therefore not a new model, but assembling the basis for someone who can perform
the measurement in the wet lab.
