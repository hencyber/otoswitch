# Pre-registration: Does the Model's SC Selectivity Depend on SOX Motifs?

> *English translation of the original Swedish pre-registration (original timestamped commit preserved in git history). No thresholds, numbers, or criteria were modified.*

**Written:** 2026-11-25, prior to measurement. **Committed before the first run.**

---

## 1. Why This Is the Next Step Toward the Goal

The goal is to regenerate hair cells via a synthetic enhancer that is active in damaged adult supporting cells and shut off in hair cells.

Two prerequisites are now met:

- **The model beats AlphaGenome 2** on cochlear cell-type specificity (+0.198, validated in another lab)
- **The model separates open from closed** at AUROC 0.9594 despite never having been trained on a closed region (`docs/bakgrundstest_resultat.md`)

A third is missing, and it is decisive: **do we know what the model's SC selectivity depends on?**

The literature says SOX. PNAS 2024 reports SOX as the top-ranked motif in mouse class 2 peaks (Sox3 p = 1e-631) and SOX motifs in over 60% of them. We have verified SOX2 enrichment ourselves in our class 2 set: 37.6% vs. background 28.9%, p = 0.001.

**Yet we have never asked whether our model's prediction depends on those motifs.** That is the difference between a model being accurate and being usable for design. If the prediction depends on something else — GC content, repetitive structure, positional artifacts — every design round would be guessing against an unknown rule, and candidates would be unexplainable.

This test must therefore come before any design, not after.

---

## 2. The Design

**Regions.** The four *Atoh1* enhancers for which we have independently measured polarity:

| element | class | ATOH1 CUT&RUN | log2(P1SC/P1HC) H3K27ac |
|---|---|---|---|
| Eh5 | 2 | 0.0 | **+3.55** |
| Eh7 | 2 | 0.0 | **+4.14** |
| Eh1 | 1 | 43.2 | −4.09 |
| Eh3 | 1 | 67.4 | −8.84 |

Class 2 is SC-selective, class 1 HC-selective. This provides a built-in polarity control: SOX dependence should appear where SC selectivity exists, not where it is reversed.

**Metric.** The model's `log2(P1SC/P1HC)` on the sequence, via `metrics.log_ratio` as in the reference runs. The change upon perturbation is what is measured.

**Perturbations.**

1. **ΔSOX** — every hit for SOX2 `MA0143.5` (log-odds ≥ 80% of max, both strands) is replaced with a dinucleotide-preserving random sequence.
2. **Δslump** — the exact same number of bases are replaced, at random positions outside the SOX hits, using the same method. **This is the null.**
3. **Dinucleotide shuffle** — the entire sequence is shuffled preserving dinucleotide frequency. Floor.

**The null is what makes the test meaningful.** Disrupting bases in a sequence almost always lowers a model's score. The question is not whether ΔSOX lowers the score, but whether it lowers it **more than disrupting the same number of bases elsewhere**. Δslump is therefore run 200 times per element, at different positions, providing a distribution to compare against.

---

## 3. Criteria

### S1 — SOX dependence at class 2

For both `Eh5` and `Eh7`, ΔSOX must lower `log2(P1SC/P1HC)` by more than the **95th percentile** of the Δslump distribution (200 draws, matched number of bases).

*This criterion fails if* ΔSOX lowers the score about as much as random disruption of the same number of bases. Then the model's SC selectivity is not SOX-driven, and the validated motif enrichment in our class 2 set says nothing about what the model actually reads. Design rules built on SOX would then be rules the model does not follow — and candidates that look good in the model would be good for the wrong reasons.

### S2 — polarity: weaker dependence at class 1

At `Eh1` and `Eh3`, the ΔSOX effect must be **smaller** than at Eh5/Eh7, measured as percentile in each element's own Δslump distribution.

*This criterion fails if* SOX ablation hits just as hard at the ATOH1-bound hair-cell enhancers. Then the effect is not tied to SC selectivity but is a generic sensitivity to SOX-like sequence wherever it occurs. Control criterion, not hypothesis.

### S3 — the floor works

Dinucleotide shuffling must lower `log2(P1SC/P1HC)` at least as much as ΔSOX at Eh5 and Eh7.

*This criterion fails if* a completely shuffled sequence retains its SC selectivity. Then the model reads base composition rather than sequence order, and no motif-based reasoning is meaningful. That would be the same verdict as if the background test had failed on the GC arm.

### Outcomes

- **Design rule holds:** S1, S2, and S3 pass. The model's SC selectivity is SOX-driven and polarized like the biology. Design can build on SOX grammar, and candidates become explainable.
- **Partial:** S1 passes but S2 fails → dependence exists but is not selective. Design can proceed but cannot be justified by class 2 specificity.
- **No-Go for motif-based design:** S1 fails → the model reads something other than SOX. That must then be identified before design, e.g., via positional mutagenesis, and no SOX-based rule may be used.

No thresholds are adjusted after the run.

---

## 4. What I Already Know

Flotoswitch reports that SOX2 ablation in their candidate lowered predicted P1SC from 3.4833 to 0.3891 — i.e., strong dependence. **However, that concerns their `SmallCNN v2/v3`, their engineered sequence, and their code now partially builds on ours** (see `docs/granskning_flotoswitch_v050.md`). It is not a reference, and it does not test our model on real enhancers.

I have not run any ablation, on any sequence, with our model.

**The expectation is that S1 passes.** That should be stated, and it is why S2 and S3 exist: a positive S1 without polarity and without a floor would mean nothing.

---

## 5. What the Test Does Not Decide

1. **It tests the model, not the biology.** SOX dependence in the model means the model learned to read SOX — not that SOX is necessary in the cell. The latter has been shown in zebrafish for `eh7` (PNAS 2024, mutation of all SOX sites abolished GFP expression), but not by us.
2. **It does not test whether a designed sequence works.** That requires an MPRA or reporter, which does not exist. The test decides whether design can rest on an **explainable** rule, not whether the rule is sufficient.
3. **One motif, one matrix.** SOX2 `MA0143.5`. The paper's top-ranked motif is Sox3, which we do not have locally. The SOX family shares a core motif (`CCWTTGT`), but a family-wide ablation would be stronger.
4. **One model, one seed.** `model_best.pt`. Seed variance on this metric is unmeasured.

## 6. Reporting

JSON to `results/`: per element and perturbation — change in log2(P1SC/P1HC), number of replaced bases, percentile in Δslump distribution, number of SOX hits; S1–S3 with outcomes; sha256 for model weights and motif matrix; genome build; git commit; timestamp. Plus `docs/motivberoende_resultat.md`.

---

# Addendum 2026-11-25: The Original Design Is Not Evaluable

The pre-registered design above — ablation on four individual enhancers — **cannot decide the question**, which was discovered on the first run.

## Why

SOX2 hits per element, 1 kb centered, `MA0143.5` at 80% of maximum score:

| element | SOX2 hits |
|---|---|
| Eh5 | **1** |
| Eh7 | **0** |
| Eh1 | 0 |
| Eh3 | 1 |

**You cannot ablate a motif that is not there.** At Eh7, ΔSOX is identical to WT by construction, and the 0% percentile is an artifact of that — not a verdict on the model.

The first run therefore gave `NO-GO FOR MOTIVBASERAD DESIGN`. **That outcome is invalid** and is reported as *not evaluable*, just as the distinction between missing and failed criteria is built into `criteria.verdict()` as of today.

The cause is statistical, not biological: a sample of 600 class 2 peaks gives **0.64 SOX2 hits per peak** on average, and 46.2% have at least one. Picking four elements and expecting ablatable motifs in all of them was therefore a design error. The earlier SOX2 enrichment (37.6% vs. 28.9%, p = 0.001) could be measured precisely because it aggregated across 4,378 peaks.

## Amended Design

**The unit of analysis changes from individual element to the full set.** Thresholds are unchanged.

**Set A:** class 2-like peaks with ≥ 1 SOX2 hit (approx. 2,021 of 4,378).
**Set B:** caliber-matched non-class-2 peaks with ≥ 1 SOX2 hit — polarity control.

**Paired design.** For each peak, two reductions in `log2(P1SC/P1HC)` are computed:

- `d_sox` — all SOX2 hits replaced with dinucleotide-preserving random sequence
- `d_rand` — the same number of spans of identical length replaced, at positions **outside** the hits

Each peak is thus its own control, which is stronger than comparing two distributions.

### Amended Criteria

**S1′** — median of `d_sox − d_rand` across Set A must be **> 0**, with 95% bootstrap CI (1,000 resamples) **excluding zero**.

*Fails if* SOX ablation lowers the score by the same amount as disrupting the same number of bases elsewhere. Then the model does not read SOX, and SOX-based design rules are rules the model does not follow.

**S2′** — median of `d_sox − d_rand` must be **larger in Set A than in Set B**.

*Fails if* the effect is equally large in non-SC-selective peaks. Then sensitivity to SOX sequence is generic and not tied to the selectivity design intends to exploit.

**S3′** — unchanged: dinucleotide shuffling must lower at least as much as ΔSOX in Set A (median).

*Fails if* a completely shuffled sequence retains its selectivity — then the model reads base composition, not order.

### Outcomes

Same three as above: design rule holds / partial / No-Go. **No threshold is changed** — only the unit, from four elements to ~2,000 peaks, for a documented reason.

The four canonical elements are still reported, but as **illustration**, not as a test.
