# Results: Genome-Wide Class 2 Definition

**Result JSON:** `results/klass2_genomtackande_20261124-104308.json`

**Pre-registration:** `docs/klass2_genomtackande_prereg.md`, commit `ef05308`.
**Run:** 2026-11-23, **recomputed 2026-11-24** after code audit.
**Outcome: NO-GO.** M1 fails — and in the opposite direction to the hypothesis.

> **Recomputation changed no conclusions.** Two bugs fixed (see
> `docs/granskning_20261124.md`): the peak set moves from 4,567 to **4,378**, the M1 difference
> from −0.262 to **−0.248**, SOX2 enrichment from 35.3/26.3% to **37.6/28.9%**
> (p = 0.0010). V1, V2, V3 pass; M1, M2 fail; M3 passes. The figures below are from the
> initial run.

---

## Summary

All three validation gates pass. The peak set **is** the right set: 4,567 class 2-like peaks, Eh5 and Eh7 in, Eh1 and Eh3 out, and the SOX2 motif enriched at 35.3% vs. background 26.3% (p = 0.001) — compare the paper's 42.98% for Sox2 consensus.

And on a set validated against the published biology, the maturation claim fails. Class 2-like peaks lose **less** H3K4me1 between P1 and P6 than matched background: median **+0.443** vs. **+0.705**. The difference goes in the wrong direction, −0.262 log2 units.

With n = 4,567 instead of Part 1's n = 2, this is no longer a question of statistical power.

---

## Outcome Against Pre-registration

| criterion | requirement | measured | outcome |
|---|---|---|---|
| **V1** Eh5, Eh7 included | both | both in | PASS |
| **V2** Eh1, Eh3 excluded | both | both out | PASS |
| **V3** SOX2 enriched | p < 0.01 | 35.3% vs. 26.3%, **+9.0 pp**, p = 0.0010 | PASS |
| **M1** above matched background | difference > 0, p < 0.01 | **−0.262**, p = 1.0000 | **FAIL** |
| **M2** difference ≥ 0.5 | ≥ 0.5 | −0.262 | **FAIL** |
| **M3** gene association carries | difference > 0, p < 0.01 | +0.106, p = 0.0010 | PASS |

**Go/No-Go:** M1 fails → **NO-GO**.

---

## The Set

| quantity | value |
|---|---|
| class 2-like peaks | **4,567** (paper's 6,208; ratio 0.74) |
| control set > 500 kb from S4D TSS | 21,085 |
| caliber-matched background | 4,212 |
| S4D genes | 1,142 |
| floor (median P1SC peak signal, n = 174,930) | 0.674 |

**Matching held this time.** The class 2 set's P1SC-H3K4me1 median is 1.2215, background's is 1.2601 — 3% apart. In Part 1 the corresponding gap was 5–6×, which was the flaw that rendered K2 uninterpretable. Caliber matching was done properly from the start here because that lesson was in place.

---

## V3 Is What Makes the Outcome Worth Something

Without V3 this would merely be a measurement on a self-defined peak set, and a negative outcome could have been dismissed as "wrong set." V3 closes that escape route.

The SOX2 motif (JASPAR `MA0143.5`, log-odds ≥ 80% of max, both strands, mm10) is present in **35.3%** (1,610/4,567) of class 2-like peaks vs. **26.3%** (1,106/4,212) in matched background. The paper reports Sox2 consensus in 42.98% and Sox3 consensus in 65.08% of its 6,208 peaks, and SOX as the top-ranked motif.

Our 35.3% vs. their 42.98% — with a different peak definition, a different motif scanner, and a PWM instead of HOMER consensus — is close. The set captures the same trans-code.

Together with V1 and V2 (the canonical class 2 enhancers in, the ATOH1-bound class 1 enhancers out), the set is as well validated as it can be without DiffBind.

---

## M1: Wrong Direction, Not Merely Absent Effect

This is not "no difference." It is a difference in the opposite direction.

| set | n | median log2(P1SC/P6SC) |
|---|---|---|
| class 2-like | 4,567 | **+0.443** |
| caliber-matched background (non-SC-selective P1SC peaks) | 4,212 | **+0.705** |
| distal SC-selective (> 500 kb from S4D) | 21,085 | +0.338 |

Class 2-like peaks are thus **more stable** across P1 → P6 than matched peaks open in both supporting cells and hair cells. By P21c the difference disappears altogether (−0.060, p = 0.979).

M3 passes formally — class 2-like peaks decline more than *distal* SC-selective peaks — but the difference is +0.106 log2 units. At n = 4,567 such differences become significant without being large. That is precisely why M2 was written in, and M2 fails.

---

## What This Means, and What It Does Not Mean

**It does not contradict the paper.** The paper's 82.5% refers to **ATAC accessibility** between P1 and P6. We measure **H3K4me1**, because P6 SC ATAC does not exist — which we verified across all 81 samples in GSE150010 and its three subseries. These are two different marks and two different claims.

What the result does is close one specific path: **H3K4me1 at class 2-like peaks is not the metric that shows decommissioning.** The priming mark declines broadly in supporting cells during maturation — Part 1 showed 64% of all P1SC peaks around these genes — and class 2-like peaks decline slower than average, not faster.

This is consistent with Part 1, where Eh5 landed at the 46th–71st percentile of its background. Two analyses with completely different n point in the same direction.

**And it is consistent with the paper in a way worth noting:** if class 2 enhancers retain their H3K4me1 priming while accessibility closes, that is precisely a two-step model — priming retained, accessibility and acetylation lost. Tao et al. describe decommissioning as two-step. Our result is an argument that H3K4me1 is not the step that closes.

That is a hypothesis, not a finding. It cannot be tested with what we have: **H3K27ac exists only for P1SC and P1HC in GSE150010, not for P6 or P21.**

---

## Limitations

1. **Wrong mark for the question.** This is the heaviest one. ATAC at P6 does not exist, H3K27ac at P6 does not exist. We measure what exists.
2. **Not DiffBind.** The set relies on peak calls and `signalValue`, not reads. 4,567 vs. 6,208 is the same order of magnitude and validated in three independent ways, but it is not the paper's set.
3. **Identity of the background.** Matched background = reproducible P1SC peaks that are not SC-selective, i.e., open in both SC and HC. Why they decline *more* than class 2-like peaks is counterintuitive and unexplained. We report it as measured and do not speculate.
4. **Replicate noise.** H3K4me1 replicates correlate at 0.56–0.63 at the stages used.
5. **Single motif in V3.** SOX2 `MA0143.5`, not HOMER de novo across the whole family. The paper's top-ranked motif is Sox3; we have no Sox3 matrix locally.

---

## What Is Not Done

No fourth definition, no reweighting, no switching of marks to hunt for an outcome. The pre-registration stated: if this fails, Part 1's NO-GO stands, and the next step requires data that do not exist.

That is where things stand. The maturation axis has been measured as far as GSE150010 permits, and the answer is that H3K4me1 does not carry it.

## Files

- `results/klass2_genomtackande_20261123-232520.json`
- `scripts/klass2_genomtackande.py`
- `docs/klass2_genomtackande_prereg.md`
