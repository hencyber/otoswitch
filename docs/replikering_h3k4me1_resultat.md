# Results: Replication of the H3K4me1 Result in GSE224563

**Result JSON:** `results/replikering_h3k4me1_20261124-104338.json`

**Pre-registration:** `docs/replikering_h3k4me1_prereg.md`, commit `a982bb0`.
**Run:** 2026-11-24. **Outcome: PARTIALLY REPLICATED.**

> **Revised 2026-11-24 after code review.** The first run yielded *NOT REPLICATED* with
> R1 at p = 0.011 — just above the 0.01 cutoff. The review found two bugs (truncated
> region measurement and asymmetric reproducibility, see `docs/granskning_20261124.md`), and with
> corrected code R1 sits at **p = 0.0030 → PASS**. The thresholds in `a982bb0` are unchanged.
>
> **The direction replicates. The magnitude does not:** the difference is −0.048 vs the original's
> −0.262, i.e., 2.7× below the R2 window. R2 and R3 still fail. The numbers below are
> from the first run; the corrected ones are in section 1 of the review document.

---

## Summary

The positive control passes — cell typing agrees between the two datasets. The analysis is
therefore interpretable, and the answer is no.

At P8, the pre-registered primary metric, the difference is **−0.041** vs the original's **−0.262**.
The sign matches but the magnitude is one sixth, and p = 0.011 does not reach the pre-registered cutoff
0.01. All three replication criteria fail.

Our original result is thus **not established as a general property of class 2-like
peaks.** It may be specific to GSE150010.

---

## Outcome Against Pre-registration

| criterion | requirement | measured | outcome |
|---|---|---|---|
| **P1** cell typing agrees | median log2(P1SC/P1HC) > 0 | **+0.669** | **PASS** |
| **R1** direction replicates | difference < 0 and p < 0.01 | −0.041, **p = 0.011** | **FAIL** |
| **R2** order of magnitude | \|difference\| in [0.131; 0.524] | **0.041** | **FAIL** |
| **R3** gene association | difference > 0 and p < 0.01 | +0.020, p = 0.088 | **FAIL** |

**Outcome:** R1 fails → **NOT REPLICATED**.

---

## Measurements

The peak set is demonstrably identical: the locked conditions from `ef05308` again yielded **4,567** peaks,
exported to `data/processed/klass2_lika_toppar.bed`, sha256 `d2d0036444b77568…`.

Matching held: class 2-like has P1SC median 10.134, background 9.820 — 3% apart, on
GSE224563's own levels.

| metric | class 2-like | matched background | difference | p |
|---|---|---|---|---|
| log2(P1SC/P8SC) — **primary** | −0.013 | +0.028 | **−0.041** | 0.011 |
| log2(P1SC/P21SC) — secondary | | | **−0.291** | 0.0010 |
| vs distant SC-selective (P8) | −0.013 | −0.033 | +0.020 | 0.088 |

---

## What Is Tempting to Do, and What I Do Not Do

At **P21** the difference is **−0.291** with p = 0.0010 — almost exactly the original's −0.262.

It would be easy to highlight that row as "replicated at a different age". That would be wrong, for
three reasons:

1. **P8 was pre-registered as the primary metric**, explicitly because it is closest to GSE150010's
   P6 and the literature's P1→P6 window. Switching the primary metric after seeing the numbers is precisely
   what pre-registration exists to prevent.
2. **The age pattern is inverted between datasets.** In GSE150010 the effect was strong at P6 (−0.262)
   and gone at P21c (−0.060). In GSE224563 it is gone at P8 (−0.041) and strong at P21
   (−0.291). That is not the same phenomenon shifted in time — it is opposite time courses.
3. **Four comparisons, two numbers near −0.27.** With four age comparisons across two datasets, a
   coincidental similarity in magnitude is not a finding.

If it were a replication, the effect would sit at the same age. It does not.

---

## What This Means

**The positive control is important and it passes.** Class 2-like peaks — defined from
GSE150010's ATAC — are H3K4me1-enriched in P1SC vs P1HC in GSE224563 with median +0.669. The two
labs thus sort comparable cells, and SC selectivity transfers from ATAC to H3K4me1.
Without that, nothing in the analysis would have been interpretable.

That makes the outcome sharper, not milder: it is **not** a technical failure. The set
behaves as expected in the new dataset along the cell-type axis. It is the maturation axis that fails to
replicate.

Two conclusions:

1. **Our original finding remains an observation in GSE150010, not a property of
   class 2-like peaks.** ~~The most likely explanation is now alternative 2 in the pre-registration:
   an artifact of peak calling, depth, or sorting in that particular study.~~

   **Measured 2026-11-24** (`docs/representationstest_resultat.md`): peak calling explains only
   **16%** of the magnitude drop. Measuring on narrowPeak instead of continuous coverage
   amplifies the effect 1.65×, whereas reaching −0.248 would have required 5.2×. The rest — roughly 84% —
   lies in lab, protocol, or the P6 vs P8 age difference, and they cannot be separated
   with published data. **The peak-calling guess was therefore mostly wrong**, and the explanation
   remains open. This is the same weakness that
   `sjalvgranskning.md` already lists — the ground truth is others' peak calls without IDR.
2. **The maturation axis in H3K4me1 is therefore exhausted.** Two datasets, two different labs, and they give different
   answers on when and whether class 2-like peaks lose priming. There is no stable finding to
   build on.

---

## Consequence, per Pre-registration

The pre-registration wrote: *"If R1 fails, the class 2 set is suspect and must be reconsidered before it is
used again — including the scATAC track, since it would use the same set."*

That holds. **The scATAC track must not be run with this peak set** without first testing the set's
validity on something other than H3K4me1.

The nuance: what has actually been tested and holds is the set's **cell-type selectivity** (P1 passes
in both datasets, and SOX2 enrichment 35.3% vs 26.3% in the original test). What does
not hold is its ability to predict **maturation behavior**. The set is therefore usable as
an SC-selective, SOX-enriched region set — but it has no demonstrated link to
decommissioning.

That is a meaningful distinction, and it determines what the set may be used for.

---

## Limitations

1. **P8, not P6.** The closest available age, but past the window the literature points
   to. If class 2 closure occurs between P1 and P6 and P8 lies after, P8 might miss it — yet
   then the effect should appear *larger*, not smaller, since the decline would have progressed further.
2. **Reproducibility ceiling.** 0.633–0.684 in GSE224563, comparable to ours (0.629–0.563). The ceiling
   is not the explanation for the absent effect.
3. **Different protocols.** CUT&Tag vs CUT&RUN. That is the replication's strength and simultaneously its
   weakness — a protocol difference can mask a real effect. However, it cannot explain why
   the age pattern is inverted.
4. **CUTAC was excluded** in QC (concordance 0.13–0.17, negative in the strongest bins), so
   the accessibility axis remains unmeasured.

## Files

- `results/replikering_h3k4me1_20261124-002627.json`
- `data/processed/klass2_lika_toppar.bed` (4,567 peaks, sha256 in the JSON report)
- `scripts/replikering_h3k4me1.py`
