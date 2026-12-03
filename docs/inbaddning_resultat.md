# Results: Scoring of Short Designed Sequences

**Pre-registration:** `docs/inbaddning_prereg.md`, commit `c78f196`.
**Run:** 2026-11-30. **Outcome: SCORING RESOLVED.** All three criteria pass.

**Selected strategy: fixed neutral flank.** Locked for all AP3 scoring.

---

## Summary

400 strong peaks on chr6/chr18, central 300 bp embedded in 1,000 bp, against their own full-length score as reference (median **+0.961**).

| strategy | Spearman ρ | 95% CI | median score |
|---|---|---|---|
| zero-padding *(current behavior)* | 0.7347 | [0.6801, 0.7786] | **+0.116** |
| shuffled flank | 0.7424 | [0.6930, 0.7878] | +0.686 |
| repetition | 0.7621 | [0.7109, 0.8067] | +1.103 |
| **fixed neutral flank** | **0.8219** | [0.7798, 0.8580] | **+1.078** |

Fixed neutral flank wins on both correlation and having its median score closest to the reference.

| criterion | requirement | measured | outcome |
|---|---|---|---|
| **I1** zero-padding inadequate | non-overlapping CI | 0.7786 vs. 0.7798 | **PASS**, by margin **0.0012** |
| **I2** at least one usable | ≥ 0.70, lower CI > 0.60 | **0.8219** [0.7798, …] | **PASS** |
| **I3** polarity holds | right sign at four elements | all four right | **PASS** |

---

## I1 Passes by 0.0012 — and That Changes the Interpretation

Zero-padding's CI ends at 0.7786; fixed neutral's begins at 0.7798. **Twelve ten-thousandths.** Formally non-overlapping, in practice borderline.

This forces a more honest formulation than the one I started from. Zero-padding preserves **ranking** surprisingly well (ρ = 0.7347). What it destroys is **magnitude**: median score +0.116 vs. the reference's +0.961, and Eh5 drops from +3.448 to +0.348.

So the trap I described in the pre-registration was real, but not quite for the reason I thought. It does not destroy which candidate ranks highest — it destroys all absolute numbers, and thus any threshold one wishes to set.

Had I measured only correlation and not median score, I would have drawn the wrong conclusion in both directions.

## I3: Polarity Holds

| element | class | score (300 bp, fixed flank) | expected | full-length |
|---|---|---|---|---|
| Eh5 | 2 | **+1.855** | + | +3.448 |
| Eh7 | 2 | **+2.228** | + | +2.586 |
| Eh1 | 1 | **−0.761** | − | −0.522 |
| Eh3 | 1 | **−0.236** | − | −8.838 |

All four signs correct. Same polarity as the H3K27ac measurement and ATOH1 CUT&RUN.

---

## Practical Rule for AP3 Following from This

**Magnitude is compressed even with the best strategy.** Eh5 yields +1.855 vs. full-length +3.448 — just over half. Eh3 yields −0.236 vs. −8.838.

Therefore, for all candidate scoring:

1. **Fixed neutral flank**, the same flank for every candidate, so that scores are comparable across candidates. The flank is taken from chr19 and is closed in all twelve GSE150010 measurements.
2. **Candidates are ranked against one another**, never against genomic full-length values. A candidate with +1.9 is not "worse than Eh5" — it is measured on a different scale.
3. **Thresholds are set on the candidate distribution**, not on numbers borrowed from genomic measurements.

Points 2 and 3 are precisely the kind of conflation that would have given false reassurance: a candidate that looks weak against Eh5's +3.448 may be equivalent.

---

## Limitations

1. **Cores from real enhancers, not designed sequences.** A designed sequence may behave differently — this is the best validation available without an MPRA.
2. **ρ = 0.82 means ranking is largely preserved, not completely.** Roughly a third of the variance in ranking is lost upon shortening.
3. **The neutral flank may contribute its own signal.** It is closed in all measurements, but "closed" is not "neutral." Using the same flank for all candidates makes the error systematic and therefore harmless for ranking — but it shifts absolute values.
4. **1,000 bp is the model's training length, not a biological truth.**
5. **No construct context.** A real AAV cassette has a minimal promoter, ITRs, and WPRE flanking the enhancer. The model has never seen vector sequence.

## Files

- `results/inbaddning_20261130-121933.json`
- `scripts/inbaddning.py`
