# Result: Damage-Responsive Elements in Retinal Müller Glia (`GSE135406`)

**Date:** 2026-12-12
**Pre-registration:** `docs/skaderespons_glia_prereg.md` (criteria `711206d`, first amendment
`fe36a38`, second amendment with the corrected controls; all before the code they govern)
**Result JSON:** `results/skaderespons_glia_20261212-224125.json`, `results/skaderespons_glia_20261212-222023.json`
**Genome build:** `mm10`/`GRCm38`. **AlphaGenome output:** none.

> **This document replaces an earlier version that reported `DR3` as failed.** That verdict was
> wrong and was produced by an invalid control of our own making, described in full below. The
> superseded version and the run that produced it remain in the git history.

## Verdict: `DR1`, `DR2` and `DR3` pass. `DR4` and `DR5` are unblocked and not yet run.

| Criterion | Outcome | Figure |
|---|---|---|
| `DR1_INDUCTION` | **PASS** | 25,023 regions, empirical FDR `0.0244` |
| `DR2_BOTH_INSULTS` | **PASS** | 24,992 of 25,023 corroborate in light damage |
| `DR3_SPECIFICITY` | **PASS** | four valid sub-tests, below |
| `DR4_GRAMMAR` | not yet run | no longer gated |
| `DR5_ORACLE` | not yet run | no longer gated |

No panel is proposed yet. `DR4` is the criterion that tests whether retinal damage grammar
resembles cochlear supporting-cell grammar, and §6 of the pre-registration makes the deliverable
conditional on it.

## `DR3_SPECIFICITY`, with valid controls

| Sub-test | Threshold | Measured | |
|---|---|---:|---|
| Permutation null | median `< 5 %` of observed | `0.0244` | passes |
| Abundance trend | `\|rho\| < 0.15` | `-0.0592` | passes |
| Replicate-split null | `< 5 %` of observed | `0.0015` | passes |
| Promoter rate, baseline-adjusted | `OR > 1`, sign test `p < 0.05` | `MH OR = 1.445`, 20/20 strata | passes |

**The replicate-split null is the decisive one.** The eight NMDA libraries were split into two
groups of four, each holding one replicate from every timepoint. The groups share timepoint,
protocol and biology by construction and differ only by replicate, so any region recovered is
purely technical. It returns **4 regions in one direction and 38 in the other**, against 25,023
for the real contrast. The pipeline is specific, and the 25,023 are not replicate noise.

**The promoter rate addresses the remaining batch concern, but is weaker than first reported.**
`devP60` comes from the developmental series rather than from either injury protocol, so a
technical difference between it and the injured libraries was a live worry. Applying the identical
machinery to the 20,281 promoter peaks gives **8.44 %** against **25.20 %** for distal candidates,
an unadjusted `OR = 3.654`.

That figure is confounded. Hit rate falls monotonically with baseline accessibility, from 82.1 %
in the lowest baseline decile to 1.1 % in the highest, and promoters sit far higher than distal
peaks (median baseline 11.06 against 3.12 CPM), so a ceiling effect inflates it. The adjusted
estimate, Mantel-Haenszel across 20 baseline strata, is **`OR = 1.445`**, with distal exceeding
promoter in **20 of 20 strata** (sign test `p = 1.91e-06`). The enrichment is real and consistent
in direction but roughly a third of what the unadjusted number suggested. A global technical
difference would move promoters at least as much as distal regions, and it does not, so the
conclusion holds on weaker evidence than first stated.

## Two defective controls of our own, both recorded

**1. The `ldP00` "baseline versus baseline" gate was never a null.** §1 of the pre-registration
states explicitly that `ldP00` must not be treated as an uninjured control, because GEO labels it
`condition: Light damage`, `time: Adult`. The first implementation then used `ldP00` versus
`devP60` as a null and read its **14,609 regions** as artefacts, which drove the `DR3` failure.
If `ldP00` is injured tissue, that contrast contains a real injury difference and those regions
are expected. The same applies to the 55.0 % `ldP00` concordance among `DR1` regions: damage-
responsive elements should be high in a damaged library. Both figures are still reported, and
neither gates anything.

The contradiction was in our own documents: the pre-registration declared the control invalid and
the code used it anyway.

**2. The depth sub-test was ill-specified and its first implementation was circular.** `DR3.2`
asked for a correlation with "the per-region difference in mean library depth". Library depth is
per-library, so that difference is a constant across regions and the test is degenerate. The
substitute used the fraction of a region's signal lying in the injured arm, which is circular with
`log2FC` by construction, and returned `rho = +0.7465`. Replacing it with an abundance trend gives
`rho = -0.0592`. CPM normalization is sound.

**3. The promoter depletion test was degenerate as written.** It asked whether the `DR1` set is
promoter-depleted, but `DR_CAND` excludes promoters by construction, so `DR1` contains none. The
meaningful form compares rates between the arms, which is what is reported above.

Three of the pre-registered controls were therefore defective, and the one unambiguous null in the
set, the permutation arm, had already passed at `0.0244` in the first run. The failure verdict
rested entirely on the invalid one.

## Interpretation, and what is not established

25,023 distal regions in adult mouse Müller glia respond to NMDA at `log2FC >= 1.0` with both
replicates of at least one timepoint agreeing, and 24,992 of them corroborate under light damage.

**The 99.9 % overlap between insults is a measurement with no published support attached to it.**
An earlier version of this document called it "consistent with the published finding of a shared
injury programme in this tissue". The abstract of PubMed `33004674` does not say that: it reports
conserved and species-specific networks **across species**, and transitions between glial
quiescence, reactivity and neurogenesis. That sentence was our inference presented as the
publication's, and it is withdrawn. The overlap remains unexplained.

**A coverage limitation that bears on the deliverable.** The pre-registered baseline filter selects
low-baseline regions by construction. The median `DR1` region carries **4.5 raw reads** averaged
over the two `devP60` libraries, a median baseline of 1.03 CPM against 3.12 for all distal
candidates, and 48.0 % lie below 1.0 CPM. A two-fold change at that coverage is a shift of a few
reads, within Poisson noise for any single region. The set-level verdict is unaffected, since the
replicate-split null establishes specificity independently at `0.0015`, but **individual elements
cannot be chosen for a 3-to-5 element panel on `DR1` membership alone.** An absolute coverage
requirement must be pre-registered before the panel is assembled.

Not established: whether any of this transfers to cochlea. `DR4` has not run. Dr Tao's reasoning
that cochlear supporting cells and Müller glia are functionally similar remains untested here,
in either direction. One finding in the paper's own abstract is a caveat for the design: in mice,
a dedicated network *suppresses* neurogenic competence and restores quiescence after injury.

## Library correlation structure

Measured on the 99,300 candidates, recorded in the result JSON:

| Pair | Mean *r* |
|---|---:|
| control vs control | 0.924 |
| NMDA vs NMDA | 0.754 |
| `ldP00` vs `ldP00` | 0.747 |
| control vs `ldP00` | 0.667 |
| control vs NMDA | 0.450 |
| control vs light damage | 0.381 |
| light damage vs light damage | 0.356 |

The control pair is the tightest cluster and the light-damage arm is diffuse even internally. In
the superseded version this was presented as the mechanism behind a false positive. With the
replicate-split null at `0.0015` that reading does not hold: the diffuseness of the injured arms
costs sensitivity, not specificity.

## Provenance

- Download and manifest: `scripts/download_gse135406.py`, commit `34583df`.
- Pre-registration `711206d`, first amendment `fe36a38`, both preceding
  `scripts/skaderespons_glia.py`; the second amendment precedes the corrected controls.
- 13 hermetic tests in `tests/test_skaderespons_glia.py`, verified in a tree containing only
  tracked files with the analysis parquet absent (Rule 15).
- 390 tests pass; `ruff` clean.
