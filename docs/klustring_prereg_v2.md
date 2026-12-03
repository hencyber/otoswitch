# Clustering Acceptance Criteria, Version 2 — Pre-registration

> *English translation of the original Swedish pre-registration (original timestamped commit preserved in git history). No thresholds, numbers, or criteria were modified.*

**Locked by the commit introducing this file.**

## What Changes, and What Does Not

**The clustering itself is not changed.** Same code, same resolution (0.2), same seed (10), same filtering. Only the acceptance criteria are rewritten.

Version 1 (`61397a9`) required 2× separation in both directions and failed on the supporting-cell side (1.48×). That requirement was biologically naive: at P2, hair cells recently derive from supporting-cell-like progenitors, and *Sox2* is expressed in hair-cell precursors. Requiring hair cells to lack supporting-cell accessibility is demanding symmetry from an asymmetric biology.

## Honesty About Blinding

**I have seen the panel means per cluster from version 1.** I know that the hair-cell panel gave 5.07× and the supporting-cell panel 1.48×.

**I have not seen individual marker values per cluster.** The criteria below rely exclusively on individual markers whose per-cluster values are uncomputed at the time of writing. The test is therefore blind in the part that decides.

The criteria are chosen based on what the markers mean biologically — not based on which numbers would pass.

## Criteria, Each with Its Failure Scenario

Per Rule 13 in CLAUDE.md, each criterion is followed by a concrete scenario in which it fails.

**1. *Ocm* in the hair-cell cluster ≥ 3× the supporting-cell cluster.**
Oncomodulin is a terminal outer hair cell protein not expressed in supporting cells.
*This criterion fails if* the hair-cell cluster is in fact a mixture of supporting cells and occasional hair cells, or consists of immature precursors that have not yet opened terminal hair-cell genes — then Ocm does not reach 3×.

**2. *Slc26a5* in the hair-cell cluster ≥ 3× the supporting-cell cluster.**
Prestin, terminal marker for outer hair cells. Independent of Ocm.
*This criterion fails if* the hair-cell cluster is dominated by inner hair cells or undifferentiated cells — then the prestin signal is absent even if Ocm may be present.

**3. *Hes5* in the supporting-cell cluster ≥ 2× the hair-cell cluster.**
Notch target gene, active in supporting cells and actively repressed in hair cells. **Not** shared with hair-cell precursors, unlike Sox2.
*This criterion fails if* the supporting-cell cluster is in fact progenitors or immature hair cells — then Notch signaling is not switched on.

**4. *Prox1* in the supporting-cell cluster ≥ 1.5× the hair-cell cluster.**
Pillar and Deiters' cells, i.e., the supporting cells OtoSwitch targets. Lower threshold than Hes5 because Prox1 is expressed in a subset of supporting cells.
*This criterion fails if* the supporting-cell cluster is dominated by lateral or medial supporting cells outside the organ of Corti.

**5. Neither cluster has mesenchyme or Schwann as its highest panel score.**
*This criterion fails if* FACS sorting let through enough contamination that a cluster is dominated by non-sensory cells. (Known outcome from version 1: both clusters have a sensory panel highest. Reported as already satisfied, not as evidence.)

**6. At least 150 cells in each cluster.**
*This criterion fails if* clustering fractured the cell types into many small clusters, which would make the pseudobulk signal too noisy.

## Sox2 Is Excluded from the Criteria

*Sox2* is expressed in both supporting cells and hair-cell precursors and therefore cannot separate them at P2. It remains in the annotation panel but not in any acceptance criterion.

## Afterward

If the clustering passes, the external validation is re-run on the two clusters using the **exact same metrics, control arms, and threshold** as before (ρ ≥ 0.25, beats all four control arms).

If the clustering fails, the tertile split remains, and this becomes a second documented failed attempt. No third round.
