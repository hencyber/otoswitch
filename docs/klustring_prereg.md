# In-House Clustering of the scATAC Data — Pre-registration

> *English translation of the original Swedish pre-registration (original timestamped commit preserved in git history). No thresholds, numbers, or criteria were modified.*

**Locked by the commit introducing this file, prior to all computation.**

## Why

The remaining weakness of the external validation is that the groups are **enriched rather than pure**: a marker score split into thirds, where half the cells lack marker signal entirely.

The labels do not need to be requested from the authors. Everything required to derive them is published: peaks, matrix, and barcodes in GEO, plus the authors' method and marker panel in their code. We perform the clustering ourselves.

This replaces the tertile split with actual cell-type clusters.

## Method

Standard scATAC pipeline, run on the peak matrix we already have (106,254 peaks × 1,367 cells):

1. **Binarization.** Counts > 0 become 1. scATAC is nearly binary per cell and peak.
2. **Filtering.** Peaks occurring in < 1% of cells are removed. Cells with < 500 reads are removed.
3. **TF-IDF normalization**, standard for scATAC (Signac/ArchR convention).
4. **LSI** (truncated SVD, 50 components). **Component 1 is excluded** — it almost always correlates with sequencing depth rather than biology, which is especially important here since depth varies 1,000-fold across cells in this dataset.
5. **Leiden clustering**, resolution 0.2 and seed 10 — **the same values the authors used** (`SnapATAC_pipeline.R`: `runCluster(..., louvain.lib="leiden", seed.use=10, resolution=0.2)`).

The resolution is not tuned to obtain a desired number of clusters.

## Annotation

Each cluster receives a cell type via the mean of depth-normalized accessibility within ±5 kb of the TSS, using **the authors' own marker panel** from `Seurat_pipeline.R`:

| cell type | markers |
|---|---|
| hair cell | Otof, Slc26a5, Myo15, Ocm, Pou4f3, Atoh1 |
| supporting cell | Sox2, Fgfr3, Lfng, Hes5, Prox1 |
| mesenchyme | Pou3f4, Tbx18 |
| Schwann | Fabp7, Mpz |

A cluster is called hair cell if its hair-cell score is highest of the four, and supporting cell analogously. Clusters where no cell type dominates are left unannotated and **not used**.

Ikzf2 is excluded from annotation: it pointed in the wrong direction in the earlier analysis and is therefore not a neutral instrument here. It is reported separately as a control.

## Criteria — Fixed Before Computation

**The clustering is usable** if all of the following are met:

1. At least one cluster is annotated as hair cell and at least one as supporting cell.
2. The HC cluster's hair-cell score exceeds the SC cluster's by at least **2×**, and vice versa for the supporting-cell score. (The tertile split reached 2.0–3.5× on the best markers; real clusters should not be worse.)
3. The HC and SC clusters together comprise at least 300 cells.

**Not met** → the clustering is rejected, the tertile split remains the main analysis with its existing caveat, and this is reported as a failed attempt to improve it.

## Afterward

If the clustering is usable, the external validation is re-run on the pure clusters using the **exact same metrics and control arms** as before. That result replaces the current one only if the clustering passed the criteria above.

The threshold for the external validation is unchanged: ρ ≥ 0.25.

## What Must Not Be Done

- No adjustment of resolution, filter cutoffs, or marker panel after ρ has been seen.
- Clustering is run before the external validation, and its criteria are decided first.
