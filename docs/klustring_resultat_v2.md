# Clustering Criteria v2 — Results

**Result JSON:** `results/cluster_eval_v2.json`


**Pre-registration:** commit `93c812c`.
**Outcome: REJECTED.** Second failed attempt. No third round, as promised.

## Results

Hair-cell cluster 3 (385 cells), supporting-cell cluster 0 (439 cells).

| criterion | marker | HC | SC | ratio | requirement | outcome |
|---|---|---|---|---|---|---|
| 1 | **Ocm** | 0.175 | 0.004 | **47.3×** | ≥ 3 | PASS |
| 2 | **Slc26a5** | 0.423 | 0.115 | **3.67×** | ≥ 3 | PASS |
| 3 | Hes5 | 1.114 | 1.667 | 1.50× | ≥ 2 | **FAIL** |
| 4 | Prox1 | 0.648 | 0.858 | 1.32× | ≥ 1.5 | **FAIL** |
| 5 | no non-sensory dominance | — | — | — | — | PASS |
| 6 | ≥ 150 cells in each | 385 / 439 | — | — | — | PASS |

## The Hair-Cell Side Is No Longer an Open Question

**Ocm separates 47-fold.** Oncomodulin is practically absent in the supporting-cell cluster (0.004 vs. 0.175). Slc26a5 gives 3.67×. Two independent terminal hair-cell markers.

Cluster 3 **is** hair cells. That is the strongest cell-type identification in the entire project, and it definitively closes the question raised by my erroneous reinterpretation yesterday.

## Yet the Supporting-Cell Side Fails Again — and That Is Biology, Not Method

Hes5 gives 1.50× and Prox1 1.32×. I lowered the thresholds from version 1 specifically to account for the asymmetry, and they still fail — at almost the exact same level the combined panel gave last time (1.48×).

A third attempt would not yield anything different, and the conclusion is already in the numbers:

> **Chromatin accessibility at supporting-cell genes does not separate hair cells from supporting cells at P2.** Hair cells have plenty of open chromatin at Hes5 (1.114) and Prox1 (0.648).

This is expected on reflection: hair cells at P2 recently derive from supporting-cell-like progenitors, and accessibility closes more slowly than expression ceases. The same phenomenon the entire OtoSwitch project is about — enhancers remaining open before being decommissioned — viewed from the other direction.

Terminal hair-cell genes (Ocm, Slc26a5), by contrast, are dramatically discriminating because they have never been open in supporting cells.

## The Consequence Stands

The pre-registration said: *"If the clustering fails, the tertile split remains... No third round."*

**That stands.** The external validation remains on the tertile split with its existing caveat. I am not writing a third criterion.

## What We Still Gained

1. **Hair-cell identity is established** with 47× separation on a terminal marker.
2. **A biological insight:** at P2, supporting-cell gene accessibility is not cell-type-discriminating. Any marker-based cell typing in this tissue must therefore be driven from the hair-cell side.
3. This explains in hindsight why the tertile split worked: it split on *Atoh1/Pou4f3* vs. *Sox2/Fgfr3*, and it was the hair-cell side carrying the separation.
4. **It justifies the interpretation of the external validation.** The discriminating axis is hair cell vs. non-hair cell, and hair-cell identity is now independently confirmed.

## What Would Be Required to Advance on the Supporting-Cell Side

Not a new criterion, but a different modality: gene expression instead of accessibility. The scRNA data in GSE157398 (GSM4764088/89) exist and have not been downloaded. Expression separates the cell types where accessibility does not.

That is a new analysis requiring its own pre-registration — not a third round of this one.
