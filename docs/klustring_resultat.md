# In-House Clustering of the scATAC Data — Results

**Result JSON:** `results/scatac_clustering.json`


**Pre-registration:** commit `61397a9`.
**Outcome: REJECTED** against criteria. The tertile split remains the main analysis.

## Results

1,024 cells and 100,726 peaks after filtering. LSI component 1 correlated with sequencing depth (r = 0.69) and was excluded, as pre-registered. Leiden with the authors' own resolution (0.2) and seed (10) yielded four clusters.

Marker scores per cluster, depth-normalized ×10⁻⁴:

| cluster | n | hair cell | supporting cell | mesenchyme | Schwann | annotation |
|---|---|---|---|---|---|---|
| 0 | 439 | 0.879 | **6.000** | 0.215 | 0.267 | supporting cell |
| 1 | 57 | 0.788 | 3.629 | 1.204 | 0.521 | supporting cell |
| 2 | 143 | 0.240 | 5.042 | 0.279 | 0.187 | supporting cell |
| **3** | **385** | **4.456** | 4.043 | 0.243 | 0.203 | **hair cell** |

| direction | separation | requirement | outcome |
|---|---|---|---|
| hair-cell markers, HC cluster vs. SC cluster | **5.07×** | ≥ 2× | PASS |
| supporting-cell markers, SC cluster vs. HC cluster | **1.48×** | ≥ 2× | **FAIL** |

## What Actually Happened

**The clustering worked well.** Hair-cell separation is 5.07× — clearly better than the tertile split's 2–3.5×, and the cluster contains 385 cells. Mesenchyme and Schwann cells are cleanly separated (cluster 1 has an elevated mesenchyme score).

**The criterion was the wrong kind of requirement.** I required 2× separation in *both* directions. However, supporting-cell markers are not hair-cell-exclusive in the reverse direction: at P2, hair cells recently derive from supporting-cell-like progenitors, Sox2 is expressed in hair-cell precursors, and chromatin accessibility lags behind expression. Requiring hair cells to have low *supporting-cell* accessibility is biologically naive.

A symmetric requirement on an asymmetric biology.

## The Consequence Still Stands

The pre-registration states: *"Not met → the clustering is rejected, the tertile split remains the main analysis."*

**That stands.** I am not re-running with a changed criterion today. The external validation remains on the tertile split with its existing caveat, and the clustering is a documented failed attempt to improve it.

## The Pattern, Worth More Than the Result

This is the **third time today** that a criterion I wrote turned out to measure the wrong thing:

| no. | criterion | flaw |
|---|---|---|
| 1 | random split must give \|ρ\| < 0.10 | absolute ceiling on the null distribution instead of comparison against it |
| 2 | HC group must be enriched for Myo6/Myo7a | markers chosen without checking them |
| 3 | clusters must separate 2× in both directions | symmetric requirement on asymmetric biology |

All three were written in good faith, before computation, and all three were the **wrong kind of requirement** — not too harsh or too lenient, but aimed at the wrong quantity.

Pre-registration protects against moving the goalpost afterward. It does not protect against drawing it in the wrong place to begin with. The latter requires something else: justifying the criterion biologically before writing it, not merely mathematically.

**Concrete measure going forward:** every pre-registered criterion must carry a sentence beginning *"This criterion fails if..."* describing a concrete, real-world scenario. If that sentence cannot be written, the criterion is not thought through.

## If the Clustering Is to Be Used

It requires a **new pre-registration** with a biologically motivated criterion — reasonably asymmetric: strong separation on hair-cell markers, and for the supporting-cell side a requirement that accounts for markers shared with hair-cell precursors.

Cluster assignments were not saved, as the outcome was rejected.
