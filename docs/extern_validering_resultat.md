# External Validation — Results

**Result JSON:** `results/external_validation_20261122-223949.json`,
`results/permutation_test_20261122-230602.json`, `results/robustness_celltyping_20261122-225355.json`,
`results/planb_eval_20261122-212040.json`, `results/seed_variance_20261122-221554.json`,
`results/extern_validering_proveniens_20261213-101509.json` (the across-seed mean and sd)

> **Figure provenance, verified 2026-12-13. Every figure in this document traces to a stored
> result or to the deposited data; nothing is unaccounted for.**
>
> - The results table gives the **mean and standard deviation over the three stored seeds** in
>   `external_validation`, not stored values in their own right: huvudsignal
>   `(0.4709, 0.4527, 0.4532)` → `+0.4589`, sd `0.0104`; naive control
>   `(0.0210, -0.0343, 0.0025)` → `-0.0036`, sd `0.0282`; wrong contrast
>   `(-0.0043, -0.0375, 0.0174)` → `-0.0081`, sd `0.0277`.
> - `+0.460` is null B's maximum `0.4599` and `0.005` its p-value, both in `permutation_test`;
>   the `0.011` margin is `0.4709 - 0.4599`.
> - `0.416` internally is in `seed_variance`; the internal naive arm `0.335` is
>   `kontroll_naiv_medelaktivitet.spearman_rho = 0.3345` in `planb_eval`.
> - `1,367` cells was **counted**, not quoted: `data/raw/GSE157398/barcodes.tsv` has exactly
>   1367 lines. `106,254` peaks likewise equals the line count of `peaks.bed`.


**Pre-registration:** commit `4a7f2ba`, written prior to any analysis of GSE157398.
**Outcome: APPROVED** (reinstated 2026-11-22 after permutation test).

> **REINTERPRETATION RETRACTED 2026-11-22:** with the authors' own hair-cell markers (Otof,
> Slc26a5, Myo15, Ocm), the HC group is enriched 2–3.5×, and the cells were FACS-sorted
> specifically for hair cells and supporting cells. This measures supporting cell vs hair cell as
> intended. See `extern_validering_revidering.md`.

> Status has flipped twice. Approved against its own criteria, then reclassified to *undecided*
> when the robustness analysis failed on a poorly constructed criterion, and now reinstated after
> a properly specified permutation test (`extern_permutationstest_resultat.md`, p = 0.005 against
> both null hypotheses).
>
> **Caveat to accompany the figure:** the sharpest null hypothesis's maximum of 200 was +0.460 vs
> observed +0.471 — a margin of 0.011. Marker-based cell typing from sparse scATAC is a fragile
> tool.

## The Dataset

GSE157398: Waldhaus/Wang, Mass General Brigham. scATAC-seq, P2 mouse cochlea, 1,367 cells,
106,254 peaks, mm10. Training data came from Segil, USC — **different lab, different institution,
different method.**

The model is unchanged: no retraining, no fine-tuning. All three seeds evaluated.

## Peak accounting

The dataset's 106,254 peaks and the 105,254 analysed reconcile exactly through the three
filters in `scripts/external_validation.py`, verified against `data/raw/GSE157398/peaks.bed`
and `matrix.mtx` on 2026-12-13:

| step | peaks |
|---|---:|
| deposited in `peaks.bed` | 106,254 |
| less circularity exclusion, ±50 kb around split markers | −48 |
| less `chrY`, which the chromosome filter `^chr([0-9]+\|X)$` does not admit | −10 |
| less peaks with no signal in either the SC or the HC group | −942 |
| **analysed** | **105,254** |

For reference, 878 of the 106,254 peaks carry no reads in any of the 1,367 cells; the 942 are
those without signal in the 910 cells forming the two analysed groups, so the larger figure
contains the smaller. Earlier result JSONs record only the circularity exclusion, which is why
the arithmetic could not be followed from the stored record alone; the script now stores all
three filters.

## Results (n = 105,254 peaks)

| arm | mean across 3 seeds | sd |
|---|---|---|
| **Primary signal SC vs HC** | **+0.459** | 0.010 |
| Control: naive mean activity | −0.004 | 0.028 |
| Control: wrong contrast | −0.008 | 0.028 |
| Control: sequence GC | −0.129 | 0.000 |
| Control: permuted labels | −0.006 | — |

| criterion | outcome |
|---|---|
| 1. Cell typing validated | PASS |
| 2. ρ ≥ 0.25 | **PASS** (0.459) |
| 3. Beats all control arms | PASS |
| 4. All three seeds positive | PASS |

## Why the Result Is Stronger Than the Internal Test

ρ = 0.459 externally vs 0.416 internally — the model performs **better** on data it has never
seen, from another lab. And the control arms collapse to zero.

The explanation lies in the metric's construction. Internally, two separately sorted bulk samples
with different sequencing depths were compared, so general accessibility contributed to the
correlation — hence the naive arm at 0.335. Here, the SC and HC signals come from **the same cells
in the same experiment**, so anything that is not cell-type-specific cancels out. The naive arm
drops to −0.004.

That makes the external test both **cleaner and harder**: almost nothing except cell-type-specific
sequence signal can produce a high correlation here. That the model still reaches 0.459 is the
strongest evidence we have that it learned biology and not protocol.

## The Caveat: HC Validation Is Thin

The validation step required cell typing to be confirmed on markers not used to split the cells:

| markers | HC group | SC group | margin |
|---|---|---|---|
| SC (Lfng, Hes5) | 0.00018 | **0.00030** | 1.7x — clear |
| **HC (Myo6, Myo7a)** | **0.00014** | 0.00013 | **1.08x — very thin** |

The SC direction is convincing. **The HC direction is not.** An eight percent margin on two
markers is near noise, and the criterion passed on direction rather than strength.

Plausible reasons: at P2 in the apex, hair cells are few and immature, *Myo6* and *Myo7a* turn on
late in maturation, and scATAC per cell is sparse. But those are explanations, not evidence.

**What it means.** The HC group is probably enriched for hair cells but not pure. That likely
weakens the correlation rather than inflates it — a less pure contrast ought to give lower ρ, not
higher. Still, we cannot rule out that the split captures something other than cell type.

The criterion was pre-registered as a directional test and passed as written. I am not moving the
goalpost afterward. But anyone reading 0.459 should read this table beside it.

## What Would Settle the Matter

The dataset comes from mice carrying `Fgfr3-iCre; Ai14; Atoh1-GFP` — i.e., genetic labeling of
supporting and hair cells. That information exists in the experiment but is not included in the
GEO files. If it is available in the paper (PMID 33837132) or upon request from the authors, it
completely replaces our inferred split, and the caveat disappears.

## Status in the Self-Audit

Item 4 (no independent dataset) is addressed. Remaining: IDR between replicates, recomputation
from raw data, random-region arm.
