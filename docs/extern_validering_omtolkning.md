> # RETRACTED 2026-11-22
>
> The conclusion in this document was wrong. It rested on Myo6/Myo7a, which turned out to be the
> least discriminating markers in the panel. With the authors' own markers, the HC group is
> enriched 2–3.5×. See `extern_validering_revidering.md`.
>
> The document is retained unchanged below, because a retracted conclusion that is deleted cannot
> be audited.

# Reinterpretation of the External Validation

**Date:** 2026-11-22. Prompted by searching for published cell-type labels and then reading the
paper behind the dataset properly.

## What I Found in the Paper

Wang et al. 2021, *Genome Research* 31(10):1885 (PMC8494220), describes GSE157398. Two things we
did not know when the analysis was run:

1. **The dataset contains six cell types, not two.** Beyond hair cells and supporting cells, there
   are periotic mesenchyme, Schwann cells, endothelial cells, and melanocytes.
2. The authors clustered the scATAC data themselves and call cluster 1 hair cells and cluster 2
   supporting cells. However, their labels are not published — neither in GEO, in the GitHub repo
   (`shuzwang/P2_cochlea`, code only), nor in the supplement that could be reached.

## What the Check Showed

I measured what our three groups actually contain, using markers for each cell type named in the
paper (depth-normalized mean signal, ×10⁻⁴):

| marker (cell type) | SC group | HC group | middle |
|---|---|---|---|
| Lfng + Hes5 (supporting cell) | **2.998** | 1.831 | 2.658 |
| Prox1 (pillar/Deiters) | **0.899** | 0.449 | 1.153 |
| **Myo6 + Myo7a (hair cell)** | **1.253** | **1.426** | **1.350** |
| Pou3f4 + Tbx18 (mesenchyme) | 0.479 | 0.462 | 0.375 |
| Fabp7 + Mpz (Schwann) | 0.224 | 0.232 | 0.146 |

**The SC group is genuinely enriched for supporting cells** — 1.6× for Lfng/Hes5 and 2× for Prox1.

**The HC group is not enriched for hair cells.** Myo6/Myo7a sits at 1.426 vs the SC group's 1.253
and the middle group's 1.350. The difference is 1.14× vs the SC group and 1.06× vs the middle —
within noise.

Mesenchyme and Schwann cells are evenly distributed, so the group is not dominated by them either.

## What This Means

**The external validation does not measure supporting cell vs hair cell. It measures supporting
cell vs everything else.**

That also explains why the HC direction in the original validation step had only an 8 percent
margin. The signal was there all along; I interpreted it as weak hair-cell enrichment when in fact
it was none.

### What Still Stands

- The model predicts a **real, cell-type-specific** chromatin contrast in an external dataset from
  another lab. ρ = 0.459.
- The controls hold: random split (mean +0.006), read depth alone (+0.069), random marker peaks
  (mean +0.033, p = 0.005).
- **The internal validation is unaffected.** GSE150010 used genetically sorted populations — P1SC
  and P1HC are real, pure cell types there. ρ = 0.416 internally is therefore a genuine
  supporting-cell-vs-hair-cell comparison.

### What May No Longer Be Claimed

> ~~"The model distinguishes supporting cells from hair cells in an external dataset."~~

Correct wording:

> "The model's supporting-cell-vs-hair-cell axis correlates with a
> supporting-cell-vs-other-cells contrast in an external dataset (ρ = 0.459). That the contrast
> specifically concerns hair cells is **not** shown externally — only internally, on genetically
> sorted populations."

## Why This Happened

Marker-based cell typing from sparse scATAC relies on knowing which cell types are present. I
assumed two. The dataset has six. The assumption was never written out in the pre-registration,
which made it invisible to all the controls I built — the controls tested whether the split was
random, not whether it split the right things.

**Lesson:** a control arm can only test what you formulated. Assumptions that are never written
down cannot be falsified by any number of permutation tests.

## What Would Settle the Matter

The authors' cluster labels. They exist (the paper describes them) but are not published. An email
to Shuze Wang or Joerg Waldhaus at the University of Michigan would give a genuine
hair-cell-vs-supporting-cell comparison in external data.
