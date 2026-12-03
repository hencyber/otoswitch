# Revision of the Reinterpretation — I Corrected in the Wrong Direction

**Date:** 2026-11-22, after reading the supplement and the authors' code.
**Conclusion: my reinterpretation was partly wrong. It is retracted.**

## What I Claimed Earlier Today

That the external validation measured *supporting cell vs other cells*, not vs hair cells. The
basis was that the HC group was not enriched for **Myo6 and Myo7a** (1.14× vs the SC group).

## What Emerged from the New Files

**1. The cells were FACS-sorted for precisely those two cell types.** From the supplement's
methods section:

> *"The FACS gating strategy was designed to isolate and pool together cells expressing
> tdTomato+, tdTomato+/GFP+, and GFP+"*

tdTomato marks supporting cells (Fgfr3-iCre), GFP marks hair cells (Atoh1-GFP). The dataset is
thus **designed** to contain hair cells and supporting cells, not an arbitrary tissue mixture. The
other clusters are sorting contamination.

**2. The authors had their own marker panel in the code** (`Seurat_pipeline.R`): Otof and Slc26a5
for inner and outer hair cells respectively, Insm1 and Ikzf2 for subtype. It was available all
along; I chose my own markers without checking their suitability.

## Retest with the Right Markers

Depth-normalized mean signal ×10⁻⁴, ratio HC group / SC group:

| hair-cell marker | SC group | HC group | ratio |
|---|---|---|---|
| **Ocm** | 0.029 | 0.100 | **3.45×** |
| **Slc26a5** (outer HC) | 0.149 | 0.306 | **2.06×** |
| **Otof** (inner HC) | 0.211 | 0.426 | **2.02×** |
| **Myo15** | 0.073 | 0.146 | **2.01×** |
| Insm1 | 0.471 | 0.623 | 1.32× |
| *Myo6 + Myo7a (my earlier test)* | 1.253 | 1.426 | *1.14×* |
| Ikzf2 | 0.444 | 0.325 | **0.73× — opposite** |

| supporting-cell marker | ratio |
|---|---|
| Prox1 | 0.50× |
| Lfng + Hes5 | 0.61× |
| Sox10 | 0.63× |

**Four independent hair-cell markers show 2–3.5× enrichment in the HC group.** Three
supporting-cell markers consistently point in the opposite direction. One marker (Ikzf2) goes
against.

Myo6/Myo7a — the markers on which my entire reinterpretation rested — turn out to be the **least**
discriminating in the panel.

## What Now Holds

The external validation measures **supporting cell vs hair cell**, as originally intended. The
reinterpretation is retracted. ρ = 0.459 stands as a genuine cell-type comparison.

Remaining caveats, unchanged:
- The groups are enriched, not pure. Sorting contamination is present.
- The sharp null hypothesis's maximum of 200 lay 0.011 below the observed value.
- Ikzf2 points in the wrong direction and is not explained away.

## What I Did Wrong, Twice

**The first time:** I chose validation markers (Myo6, Myo7a) without checking whether they
discriminate hair cells in ATAC data at P2. They barely do.

**The second time:** when that test gave a weak readout, I drew a strong conclusion — that the
entire contrast was something else — instead of first questioning the markers. I applied
skepticism to the result but not to my own measuring instrument.

Correcting oneself is right. Correcting oneself on grounds just as thin as what one is correcting
is not better, just faster. Both directions require the same burden of proof.

**Lesson:** a measuring instrument must be validated before it is used to question a result. And
when the authors of a dataset have published their own marker panel, that is the one to use — not
one you invented yourself.

## Follow-Up Check 2026-11-23: Hair-Cell Identity Independently Confirmed

Independent clustering of the scATAC data (see `klustring_resultat_v2.md`) yields a hair-cell
cluster where **Ocm separates 47-fold** from the supporting-cell cluster (0.175 vs 0.004) and
Slc26a5 3.67-fold.

This independently confirms that the dataset contains a pure hair-cell population, and that the
revision above was right: the HC group is hair cells.

The same analysis also showed why the supporting-cell side is hard to measure: **accessibility at
supporting-cell genes does not separate the cell types at P2.** Hair cells have open chromatin at
Hes5 (1.114 vs supporting cells' 1.667) and Prox1 (0.648 vs 0.858). The discriminating axis in
this tissue is hair cell vs non-hair cell.
