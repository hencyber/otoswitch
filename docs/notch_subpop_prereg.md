# Pre-registration: The Notch-Responsive Subpopulation as a Test Environment

> *English translation of the original Swedish pre-registration (original timestamped commit preserved in git history). No thresholds, numbers, or criteria were modified.*

Written 2026-12-02, **before** any analysis of GSE310785. Genome build **mm10**.
`chr6`/`chr18` are not touched by any criterion here.

---

## 1. What This Is, and What It Is Not

GSE310785 (subseries of GSE327017, GEO 2026-04-30) is 10x multiome of **P0 cochlear explants**
treated with a Notch inhibitor (CompE) or vehicle (DMSO), two replicates each. The study
defines a **Notch-responsive regenerative subpopulation** of supporting cells.

**This does not solve the maturation target.** The explants are neonatal, and nothing in this plan may
be used as if they were adult. `orakel_300` remains `NO-GO`, and no
candidate generation is started (project rule 1).

**The 30 candidates cannot be measured here.** They are synthetic and have no measured
accessibility anywhere. Claiming otherwise would be fabricating results. What can be tested, however,
are the two links that make candidate scores interpretable at all:

1. **Does the oracle hold in this cellular system?** New lab, new method (scATAC instead of bulk
   ATAC), new cell state.
2. **Are the regions the design imitates open in the cells that actually convert?**
   The entire AP3 logic rests on the premise that class 2 elements can be reopened. Here, for the first
   time, we have cells that demonstrably change fate.

## 2. The Cell-Type Gate — and Why Marker Selection Comes First

The previous multiome gate (`GSE224563`, 2026-11-24) failed due to too few cells and wrong
tissue composition, and its first criterion gave the right answer for the wrong reason. Two lessons
are applied here **before** analysis.

**Markers must not be Notch targets.** This is a Notch-inhibition experiment. `Hes5`, `Hes1`,
`Hey1`, and `Heyl` are repressed by the treatment by construction, and using them as
supporting-cell markers would make the supporting cells in the CompE arm disappear as an artifact. The project
has already been penalized for that exact fallacy once (`decisions.md`, the note on `Hes5` at
P70). `Lfng` is also avoided: it is both a Notch modulator and the reporter line gene.

Markers used, none of them canonical Notch targets:

| role | genes |
|---|---|
| supporting cell | `Sox2`, `Sox9`, `Slc1a3` |
| hair cell | `Atoh1`, `Pou4f3`, `Myo7a`, `Myo6` |
| non-sensory control | `Mpz` (Schwann), `Col1a1` (mesenchyme) |

**Absolute levels, not enrichment ratios.** Last time the ratio became meaningless when all
clusters were annotated as the same type. Annotation is performed on absolute expression levels per cluster.

### `N1` — Are There Enough Supporting Cells?

**Requirement:** `≥ 500` cells annotated as supporting cells per treatment arm (replicates pooled).

> *This criterion fails if* the explants, like the `P70` samples, are dominated by
> non-sensory tissue or are simply too small. Then the data cannot carry the question, and no
> fragment files should be downloaded.

`500` is not arbitrary: pseudobulk over `500` cells at the typical 10x multiome
fragment depth yields a coverage profile approaching bulk, whereas the previous gate's
`396–754` cells **in total, all cell types** did not.

### `N2` — Is the Converting Subpopulation Present?

**Requirement:** cells with supporting-cell identity **and** an activated hair-cell program
(`Atoh1 > 0` and `Pou4f3 > 0`) must constitute a larger fraction in CompE than in DMSO
(Fisher's exact test, `p < 0.01`), and amount to `≥ 100` cells in the CompE arm.

> *This criterion fails if* the conversion is not visible in our hands with our
> annotation. The study authors report it, so a failure primarily says something about
> our panel and our clustering — just as at `P70` — and must be stated as such, not interpreted
> as the finding not existing.

## 3. What Is Measured If the Gate Holds

Pseudobulk accessibility is built per population: `SC_DMSO`, `SC_CompE`, `tDC_CompE`
(converting), `HC`. The peak matrix in the h5 files is used as is; no custom peak calling.

### `P1` — Does the Oracle Hold Here? *(primary)*

**Requirement:** Spearman between the oracle's `log2(P1SC / P1HC)` and the measured
`log2(SC_DMSO / HC)` contrast across shared regions must be `> 0` with a
95% bootstrap CI excluding zero, **and** beat all four control arms
(naive mean activity, GC, permuted labels, wrong contrast) by paired bootstrap.

> *This criterion fails if* the oracle does not transfer to scATAC pseudobulk. Then any
> statement about candidates in this system is meaningless, and item 2 below is reported without
> an oracle link.

No absolute threshold on ρ is set. External validation against GSE157398 gave `0.459` and
the random-regions arm showed that ρ depends strongly on region selection; a cutoff drawn on a number here
would be a guess with authority (rule 13).

### `P2` — Are the Design's Target Regions Open in the Cells That Convert? *(primary)*

**Requirement:** the class 2 cores on which AP3's reference distribution is built must have higher
pseudobulk accessibility in `tDC_CompE` than in `SC_DMSO` (paired Wilcoxon across regions,
`p < 0.01`), and the difference must exceed that of GC-matched control regions.

> *This criterion fails if* the class 2 elements remain closed even in cells that
> demonstrably change fate. Then AP3's premise — that these elements are the right targets to reopen —
> is unsupported even in the most favorable measured system, and that is a heavy negative
> verdict on the design strategy.

## 4. What Must Not Be Claimed Regardless of Outcome

- Nothing about **adult** supporting cells. The explants are P0.
- Nothing about the candidates working. They are not measured.
- `orakel_300` remains `NO-GO`.

A negative outcome is a valid outcome (project rule 1). A failure on `P2` is the most
informative, because it hits the design premise rather than just a model choice.

---

# Addendum 2026-12-02: Authors' Annotation Replaces Ours

Written **after** `N2` failed and **before** any computation of `P1` or `P2`.

`N2` remains **FAIL**. This is not a re-run of the criterion but a change of
substrate: from our hand-written marker panel to the authors' own cell classification.
Section 2 of the pre-registration stated in advance that a failure on `N2` *"primarily says something
about our panel and our clustering"*, and that proved to be true.

## T1. Source and Matching — Verified

Authors' annotation retrieved from the gEAR portal, which the article's data availability statement points
to alongside GEO (`scripts/download_gear_notch.py`, sha256 in
`data/raw/gEAR_notch/MANIFEST.json`). Dataset: *"Multimodal profiling of cochlear
supporting cells — Annotated Cell Subset"*, `3,566` cells.

The barcode suffixes map unambiguously to the samples (`_1` → DMSO_rep1, `_2` → DMSO_rep2,
`_3` → CompE_rep1, `_4` → CompE_rep2), and **all 3,566 cells match the GEO h5
barcodes**, including all `144` rDCs. The matching is therefore not an approximation.

Authors' cell types and what our gate missed:

| cell type | CompE | DMSO |
|---|---:|---:|
| DC (Deiters) | 809 | 408 |
| IPhC/BC | 559 | 354 |
| PC (pillar) | 264 | 119 |
| OHC | 543 | 180 |
| IHC | 128 | 58 |
| **rDC** (transdifferentiating) | **139** | **5** |

`rDC` accounts for `5.69%` of CompE cells versus `0.44%` in DMSO. The population exists and is
strongly enriched. Our panel failed to find it; the panel was at fault.

## T2. Mapping to Plan Populations — Locked Here

| plan name | authors' labels |
|---|---|
| `SC_DMSO` | `DC` + `PC` + `IPhC/BC`, treatment DMSO (`881` cells) |
| `SC_CompE` | same three, treatment CompE (`1,632`) |
| `HC_DMSO` | `IHC` + `OHC`, DMSO (`238`) |
| `tDC_CompE` | `rDC`, CompE (`139`) |

`rDC` in DMSO (`5` cells) is not used for anything — too few.

## T3. Coverage Requirement — Set Before Computation

Measured pseudobulk depth across the peak matrix (`6,054`–`8,535` counts per cell):

| population | cells | counts |
|---|---:|---:|
| `SC_CompE` | 1,632 | 10,851,733 |
| `SC_DMSO` | 881 | 7,519,024 |
| `HC_CompE` | 671 | 4,062,162 |
| `HC_DMSO` | 238 | 1,492,972 |
| `tDC_CompE` | 139 | 889,796 |

A peak is included in a comparison only if the sum of raw counts across the two compared
populations is `≥ 20`. The reason is concrete: at `1.5` million counts across `~150,000`
peaks, mean coverage is around `10` per peak in the thinnest arm, and a log-ratio
computed on single-digit numbers measures sampling noise. The number of peaks passing the requirement
is reported.

Counts are normalized per population to mean 1 across the included peaks
(the same normalization used by `build_peak_matrix.py`), so depth differences do not become
biology.

## T4. `P1` and `P2` Are Unchanged

The requirements in section 3 stand verbatim. The only change is which cells form each
population. `P2`'s "class 2 cores" are `data/processed/klass2_lika_toppar.bed`, the same set
AP3's reference distribution is built on, mapped to the peak matrix coordinates by overlap.

`orakel_300` remains `NO-GO`. The explants are P0; nothing is claimed about adult cells.
The candidates are synthetic and are not measured here.

## T5. Obstacle Discovered Before Computation: Samples Share No Peaks

Measured 2026-12-02, before any statistics: the peak sets of the four h5 files are
**disjoint**. `159,471`, `129,153`, `156,958`, and `92,101` peaks respectively, and
**zero** intervals are identical across all four. CellRanger ARC called peaks per
sample, so counts cannot be summed by peak identity.

**Chosen solution, locked here:** counts are aggregated onto the project's **existing
consensus windows** (`data/processed/peak_matrix.parquet`, 1,000 bp, defined from
GSE150010 and completely independent of this dataset). A peak's counts are added to the window
it overlaps; peaks without overlap are dropped. This is not custom peak calling —
the pre-registration's requirement stands — but an aggregation onto a common reference.

**The price, which must be stated in the report:** measurement therefore occurs only where GSE150010 had peaks.
This is the same peak-anchoring measured in item 6 of the self-audit, and the degradation outside
peaks (`ρ` drops `0.1057`) applies on top of what is measured here.

**The oracle referred to in `P1`:** `results/planb/model_best.pt` (1,000 bp, four channels), not
the 300 bp ensemble. The reason is that this is the model whose transfer to another lab has already
been measured (GSE157398, `ρ = 0.459`), and `P1` specifically asks about transfer. The 300 bp ensemble
is reported as a secondary description without a criterion.

## T6. Leakage Guard: `P1` Must Not Be Measured on the Oracle's Training Windows

Written 2026-12-02, **before** any computation of `P1` or `P2`. This is a **tightening**
of `P1`, not a relaxation: the criterion becomes harder to pass, and the rationale does not depend on
any number already computed.

**The problem T5 created.** T5 locked aggregation onto `data/processed/peak_matrix.parquet`.
However, that is the exact matrix `results/planb/model_best.pt` was trained on, and its
`train` windows (`409,680` of `505,637`) carry the model's memorized `P1SC`/`P1HC` values. A
high `ρ` against GSE310785 would then partly measure memorization of GSE150010's contrast, because the
two datasets' SC/HC contrasts are correlated with each other. That is project rule 5's
leakage, and it arises from the coordinate system — not from anything we do with the cells.

Changing the coordinate system does not solve it. The leakage sits at genomic position, not at
interval identity: any cochlear peak overlapping a training window carries the same
memorization. Only the chromosome split closes it.

**Locked decision:** `P1`'s criterion is computed **solely on the validation chromosomes
`chr13`/`chr9`** (`49,575` windows before coverage filtering).

- The `train` stratum is computed and **reported as a diagnostic**, never as a criterion.
  The difference `ρ_train − ρ_val` is a direct measure of how much memorization inflates
  the number, and that figure is worth having.
- `chr6`/`chr18` are **completely excluded** from this run. The test-set budget
  (`decisions.md`, 2026-12-02) remains unspent at two uses. A third draw
  must be pre-registered for its own sake, not slipped in as a side effect of a change of
  substrate.

**What `val` is not.** `chr13`/`chr9` selected the checkpoint via early stopping. That is a
selection over epochs on a scalar, hence a small and bounded inflation — not
independent in the strict sense. This is stated in the report; it is not claimed to be a held-out
set.

> *This criterion fails if* `ρ_val` does not differ from zero while `ρ_train` is
> clearly positive. Then the measured transfer is memorization, and `P1` must fail — which
> it would not have done with T5's original window set.

**`P2` is unaffected.** It compares two measured populations (`tDC_CompE` vs `SC_DMSO`) without
any model involved, so the oracle's training set is irrelevant. `P2` is computed across
all autosomes except `chr6`/`chr18`, which are excluded for the same budget reasons.
