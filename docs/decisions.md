# Decision Log and Open Questions

Rule: no assumption is moved here as a "fact" without a primary source. The background reports are
AI-generated and count as leads, not as evidence.

## Verified 2026-11-22

- `alphagenome` 2.0.0 and `crested` 1.6.0 are published on PyPI.
- GSE157398, GSE150010, GSE251854, GSE213796, and GSE214099 exist in NCBI GEO and their titles match
  the roles assigned to them in the plan. See `data/datasets.yaml`.
- Hardware: RTX 4070 Laptop (8 GB VRAM), 22 cores, 15 GB RAM, ~72 GB free. Sufficient for AP1–AP2
  and for CREsted training on individual tissues. Insufficient for Evo 2 40B.

- **Cell-state conditioning genuinely exists.** `alphagenome.models.v2.dna_client.DnaClient`
  has `encode_cells()`, which takes an `anndata.AnnData`, and `cell_conditioning` is a parameter on
  `predict_sequence`, `predict_interval`, `predict_variant`, `score_interval`, and `score_variant`.
  Limits in code: `MAX_CONDITIONING_CELLS = 256`, `MAX_ENCODE_CELLS_PER_REQUEST = 1000`.
  Supported sequence lengths: 16 kb, 100 kb, 500 kb, 1 Mb. The report's description is accurate here.

## Critical Finding 2026-11-22: AP1 Cannot Be Run in Mouse as Planned

`cell_conditioning` is hardcoded to Homo sapiens in `dna_client.py`:

    if cell_conditioning is not None and organism != Organism.HOMO_SAPIENS:
        raise ValueError('Cell conditioning is only supported for Homo sapiens')

`encode_cells()` also requires a human AnnData with Ensembl ENSG IDs. The background report's AP1
("feed in mouse scRNA P1 vs P21 via cell_conditioning") is therefore not feasible.

Furthermore: the docstring states that `cell_conditioning` unlocks `SC_GENE_EXPRESSION_DENOISED`, i.e.,
gene expression. Whether conditioning also steers ATAC/SC_ATAC is undocumented and must be tested.

Consequence: AP1 is split into AP1a (mouse, ontology-based condition, without conditioning) and AP1b
(human tissue with ground truth, testing whether conditioning affects epigenomic tracks at all).
See `docs/ap1_analysplan.md`.

## Open Questions — Must Be Resolved Before AP2

1. **Is adult cochlea within the model's domain?** The report states that adult cochlea is not included among
   the training tissues. If so, AP1 is not a formality but the project's real risk.
2. **The license.** The free API is stated to be restricted to non-commercial research. Read the
   actual terms before anything is published or patented.
3. **Genomic coordinates.** All regions in `datasets.yaml` are `null`. Fetch from Ensembl/UCSC and
   record the genome build (mm39 vs mm10, hg38) — the wrong build gives silently wrong results.
4. **P20 supporting cells.** AP1 requires mature mouse supporting cells with both RNA and ATAC. Verify that
   one of the verified datasets actually covers that age; otherwise another dataset is needed.

## Settled Design Choices

- **Python 3.12**, not the system's 3.14: `alphagenome` requires 3.11+, `crested[motif]` works up
  to 3.12.
- **Plan B built in from the start.** If the zero-shot correlation in AP1 is weak, a local
  CREsted model is trained on mouse scATAC instead. The project should yield a publishable result in either case.

## AlphaGenome License Terms (Read 2026-11-22, Upon Registration)

Three terms that directly govern the project's design:

1. **Non-commercial only.** The service may be used by individuals and non-commercial
   organizations (universities, research institutes), never in commercial activity or
   research for a company. A future company may not rely on AG2 output.
2. **May not be used to train ML models** that predict variant effects in a similar
   way to AlphaGenome. This bears directly on Plan B: **CREsted may be trained solely on real
   measured ATAC-seq, never on AG2 predictions.** That is also scientifically right — training
   on the model's own output would be circular and worthless as validation.
3. **Not for clinical purposes.** The results are hypotheses for wet-lab testing, not medical decisions.

Other: the API key is personal and must never be published or shared (hence `.env` + `.gitignore`).
Output may be published and shared if the AlphaGenome Output Terms of Use are clearly stated — so any
future preprint must include such a notice.

## API Key Verified + Cochlea Conditions Found (2026-11-22)

The key works. `supported_conditions()` returns 2,799 human and 720 mouse conditions, saved in
`results/supported_conditions_{human,mouse}.csv`.

**Mouse has three inner-ear conditions:**

| condition | biosample_name | atac / sc_atac | cage |
|---|---|---|---|
| `UBERON:0002227_CL:0002490` | spiral organ of cochlea **organ of Corti supporting cell** | imputed_exploratory | observed |
| `UBERON:0002227_CL:0000589` | spiral organ of cochlea cochlear inner hair cell | imputed_exploratory | observed |
| `UBERON:0000395` | cochlear ganglion (tissue) | imputed_exploratory | observed |

The project's exact target cell type thus exists as a condition in mouse. However, all epigenomic tracks
are `imputed_exploratory` — the model's weakest confidence tier, not validated by DeepMind. Only
CAGE is `observed`.

**Human: zero inner-ear conditions** among 2,799. The human epigenome blind spot is
confirmed directly in the model's own table, not just in the literature. That is precisely the gap
AP2 is meant to fill — and the reason AP1 must be validated in mouse.

Consequence for AP1a: RUNNABLE, and against the right cell type. The question is no longer "does cochlea exist?" but
"is exploratory imputation in cochlea reliable enough?". That is a better and more publishable
test than originally planned.

### Bug That Nearly Hid This

The first run reported "NO match". The cause was in my own script:
`text_cols = [c for c in df.columns if df[c].dtype == object]` returned an empty list, so the search string
became empty and everything matched negatively. A false negative, not a false positive — the most dangerous
kind, because it looks like a result.

Lesson recorded in `CLAUDE.md`: **a negative result from one's own code must be verified just as hard
as a positive one.** Had we trusted the printout, the project would have switched to Plan B unnecessarily.

## Data Inventory and Coordinates (2026-11-22)

### Genome Build Matches — No Liftover Needed
AlphaGenome mouse = **GRCm38/mm10** (`dna_model.py` line 42). GSE150010 and GSE157398 both state
`Genome_build: mm10` in the GEO metadata. Same build all the way through. (Ensembl REST returns GRCm39 by
default — that route would have introduced a silent ~23 kb error at Atoh1. Use UCSC mm10 instead.)

Coordinates fetched via `scripts/fetch_regions.py` -> `data/regions.json`, with track and
timestamp. Atoh1 mm10: `chr6:64,729,125-64,731,245` (ncbiRefSeqCurated, confirmed by GENCODE VM25).

Two coordinates look suspicious and must be inspected before use: Sox2 mm10 (117 kb) and
POU4F3 hg38 (138 kb). Both genes are small; likely a long isoform or readthrough transcript.
Not usable until verified.

### GSE150010 Is Better Than We Thought
Sorted populations by assay:

| population | ATAC | H3K4me1 | H3K27ac | H3K4me3 | H3K27me3 | RNA |
|---|---|---|---|---|---|---|
| P1SC (cochlea supporting cell) | yes | yes | yes | yes | yes | yes |
| **P21cSC (cochlea supporting cell, mature)** | **yes** | **yes** | - | - | - | - |
| **P21uSC (utricle supporting cell, mature)** | **yes** | **yes** | - | - | - | - |
| P6SC | - | yes | - | yes | - | - |
| E17SC | - | yes | - | yes | - | - |
| P1HC (hair cell) | yes | yes | yes | yes | yes | yes |

This answers open question 5: **mature supporting cells exist**, P21cSC with ATAC in two replicates.

Plus a free control arm nobody had planned: **P21cSC vs P21uSC** — same age, same
assay, but cochlea (does not regenerate) versus utricle (retains some regenerative capacity). That contrast is
precisely what a model must capture if it understands inner-ear epigenetics.

### Critical Design Limitation: AG2's Cochlea Conditions Are Ageless
There is ONE condition for cochlear supporting cell (`UBERON:0002227_CL:0002490`). It has no
age parameter. **AG2 can therefore not, via conditions, predict the difference between P1 and P21.**
And `cell_conditioning` — which could have provided age via RNA — is blocked for mouse.

AP1a must therefore be redesigned again: the primary axis becomes **cell type** (supporting cell vs hair cell), where both
conditions exist and both measurements exist (P1SC vs P1HC). Age becomes a descriptive
secondary question: does the model's single cochlea prediction resemble P1SC or P21cSC more closely?

## First Live API Call Succeeded (2026-11-22)

`predict_interval(organism=MUS_MUSCULUS, condition="UBERON:0002227_CL:0002490",
requested_outputs=[ATAC])` over 131,072 bp at Atoh1 returns ATAC at **1 bp resolution**,
two tracks (ENCODE paired/single-ended). The metadata contains `imputation_mode:
imputed_exploratory` — the confidence tier accompanies every prediction and must be logged in every
result file, never dropped along the way.

The last technical uncertainty is thus cleared: AP1 is runnable as planned.

## Ground Truth Downloaded and QC-Approved (2026-11-22)

Eight narrowPeak files from GSE150010, mm10, with sha256 in `data/raw/GSE150010/MANIFEST.json`.
QC via `scripts/inspect_peaks.py` -> `results/tables/qc_peaks.csv`.

Format and build correct: >99.9% canonical chromosomes, `chr` prefix, mm10 coordinates.

**Known biology is visible in the raw data.** Depth-normalized peak count within 1 Mb around Atoh1:

| population | peaks/100k | interpretation |
|---|---|---|
| P1SC | 48.1 | young supporting cell, chromatin open |
| P1HC | 29.2 | hair cell |
| P21cSC | 22.9 | mature cochlear supporting cell — **halved vs P1SC** |
| P21uSC | 21.8 | mature utricular supporting cell |

P1SC -> P21cSC gives 2.1x fewer peaks. Enhancer decommissioning is thus measurable in the ground truth,
which is a prerequisite for AP1 to measure whether the model captures it.
The P21cSC replicates are nearly identical (22.86 / 22.89); the P1SC replicates diverge (35.4 / 60.8)
and must be handled as replicates, not pooled unthinkingly.

### Methodological Decision Forced by the Data: Quantitative Signal, Not Peak Calls

Raw peak counts were misleading. Unprocessed, P21uSC appeared to have twice as much open
chromatin as P21cSC (36 vs 18.5 peaks) — which would have neatly confirmed that the utricle retains
regenerative capacity. **After depth normalization the entire difference disappears** (ratio 0.95).
That "discovery" was an artifact of the P21uSC libraries having 2.1x more peaks overall.

Consequence for AP1: comparisons must be made on **quantitative signal strength over fixed regions**,
never on presence/absence of peak calls, since peak calls depend on sequencing depth and
caller settings. This does not change any threshold in the analysis plan — Tests 1 and 2 were already
defined as correlations over regions, not as peak overlaps.

## Primary Sources Read 2026-11-22 (Evening) — Three Corrections

### 1. `imputation_mode` Is Now Officially Defined

Source: <https://www.alphagenomedocs.com/user_guides/imputation.html>, read in browser.

- `observed`: "This exact channel was experimentally measured in this condition and used for
  training."
- `imputed_supported`: "Not measured here, but inferred from measured assays where the
  direction of imputation makes biological sense and has been benchmarked."
- `imputed_exploratory`: "Not measured here, and the condition's measured assays do not
  reliably constrain this readout. **Performance in this regime is not benchmarked and can be
  poor or systematically misleading.**"

The documentation's own example filter is
`tidy.query('imputation_mode in ["observed", "imputed_supported"]')` — i.e., **DeepMind's
recommended practice excludes exploratory tracks**. There is also `output.filter_to_observed()`.

**Why cochlea ATAC is exploratory.** The rule table states that ATAC/DNASE/SC_ATAC becomes
`imputed_supported` when the condition has measured *accessibility and/or gene expression*. Our three
cochlea conditions have neither — the only `observed` track is CAGE, which is on the list "always
exploratory when unmeasured" and does not support accessibility imputation.

**Consequence for the AP1 result.** Our NO-GO is not a surprise — it is exactly what the
documentation predicts. It changes the character of the contribution: from "the model performed poorly"
to "we have quantified what 'can be poor or systematically misleading' means in a concrete
tissue". rho = 0.19, indistinguishable from a naive baseline. That is a better and more honest contribution.

### 2. CORRECTION: Class 1/2 Enhancers Are Defined in ZEBRAFISH, Not Mouse

Source: PNAS 2024, "Long-range Atoh1 enhancers maintain competency for hair cell regeneration in
the inner ear", fetched via NCBI E-utilities (PMC11665905).

Our analysis plan and the background report described "Class 2 enhancers at Atoh1" as a
mouse phenomenon that closes between P1 and P14/P21. Both parts are wrong:

- The classes are defined at **zebrafish `atoh1a`**: Class 1 = eh1–4 (hair-cell-specific,
  contain ATOH1 motifs, autoregulatory); Class 2 = eh5, eh7–9 (supporting-cell-specific,
  **lack** ATOH1 motifs).
- In mouse, the paper states that Atoh1 Class 2 enhancers are "still open" in **P1 SCs** and "closed" in
  **P6 SCs**. Closure thus occurs between P1 and P6 — not P1 to P21.

The paper's main text contains **no genomic coordinates**. They are in Dataset S1–S6 (xlsx).

### 3. A Better Region Set Exists — Dataset S4

The paper identified **6,208 "Class 2-like" ATAC peaks in mouse**, linked to 1,143 early
hair-cell genes, within +/-200 kb of the TSS, in P1 supporting cells. Correspondingly 5,834 in zebrafish.

That is a far better region set B than our +/-500 kb windows around four genes: defined in the
primary literature, independent of our data, and directly tied to the hypothesis.

**Blocker:** PMC's bot protection blocks downloading the xlsx files via script. They must be fetched
manually in a browser from the article page (`pnas.2418098121.sd04.xlsx` and others) and placed in
`data/raw/pnas2024/` with checksums.

### What This Does NOT Change

Test 1 compared supporting cell versus hair cell at P1 — that axis does not depend on class nomenclature
or on when closure occurs. The result stands. What changes is how region set B should be
defined in the next version, and that wording about "Class 2" in our documents must describe
zebrafish accurately.

## PNAS Supplements Ingested — Exact Enhancer Coordinates (2026-11-22)

The supplements were fetched manually and reside in `data/raw/pnas2024/` (gitignored; publisher files
should not be versioned). Ingestion: `scripts/ingest_pnas.py` -> `data/enhancers.json`.

**Genome build verified, not assumed.** SI Appendix: "Mouse data obtained from GEO: GSE150010".
The GEO metadata for GSE150010 specifies `Genome_build: mm10`. It is the same dataset already in
`data/raw/GSE150010/` and the same build AlphaGenome uses. The chain is closed.

### Mouse Enhancers at Atoh1 (mm10), Distance from the Gene's 3' End

| enhancer | coordinate | length | distance | class |
|---|---|---|---|---|
| Eh1 | chr6:64,733,919-64,735,537 | 1618 | 2.7 kb | 1 |
| Eh2 | chr6:64,798,886-64,800,138 | 1252 | 67.6 kb | 1 |
| Eh3 | chr6:64,822,805-64,823,797 | 992 | 91.6 kb | 1 |
| Eh4 (3 parts) | chr6:64,863,183-64,865,864 | 2681 | 131.9-134.0 kb | 1 |
| **Eh5** | **chr6:64,910,151-64,911,247** | 1096 | **178.9 kb** | **2** |
| Eh6 | chr6:64,914,597-64,915,007 | 410 | 183.4 kb | - |
| **Eh7** | **chr6:64,917,064-64,917,690** | 626 | **185.8 kb** | **2** |

### FINDING: Test 1's Atoh1 Window Missed Eight of Nine Enhancers

The analysis plan states that region set B is "+/-500 kb around Atoh1". The code uses
`WINDOW = 131_072` (AG2's `SEQUENCE_LENGTH_100KB`), i.e., **+/-65.5 kb**. The window became
`chr6:64,664,649-64,795,721`.

Of nine mouse enhancers, **only Eh1** lay inside. Both Class 2 enhancers — the ones the entire
project's hypothesis is about — lay 113 and 120 kb outside, respectively.

This is a discrepancy between plan and implementation, not a measurement error: the plan wrote 500 kb,
the code ran 65.5 kb, and nobody compared. Test 1's conclusion still stands (cell-type axis, pooled
over twelve windows, where the main signal did not beat the naive baseline), but the claim that
region set B covered the relevant enhancers was false.

**Action:** `SEQUENCE_LENGTH_500KB` (524,288 bp, +/-262 kb) covers all nine. A rerun
with that window is the next concrete step, and then on actual enhancer coordinates instead of
generic gene windows.

### Dataset S5: Mouse Class 2 Peaks Are SOX-Driven

HOMER enrichment of known motifs in mouse Class 2 peaks, top 5:

| motif | consensus | p |
|---|---|---|
| Sox3 (HMG) | CCWTTGTY | 1e-631 |
| Sox10 (HMG) | CCWTTGTYYB | 1e-581 |
| **Sox2 (HMG)** | **BCCATTGTTC** | **1e-527** |
| Sox21 (HMG) | BCCWTTGTBYKV | 1e-499 |
| Sox15 (HMG) | RAACAATGGN | 1e-492 |

The entire top list is the SOX family. That is independent support for the ON side of the OtoSwitch design:
the enhancer should be recognized by the supporting cell's own SOX factors. We already have the SOX2 matrix
(JASPAR MA0143.5) in `data/motifs/`.

## SERIOUS ERROR IN COORDINATES, Discovered 2026-11-22 Evening

While preparing the external validation, strand was required (TSS depends on it). That
check revealed that `scripts/fetch_regions.py` trusted UCSC's **fuzzy search hit**
instead of confirming gene identity. Three of ten coordinates were wrong:

| gene | we had | correct | error |
|---|---|---|---|
| **Gfi1 (mm10)** | **chr2:28,609,450** | **chr5:107,716,654** | **wrong chromosome — it was Gfi1b** |
| Sox2 (mm10) | chr3:34,560,381 (117 kb) | chr3:34,649,994 (2.5 kb) | it was Sox2ot, 89.6 kb off |
| GFI1 (hg38) | chr9:132,945,531 | chr1:92,473,042 | wrong chromosome |
| POU4F3 (hg38) | chr5:146,203,605 (138 kb) | chr5:146,338,838 (2.9 kb) | 135 kb off |

In addition: `Myo7a` is minus-stranded. Without strand, its TSS would have landed 58 kb off.

### Why It Was Not Caught Earlier

I flagged Sox2 and POU4F3 already on the morning of 2026-11-22 because their **length** looked
implausible. But Gfi1b is 12.5 kb — a completely reasonable size for Gfi1. **The size check
could not detect the wrong gene on the wrong chromosome.** An independent check of
gene identity was required, and it was only done now.

### Scope

The `Gfi1` window was included in region set B in Test 1 and Test 4, as one of twelve windows:

| run | window | rho |
|---|---|---|
| Test 1 (131 kb) | chr2:28,550,180-28,681,252 | +0.119 |
| Test 1 (524 kb) | chr2:28,353,572-28,877,860 | +0.192 |

So it was not a random window but the **Gfi1b locus** — a paralog expressed in
blood cells, not in the inner ear.

**The conclusions stand.** Test 1 gave NO-GO on a pooled signal across twelve windows; that one of them
was the wrong gene does not change the outcome, and the per-window values lay near the median. Test 4 partitioned
bins by ENCODE cCRE, not by gene. Plan B never used `regions.json` for training or
evaluation, and the head-to-head comparison used only Atoh1 and Pou4f3 — both correct.

However, **the claim that region set B consisted of four inner-ear genes was false**. It consisted of
three, plus a blood-cell locus.

### Action

`fetch_regions.py` now confirms every hit against `ncbiRefSeqCurated` with exact matching on
`name2`, and stores strand and TSS. The search hit is saved as `search_hit_was` so discrepancies
are visible. The regions have been re-fetched.

**Lesson:** a sanity check on size is not sufficient to verify identity. A
coordinate is verified only once the gene's name has been confirmed in an annotation database — not when
it "looks reasonable".

---

## 2026-11-23: Data Fetched from the Parallel Flotoswitch Project

A sister project (`~/Skrivbord/Flotoswitch`, `github.com/hencyber/Flotoswitch`) had already
downloaded primary data that this project lacked. That folder and repo are read-only to us and
have not been modified.

### What Was Fetched

| directory | contents | files |
|---|---|---|
| `data/raw/GSE150010_histones` | H3K4me1, H3K27ac, H3K27me3, H3K4me3, ATOH1 CUT&RUN; P1HC, P1SC, **P6SC**, P21cSC, P21uSC, E17HC | 22 |
| `data/raw/GSE150010_permissive` | P1SC 48 h permissive/non-permissive ATAC and H3K27ac CUT&RUN | 6 |
| `data/raw/ENCODE_brain_mm10` | ENCODE P0 mouse brain ATAC (`ENCSR310MLB`) and H3K27ac (`ENCSR094TTT`), IDR and replicated peaks | 4 |

All are mm10, the same build we already use (Rule 7). Every file carries `MANIFEST.json` with
GSM/ENCFF accession, source URL, md5, sha256, build, and peak count.

### Verification

All 32 sha256 checksums were recomputed independently in this repo against the manifest values: 32 OK,
0 errors. The filenames come from GEO's own supplementary filenames, so the stage labels (`P1SC`, `P6SC`,
...) are the authors', not applied after the fact. The data are gitignored (Rule 10).

`ENST00001118702` ("TBX2-208") looked like a fabricated Ensembl ID. It was checked against
Ensembl REST and **is genuine**: `protein_coding`, GRCh38, chr17, `ENSG00000121068`. The suspicion
was wrong, and that is the reason to verify rather than assert.

### What Was Deliberately NOT Fetched

- **Results, metrics, and conclusions.** In Flotoswitch the preregistrations and results sit in
  the *same* commit (`d004f64`, the entire repo has three commits). Rule 4 rests on the git timestamp
  showing that the threshold was set before computation. That evidence does not exist there, which does not
  mean any threshold was moved — only that it cannot be shown that it was not.
  Every number we want to use is recomputed here, under our own preregistration.
- **Trained `SmallCNN v2/v3` weights.** 12 channels and a different architecture from our model; not
  comparable with our metrics without retraining.
- **AP3 artifacts** (MPRA libraries, AAV plasmids, Pareto candidates). Rule 1: the stage-gate
  for AP3 is not open.
- **Human scRNA** (`GSE207817`, `GSE244056`, `GSE213796`, 301 MB). Belongs to AP2 and is left
  aside until AP1 is completed. The path is known when the gate opens.

### Why This Matters for the Maturation Axis

P1 -> P21 had been unevaluated because we only had ATAC. Now H3K4me1 exists for **P1SC, P6SC,
P21cSC, and P21uSC** — and the literature states that Class 2 closes between P1 and **P6**, not P1
and P21. The P6 timepoint is what makes the axis measurable.

An initial exploratory measurement (signal-weighted coverage at our mm10 coordinates, normalized
to the file's median peak) points in the expected direction:

| stage | Class 1 (n=6) | Class 2 (Eh5, Eh7) | ratio k2/k1 |
|---|---|---|---|
| P1SC | 2.625 | 3.257 | 1.241 |
| P6SC | 1.192 | 1.370 | 1.150 |
| P21cSC | 0.801 | 0.506 | 0.631 |
| P21uSC | 1.406 | 1.082 | 0.770 |

Eh7 individually: 3.53 (P1SC) -> 0.62 (P6SC) -> 0.30 (P21cSC).

**This is not a result.** It is a preliminary look showing that the data are sufficient to
ask the question. Two objections are already visible: Class 1 also drops (a global decline,
so the ratio is the interesting metric, not the level), and spread between replicates is large
— the P6SC replicates give 0.454 vs 2.286 for Class 2, a fivefold difference at n=2 without IDR.
The numbers above may therefore not be cited, and no threshold has been set from them. The maturation axis
will be preregistered separately, with a null distribution and the control arms required by Rule 2.

---

## 2026-11-23: Audit of Flotoswitch — What Held, What Cannot Be Shown

Review of the sister project `~/Skrivbord/Flotoswitch` (14,500 lines of code, 741 lines of docs, 3
commits, all dated 2026-11-23). That folder and repo are read-only to us and remain unchanged.
Note: the working tree there had 30 uncommitted changes before we started — reading could not have
caused them, but unsaved work exists.

### What Held, Independently Verified

**1. ATOH1 CUT&RUN separates Class 1 from Class 2 in mouse.** This is the audit's most important finding.
Independent measurement on `GSM4519392/93_E17HC_ATOH1_CutnRun`, highest overlapping `signalValue` per
element, both replicates:

| element | class | rep 1 | rep 2 |
|---|---|---|---|
| Eh1 | 1 | 35.7 | 50.6 |
| Eh2 | 1 | 25.2 | 42.0 |
| Eh3 | 1 | 57.6 | 77.3 |
| Eh4 (3 parts) | 1 | **0.0** | **0.0** |
| Eh5 | 2 | 0.0 | 0.0 |
| Eh6 | - | 0.0 | 0.0 |
| Eh7 | 2 | 0.0 | 0.0 |

Until now the Class 1/2 label in `data/enhancers.json` had been **transferred from zebrafish** — that
is stated explicitly in the file's `_provenance`. Now there is physically measured ATOH1 binding in mouse
supporting the split: Class 1 Eh1–Eh3 are ATOH1-bound, Class 2 Eh5/Eh7 are not.

**And a correction:** `Eh4` is labeled Class 1 in our file but does not bind ATOH1 at all. Class 1 is
therefore not a homogeneous group in mouse, and three of our six Class 1 elements are Eh4 segments. Any
analysis using "Class 1" as a contrast group would have been half composed of elements that do not
belong there. Flotoswitch reports higher absolute numbers (55.9 / 47.6 / 127.3) than we obtain, presumably
a different aggregation than max — but the zeros are exact in both measurements and the pattern is identical.

**2. The normalization trap.** Flotoswitch warns that per-window normalization inflates Eh5 in
silent P21cSC windows, and has a separate `measure_genome_normalized_signal()` for it. We tested
both approaches on the same data:

| element | per-window, log2(P1SC/P21cSC) | genome-normalized |
|---|---|---|
| Eh5 | **-1.00** (rises 2x) | **+1.93** (drops 3.8x) |
| Eh7 | +0.15 | +3.03 |

**Opposite sign on the project's central claim.** The cause: the entire Atoh1 locus is silenced 6.8x from
P1SC to P21cSC (window mean 0.234 -> 0.090 -> 0.034), and per-window normalization divides
away exactly that.

Our `measured.py::population_signal` normalizes per window. That is **right for the cell-type axis**
— P1SC and P1HC share the locus level, so the window mean is pure depth difference — and **wrong for
the maturation axis**. The function is not modified, since already-reported cell-type results rest on
it; the maturation axis gets its own path. See `docs/mognadsaxel_prereg.md` Section 3.

The numbers in the previous entry (exploratory H3K4me1 coverage) used a third variant,
scaling by the file's median peak. They are therefore not comparable with either row above and must
not be cited.

**3. Replicate concordance in H3K4me1 ground truth**, independent measurement, chr6+chr18, 1 kb bins, bins called in
both replicates: P1SC 0.629 · P1HC 0.658 · P6SC 0.560 · P21cSC 0.563 · **P21uSC 0.407**.
This is the reproducibility ceiling and is what sets the threshold in the preregistration, not a
guess. P21uSC is the weakest in the entire material.

**4. `ENST00001118702` ("TBX2-208")** — verified against Ensembl REST, genuine (see previous
entry).

### What Cannot Be Shown, and Is Therefore Not Fetched

**The preregistrations and results sit in the same commit** (`d004f64`; the repo has three commits,
all on the same day). Rule 4 rests entirely on the git timestamp showing that the threshold was set before
computation. That evidence does not exist. That does not mean any threshold was moved — only that
it cannot be shown that it was not, and a number without that evidence is no stronger
than a post-hoc narrative.

Therefore no metrics, no conclusions, and no thresholds are fetched. Specifically, this also applies to the
claims that look most useful: the `SmallCNN v2/v3` results, the Test E1/E2/E3 figures,
the `Lfng RE1-RE3` coordinates (PNAS 2025, we do not have the paper — coordinates we cannot trace
to a primary source are not used), Dataset S4D's 82.5% (must be read from our own `sd04.xlsx` before
being cited), and all PMID, FDA, and ClinicalTrials claims, several of which lie beyond
our knowledge cutoff and none of which have been verified here.

Nor: trained `SmallCNN v2/v3` weights (12 channels, different architecture — not comparable with
our metrics), AP3 artifacts (MPRA libraries, AAV plasmids; Rule 1, the stage-gate is not open),
or human scRNA (AP2).

### Noted Without Being Fetched

Two of Flotoswitch's own outcomes are worth remembering because they point toward our limitations,
not our strengths: their Test C1/C2 gives `FAIL` because `SmallCNN` does not beat AG2 on AUROC
over unselected windows at Atoh1/Pou4f3 (we never measured unselected windows), and their Test A1
gives `FAIL` on replicate concordance in the ATAC ground truth. Both touch weaknesses we already listed in
`sjalvgranskning.md`. They are mentioned here as secondhand reports, not as results.

---

## 2026-11-23: Dataset S4D's 82.5% Verified from the Primary Source

The sister project cited "82.5% (5,124 / 6,208) of Class 2-like peaks lose accessibility
between P1 and P6". The number has now been read from our own copy of the paper
(`data/raw/pnas2024/pnas.202418098.pdf`, main text):

> "revealed 6,208 Class 2-like peaks associated with 1,143 early HC [genes] ... 82.5 % of
> Class 2-like peaks (5,124) lost accessibility in SCs (log2FC < -0.5) from P1 to P6"

**Genuine, and accurately cited.** Two clarifications: the measurement is for **ATAC accessibility**, not
H3K4me1, and the paper's text says 1,143 genes whereas `sd04.xlsx` sheet "Dataset S4D" has 1,142
data rows. Our own H3K4me1 measurement gives 64.3% across 2,593 peaks on chr6/chr18 — same direction,
lower magnitude, different mark.

Also fetched: `data/raw/ucsc_mm10/ncbiRefSeqCurated.txt.gz` (sha256 in `MANIFEST.json`) for TSSs of
the S4D genes and for TSS distances in the matched background. Individual per-gene API calls are not feasible
for 1,142 genes; the table is the same source and same track used by `fetch_regions.py`.

---

## 2026-11-23: GSE150010 Has No P6 SC ATAC — A Gap in the Published Documentation

PNAS 2024 states in the methods (SI Appendix, "Differentially accessible peaks near HC genes") that
Class 2-like peaks were determined with DiffBind on "previously published HC and SC chromatin
accessibility data(15)", and the Fig. 6 legend states "Class 2 peaks are selectively accessible in
P1 SCs versus P1 HCs and **P6 SCs**". Ref 15/39 is GSE150010.

**We inspected every sample in GSE150010:** 81 samples via GEO `targ=gsm`, and its three
subseries GSE150000 (48), GSE150001 (7), GSE150002 (26) — 48+7+26 = 81, i.e., complete coverage.
P6SC exists **only** as `H3K4me1_CutnRun` and `H3K4me3_CutnRun`. **No P6 SC ATAC-seq
exists in the study.**

Either the authors used H3K4me1 at P6 as an accessibility proxy without stating so, or
data that were never deposited. It cannot be determined from here, and it cannot be solved
computationally: SRA also lacks the reads, because the sample does not exist.

Furthermore: GEO deposited **only `.narrowPeak`** for all samples (no BAM, no bigWig), so
DiffBind cannot be re-run. An attempt to emulate it with `signalValue` ratios yielded 22,000–28,000
peaks almost independent of threshold, versus the paper's 6,208 — the cause is that a peak not
*called* in P1HC gets the value 0 instead of its actual coverage. **Peak calls cannot emulate
read-based differential analysis.**

Locally we have none of `bowtie2`, `bwa`, `hisat2`, `macs2`, `samtools`, `bedtools`, or `sra-toolkit`.

**Consequence for the project:** the paper's 82.5% measurement cannot be reproduced by anyone from the
public material. Our maturation measurement is performed on H3K4me1, the only mark available at P6, and must
therefore not be compared against 82.5% as if they measured the same thing. See
`docs/klass2_genomtackande_resultat.md`.

### Correction to Part 1

Part 1 described Class 1 as "hair-cell enhancers that were never SC-active". That applies to
ATOH1 **binding** (Eh1–Eh3 bind, Eh5/Eh7 not at all), but **not accessibility**: in P1 ATAC,
Eh1 and Eh3 are open in both SC (11–23) and HC (7–14). The paper's Fig. 6 legend confirms this —
Class 1 is defined by closing at P6, not by HC selectivity. The error does not change Part 1's
outcome, since Class 1 was not used as a contrast group there, but the reasoning was wrong.

---

## 2026-11-23: GSE224563 Solves the Accessibility Axis; H3K27ac After P1 Does Not Exist

Systematic GEO search for the data the synthesis concluded were missing. See
`docs/externa_data_mognadsaxeln.md` for the full inventory and verified file sizes.

**The finding:** GSE224563 (Nguyen et al., *PNAS* 2023, PMID 37549271, mm10) has sorted
supporting cells at **P1, P8, and P21** with CUTAC H3K4me2 (accessibility), H3K4me1, H3K27me3, and
WGBS — two replicates per cell, all as **bigWig**. Plus scMultiome ATAC at P1, P8, **P70
wildtype, and P70 deafened**.

Three obstacles fall at once: (1) accessibility at mature ages in sorted supporting cells, which
GSE150010 lacks completely; (2) H3K4me1 at the same three ages from a **different lab and different protocol**,
i.e., an independent replication of our negative result with the direction predicted in advance;
(3) bigWig instead of peak calls, which solves the pseudocount problem that made
DiffBind emulation impossible. `pyBigWig 0.3.30` is already in `.venv`.

**H3K27ac after P1 does not exist.** All mouse series in GEO with H3K27ac and cochlea inspected at
sample level: sorted supporting cells with H3K27ac exist only at P1. The only adult H3K27ac is whole
cochlea in a single replicate (GSE303887), where hair cells, supporting cells, *stria vascularis*, and neurons
are mixed. The two-step hypothesis in Section 5 of the synthesis can therefore not be tested directly — but CUTAC
measures accessibility, the other leg of the same hypothesis.

**Note on the paper:** Nguyen et al. themselves write that the loss of transdifferentiation capacity
was previously linked *"in part"* to H3K4me1 decommissioning, and put forward DNA methylation as
what replaces H3K27me3 repression. The field has thus itself moved away from H3K4me1 as the
entire explanation. Our negative result is in line with that shift.

### Methodological Note: 403 Does Not Mean "File Missing"

NCBI's FTP mirror returned `403` on randomly different files on each attempt. At first it looked as if
several samples lacked files. On rerunning, the errors shifted — pure rate limiting — and
GEO's own download page (`/geo/download/?acc=GSM...`) confirmed all 14 files. The same kind of
false negative that Rule 12 exists for, and FTP directory listing did not work as a check either.
**Use GEO's download page, not FTP HEAD, to determine whether a file exists.**

---

## 2026-11-24: The H3K4me1 Result Did NOT Replicate in GSE224563

Preregistration `a982bb0` with **direction predicted in advance**. Outcome: P1 (positive control)
PASS, R1/R2/R3 FAIL. See `docs/replikering_h3k4me1_resultat.md`.

On the preregistered primary metric P8, the difference is **-0.041** vs the original's **-0.262** —
the sign matches, the magnitude is one-sixth, and p = 0.011 misses the 0.01 cutoff.

**The positive control passes**, and that is what makes the outcome sharp. Class 2-like
peaks, defined from GSE150010 ATAC, are H3K4me1-enriched in P1SC versus P1HC in GSE224563 with
median +0.669. The two labs sort comparable cells and SC selectivity transfers across
marks. This is not a technical failure — it is the maturation axis that does not replicate.

**Action, per the preregistration:** the Class 2 set may not be used as if it predicted
decommissioning. What has been tested and holds is its cell-type selectivity (P1 in both datasets,
plus SOX2 enrichment 35.3% vs 26.3%). What does not hold is the link to maturation. The set is
therefore usable as an SC-selective, SOX-enriched region set — nothing more. The scATAC track must
not be run with it as a maturation predictor.

### One Line I Did Not Highlight

At P21 the difference is -0.291 (p = 0.001), almost identical to the original's -0.262. That is NOT a
replication: P8 was preregistered as the primary metric, and the age pattern is inverted between
datasets (GSE150010 strong at P6 and gone at P21c; GSE224563 gone at P8 and strong at P21).
With four age comparisons across two datasets, a chance resemblance in magnitude is not a finding.
Noted here so that it cannot be picked up later as if it were one.

---

## 2026-11-24: Multiome Gate Fails — Fragment Files Will Not Be Fetched

The four multiome h5 files (199 MB) were fetched before the fragment files (5 GB) as a deliberate gate. 4/4
sha256 OK. The gate fails. See `docs/externa_data_mognadsaxeln.md` Section 8.

**Cause:** the multiome samples are whole cochlea, not sorted sensory epithelium. At P8, **51.9% of
cells are Mpz+** (Schwann cells). At P70 there are **no hair cells at all** (Pou4f3 and Atoh1 in 0.0%
of cells), and the entire sample is 396 and 754 cells respectively, of which 41–48% are non-sensory epithelium.

My first criterion (">= 3x enrichment vs other cells") gave the right answer for the wrong reason: at P70wt
all six clusters were annotated as supporting cell, making a ratio against other cells meaningless. The check
against absolute marker levels confirmed the no but changed the cause — from "no enrichment" to "wrong
tissue composition and too few cells".

**Correction:** I wrote yesterday that P70-deafened is "OtoSwitch's actual target cell ... and it exists
measured". That was too optimistic, written from the sample list and the paper's abstract before
measuring in the files. The data exist but cannot carry the question.

**Note on Hes5:** from 0.3% at P70 one must NOT conclude that the Sox2+ cells are not
supporting cells. Hes5 is a Notch target in neonatal supporting cells and declines with maturation — precisely the
kind of marker fallacy that Rule 13 and the clustering have already punished us for.

**Scope:** the authors clearly identified supporting cells in these samples. That we cannot
do so says first and foremost something about our panel and our cell count.

---

## 2026-11-24: H3K27ac at P1 Confirms the Class 1/2 Split — Second Independent Mark

When specifying the missing experiment I needed an expected outcome for the
cell-type control, and first cited the sister project's numbers. Under the 2026-11-23 decision,
their metrics may not be used, so the numbers were re-measured from primary data (GSE150010, genome-normalized H3K27ac,
both replicates, our mm10 coordinates):

| element | class | P1SC | P1HC | log2(SC/HC) |
|---|---|---|---|---|
| Eh5 | 2 | 1.541 | 0.122 | **+3.55** |
| Eh7 | 2 | 1.331 | 0.066 | **+4.14** |
| Eh1 | 1 | 0.308 | 5.383 | **-4.09** |
| Eh3 | 1 | 0.000 | 4.565 | **-8.84** |

**Class 2 is strongly SC-specific in active enhancer marking, Class 1 strongly HC-specific** —
over 12 log2 units of span. Together with ATOH1 CUT&RUN (Eh1–Eh3 bound, Eh5/Eh7 zero),
**two independent marks yield the same split**. This is the project's best-supported biological finding.

**And a note on comparability:** Flotoswitch reports +5.69 / +6.02 for Eh5/Eh7 and -2.46 /
-6.41 for Eh1/Eh3. Signs and pattern match exactly; magnitudes differ by ~2 log2 units
throughout. Likely a different normalization. That two measurements on the same rows can be
consistent in direction but not in level is a concrete argument for always stating the
normalization explicitly.

---

## 2026-11-24: Criteria K0–K4 as Code; Two Bugs Caught by Tests

`src/otoswitch/criteria.py` (pure functions), `tests/test_criteria.py` (32 tests against
hand-calculated answers), `scripts/run_experiment_criteria.py` (execution + evaluability).
See `docs/experiment_som_saknas.md` Section 10.

**K0 is runnable today** and was run: median log2(P1SC/P1HC) = +0.4878 across 4,567 peaks, with
Eh5 +3.46, Eh7 +3.95, Eh1 -4.01, Eh3 -8.84. Within 0.2 log2 units of the independent
measurement the same day — two implementations agreeing within that tolerance.

### Bug 1: The Permutation Test Degenerates on Bimodal Data

`permutation_p` on two sharply separated constant distributions gave **p = 0.47 despite a
difference of 5.0**. Cause: when pooled, the median of each random half lands on the boundary
between modes and jumps between them. K1 and K2 therefore use bootstrap CIs. Warning added in
the docstring, and a test pins the degeneration so it is not silently masked.

**Does NOT affect earlier results.** Checked: the Class 2 analysis's log2(P1SC/P6SC)
distribution has 89.5% unique values, most common value in 5.8% of cases, smooth quantiles.
Continuous, not bimodal. The reported p-values stand.

### Bug 2: "NO-GO" for an Experiment Never Performed

`verdict()` treated a **missing** criterion as a **failed** one, so a run with only
K0 reported "NO-GO (K1 fails)". That could have been read as a scientific outcome.

Fixed with explicit precedence: K0 fails -> NOT INTERPRETABLE; K1 fails -> NO-GO; any mandatory
criterion missing -> NOT EVALUATED. The first two apply even when later criteria were not run.
Regression test added.

The bug was only in reporting, not in measurement. **A criterion that could not be run
is not a negative result** — and the code must not be able to claim otherwise.

---

## 2026-11-24: Code Review Yielded Six Findings; One Preregistered Outcome Changed

Full report: `docs/granskning_20261124.md`. Six confirmed findings in `src/otoswitch/` and
`scripts/`, all fixed, all maturation analyses recomputed.

**The replication outcome moved from NOT REPLICATED to PARTIALLY REPLICATED.** R1 required p < 0.01
and sat at 0.011 — just above. With the fixed code it sits at 0.0030. Thresholds in `a982bb0` are
unchanged; two bugs in the implementation were fixed.

The conclusion became more precise, not more favorable: **the direction replicates (-0.048, same sign as
the original's -0.248), the magnitude does not** (2.7x below the R2 window [0.131, 0.524]). R2 and R3 still
fail.

To be clear about boundaries: I changed code, not thresholds, and one of the bugs meant that
the code did not even implement the condition stated in the preregistration. Still, the outcome crossed
a threshold, and it must be read with that knowledge. Old code: `9875559`. New: HEAD.

### The Two That Mattered

**1. `maturity._profile` did not measure the whole region.** `(end - start) // bin_size` ignored everything
after the last full bin — on average 10.9% of each Class 2-like peak, up to 49.7%. Eh5 (1,096 bp)
was measured as 1,000 bp. Regions narrower than `bin_size` also produced an empty profile and thus NaN, which
makes criteria FAIL and looks like a negative scientific outcome instead of a data error.

**2. The reproducibility condition was asymmetric.** "Called in both P1SC replicates" was
implemented as "called in replicate 1 and overlapping anything in replicate 2". The set depended on
file order: 81,980 vs 92,441 reproducible peaks. Now `consensus_reproducible()`, symmetric
by construction.

### Other Findings

NaN produced invalid JSON in reports (now `null`); the runner duplicated the profile code and therefore gave
different answers from the module; the multiome gate's ratio became NaN at a single cluster and was silently read as
a no.

### What Recomputed Numbers Showed

Class 2: 4,567 -> 4,378 peaks, M1 -0.262 -> -0.248, SOX2 35.3/26.3% -> 37.6/28.9%. **All
conclusions unchanged** (NO-GO). Part 1 unchanged. Rule 12 check unchanged (Eh5 76.0th
and Eh7 90.0th percentile, both below 95). Cell-type axis completely unaffected — it goes through
`measured.py`, where 524288/128 = 4096 divides evenly.

### Correction of My Own Phrasing from Yesterday

I described the discrepancy between the runner and the standalone measurement (Eh5 +3.455 vs +3.55) as
"a binning detail" and "a reasonable consistency check". That was wrong. It was two implementations
of the same thing, one of them buggy. After the fix, both give +3.551. **Two different answers to the same
question are not a consistency check — they are a bug that was not investigated.**

Test suite: 31 -> 85 tests.

---

## 2026-11-24: `AGENTS.md` Is a Symlink to `CLAUDE.md`, Not a Copy

An untracked `AGENTS.md` appeared in the repo, byte-identical to `CLAUDE.md` — likely mirrored by
some tool. Three options, and the choice is about what happens when the files drift apart.

| option | risk |
|---|---|
| gitignore | The file becomes unversioned and can remain with old rules when `CLAUDE.md` changes. A tool reading `AGENTS.md` then follows **stale project rules**, silently. |
| commit as copy | Two files with the same content that must be kept in sync by hand. Drift is not a risk but a matter of time. |
| **symlink** | No drift is possible. Both filenames work, a single source of truth. |

**Chosen: symlink**, relative, `AGENTS.md -> CLAUDE.md`. Git stores it as mode 120000.

Why it is the *safest* and not just the cleanest option: the project rules govern every
analysis in the repo. A second copy of them that goes silent and stale is precisely the kind of failure that is
hard to detect — no alarm rings when a tool follows the wrong rules file. If the symlink
fails somewhere (Windows checkout, tools that do not follow links), on the other hand,
it fails **visibly** instead of silently serving outdated rules. A loud failure is better than
a silent failure.

Checked before switching: no code, no CI step, and no config reads either
file (grep over `*.py`, `*.yml`, `*.toml`), and CI runs on `ubuntu-latest` where symlinks work.

---

## 2026-11-24: Peak Calling Explains Only 16% of the Magnitude Drop — The Guess Was Mostly Wrong

Preregistration `5ef6bdf`, result `docs/representationstest_resultat.md`.

The project had stated that the replication's magnitude drop (-0.248 vs -0.048) was "most likely" an
artifact of GSE150010's peak calling. That was a guess. Now measured, entirely within GSE224563 so that
lab, protocol, and ages are constant and only the representation varies:

| arm | difference |
|---|---|
| A continuous bigWig coverage | **-0.0481** |
| B same data, thresholded so genomic fraction matches GSE150010 peak coverage | **-0.0796** |
| GSE150010 (narrowPeak) as reference | -0.248 |

Thresholding amplifies by 1.65x. To reach -0.248 it would have needed to amplify by 5.2x. **Representation
accounts for 16% of the gap; the rest lies in lab, protocol, or P6 versus P8.** Outcome:
PARTIAL EXPLANATION (P1 and R1 PASS, R2 FAIL).

**Arm A gave -0.0481 — the exact replication value.** Same data through a different code path, same answer
to four decimal places. That was the test's reference point and what made the result decidable.

### Why the Reference Point Was Decisive

Four configurations gave four answers: arm A ranged from **+0.091 to -0.098**, arm B from +0.011
to -0.271, and the fraction of the gap from -51% to 115%. At n in the hundreds, a median difference
of 0.05 is not estimable — CIs overlapped throughout.

Only the full genome-wide run reproduced arm A's reference value. **Without a
prespecified number to hit, any one of the four could have been chosen and rationalized after
the fact.** That is the concrete reason an analysis should have a built-in check against a known
value, not just preregistered thresholds.

### One Deviation I Made and Reverted

Two of the runs were restricted to chr6+chr18 — introduced during debugging to match where
thresholds had been calibrated, but that was NOT in the preregistration and cut n from 4,378 to 463.
Fixed by calibrating thresholds genome-wide instead; the target fractions (4.79% / 4.06%)
are the locked ones.

---

## 2026-11-24: Flotoswitch v0.5.0 — Code Flow Runs OtoSwitch -> Flotoswitch

Full review: `docs/granskning_flotoswitch_v050.md`. Folder and repo unchanged; read-only
inspection.

**The finding that changes everything else:** Flotoswitch v0.5.0's `src/otoswitch/criteria.py` contains
identifiers I coined in THIS project today — `K0_celltypskontroll`, `K1_tappar_h3k27ac`,
`K2_specifik_mot_bakgrund`, `failure_scenario` (7 occurrences in both), `consensus_reproducible`,
the same `REQUIRED` tuple, plus our NaN fix and our caliper matching. Our file was created at **10:08**
(`07e0f10`), theirs at **18:02** (`9ad6b8c`) — eight hours later. Their README states that they read
`../OtoSwitch`.

That the same person copies their own work between their own repos is legitimate. The epistemic
consequence is non-negotiable: **Flotoswitch's Phase 5 cannot serve as independent confirmation of
anything in OtoSwitch.** Their analyses use our criteria and our thresholds.

**And I came close to counting it as such.** During the review I initially described their Phase 5 FAIL
on methylation as "independent convergence" with our H3K4me1 results. That was wrong — it is our own
method on a different mark. Precisely the circularity Rule 2 exists to prevent.

### What Is Worth Taking: The Pointer to the Methylation Axis

Verified against GEO, not against their claim. GSE224563 has, as bigWig in mm10:

- **WGBS** at P1_HC, P1_SC, **P6_SC**, P21_SC, and **P6_SC_DAPT** (10 files)
- **H3K27me3** CUT&Tag at P1_HC, P1_SC, P8_SC, P21_SC (8 files)

**DNA methylation exists at P6** — the exact age the literature points to, and the mark Nguyen et
al. identify as the mechanism. Plus a Notch-inhibited perturbation.

### Correction of a Factual Error in Our Own Synthesis

`mognadsaxel_syntes.md` stated "the maturation axis can therefore only be measured in H3K4me1". That is wrong. What
does not exist at P6 is **accessibility and acetylation**; methylation and H3K27me3 do exist.

Worse: **our own inventory contradicts the claim.** `externa_data_mognadsaxeln.md` has the row
`| WGBS (metylering) | ✓✓ | – (P6 ✓✓) | ✓✓ |`. We noted that the data existed and then wrote a
conclusion that ignored it. Our own error, though it was inspecting their Phase 5 that exposed it.

### Methodological Lesson

**Code reuse across one's own projects makes them dependent, and the dependency is invisible in
the result files.** None of their JSON reports state that the criteria come from here. Had I
not recognized my own identifier names I would have counted their Phase 5 as independent.

Argument that every result file should carry provenance for its **method**, not just for its data —
in the same way our CI already requires `git_commit` and `genome_build`.

---

## 2026-11-24: Methylation Axis Tested Against EXTERNAL DMR Calls — Class 2 Is Depleted

Preregistration `f53153c`, result `docs/dmr_anrikning_resultat.md`.

The review of Flotoswitch revealed that methylation exists at P6. Instead of a fourth
continuous signal test — and instead of relying on their Phase 5, which is built on our own code —
we used **the authors' own DMR calls**, deposited in GSE224563: an external region set computed
by them, with their methods, on their data.

| DMR set | Class 2 | background | enrichment | p |
|---|---|---|---|---|
| **de novo SC-specific** | 0.55% | 1.14% | **0.48x** | 0.999 |
| de novo HC-specific | 0.82% | 1.76% | 0.47x | 1.000 |
| de novo common | 4.77% | 5.59% | 0.85x | 0.958 |
| pre-established | 1.60% | 1.17% | **1.37x** | 0.057 |

**E1 fails.** Class 2-like peaks are not enriched in de novo SC-specific DMRs — they are
depleted. Matching held (ATAC median 1.2550 vs 1.2128), and because the background also consists of
ATAC-open peaks, the general hypomethylation of open chromatin is controlled for.

**E2 passed but means nothing**: both values are depletions (0.48 vs 0.47), so
"SC more than HC" is true in the third decimal place of two nearly identical negative numbers. Fifth example
in the project of a criterion passing for the wrong reason.

`pre-established` is the only set with enrichment (1.37x), but p = 0.057 vs preregistered 0.01 —
not a result, noted because it is the only thing pointing the other way.

**Status:** four tests, three marks, two datasets, and now an external region definition. The premise's
prediction has received no support in any of them. That is not the same as proving the premise wrong, but
it is four independent attempts to find the support where it ought to be.

### Hazard: Swapped Labels in GSE224563's DAPT Samples

GSM7026040 has title `..._TDT_GFP_WGBS_rep1` but filename `..._TDT-cSC-...`; GSM7026042 has the
reverse. GSM7026044 is titled `P6_SC_DAPT...` but has `developmental stage: P0`, plus explant culture
and Lfng-creERT2/Atoh1-GFP versus P6_SC's in vivo NuTRAP. **No DAPT contrast is safe from the
public material**, and the contrast that would have been cleanest (GFP+ vs GFP- in the same explant) is
the exact one with swapped labels. Would have inverted the entire analysis if used.

---

## 2026-11-25: The Model Separates Open from Closed at AUROC 0.96

Preregistration `330b4d6`, result `docs/bakgrundstest_resultat.md`.

Plan B was trained solely on peaks and had never been evaluated on a closed region. The claim
rho = 0.4255 therefore concerned relative signal AMONG peaks. For the project's goal — a synthetic
enhancer — an oracle is needed that can score a CONSTRUCTED sequence, and a ranker of known
peaks is not enough.

6,391 open vs 6,391 closed 1 kb windows on chr6/chr18. Closed = zero overlap with any peak
in any of 30 measurement files (164,466 merged intervals).

| arm | AUROC | 95% CI |
|---|---|---|
| **model** | **0.9594** | [0.9562, 0.9627] |
| GC content | 0.7910 | [0.7837, 0.7984] |
| permuted | 0.4957 | - |

**B1, B2, B3 pass.** The model generalizes to a region class it was never trained on. First
clearly positive preregistered outcome in two days — and it concerns the tool, not the premise.

### Two Things Not to Overinterpret

**Random genome is an easy negative.** GC content alone reaches 0.79, showing that negatives
differ in base composition. The hard task for design — distinguishing a sequence that LOOKS
like an enhancer from one that functions — is not tested and requires MPRA.

**B3 gave +0.5736 vs the reference's 0.4255.** That is NOT an improvement, just a somewhat easier
region set (consensus peaks on chr6/chr18 centered to 1 kb). The criterion was set as an
interval 0.25–0.65 specifically to catch both degradation and implausible inflation. The governing number
remains 0.4255 on the reference set.

Closes a gap in `sjalvgranskning.md` (new item 10).

---

## 2026-11-25: The Model's SC Selectivity Is SOX-Driven — The Design Rule Holds

Preregistration `fa292ec` with addendum `f293f60`, result `docs/motivberoende_resultat.md`.

| set | n | d_sox | d_rand | difference | 95% CI |
|---|---|---|---|---|---|
| **A Class 2-like** | 2,018 | 0.2587 | 0.0073 | **+0.2572** | [+0.2247, +0.2892] |
| B matched background | 1,322 | 0.0636 | 0.0036 | +0.0679 | - |

Destroying SOX2 sites lowers log2(P1SC/P1HC) by 0.26; destroying the same number of bases
elsewhere lowers it by 0.007. The effect is **3.8x larger in Class 2-like peaks** than in matched
non-Class-2 peaks. Dinucleotide shuffling lowers it by 1.97 — the floor works, the model reads order.

**S1', S2', S3' pass.** Third positive outcome in a row on the tool side:
(1) beats AG2 by +0.198, (2) AUROC 0.9594 open vs closed, (3) SOX-dependent rule.

That third one was what was missing to make design defensible. A candidate that scores well for
an unknown reason cannot be improved, debugged, or defended.

### The Original Design Was Not Evaluable

The first run gave NO-GO, invalid: SOX2 hits per element were 1, 0, 0, 1. Class 2 peaks have
0.64 hits on average and 46.2% have at least one, so four elements were too few. The addendum changed the
UNIT OF ANALYSIS to ~2,000 peaks with a paired design. No thresholds changed. Both are in git in
order.

Sixth time a preregistered criterion measured the wrong thing — first time the cause was too little data
per unit rather than the wrong comparison.

### One Observation Worth Remembering

Eh7 has **zero** SOX2 hits yet retains +2.586 in selectivity. Its selectivity therefore comes
from something other than SOX2 MA0143.5 — consistent with the paper's top-ranked motif being **Sox3**, and
the SOX family sharing the core motif CCWTTGT. A family-wide ablation would be stronger.

The model also gives Eh5/Eh7 positive and Eh1/Eh3 negative selectivity — the same polarity as our
H3K27ac measurement and as ATOH1 CUT&RUN. Three independent measures of the same split.

## 2026-11-25: The CNS Channel Works but Cannot Certify Silence — AP3 Does Not Open

Preregistration `2b4901f`, result `docs/hjarnkanal_resultat.md`. Six-channel model trained on
531,985 windows (430,607 train), 975,238 parameters, GPU, best val loss 0.25516 at epoch 8.

**C1 PASS:** the brain channel gives rho = +0.5111 [0.5026, 0.5188] vs naive 0.2371, GC 0.1814,
permutation 0.0030. Non-overlapping intervals.

**C2 PASS:** cell-type axis unchanged, rho = +0.4311 [0.3931, 0.4744] on the exact 1,809 windows
used by the reference (0.4255). Six outputs cost nothing.

**C3 FAIL:** Eh5 and Eh7 measure **exact zero** in P0 brain yet are predicted at the **65.8th and
75.9th percentiles**.

### Rule 12 Check: Not a Threshold Artifact

The model CAN predict low (14.5% of test windows get exact 0) and genuinely separates
(median 0.0754 for measured closed vs 0.8749 for open — **11.6x**). Yet only 30.5% of
measured closed windows fall below p25, and Eh5/Eh7 lie above the MEDIAN. Even a requirement of "below
the median" would have failed.

**Likely cause:** Eh5/Eh7 are strong, open, SOX-rich elements. The model has learned that such sequences
look like enhancers, and enhancer-like sequence triggers EVERY tissue channel. That Eh1 gets the
highest value of all four and is actually the only one with measured brain signal shows the channel is not
blind — but it cannot say no.

**That is precisely the failure mode that makes AP3 indefensible.** A designed enhancer is maximally
enhancer-like. A screen that cannot say no is not a screen.

### Consequence

**AP3 does not open.** The stage-gate holds, now for a measured reason instead of a formal one.

Next step per the preregistration: negative tissue that shares epithelial context with the cochlea.
ENCODE P0 forebrain is whole tissue dominated by neurons and glia — a model asked to learn
"inactive in CNS but active in supporting cell" risks instead learning to separate brain from
epithelium.

The six-channel model can still replace the four-channel model: it costs nothing on the cell-type axis and
ranks CNS risk, even though it cannot certify silence.

## 2026-11-25: Strength Predicts Promiscuity — The Preregistration's Next Step Was the Wrong Action

Diagnosis after the C3 failure, before the next preregistration. `docs/exklusivitet_prereg.md` Section 1.

The C3 preregistration stated the next step as "negative tissue that shares epithelial context with
the cochlea". **That diagnosis did not hold on inspection.** Measured data on chr6/chr18:

| P1SC strength | n | fraction with brain = 0 |
|---|---|---|
| p50-p75 | 7,545 | 85.1% |
| p90-p95 | 2,467 | 53.6% |
| p95-p99 | 1,966 | **32.3%** |
| p99-p100 | 490 | **21.0%** |

**The stronger the cochlear peak, the more likely it is also open in brain.** Among the top 5%,
only 30.1% are brain-closed.

The model is therefore not underfitting — it has learned a real relationship. Giving Eh5/Eh7
high brain values is that rule applied, and Eh5/Eh7 (99.4th and 99.6th percentiles, brain = 0)
belong to the 21% exception.

**More negative tissue of the same kind does not fix this.** The problem is not that brain is a poor
negative, but that tissue exclusivity is the rare case among strong enhancers.

### Two Consequences

**For design:** a sequence optimized for high SC activity will resemble the strong
majority, which is usually promiscuous. "High activity + CNS silence" is therefore not only hard
to verify — it may be intrinsically rare, achieved by ~21–30% of the strongest natural
cochlear enhancers. The design objective must optimize AGAINST promiscuity, not only FOR activity.

**For the next test:** the question is reframed. Not "can the model say no" but "is
tissue exclusivity predictable from sequence, with strength controlled out". Preregistered in
`docs/exklusivitet_prereg.md` with P1SC strength as a mandatory comparison arm — that is the rule
that fails C3, and if sequence does not beat it we have nothing new.

## 2026-11-25: Tissue Exclusivity IS Predictable from Sequence — AP3's Safety Arm Is Buildable

Preregistration `afa5d9f`, result `docs/exklusivitet_resultat.md`.

| arm | AUROC | information content |
|---|---|---|
| **sequence** | **0.8614** [0.8482, 0.8747] | **0.3614** |
| GC content | 0.2168 [0.1993, 0.2340] | 0.2832 |
| P1SC strength | 0.3807 [0.3553, 0.4039] | 0.1193 |
| permuted | 0.5008 | 0.0008 |

GC and strength lie BELOW 0.5 — both predict promiscuity. Therefore we compare
information content, distance from 0.5. Sequence's lower CI (0.8482) exceeds GC's UPPER
information bound (0.8007) and strength's (0.6447) — holds even strictly.

**E1, E2, E3 pass.** The classifier finds Eh5 at the 89.7th and Eh7 at the 98.3rd percentile —
precisely the elements the regression model missed in C3. Precision 0.659 at 50% recall vs
base rate 0.292, i.e., 2.3x lift.

**AP3's safety arm is therefore buildable in principle** — not by asking the regression model to say
no, but via a dedicated exclusivity classifier. That was the blocking question.

### The Objection That Carries the Most Weight

**GC content alone gives information content 0.2832 out of sequence's 0.3614.** A large share of the signal
is compositional: "exclusive" is to a substantial degree "not GC-rich, not CpG-island-like".

The consequence for design is concrete: an optimizer rewarded for exclusivity can get there by
lowering GC content, without the sequence becoming CNS-silent in a cell. **The model can be ranked against, but it
can be gamed.** A design pipeline must therefore hold GC fixed (or match natural Class
2 enhancers) and require the score to rise WITHIN that constraint.

### Training Was Unstable, the Result Robust

Best epoch is 2. Validation loss oscillates 0.56–1.29 while training loss drops monotonically —
overfitting on 20,610 windows. Yet a smoke test with ONE epoch gave AUROC 0.8707 vs the full
run's 0.8614, so the signal is learned almost immediately and the conclusion does not rest on a lucky
checkpoint choice.

## 2026-11-25: The GC Objection Tested — The Exclusivity Signal Is More Than Base Composition

Preregistration `47199c7`, result `docs/gc_kontroll_resultat.md`.

I reported the GC dependence as the heaviest objection to the exclusivity result. Instead
of letting it stand as a caveat, it was tested.

| set | sequence AUROC | GC AUROC |
|---|---|---|
| unmatched (2,637) | 0.8614 | 0.2168 |
| **GC-matched (680 pairs)** | **0.7723** [0.7462, 0.7972] | **0.4993** |

**G1, G2, G3 pass.** Matching was verified instead of assumed: median GC
0.4495 in both classes, largest pair difference 0.004, and GC's own AUROC became 0.4993 — effectively
a coin flip.

GC explains **0.089** of the 0.8614, not the bulk of it. And Eh5/Eh7 remain at the 85.0th and
96.7th percentiles among hundreds of peaks with nearly identical GC content — so the classifier is not
finding them from their composition.

**The conclusion that AP3's safety arm is buildable stands, and stands stronger** because its stated
weakness has now been tested.

The requirement for GC-matched comparison in the design pipeline remains, but as a motivated
precaution rather than a rescue.

**Next natural step:** we know something beyond GC exists, not what it is. A motif analysis of what
distinguishes exclusive from promiscuous strong enhancers is untested.

## 2026-11-30: Exclusivity Is Distal and CpG-Poor — The Signal Is Explainable

Preregistration `9b15e63`, result `docs/exklusivitet_motiv_resultat.md`. 679 GC-matched pairs.

| metric | exclusive | promiscuous | difference | p | outcome |
|---|---|---|---|---|---|
| SOX2 hits (median) | 0.0000 | 0.0000 | +0.0000 | 1.0000 | FAIL |
| **CpG obs/exp** | **0.2111** | **0.3472** | **-0.1352** | **0.0010** | PASS |
| **log10 TSS distance** | **4.4681** | **3.2279** | **+0.6807** | **0.0010** | PASS |

**2 of 3 -> the signal is explainable.** Promiscuous strong enhancers lie at a median of **1.7 kb**
from a TSS, exclusive ones at **29 kb**. And the promiscuous ones are more CpG-rich at the same GC content, i.e.,
CpG-island-like. What makes a strong cochlear region also open in brain is that it is a
promoter, not a tissue-specific enhancer.

### M1 Failed on the Wrong Statistic, Not the Wrong Hypothesis

The median is 0 in both classes because half the regions lack a SOX2 hit. Rule
12 check with statistics that handle zeros:

- mean hits 0.649 vs 0.489
- fraction with >= 1 hit 48.6% vs 37.8%
- paired sign test on 390 non-tied pairs: exclusive had more in 237 (60.8%), **p < 0.0001**

**SOX2 IS enriched in exclusive elements.** However, the preregistration specified a median test, and it failed. Switching
statistics after the fact and calling the criterion passed would be precisely what Rule 4 exists to
prevent — the outcome stands at 2 of 3. The diagnosis is reported separately, because writing "SOX2 does not
separate the classes" would be factually wrong.

Seventh time a preregistered criterion measured the wrong thing, and the first time the error was the choice of
TEST STATISTIC rather than comparison, region, or unit.

### The Design Rule Is Now Two-Part and Supported

| property | rule | supported |
|---|---|---|
| SC selectivity | SOX grammar | dSOX +0.2572, 3.8x over background |
| CNS exclusivity | distal, CpG-poor | 29 kb vs 1.7 kb; CpG 0.21 vs 0.35 |

And they are NOT independent — SOX2 is enriched in both, making the design problem easier than M1's
failure scenario assumed. Concretely: a candidate should carry SOX grammar AND look distal and
CpG-poor. Maximizing SOX without keeping CpG down risks a promoter-like sequence —
i.e., precisely the promiscuous class.

## 2026-11-30: Scoring 300 bp Candidates — Fixed Neutral Flank, Locked for AP3

Preregistration `c78f196`, result `docs/inbaddning_resultat.md`.

**The trap:** Rule 11 specifies a candidate length of 200–350 bp, the model was trained on 1,000 bp, and
`one_hot` pads the rest with all-zeros — the same encoding as N. A 300 bp candidate is thus scored
as "300 bp of sequence followed by 700 N". Eh5 drops from +3.448 to +0.348.

**Outcome**, 400 peaks on chr6/chr18, central 300 bp against own full-length score (median +0.961):

| strategy | Spearman | median score |
|---|---|---|
| zero-padding | 0.7347 | **+0.116** |
| shuffled flank | 0.7424 | +0.686 |
| tiling | 0.7621 | +1.103 |
| **fixed neutral flank** | **0.8219** | **+1.078** |

I1, I2, I3 pass. **Chosen strategy: fixed neutral flank** (chr19, closed in all twelve
measurements), locked for all AP3 scoring.

### I1 Passed by 0.0012 — and That Changed the Interpretation

Zero-padding's CI ends at 0.7786; fixed neutral's begins at 0.7798. Formally
non-overlapping, in practice on the knife-edge.

That forced a more honest formulation: zero-padding preserves RANKING surprisingly well
(0.7347). What it destroys is MAGNITUDE — median +0.116 vs +0.961. The trap was real, just not for
the reason I thought. **Had I only measured correlation and not median score, I would have drawn the wrong
conclusion in both directions.**

### Practical Rule That Follows

Magnitude is compressed even with the best strategy: Eh5 gives +1.855 vs full-length +3.448.

1. Fixed neutral flank, identical for every candidate
2. Candidates are ranked AGAINST EACH OTHER, never against genomic full-length values
3. Thresholds are set on the candidate distribution, not on borrowed genomic numbers

Points 2 and 3 are the confusion that would otherwise have given false reassurance: a candidate that looks weak
against Eh5's +3.448 may be equivalent.

## 2026-11-30: P21uSC Is UTRICLE, Not a Second Mature Cochlear Stage

Discovered during a check ahead of AP3's design specification, after having been used throughout the project without
verification. GEO's `Sample_source_name`, both ATAC and histones:

| population | organ | age | cell type |
|---|---|---|---|
| P1SC | Cochlea | P1 | supporting cells (Lfng-GFP) |
| P1HC | Cochlea | P1 | hair cells |
| P21cSC | **Cochlea** | P21 | supporting cells | <- "c" = cochlea
| P21uSC | **UTRICLE** | P21 | supporting cells | <- "u" = utricle, NOT "untreated"

I have consistently described the P21cSC-vs-P21uSC arm as "two mature stages". That is wrong — they
are two ORGANS at the same age.

### Does It Affect Any Result? No — and the Arm Was Better Than I Thought

The arm is used as an orthogonal control in `maturity_axis_part1`, `klass2_genomtackande`,
`external_validation`, and `eval_planb`, everywhere with the same purpose: a contrast that should NOT
correlate with the main signal. As cochlea-vs-utricle it is a **tissue contrast**, which is
a stronger such negative than two redundant ages would be. The control did its job;
the description was factually inaccurate.

Fixed in `config.py` (with `TISSUE` map), `docs/mognadsaxel_prereg.md`, and
`docs/mognadsaxel_resultat.md`. Outcomes unchanged.

### And It Is an Asset for AP3

The model's fourth channel is therefore **utricular supporting cell** — a non-cochlear sensory organ.
Rule 11 requires cochlear specificity, and utricle is a SUBSTANTIALLY closer negative than whole
forebrain: same cell type, same marker (Lfng-GFP), same age, different organ.

The design specification can therefore include an off-target arm I did not know we had. Had I
written the specification without this check, it would both have contained a factual error and missed an
asset.

**Lesson:** an abbreviation in a filename is not a verified label. Same class of error that
Rule 7 exists for (mm10 vs mm39) — and this one lived in the project for eight days.

## 2026-11-30 — The Peak Set's sha256 in Three Documents Is Outdated

While writing `docs/designspec_prereg.md`, I checked the hash of
`data/processed/klass2_lika_toppar.bed` instead of copying it from an earlier
document. It did not match.

| source | sha256 | n peaks |
|---|---|---|
| `replikering_h3k4me1_resultat.md`, `dmr_anrikning_prereg.md`, `experiment_som_saknas.md` | `d2d0036444b77568...` | 4,567 |
| **file on disk, measured 2026-11-30** | **`d2c845d1c06112f5...`** | **4,378** |

The explanation is in the result JSONs: `replikering_h3k4me1_20261124-002627.json` records
`d2d00364...`, and the rerun the same day, `replikering_h3k4me1_20261124-104338.json`, records
`d2c845d1...`. The file was regenerated between runs and shrank from 4,567 to 4,378
peaks. All later JSONs (`representationstest`, `dmr_anrikning`) use the new one.

The documents describe runs that actually used the version they cite. They are therefore **not**
retroactively edited — that would be rewriting what was measured. However, every new document must
state the verified current hash, and `designspec_prereg.md` Section 2.1 explains
the discrepancy in place.

**Lesson:** a hash copied from an earlier document is not a check of the file, only a
copy of an earlier check. The file had changed content without any citation following along.
Same class of error as the P21uSC label: a value that looked verified because it was written
down.

## 2026-11-30 — The Reference Run: One Criterion Rewritten, One Negative Finding Rejected

`scripts/designref.py` ran the reference distribution for AP3's design filter. Three decisions fell out.

**1. D2 is rewritten to D2' (addendum in `designspec_prereg.md` Section 8).** The criterion's threshold
was the 25th percentile of the natural cores' dSOX. That percentile is 0.000, as are the median
and p75: only 24.0% of the 300 bp cores have a SOX2 site at all. The same zero-inflation that failed
M1. D2' requires at least one site and dSOX above the CONDITIONAL median (+0.876). The change is made
before any candidate exists — the reference run scores only natural enhancers — and
that is the difference from moving a goalpost.

**2. The GFI1 zero is real and stands.** Sites occur in 0.7% of cores at 80% of max score
and 2.4% at 65%. Checked across five thresholds per Rule 12. The motif on which
self-shutdown rests is thus nearly absent in the enhancers we are mimicking. That is a
negative finding about the project's central mechanism, and it is the decisive reason D7 does not
gate: there is no natural comparison distribution to set a threshold against.

**3. A blocking finding was a misreading — and I nearly accepted it.**
`rho(300 bp core, full length)` for the exclusivity score came out 0.55. The oracle's corresponding requirement was
0.70. Read literally: D3 unusable, CNS screening impossible, AP3 halted. The DIRECT measurement
(`scripts/a3_vid_300bp.py`) gives AUROC **0.7827** [0.7665, 0.7997] at 300 bp vs 0.8614 at
full length, with GC control 0.2922 and permutation 0.5010. The classifier works.

The difference is range restriction: the Class 2 set is selected on strength, and a correlation
within a narrowed distribution drops even when the signal is unchanged. **I corrected myself on
this exact error once before in the project** (the usability rule that required rising
concordance in top bins) and nearly repeated it, this time with a negative outcome that would have
halted AP3.

**Lesson:** Rule 12 applies even when the proxy is negative. A low value on a proxy metric must
not condemn a tool when the direct measurement exists, is cheap, and answers the question.

## 2026-11-30 — AP3 Run: GO on Paper, No in Substance

The generator ran the locked budget once. 173 of 400 candidates passed; D6 passes with
0 of 800 control sequences passing. The preregistered outcome is GO.

**The list must not go to the wet lab.** The candidates carry 5 SOX2 sites in median, max 13. No natural
Class 2 core carries more than 3. Thirteen sites is 91 of 300 bases of pure consensus — a motif stack,
not an enhancer. D2' required SOX dependence, not a copy number within the natural range, and a
greedy search of course discovers that more copies give more.

**The control changed my initial conclusion.** I suspected that dSOX was an artifact metric: five
sites ablate 35 bp, one ablates 7. `motivberoende.py` already had the right control — delta-random with
the same number of bases outside the sites — and I had omitted it. Run post-hoc:

| | dSOX | delta-random | ratio |
|---|---|---|---|
| candidates | +4.674 | +1.147 | **4.1x** |
| natural | +0.896 | +0.216 | **4.2x** |

Per site, the candidates are natural-like. The suspicion did not hold, and the critique became sharper rather
than weaker: the problem is copy number, not measurement.

**D8 stopped extrapolation in score but not in sequence.** A1 sits on the ceiling +5.062 for all
400 to four decimal places (sd 0.0004). The ceiling did its job as a filter, but as
guidance the penalty weight was too weak (186 of 400 above ceiling during search), and A1 lost all
discriminative power. Ranking now rests on an A3 margin spanning 0.05.

New criteria are required, and neither may be added to this run: D9 motif copy number within
natural range, D10 hard projection instead of penalty. The budget was locked to one
run, and new thresholds require a new preregistration.

**Lesson, ninth time a preregistered criterion measured the wrong thing — but at a new level:** a cap
on the OUTCOME does not prevent a model from being reached via a path no biology takes. Bounding
the score is not the same as bounding the sequence.

## 2026-11-30 — AP3 Run 2: Motif Stack Gone, but Everything Sits on the Boundaries

290 of 400 passed; D6 passes (1 of 800 control sequences). SOX copy number 3 in median vs
the previous run's 5 (max 13). Delta-random control: ratio dSOX/delta-random is 3.65x for
candidates and 4.16x for natural — dependence is natural-like, not inflated. The top list is 50
independent sequences (pairwise identity 0.2533).

**The objection that remains:** every binding constraint is saturated. A1 sits on the ceiling (sd
0.0074), copy number on the ceiling (3 of 3 allowed in 229 of 290). Natural cores have 0 sites in
median and 1% have two or more — the candidates sit at the 99.9th percentile of natural
copy number. Formally inside the envelope, in its extreme corner. D9c and D4 are NOT saturated, so
saturation arises where the objective function has something to gain, not everywhere.

**And the cap of three is not necessary:** candidates with ONE site pass D2' in 100% of cases,
with dSOX +1.778 vs threshold +0.868. Among the passing candidates are 6 with one site and 55 with two. A
stratified selection across copy number would give the wet lab a dose-response series. That selection is NOT
done now: ranking was preregistered on the exclusivity margin, and changing the selection rule after
seeing the outcome is what Rule 4 exists to prevent. It requires its own preregistration.

## 2026-11-30 — Reference Lock: The Thresholds Lived in a Gitignored File

All thresholds in D1–D9 are read from `data/processed/designref.json`. That file is
**gitignored** (`data/processed/*`) and every run of `designref.py` overwrites it.
A change in how an arm metric is computed, a different peak set, or a different seed thus produced new
thresholds — and `generera.py` read them with nothing stopping it.

This is not a hypothetical problem. During the day the conditional dSOX median shifted from
+0.876 to +0.797 solely because a random generator changed state, and motif coverage and
the repeat metric were added after the fact. Every such change silently overwrote the thresholds. That
the runs still came out correct depended on my checking manually each time — not on
anything preventing the error.

**`reference_lock.json`** in the repo root is now committed and contains the content hash over
the reference's `reference` tree, the 18 gating numbers (both references), and the sha256 of the peak set,
flank, and both models. `reflock.verify()` compares **with zero tolerance** and aborts
with the name of the threshold that moved. `generera.py` runs it before anything else;
`designref.py` checks and requires `--update-lock` to rewrite the lock, so that any
intended change appears in a diff.

Tolerance is zero by design: the thresholds are computed with the same seed and the same code, so they must be
bit-identical. A tolerance would have hidden precisely the drift the lock exists to catch.

**The guard was tested by triggering it, not by observing it stay quiet.** 16 tests require that
`verify()` ABORTS on a shifted threshold (even 1e-9), swapped peak set, swapped model, swapped flank,
changed number of ablation draws, missing or added threshold, and missing lock. Also
tested in the real pipeline: with the D1 floor tampered by +0.5, `generera.py` refuses to start and
names both the number and the remedy. The reference was then restored and the hash verified against
a saved sha256.

**Lesson:** whatever a result rests on must be locked and verifiable, not implicit.
That I checked manually every time is not a control — it is a dependency on my
not forgetting.

## 2026-11-30 — D8's Outcome Is Noise for 39% of Candidates

U3 in the selection preregistration required every row to be recomputed from the sequence. It failed — and
caught something completely different from what it was written for.

**The model is deterministic per device and batching, but not independent of batching.**
The same call twice gives a bit-identical answer; cuda vs cpu gives 3.9e-3 in A1, and batch 512 vs
batch 8 gives 7.2e-4. Across six configurations (cuda/cpu x batch 8/64/256/512), A1's spread is
median 3.0e-3, p95 6.6e-3, max 1.1e-2. cuDNN chooses algorithm and reduction order based on
tensor shape.

**And D8's margin is smaller than that.** The ceiling is +5.062261; candidates' margin to it is
median 4.97e-3 and minimum 1.19e-5. **114 of 290 (39.3%) have a smaller margin to the ceiling than their
own numerical spread.** For them, D8 is decided by which device and batch size happened to
score them. That is not an outcome.

The cause is structural: the objective function pushes A1 against the ceiling, so every candidate lands in the
immediate vicinity of the boundary — and then measurement precision must be much finer than the margin.

**Second finding: dSOX is not a property of the candidate.** The ablation fills are drawn from a
shared RNG stream in list order, so a candidate that is number 7 of 400 gets different fills
than as number 7 of 30. The discrepancy was 0.88. Same class of error I fixed earlier the same
day by averaging five draws — averaging made the number more stable but not
order-independent, and I did not check the second point.

I do NOT lower D8's ceiling and do NOT relax U3's tolerance. Either would have made the list deliverable on
paper.

**Lesson, and it applies to Rule 13:** a criterion needs two things, not one — a concrete
failure scenario AND a margin larger than measurement precision. D8 measures the right thing, in the right
direction, with a biologically motivated ceiling, and yet 39% of outcomes were noise. Rule 13 covered
the first but not the second, and I never checked the second until a
validation criterion forced me to.

U3 was written to catch "an error between the run and the file" and was expected to pass.
That is the argument for writing validation criteria even when one is confident of the outcome.

## 2026-11-30 — Selection Deliverable, U3 Impossible, My Prediction Wrong

**Run 3 under D11: 311 passed, 21 indeterminate, 0 of 800 control sequences passed.**
Candidates' margin to the A1 ceiling is now 1.35x delta in median vs Run 2's 0.34x.

**My prediction was wrong in direction.** I wrote in the preregistration that the number of passing candidates
would drop sharply, since 80% of Run 2's candidates lay within delta of the ceiling.
The count ROSE, from 290 to 311. I reasoned as if the old candidates would be re-tested
under the new rule — but a new search was run, and because the hard constraint is now the ceiling
minus delta, the search moved inside the boundary instead of getting stuck in the noise band. That
was the intent of the change, but the prediction stood in git before the run and was wrong.

**U3 was an impossible requirement, not a strict one.** The tolerance 1e-5 is 0.0007x delta for A1 — i.e.,
reproducibility a thousand times finer than the model's own numerical precision. Two runs failed
on it. Same defect as D8: a threshold set without comparing it to measurement precision. Tenth
time in the project a preregistered criterion measures the wrong thing.

U3' replaces it with tolerance delta. Softening after a failure is a legitimate
objection and U3's failure remains in the protocol. The defense: delta was measured on natural
cores and locked in `reference_lock.json` BEFORE the run, U3's 1e-5 was written before delta was measured,
and U3' still requires reproducibility to the hardware limit plus exactness for everything
sequence-based. dSOX sits at 0.98x delta.

**U3 caught a real bug before it was softened.** The first recomputation gave a dSOX discrepancy of
1.164 — `urval.py` seeded the ablation from the OLD shared stream while `generera.py` seeds from
the sequence's hash. The check compared two definitions of the same metric. After the fix, 3.71e-3.
That is precisely what U3 existed for, and no other criterion would have caught it.

**Two process errors of mine, both noted:** I started the run twice (18:12:25 and
18:13:15) so they competed for GPU and CPU for an hour, and I could not estimate remaining
time because stdout was buffered. Going forward: `pgrep` check before start, and `python -u` when
logging to file.

**Remaining objection not resolved:** candidates sit ON the new hard constraint
(minimum margin exactly delta, 86.2% within 2 delta). D11 moved the wall and the search
moved to the new wall. A more robust rule would be 2 delta, which requires a new preregistration
and a new run.

## 2026-11-30 — 2 delta: Run 3's List Replaced, and Why It Had to Be

**Run 4 under D11' (2 delta, delta over 4,378 cores): 285 passed, 29 indeterminate, D6
passes. Selection DELIVERABLE with 8/10/12 across copy numbers 1/2/3.**

The stricter requirement cost 26 candidates out of 311 — not half, and not the No-Go I
flagged. And it gave something back: stratum 1 grew from 3 to 8 passing, because a lower
A1 ceiling makes the criteria easier to reach with a single SOX site. The dose-response series's weakest end
became its biggest improvement.

**Run 3's list is replaced, and the reason is not cosmetic.** Measured against the correct delta
(2.190e-2, over 4,378 cores), its candidates had a margin of 0.91x in median and 0.67x at minimum —
i.e., INSIDE the noise band, even though they passed D8. The outcome was not wrongly computed; it was
rightly computed against a wrong number.

The only thing that caught it was that I measured delta's sample-size dependence BEFORE raising the margin
instead of after. Had I simply set 2 x delta(400), the dSOX margin would have been 7.56e-3 against an
actual spread of 1.16e-2 — still inside the noise, in the arm where underestimation was
largest (3.05x).

**Remaining, and it is a matter of principle:** 94.4% of candidates lie within 3 delta.
Search always goes to the boundary, wherever it is set — that is what an optimizer does. Raising
to 3 or 4 delta just moves the wall again and costs A1 every time without making the margin
more motivated. The stopping point is not "as far away as possible" but a margin motivated
by a measurement, and that is 2 delta now: delta is the max over the entire natural core set and the factor
of 2 corresponds to the max statistic's own sampling spread. Further iterations would be numbers without new
reasons.

**Lesson:** when a result rests on a measured quantity, that quantity's OWN
estimation uncertainty must be measured, not assumed small. delta was a max, and a max grows with
sample size — that is elementary, yet I used it across three runs before checking it.

## 2026-11-30 — Peak Anchoring Flatters: R1 Failed, Item 6 Is Measured

Item 6 of the self-review, open since November 22, is now measured. The objection held, and more than
I expected.

| arm | model | naive | paired difference |
|---|---|---|---|
| peak-anchored, n = 37,204 | +0.4048 | +0.3164 | +0.0884 [+0.0803, +0.0963] |
| random with signal, n = 4,185 | +0.2991 | +0.2530 | +0.0461 [+0.0219, +0.0706] |
| random, all, n = 20,000 | +0.0641 | +0.0441 | +0.0200 [+0.0092, +0.0310] |

**A quarter of the correlation vanishes (+0.1057) outside peak-anchored windows, and the margin
over naive is halved.** R1 — non-overlapping marginal CIs — FAILED.

**R1 stands as failed.** The paired bootstrap excludes zero in all three arms, so
the model is not merely an openness detector — but marginal CI was the test preregistered,
and switching to paired bootstrap after the fact to call the criterion passed would be precisely what Rule
4 exists to stop. The diagnosis is reported separately, as with M1.

Eleventh time a preregistered criterion chose the wrong measuring instrument, and the time it matters most:
the result is negative, so the temptation to shop for statistics is highest.

**Binding consequence:** every rho in the project must be reported alongside the random-region arm.
The wording that replaces standalone "rho = 0.43" is in `slumpregioner_resultat.md` Section 4.

**Two process errors of mine, both silent:**

1. The `pgrep` guard I added to prevent duplicates matched its OWN command line,
   because the command contained both `"[s]lumpregioner.py"` and the unguarded path
   `scripts/slumpregioner.py` (in the `nohup` part and in the commit message). The run never started,
   the process reported exit 0, and it looked successful. Twenty minutes lost.
2. The waiter suffered from the same bug and would have waited forever.

Lesson: a guard against a loud error can cause a quieter one. A run that never starts looks
like a run that is going fine. The pattern may appear in ONE form in the command, and the waiter
now uses `"slumpreg[i]oner"` in a command that does not mention the script anywhere else.

---

## 2026-12-01 – 2026-12-02: Replicate Concordance (Item 2 in Self-Review) — GO

Preregistration `docs/idr_prereg.md` (`21fe3f7`), result `docs/idr_resultat.md` and
`results/replikat_idr_20261202-022408.json` (commit `73d229c`, `mm10`, `contains_alphagenome_output: false`).

- **2026-12-01 (commit `21fe3f7`):** Preregistered `V1`/`V2`, `I0–I4`, and Go/No-Go rules in
  `docs/idr_prereg.md` before any changes to the run script.
- **2026-12-02 (commit `73d229c`):** Fixed wrong `CHROMSIZES` path (`ucsc_mm10` →
  `genome`) that caused `FileNotFoundError` in `I1`, extended `--dry-run` to check
  all 11 external input files, added unit tests in `tests/test_replikat_intervall.py`,
  and added the non-gating diagnostic `i5_mogen_diagnos` (`I5_diagnos_p21`). All
  preregistered thresholds and formulas in `V1`, `V2`, `I0–I4` were left untouched.
- **2026-12-02 (run `results/replikat_idr_20261202-022408.json`):** `V1` (`0.5296 / 0.9481`)
  and `V2` (`0.5564 < 0.70`) failed as expected because `idr 2.0.3` is inapplicable to the
  quantized tie grid in `GSM4519350` (`48.6%` tied `signalValue`). `I0` (`+0.4084`),
  `I1` (`11.78×–26.86×` over random), `I3a` (`T1 ρ = +0.5137`, `T2 ρ = +0.5449`), and `I3b`
  (paired difference `+0.6485` and `+0.7396`, respectively) passed. Per Section 5 of the preregistration,
  self-review Item 2 is closed with outcome **GO (ground truth is stable)**: current Plan B numbers
  do not need retraining due to replicate noise, though the limitations in `docs/idr_prereg.md`
  Section 6 (peak calls instead of raw data, plus the random-region degradation on top) remain.

---

## 2026-12-02: Evaluation of Mature Chromatin Oracle (`P21cSC`, Plan B) — NO-GO

Preregistration `docs/mogen_orakel_prereg.md` (`fc7884d`), result `docs/mogen_orakel_resultat.md`
and `results/mogen_orakel_20261202-022712.json` (`mm10`, `contains_alphagenome_output: false`).

- **2026-12-02 (`fc7884d`):** Preregistered `M0`, `M1_HC`, `M2_NEONATAL_SEP`, `M3_UTR`, and
  secondary `M4_EXT` with paired bootstrap (`N = 2000`, `RANDOM_SEED = 20261122`) and
  consensus normalization over `505,637` windows in `mm10` prior to all code and runs.
- **2026-12-02 (`e7c6c36`):** Implemented and verified `scripts/eval_mogen_orakel.py`
  (`--dry-run` + synthetic tests) and `tests/test_mogen_orakel.py` (154/154 tests passed).
- **2026-12-02 (`results/mogen_orakel_20261202-022712.json`):** Live run gave `M0` PASS
  (`+0.4084`), `M2_NEONATAL_SEP` PASS (`+0.1799` / `+0.3125`), `M3_UTR` PASS (`+0.2141`),
  `M4_EXT` PASS (`+0.1766`), but **`M1_HC` FAIL** (`K_HC` Arm A `ρ = +0.2182 < 0.30`, Arm B
  `ρ = +0.1576`). Stage-gate decision: **`NO-GO`** for mature enhancer design based solely on
  `results/planb/model_best.pt`.

---

## 2026-12-02: Audit of AP3 v3 (`P21cSC` and Sub-Threshold SOX2) and Mature SC Grammar

Preregistration `docs/ap3_v3_audit_prereg.md` (`4114308`), result `docs/ap3_v3_audit_resultat.md`
and `results/ap3_v3_audit_20261202-022735.json` (`mm10`, `contains_alphagenome_output: false`).

1. **Git ordering and zero leakage strictly followed:** `docs/ap3_v3_audit_prereg.md` was committed in
   `4114308` before code/tests (`0076465`), followed by a one-off bugfix for a missing `gc_core` column
   in `sample_random_distal_controls` (`4952ee4`) prior to the live run
   (`2026-12-02T01:27:35+00:00`, in `results/ap3_v3_audit_20261202-022735.json`). No criteria
   or thresholds were altered after execution.
2. **Consequences for AP3 generation:**
   - **The SOX2 ceiling D9a (`0.80 × max`) must be complemented with a sub-threshold control down to
     `0.65 × max`** (or direct measurement of `dSOX_65`), because the optimizer otherwise smuggles in
     degenerate `[0.65, 0.80)` SOX2 sites that account for **`78.3%`** of remaining `A1` in
     `godkanda_285` (`A2_SOX_SMUGGLING` PASS: CMH `OR = 2.43`, `p = 2.47e-03`; Wilcoxon
     `p = 1.54e-16`).
   - **AP3 v3 candidates cannot be assumed active in mature cochlear supporting cells
     (`P21cSC`):** `100.0%` (`30/30`) of the wet-lab candidates have `P21cSC < P21uSC` (`A1_P21_KOLLAPS`
     FAIL with `56.7%` below `M_PERSIST` median `0.1203` in `urval_30`, `66.0%` in `godkanda_285`),
     and moreover the current `SmallCNN` oracle underpredicts `P21cSC` even on genuine
     `M_PERSIST` enhancers (`0.120` vs `0.378` for `K_slump_300`). A new model/training or
     improved 300 bp representation for `P21cSC` is needed before `P21cSC`-selective design can proceed.
   - **Biological lead for mature cochlear supporting-cell design:** Natural `M_PERSIST` enhancers
     (`591` windows in `train`, confirmed by increasing `H3K4me1` P1→P8→P21 in Nguyen et al.
     `GSE224563`, `log2(P21SC/P1SC) = +1.026` vs `−0.642`, `p = 3.19e-52`, even though the
     DMR sub-criterion in `B2_NGUYEN_RETENTION` failed at `p = 0.0894`) have **lower** SOX2 density than
     transient neonatal elements (`OR = 0.63` at `0.65 × max`) and are instead strongly enriched
     for **`AGGTCA`** (nuclear receptors, `OR = 2.39`, `FDR = 1.23e-05`) and **AP-1
     (`GACTCA`/`AGTCAC`)** (`B1_MOTIV_SIGNATUR` PASS).

---

## 2026-12-02: Triangulation of Mature Cochlear Supporting-Cell TFs (`M_PERSIST` on `train`) — `MOGEN_TF_TRIANGULERING = FAIL`

Preregistration `docs/tf_mogen_prereg.md` (`9e2086b`), code/tests/motif bank `38c6f6b`, result
`docs/tf_mogen_resultat.md` and `results/tf_mogen_20261202-143529.json` (branch `swarm/tf-mogen`,
`aee66b5`; `mm10`, `contains_alphagenome_output: false`).

1. **Strict git ordering, zero leakage, and no moved goalposts:** `docs/tf_mogen_prereg.md`
   was committed separately (`9e2086b`) before scripts, tests, and `data/motifs_mogen/` (`38c6f6b`) and before
   the live run (`timestamp_utc: 2026-12-02T13:35:29+00:00`). Tier 1 was run strictly on
   `split == "train"` (`430,607` windows, `0` windows from `chr6`, `chr18`, `chr9`, `chr13`).
   `T0_SCRNA_QC` (`GSE137299`) passed (`P1`: `n_SC=883`, `n_HC=875`, ratios `12.6×` / `142.8×`;
   `P7`: `n_SC=81`, `n_HC=235`, ratios `8.9×` / `249.2×`), but `T0_TSS_QC` failed on `P21SC_CUTAC`
   (`r = 0.4167 < 0.50`) and **`MOGEN_TF_TRIANGULERING` is reported as `FAIL`** (`0`
   `VALIDERAD_MOGEN_AKTIVATOR`, `GFI1` = `EJ_STODD`).
2. **Diagnostics of JASPAR matrices and promoter filter:**
   - Four factors pass both `TF1_PWM` (300 bp `0.80` and `0.70 × max`) and `TF3_UTTRYCK` in P7-SC
     (`DELVIS` 2/3): **`ATF3`** (`MA1988.2`, `OR = 3.58`/`2.12`, `FDR = 3.67e-06`/`1.84e-04`, `37.0%`
     P7-SC), **`RORB`** (`MA1150.2`, `OR = 2.13`/`2.17`, `34.6%` P7-SC, `log2FC = +2.00`),
     **`NR2F2`** (`MA1111.2`, `OR = 3.32`/`2.60`, `17.3%` P7-SC), and **`ESRRA`** (`MA0592.4`,
     `OR = 4.30`/`2.46`, `6.2%` P7-SC), with **`RORA`** (`MA0072.2`) right on the `0.70` boundary in
     300 bp (`FDR = 5.52e-02`, but `1.04e-03` in 1,000 bp and `87.7%` expression in P7-SC).
   - `FOS::JUN` (`MA1126.2`) and `FOSL2::JUNB` (`MA1139.2`) encode the palindromic CRE motif
     (`ATGACGTCAT`, `OR = 0.40–0.50`) in JASPAR CORE rather than the 7 bp TRE motif (`TGACTCA`) that
     `ATF3` (`MA1988.2`) captures; short half-site matrices for `AGGTCA` capture the signal whereas `15–18 bp`
     DR dimer matrices (`THRB`, `THRA`, `NR2F1`, `RARA`) give `0–0.2%` hits.
   - `TF2_PROMOTOR` (`P21SC_H3K4me1 >= P1HC_H3K4me1` and `P21SC_CUTAC >= P1HC_CUTAC`) failed for `26/27`
     factors (including `SOX2`, `PROX1`, `SOX9`) and must **not** be used as a hard filter in
     future preregistrations; use instead `P6SC_H3K4me3` (`r = 0.9731`), `P21cSC_H3K4me1`
     (`r = 0.8924`), and `P21SC_H3K4me1` (`r = 0.8590`) against active promoter level.

---

## 2026-12-02: Native 300 bp Replicate-Clean Ensemble Oracle (`orakel_300`) and Phase 3 Stage-Gate Halt — `NO-GO`

Preregistration `docs/orakel_300_prereg.md` (`b1a71a1`), code/tests `882ef32`, trained weights
`5d64cbb`, result `docs/orakel_300_resultat.md` and `results/orakel_300_eval_20261202-150245.json`
(branch `swarm/orakel-300`, `4bb48c2`; `mm10`, `contains_alphagenome_output: false`, `cuda`).

1. **Matrix construction and training without test leakage:** Built `data/processed/matrix_300_repro.parquet`
   (`249,537` windows of `300 bp`: `199,956` `train`, `25,363` `val` on `chr9`/`chr13`, `24,218` `test`
   on `chr6`/`chr18`, including `40,000` true closed negatives with `0 bp` overlap against 34 peak/bed files)
   and trained the 3-seed ensemble `SmallCNN300` (`20261122`, `20261123`, `20261124`, `874,182`
   parameters) with replicate masking, online dinucleotide-shuffled negative augmentation (`p = 0.15`),
   inverse-prevalence-balanced MSE, and pairwise contrast MSE.
2. **Evaluation on `chr6`/`chr18` (`O1–O4`):**
   - **Clear methodological lift:** `T0_300_repro = +0.6089`; **`O2_K_UTR` PASS** (`ρ = +0.4755`, all 4
     controls exclude 0 positively); **`O4_EXT_MOGNAD` PASS** (`ρ = +0.1733`, `+0.2516` above
     neonatal `P1SC/P1HC`); `O1` Arm A `ρ = +0.4500` (more than double the previous `+0.2182`);
     `M_PERSIST_TEST` (`n = 46`) beats `K_slump_300` (`n = 230`) by a **`3.1068×`** median ratio,
     `K_blandad_300` with `AUROC = 0.8250` (`PASS`), and `M_TRANSIENT_TEST` (`n = 44`) with
     `AUROC = 0.7347` (`PASS`). All three seeds have `same_sign = True`.
   - **Failed stage-gate criteria:** **`O1_K_HC_REPRO` FAIL** due to low sample size in `Arm B_300`
     (`n = 263` reproducible out of `20,000` random 300 bp windows, `Δnaiv = +0.0810 [−0.0798, +0.2470]`),
     and **`O3_SLUMP_OCH_PERSIST` FAIL** on `vs_K_slump_300` (`AUROC = 0.7474 < 0.85`) and
     `vs_BRAIN_open` (`AUROC = 0.6343 < 0.70`).
3. **Stage-Gate decision (Rule 1):** Both `tf-mogen` and `orakel-300` stop at **`FAIL` / `NO-GO`**
   with no post-hoc adjustment of thresholds. **No `ap3-v4` generator is launched on `orakel-300`**
   (see synthesis in `docs/fas3_mogen_design_syntes.md`). Next steps require wet-lab work per
   `docs/experiment_som_saknas.md`, as well as a dedicated 300 bp brain-exclusivity classifier and
   stronger separation against closed GC-matched DNA if `O3` is to reach `≥ 0.85 / 0.70`.

## 2026-12-02 — Independent Verification of Phase 2 and Phase 3, and a Correction in `I3b`

Audit of the swarm work merged to `develop` (`5391436`, `4d7fd82`), performed without
trusting the summary: git chronology, test suite, and main numbers against raw data.

**What held.** All five runs have the preregistration committed before the code and the code
before the result's `timestamp_utc`. `ruff` clean, `171/171` tests green. The `CHROMSIZES` bug
(`ucsc_mm10` → `genome`) was mine, and is fixed in `73d229c`. The stage-gate rule held: two
NO-GOs (`mogen-orakel`, `orakel-300`) stopped AP3 v4.

**Correction in `I3b`.** The paired margin `+0.6485` / `+0.7396` was described as the model's
lead over the naive arm. It is not. `P1HC`-only windows make up `49.8%` of `T0` but
`6.5%` / `10.2%` of `T1` / `T2`, because they are predominantly single-replicate calls
(`GSM4519350`: `419,011` peaks vs `GSM4519349`: `112,658`). The correlation between measured
total signal and measured contrast therefore flips in the **ground truth itself**, computed without the model:
`+0.4310` → `−0.2329` → `−0.2527`. The naive arm follows that flip. The criterion remains
`PASS` — it was tested as written — but the number is not used.
`I3a` stands, and stronger than reported: ρ rises even as the contrast's span shrinks
`6.9×`.

**Lesson:** a control arm is defined by its sampling rule just as much as by its formula. When
the sampling rule is what is being tested, the control changes meaning mid-comparison. Add to
Rule 13's checklist: *does this criterion alter the selection of the units the control arm is measured on?*

**Discrepancy between chat summary and repo.** The summary of `motiv-audit` reported the
`P21cSC` collapse as established. `docs/ap3_v3_audit_resultat.md` gets it right:
`A1_P21_KOLLAPS` is **FAIL**, because the second sub-requirement failed on `urval_30` (`17/30`,
`p = 0.292`). The documents in the repo govern, not recaps of them.

## 2026-12-02 — CI Failed: Two Tests Read Downloaded Data

First red CI run in the project (`46903873693` on `develop`, `46904412110` on `main`).
Locally it passed 171/171. The cause was not a difference in dependencies but in **data**:
`test_indatafiler_innehall_och_chromsizes` and `test_dry_run_fangar_saknad_fil` relied on
`kontrollera_indatafiler() == []`, which is only true if the eleven gitignored input files
exist on disk. They were therefore testing whether the data were downloaded, not whether the guard works.

This is the same error class as Rule 13, moved down into the test layer: the assertion was formally
correct and measured the wrong thing. And it was invisible here, because it was always true on my
machine — `ci.yml` explicitly states that the tests *"must be runnable by anyone who
clones the repo"*.

**Action.** The tests now construct their own complete input tree in `tmp_path` and patch
`CHROMSIZES`, `MATRIX`, `MODEL`, and `C.RAW` there. The guard is tested on controlled files:
complete tree → `[]`, one file removed → exactly that file, `main()` returns `1` and `0` respectively.
The structural test keeps the path check (including `genome` instead of `ucsc_mm10`) but
retains no filesystem-dependent assertion.

**Verified, not assumed.** The fix was tested in a copy containing only tracked files
(`git ls-files | tar`), i.e., without data, which is exact CI conditions: the old tests fail
there, the new ones pass (15 skipped, the same count CI reports). Running the test suite in
the project directory cannot distinguish the two cases.

**Lesson:** a test whose outcome depends on what happens to be downloaded tests the environment, not
the code. The repo already has the right pattern — 15 tests skip when data are absent — and these two
did not follow it.

## 2026-12-02 — Decidability Analysis of `orakel_300`'s NO-GO

`docs/avgorbarhet_resultat.md`, `scripts/avgorbarhet.py`, `results/avgorbarhet_20261202-155026.json`.
No new run: arithmetic on already-recorded numbers, with Hanley-McNeil's SE validated against
simulation at the actual sample sizes (`tests/test_avgorbarhet.py`).

**The outcome stands.** `NO-GO` unchanged. What became clear is what it rests on.

- `O1 Arm B` (`n = 263`) required effect `≥ +0.1634` to exclude zero, whereas Item 6's
  measured degradation outside peaks (`0.521×`) yields an expected effect of `+0.0999`. The criterion
  demanded `1.64×` the effect it was looking for and could not be decided. The `1/√n` scaling
  was tested against the observed `arm_B_300_raw` (ratio `0.931`), not assumed.
- `O3 vs_BRAIN_open`: `AUROC = 0.6343`, `95% CI [0.547, 0.721]` includes the `0.70` requirement.
  Undecidable at `n_pos = 46`.
- `O3 vs_K_blandad_300`: passed by `0.64 SE` — within its own noise.
- **`O3 vs_K_slump_300` is the only informative one:** `0.7474`, `CI [0.661, 0.833]` excludes
  `0.85`. Same wall that the AP3 v3 audit saw from the other side (`M_PERSIST` gets `P21cSC = 0.120`
  vs GC-matched random `0.378`).

**Decision:** the next effort goes to `K_slump` separation, not to enlarging `Arm B`
(`≈ 126,000` random windows for 80% power) or the brain set. Fixing the undecidable
arms would be optimizing against measurement noise.

**Correction during work:** I hardcoded the `K_blandad` requirement to `0.85`. The preregistration
says `0.80`. Read from `orakel_300_prereg.md` line 132 and corrected before reporting — the sign of
the distance thus flipped from `+0.64 SE` to `−0.64 SE`.

**Lesson for Rule 13:** compute resolution *before* locking the threshold. `O1` and `O3` had
well-written failure scenarios but no number for what effect they could resolve at their
`n`. So far precision has been checked after the fact every time (`D11`, `D11'`, `U3'`).

## 2026-12-02 — Diagnosis: The `K_slump` Ceiling Already Holds on the Training Data

`docs/diagnos_kslump_resultat.md`, `scripts/diagnos_kslump.py`,
`results/diagnos_kslump_20261202-160305.json`. Diagnosis, no criterion; `NO-GO` unchanged.

`AUROC` for `pred_P21cSC`, `M_PERSIST` vs GC-matched closed, same construction as `O3`:
`train` `0.7819` [0.758, **0.806**], `val` `0.7519`, `test` `0.7474`. Span `0.0345`.
The GC control sits at `0.5008` / `0.5000` and measured `P21cSC` at `1.0000`, so the sets are
the intended ones and separation does not come from base composition.

**The model does not reach the `0.85` requirement even on windows it was trained on** — the train arm's upper
CI bound is `0.806`, and the requirement lies `5.5 SE` above the point estimate at `n = 530`.
Thus a ceiling, not overfitting.

**Decision:** regularization, more seeds, more GC-matched negatives, and a larger `Arm B` pool
are ruled out as remedies — none of them can lift a ceiling that holds on the training data.
What remains is architecture, target variable (`P21cSC` is open in only `21.9%` of valid
training windows yet has median `3.163` among the open ones), or sequence length. The next experiment
separates them: a dedicated binary classifier on this exact discrimination, trained on
`train`, measured on `val`. Preregistered before execution.

**Own process error, repeated.** The wait loop `until ! pgrep -f "scripts/diagnos_kslump.py"`
matched its own command line and could never exit. Exact same trap as
2026-11-30 (`slumpregioner`), where a `pgrep` guard matched itself. The analysis was done and
saved; only the loop hung. The lesson from that time had been formulated but not
applied: **never match on a string that appears in your own command line** — wait on PID,
or on an output file containing its final line.

## 2026-12-02 — Classifier Experiment: Both Criteria Failed, the Interpretation Did Not Hold

`docs/klassificerare_resultat.md`, preregistration `1d5aea5`, script `82fccfb`,
result `results/klassificerare_20261202-161342.json`.

Out-of-fold `AUROC = 0.6947` [0.6703, 0.7181] vs the ensemble's `0.7819` on the same windows;
paired difference `−0.0873` [−0.1136, −0.0610]. `K1` and `K2` **FAIL**, and they stand as failed.

**However, the preregistered interpretation is invalid.** Section 5 stated that a double failure argues
that `300 bp` does not carry the distinction. That does not follow: the ensemble was trained on `199,956`
windows, the classifier on `≈ 2,400` per fold — a factor of `84`. The preregistration locked
architecture, sets, folds, and thresholds, but not the **training budget**, so the arms differed
in more than what was being tested.

The error was written the same day as the lesson in `avgorbarhet_resultat.md`. The routine that was missing:
**list everything that differs between the arms, not only what is meant to differ between them.**

**What stands independent of the confound:** the classifier reaches `AUROC = 0.5792` on
dinucleotide-shuffled sequences while GC alone gives `0.5008`. The signal is therefore
predominantly k-mer composition beyond GC, not motif arrangement — consistent with
`B1_MOTIV_SIGNATUR`, which found 6-mer frequencies (`AGGTCA`, `GACTCA`), not syntax.

**Next step:** new preregistration where both arms start from **the same pretrained weights**
and only the objective differs (frozen six-channel `pred_P21cSC` vs fine-tuned single-channel head).
Not "more n until it flips" — removal of a confound that renders the outcome uninterpretable.

## 2026-12-02 — The Objective Was Not the Bottleneck; Fine-Tuning Was

`docs/mal_vs_komposition_resultat.md`, preregistration `d9a6a82`, script `bd49288`/`9beb961`,
result `results/mal_vs_komposition_20261202-163022.json`.

`T1` **FAIL**: `B − A′ = −0.0000` [−0.0083, +0.0086]. With the same pretraining, windows, steps, and
augmentation, switching from six-channel regression to a binary objective makes **no** difference.
Verified that it is not a plumbing error (Rule 12): the arms have different score scales
(`−0.45…3.99` vs `−10.57…14.58`) and `Spearman = 0.8577` between them, yet rank equally well.

`T2` **PASS**: `+0.1100` [+0.0864, +0.1326]. The deep model beats a linear model on
2,080 canonical 6-mers. Of the k-mer arm's `0.7448`, `0.5491` sits in dinucleotide composition.

**The most important finding lay outside both criteria:** fine-tuning on the task lifted `0.7819` →
`0.8548`, regardless of objective. My earlier diagnosis called `0.78` a ceiling and ruled out remedies on that
basis. That was too broad: the model had seen the windows with a *regression objective*, never been trained on
the *discrimination*. Correction added to `diagnos_kslump_resultat.md`.

**`0.8548` is not a passing `O3`.** It is out-of-fold on the training chromosomes; the
fine-tuned model has never been measured on `chr6`/`chr18`. The frozen model dropped `0.0345`
from train to test; an equally large drop lands below the requirement. `orakel_300` remains
`NO-GO`.

**Test-set budget:** `chr6`/`chr18` have now carried the AP1 evaluation and `orakel_300`.
A third test must preregister how repeated use is accounted for. A held-out set
retested enough times is no longer held out.

## 2026-12-02 — Fine-Tuning Is Contrast-Specific: G1 Failed, and the Test Set Was Spared

`docs/generalisering_resultat.md`, preregistration `7328a9a`, script `176317f`,
result `results/generalisering_20261202-164748.json`. `chr6`/`chr18` untouched.

The reproduction check gave `+0.0728` vs expected `+0.0729`, so the setup reproduces
the earlier measurement exactly.

| negative class | seen | `A` frozen | `A′` | gain |
|---|---|---:|---:|---:|
| `K_slump` | yes | 0.7819 | 0.8548 | +0.0728 |
| `M_TRANSIENT` | no | 0.6856 | **0.5063** | **−0.1793** |
| `K_blandad` | no | 0.8084 | 0.8142 | +0.0058 |
| `BRAIN_open` | no | 0.2644 | 0.6683 | +0.4039 |

**`G1` FAIL, and worse than the failure scenario predicted:** the gain did not merely vanish, it reversed.
Fine-tuning erased the ability to distinguish mature persistent from neonatally transient
enhancers (`0.6856` → `0.5063`, coin flip) — the exact confusion AP3 requires.
`G2` PASS (CNS), `G3` descriptive (`+0.0058`, CI includes zero).

**Conclusion:** `0.8548` was not a better oracle candidate, just a better openness detector.
The test set is not spent on it — that was stated in the preregistration prior to running.

**New finding:** the frozen model's `pred_P21cSC` ranks CNS-open windows **higher** than
genuine mature cochlear enhancers (`AUROC = 0.2644`). This does not contradict `O3`'s `0.6343`, which
measured the contrast against the `BRAIN` channel — but it means `P21cSC` alone lacks
CNS exclusivity, and a generator must carry an explicit CNS guard.

**Methodological gain worth keeping:** asking the cheap question (other negative classes,
within train) before the expensive one (the test set) saved the third use of `chr6`/`chr18` on a
model that is worse on the project's actual question. That ordering should be the default
whenever a result appears to justify spending held-out data.

## 2026-12-02 — Maturation Target from GSE224563: The Premise Failed on Replicate Quality

`docs/qc_mognadsmal_resultat.md`, `scripts/qc_mognadsmal.py`,
`results/qc_mognadsmal_20261202-170013.json`. Premise check, no criterion.

The plan was to replace the quantized `P21cSC` target (58 levels, open in 21.9% of
windows) with continuous coverage from GSE224563. The pre-preregistration check killed it.

`P21_SC_CUTAC` — the sample the project needs — has replicate Spearman **`0.2667`** across
consensus windows, and only `296 / 4,000` windows have signal in both replicates. Restricting
to windows with signal gives `0.2185`. **Spearman is scale-invariant, so it cannot be
normalized away.** `H3K4me1` is stable (`0.71–0.75`) but correlates better with neonatal
ATAC (`+0.4020`) than with mature (`+0.2148`), which is expected for a priming mark and makes it
unsuitable as a maturation target.

Independent support: `T0_TSS_QC` in `tf_mogen_resultat.md` failed the same sample at promoter level
(`r = 0.4167 < 0.50`, the other five `0.8335–0.9731`). Two measurements, different region sets, same
sample.

Earlier results using GSE224563 (`O4_EXT_MOGNAD`, `B2_NGUYEN_RETENTION`) used
`H3K4me1` and stand.

**Methodological gain:** the premise check took fifteen minutes. Building matrix, targets, and training would have taken
days and produced a model trained against something whose own replicates agree to `ρ = 0.22`.
GSE224563 moreover remains an independent validation set, since it never became training data.
**Measure the target before you train against it.**

## 2026-12-02 — GSE310785: N1 Passed, N2 Failed on My Own Definition

`docs/notch_subpop_resultat.md`, preregistration `9eca0ee`, script `9dca3f5`,
result `results/grind_notch_subpop_20261202-172139.json`. 410 MB downloaded with sha256.

`N1` **PASS** (`36,833` and `21,164` supporting cells, respectively — vs `396–754` cells *total* in
the P70 gate). `N2` **FAIL** (`68` vs `32`, `OR = 1.22`, `p = 0.204`).

**Two errors, both mine.** (a) Argmax over raw marker means annotated `96.8%` of cells
as supporting cell and gave **zero** Schwann cells in three of four samples; `score_genes` yields
`3,105–3,832` Schwann cells per sample. Same error documented at P70 on 2026-11-24.
(b) `N2` required supporting-cell identity **and** an activated hair-cell program, but a converting
cell by definition stops looking like a supporting cell — the criterion selected a thin slice mid-transition.
Thirteenth time a preregistered criterion measures the wrong quantity.

Diagnosis (Rule 12, not a criterion): the fraction of cells with `Atoh1 > 0` and `Pou4f3 > 0` is
`1.310%` in CompE vs `1.120%` in DMSO, `OR = 1.17`, `p = 0.0225` — right direction, below
`α = 0.01`, small effect. Contradiction noted explicitly: corrected annotation gives **more**
hair cells in DMSO_rep1 (`3,022`) than in CompE (`1,007`, `688`), which is the opposite of expected.

**Decision:** no further definition adjustments — that would be statistics shopping. The authors' own
cell annotation is not in the GEO series; it must be fetched from the paper's supplementary material before
`P1`/`P2` are run, so that they test the oracle rather than our ability to recreate their clustering.

**Lesson:** a marker panel argmaxed over raw means measures which gene set
has the highest baseline, not which cell type the cluster is. Use baseline-corrected scoring.
This is the second time the same error has cost a gate.

## 2026-12-02 — Authors' Annotation Fetched; rDC Exists, Our Panel Was the Error

`scripts/download_gear_notch.py`, `data/raw/gEAR_notch/MANIFEST.json` (970 MB, sha256).

The paper's data-availability statement points to the **gEAR portal** alongside GEO. Hosted there is
*"Multimodal profiling of cochlear supporting cells — Annotated Cell Subset"*: `3,566` cells
with the authors' own subtypes.

**The converting population exists: `rDC`, `139` cells in CompE vs `5` in DMSO**
(`5.69%` vs `0.44%`). `N2` thus failed entirely on our marker panel, precisely as the
preregistration stated in advance a failure would mean. `N2` remains FAIL.

**The match is exact:** barcode suffixes `_1`–`_4` map unambiguously to the samples, and
**all 3,566 cells** are recovered in the GEO h5 barcodes, including all 144 rDC.

**Obstacle measured before computation:** the four h5 files' peak sets are disjoint — `92,101`
to `159,471` peaks per sample and **zero** shared intervals. CellRanger ARC calls
peaks per sample. Counts are therefore aggregated into the project's existing 1,000 bp
consensus windows (independent of this dataset). The cost is peak anchoring, which must be stated in
the report alongside Item 6's degradation.

**Lesson:** per-sample peak calls in 10x ARC cannot be summed by identity. Check
overlap between peak sets before laying out a pseudobulk plan, not after.

## 2026-12-02 — `P1` Passed, `P2` Failed on Its Own Direction

`docs/notch_subpop_resultat.md`, preregistration `9eca0ee` + `T6` `3488327`, script
`054290f`, result `results/notch_p1p2_20261202-223458.json`. `chr6`/`chr18` untouched.

**`P1` PASS.** The oracle (`results/planb/model_best.pt`) transfers to 10x multiome scATAC
from another lab, `ρ = 0.3462` [+0.3263, +0.3659] on `chr13`/`chr9`, `n = 7,882`. All
four control arms are beaten with paired bootstrap.

**`T6`'s number:** `ρ_train = 0.3559` vs `ρ_val = 0.3462`. Memorization of the oracle's
training windows inflates the figure by `0.0097`. The leak existed in the setup but not in the
outcome — and nobody could have known that in advance. The guard cost nothing and made the number
interpretable. The earlier external validation (`GSE157398`, `ρ = 0.459`) was computed across all
chromosomes and thus carries the same, now quantified, inflation.

**`P2` FAIL — and the criterion measured the wrong thing.** The Class 2 cores are `−0.5815` in
`log2(tDC_CompE/SC_DMSO)`, vs `−0.2052` for GC-matched control.

Three explanations were tested before interpretation (`scripts/notch_p2_diagnos.py`, `4c861c0`):

1. **Selection artifact:** no. Rematching on `SC_DMSO` signal instead of GC gives `−0.3760`
   vs `−0.3763`. Correlation of signal/log-ratio in the pool is `−0.0540`.
2. **Baseline:** Class 2 was already open in `SC_DMSO` at P0 (`0.7702` vs pool's
   `0.5028`). The failure scenario assumed a closed starting point.
3. **Definition of the region set:** condition 4 in `klass2_genomtackande_prereg.md` (`ef05308`)
   is SC selectivity. `P2` asked SC-identity elements to open further in cells that are leaving
   SC identity.

Rule 13's error class again, but a new variant: the direction was inherited from **the region set's own
definition**, not from a threshold. The criterion was formally valid and written in good faith.
The preregistered failure scenario did not catch it, because the scenario itself rested on the
mistaken premise that the elements were closed at baseline. Lesson: when a criterion
compares a region set between two cell states, write out what the set's **definition** already
says about that comparison — otherwise the direction is decided before biology gets a word in.

**What the run showed instead.** The Class 2 definition replicates in independent data
(`SC_DMSO/HC_DMSO`: `+1.5856` vs pool's `+0.0895`, `p ≈ 4 × 10⁻²⁵³`) — the first time
the set has been tested against data it was not derived from. The converting cell lies between
supporting cell and hair cell on the Class 2 axis (`SC → tDC` `+0.58`, `tDC → HC` `+0.79`). And: at
P0, Class 2 is open in supporting cells that still do not convert without Notch inhibition (`rDC`
`0.44%` in DMSO vs `5.69%` in CompE), so **open Class 2 is not sufficient for
conversion**. That is a limitation for AP3's design logic, not a refutation of it.

`N2` and `P2` remain FAIL. `orakel_300` remains `NO-GO`. Nothing is said about adult
cells; the explants are P0.

## 2026-12-03 — Ground Truth Recomputed from Raw Data: `R0` Failed on My Gate Choice, `R1`–`R3` Passed

`docs/radata_resultat.md`. Preregistration `f94120b` + `623c041` + `558b813`, scripts `279f696`
and `9813490`, result `results/radata_jamfor_20261203-074024.json`, diagnosis
`results/radata_diagnos_20261203-074328.json`. `chr6`/`chr18` untouched.

Self-review Item 1 is no longer literally true: `231,259,538` read pairs fetched
from AWS SRA Open Data, `vdb-validate` passed, independent `bowtie2` alignment against the project's own
`mm10.fa`, and coverage across the existing `505,637` consensus windows.

**`R0` FAIL (6/8 signs).** `Myo7a` (`+0.5066`) and `Gfi1` (`+0.0957`) came out positive where
their data give `−0.9439` and `−1.4562`.

**The cause is my gate choice, and Project Rule 2 names it in plain text.** The markers are
**promoters**, and promoters are open in almost all cell types. Measured in our coverage:
promoter-proximal windows carry `3.09×` the mean signal, and the median is `65.42` in `P1SC` vs
`42.86` in `P1HC` — high in both. A raw coverage metric pushes the ratio toward zero right there, whereas
`signalValue` (fold enrichment with a zero floor) retains a large number.

I applied Rule 2 to the main signal and missed it in my own validation gate. **A
validation gate requires the same scrutiny as a result.**

**Pipeline error is ruled out, by measurement:** TSS enrichment `3.38×`, overlap rate `82–98%`,
and the contrast reappears with the right sign in all four strata `D3` tested — HC-specific
distal windows give `−0.9591` across `137,386` windows. The same eight markers measured **distally**
give `7/8` right signs; `Myo7a` flips to `−0.7068` and `Gfi1` to `−0.4538`.

`R0a` stands as **FAIL**. However, its preregistered consequence — that `R1`–`R5` are then meaningless and
the run is a pipeline failure — does not follow, because every cause it rested on is refuted.
Same pattern as `P2` the day before. The consequence is stated explicitly: `R1`–`R3` are reportable but
protected by post-hoc diagnostics, not by their gate.

**`R1` PASS:** `0.7961` / `0.7064` / `0.5850` / `0.7467`, i.e., `73.2`–`91.0%` of the
computed ceiling. The ceiling was decisive: `P21cSC` has `80.1%` zeros and can never exceed
`0.6971`, so an absolute threshold of `0.80` would have failed by pure structure.

**`R2` PASS:** contrast `ρ = +0.6750` [+0.6732, +0.6767], `68.2%` of ceiling `0.9897`.
Two independent derivations share `68%` of the ranking — the rest is pipeline-dependent, and that
third was previously unknown.

**`R3` PASS, and better than expected:** the model gives `ρ = +0.3973` against their ground truth and
**`+0.4442` against ours**. Paired drop `−0.0470` [−0.0541, −0.0400], i.e., a **gain**.
The objection was that the model might have learned the `narrowPeak` signature; it performs better
against an independent ground truth. The most plausible reading is that their quantization (`58` levels, `48.6%`
at a single value) cost performance. Retraining against the new ground truth is a separate run with its own
preregistration — it is not slipped in here.

**`R4`, new and sobering:** replicate Spearman from the reads is `0.5837` / `0.5115` / `0.3832`
/ `0.6060`. `idr_resultat.md` measured `11.78×`–`26.86×` overlap on peak calls and gave `GO`;
continuously, concordance is moderate. Peak calls hide spread. Compare
`P21_SC_CUTAC` in `GSE224563` (`0.2667`, judged unusable): our weakest, `P21cSC` at
`0.3832`, is better, but not by much.

**`R5` descriptive:** we call `2`–`7.6×` fewer peaks. Their `P1HC_2` has `419,011` peaks
from `12.1` million read pairs — the smallest library with the most peaks in the series — and it is
the exact sample where our Jaccard is lowest (`0.2616`).

**Eh5 and Eh7 hold in our own alignment:** `+4.1139` and `+4.6525` vs their `+4.4257` and
`+5.0765`. All eight Eh elements have the same sign in both derivations. Descriptive,
preregistered as such, no decision depends on them.

**Tooling note:** `sra-tools 3.4.1` segfaults across all its tools in this environment;
`3.2.1` reads the same files without issue. A segfaulting integrity tool looks like a
corrupted download — file sizes were verified against metadata before switching versions.

**GPU note:** the bootstrap was moved to `cuda`, measured `11.8×` (`7.6` vs `90.6` ms per
iteration at `n = 409,680`). More importantly: the **naive** port was wrong. `argsort` rank gave
`ρ = 0.2971` where scipy gives `0.2441` — `5.3 × 10⁻²` — because `61.6%` of windows sit at
zero and average ranks are required. `R1`'s cutoff for `P1SC` is `0.4375`; an error of `0.05` would have shifted
a preregistered comparison silently. `src/otoswitch/spearman_torch.py` has exact
tie handling, bit-identical to `scipy.stats.rankdata` in tests at `0`, `30`, `61.6`,
`80.1`, and `95%` ties.

## 2026-12-03 — Retraining Against the Continuous Ground Truth: `O1` Failed, and the Explanation Is Missing

`docs/omtraning_resultat.md`. Preregistration `6e162e2`, scripts `4de32ff` and `9ecd208`,
result `results/omtraning_eval_20261203-112022.json`, diagnosis
`results/omtraning_diagnos_20261203-112500.json`. Held-out `chr3`/`chr16`; `chr6`/`chr18`
untouched.

**Correction of my own claim.** I wrote that `R3` indicated retraining against the new
ground truth *ought* to yield a better model. Wrong inference: `R3` measured that the ground truth is a better
**evaluation target**, not a better **training target**. The preregistration's failure scenario named
the distinction, and it occurred.

**`O1` FAIL, in the opposite direction.** On GSE157398 (other lab, `8,714` peaks on `chr3`/`chr16`),
`A_deras` ensemble gives `+0.4697` and `B_vart` `+0.4472`. Paired difference `−0.0226`
[−0.0331, −0.0125]. Seed intervals do not overlap (`0.4507`–`0.4551` vs `0.4180`–`0.4320`),
and all nine pairwise comparisons favor A.

**`O3` PASS.** On the held-out chromosomes, `B` beats `A` against **both** ground truths: `+0.0193` against
theirs, `+0.0451` against ours. The gain is real but local to the dataset.

The pattern — better within dataset, worse across the lab boundary — has the same shape as
`generalisering_resultat.md`'s `G1`: fine-tuning raised the seen contrast (`+0.0728`) and
destroyed maturation discrimination (`−0.1793`). The axis is different, the conclusion the same.

**`O2` PASS** for both arms against all four controls, so neither is an
openness detector. **`O4`:** `B` is `3.2×` more seed-variable (`sd 0.0070` vs `0.0022`) — the
continuous target also yields less stable training.

**Two explanations tested post-hoc. Both refuted.**

1. *General accessibility* (the preregistered failure scenario): no. The deficit is largest
   at **strong** contrast (`−0.0316`) and absent at weak (`+0.0064`); the promoter stratum's CI
   includes zero; and `B` correlates **less** with GC than `A` (`−0.2587` vs `−0.3579`).
2. *Target noise damps learning*: no, and in the wrong direction. The deficit is larger where **our own**
   replicates **agree** (`−0.0240`) and disappears where they disagree (`−0.0041`).

**The drop is robust and unexplained.** No explanation is substituted. Three untested candidates
are named as untested: the asymmetric winsorization (`B` winsorized, `A` not — an
intervention I introduced myself), lab-specific contrast structure, and peak anchoring.

**One hypothesis is motivated by the failure:** background-corrected coverage. It was rejected before
preregistration because it was a worse *evaluation target* (`+0.4229` vs `+0.4442`) —
but `O1` shows that evaluation and training targets are distinct questions, so that number says nothing about
its value as a training target. Next test, with its own preregistration.

**Decision:** the existing `planb` model remains the oracle. `radata_matrix.parquet`
is used solely as an evaluation ground truth. The 30 candidates are not rescored. `orakel_300` remains
`NO-GO`. `chr3`/`chr16` are now spent as a held-out set.

## 2026-12-03 — `O1`'s Failure Was Neither My Winsorization Nor Lab-Specific Background

`docs/malvarianter_resultat.md`. Preregistration `df0f12d`, scripts `883f8ab` and `e31c58c`,
result `results/malvarianter_eval_20261203-144818.json`. Held-out `chr4`/`chr19`;
`chr6`/`chr18` untouched.

Four arms, three seeds each, identical in everything except the target. GSE157398, `10,228` peaks:
`A_deras +0.4696`, `B_winsor +0.4282`, `C_rat +0.4275`, `D_bgkorr +0.4097`.

**`P2` FAIL — and that was the question.** `ρ(C_rat) − ρ(B_winsor) = −0.0008` [−0.0074, +0.0048].
Winsorization had no measurable effect. `O1`'s conclusion is therefore **not** an artifact of the
asymmetry I introduced myself. The preregistered failure scenario described this exact outcome, so
the interpretation is not post-hoc.

**`P1` FAIL, stronger than `O1`.** The pure ground-truth comparison with no intervention anywhere:
`ρ(C_rat) − ρ(A_deras) = −0.0421` [−0.0504, −0.0328], vs `O1`'s `−0.0226`. Without winsorization
the deficit grows larger. Seed intervals do not overlap.

**`P3` FAIL on both legs.** `D_bgkorr − C_rat = −0.0181` [−0.0258, −0.0107] and
`D_bgkorr − A_deras = −0.0598`. Background correction makes it **worse**, and `D_bgkorr` is worst
of all four. The hypothesis motivated by `O1` is refuted.

**`P4` PASS** for all four arms against all four controls. **`P5`:** seed spread
`sd 0.005`–`0.012`, smaller than every decided effect.

**Secondary, and the most general finding:** on the held-out windows, **every**
coverage-trained arm beats `A_deras` against **both** ground truths (`B +0.4248/+0.4753`, `C +0.4266/+0.4740`,
`D +0.4151/+0.4683` vs `A +0.4067/+0.4392`). The pattern "better within dataset, worse across
the lab boundary" is therefore a property of the coverage target as such, measured across three independent
variants — not a consequence of any post-processing.

**Two of three candidates ruled out.** Remaining as the sole named, untested candidate: **peak anchoring**
(self-review Item 6, `ρ` drop `0.1057`).

**New hypothesis, named as untested:** if it is not background normalization that gives
`signalValue` its transferability, the nearest candidate is its **thresholding** — MACS2 discards
signal below `p < 0.01` completely, whereas our coverage retains everything including what in another
lab is noise. Testable with a thresholded coverage target, under its own preregistration.

**Decision:** `planb` remains the oracle. `radata_matrix.parquet` is an evaluation ground truth.
Candidates are not rescored. `orakel_300` `NO-GO`. `chr3`/`chr16` and `chr4`/`chr19`
are spent as held-out sets.

**Boundary:** three runs in a row have yielded more precise answers about why a training target
performs worse, without making the oracle better. What binds the project is the absence of an
accessibility measurement in mature supporting cells, not computation.

## 2026-12-03 — Audit of Today's Reporting Against Stored Results

No new experiment. A check that what I reported matches what the scripts
actually wrote, since three runs in one day produce many numbers cited onward.

**31 numbers audited** against `results/radata_jamfor_20261203-074024.json`,
`results/omtraning_eval_20261203-112022.json`, `results/malvarianter_eval_20261203-144818.json`,
`results/radata_diagnos_20261203-074328.json`, and `results/omtraning_diagnos_20261203-112500.json`:
`R1`–`R4`, `Eh5`/`Eh7`, `O1`/`O3`/`O4`, `P1`–`P3`, secondary numbers, `D2`'s TSS enrichment, and both diagnostic tiers.

**Zero discrepancies.** Every number in `radata_resultat.md`, `omtraning_resultat.md`,
`malvarianter_resultat.md`, and today's entries here matches the JSON files identically.

**One error was found, and it lay outside the repo.** I stated verbally `318` tests; the correct
count is **`333`** across 22 files, verified by two independent counts. The error was that I
cited a figure from before `tests/test_traningsmal.py` (15 tests) was added. The number does not appear
in any document, so nothing in the repo needed fixing — but it is worth noting that a
number I had not counted was the only one that proved wrong in today's reporting.

The lesson is narrow but concrete: numbers concerning **the code** (test counts, file counts) were not checked
with the same discipline as numbers concerning **the results**, because the latter flow through
JSON reports and the former do not. Count them, or do not mention them.

## 2026-12-03 — Converting Supporting Cells in GSE310785: Chromatin (`K1`–`K3` FAIL) and TF Expression (`T1`–`T4` PASS); Wave 2 Halted

Two preregistered analyses were merged into `develop`:

1. **Chromatin opening (`docs/konvertering_oppnar_resultat.md`, prereg `d8fc72b`, JSON
   `results/konvertering_oppnar_20261203-172355.json`, `chr6`/`chr18` excluded):**
   - `K1_OVER_SLUMP` **FAIL** (`4,705` opening vs perm `p95 = 3,914.55`, `1.20× < 2.0×`),
     `K2_REPLIKAT` **FAIL** (`ρ = +0.0942`, but `Fisher OR = 1.8245 < 2.0`),
     `K3_TRANSIENT_KLASS` **FAIL** (`tDC_UNIK = 3,534` vs perm `p95 = 3,301.80`,
     `FDR_median = 87.0%`, `FDR_p95 = 93.4%`), `K4_RNA_KOPPLING` **PASS** (`p = 9.48e-12`).
     Identical outcome in both `max` and `alla`.
   - Reproducible opening is driven by early ATOH1-bound `tDC_TILL_HC` elements (`47.48%`
     union vs `5.81%` in matched control, `OR = 14.66`, `p = 1.22e-126`; replicate intersection
     `36.98%`, `OR = 19.62`). Class 2 is not enriched (`OPPNAR_ALLA`: `OR = 0.99`, `p = 1.0`).
   - Only in the extreme tail (`log2 ≥ +2.0`) does the signal sit clearly above chance (`313` vs
     perm `p95 = 132.05`, `2.37×`).

2. **TF expression (`docs/konvertering_tf_resultat.md`, prereg `0a24bec`, JSON
   `results/konvertering_tf_20261203-172329.json`, `3,566` cells):**
   - `T1`–`T4` **PASS**. Replicate `ρ = 0.7483` in the panel and `0.8817` genome-wide (`97.22%`
     sign consistency); permutation (`N = 500`) yields `0.064` false positives on average vs `18`
     observed.
   - `TF_TILL_HC`: `Pou4f3` (`+3.96`), `Atoh1` (`+2.72`), `Gfi1` (`+2.14`, late HC rise
     `tDC/HC = −2.20`), and `Bach2` (`+1.35`).
   - `TF_STANG`: mature/AP-1/NR factors shut down (`Rora −2.30`, `Atf3 −1.82`, `Nr4a1 −1.75`,
     `Rorb −1.58`, `Sox9 −1.52`, `Thra −0.81`, `Junb −0.68`, `Jun −0.50`, `Ikzf2 −1.70`).
   - Transient project TFs limited to `Nfib` (`+0.53` vs SC / `+2.36` vs HC) and
     `Nr2f2` (`+0.44` vs SC, weaker than the drug effect `+0.72`).

**Decision (Rule 1 — stage-gate):** Wave 2 (`konv-grammatik`, motif-grammar analysis on
`tDC_UNIK`) is **not** run. When `K1_OVER_SLUMP`, `K2_REPLIKAT`, and `K3_TRANSIENT_KLASS` fail and
`tDC_UNIK` at `log2 ≥ +1.0` is dominated by sampling noise (`FDR_median = 87.0%`), a
follow-up motif analysis on that set would be interpreting noise. The design consequence is that
self-shutdown cannot be obtained as a ready-made `tDC_UNIK` class from P0 conversion and must instead
be built with active HC repression (`Gfi1`/`Bach2`) layered on top of SC activators. `orakel_300` remains
`NO-GO`, `planb` and the 30 candidates are unchanged, and `chr6`/`chr18` remain untouched.

## 2026-12-04 — Phase 4 Integration: Cross-Species Regenerative Grammar (`GSE273764`) and Human Fetal AP2 Transfer (`E-MTAB-16331`)

Two pre-registered Phase 4 analyses were audited (`@granskare-5`) and merged into `develop` and `main`:

1. **Zebrafish regenerative SC cis-grammar (`docs/regen_grammar_resultat.md`, prereg `868702f`, JSON `results/regen_grammar_20261204-013936.json`, `danRer11` vs `mm10`):**
   - All four pre-registered criteria **PASS** (`RG0_DATA_QC`, `RG1_SC_ENRICHMENT` with 6 passing PWMs, `RG2_CROSS_SPECIES_CONCORDANCE`, `RG3_MATURE_GAP_MOTIFS`).
   - Adult regenerative zebrafish SCs (`12 mpf`, `n = 4,995`) correlate most strongly with neonatal mouse `MM_KLASS2` (`ρ = +0.5474`, `p = 9.78e-04`, `perm_p = 0.0050`, `Δρ = +0.6179` over HC control) rather than mature mouse `MM_MPERSIST` (`ρ = +0.4004`; `0.80×` sensitivity `+0.2173` NS).
   - `RG3` identifies the mammalian mature gap: zebrafish retains `SOX2`/`SOX9` (`OR = 2.38`/`2.21`, `Δlog2OR = +0.922`/`+0.858` vs `MM_MPERSIST`), while mature mouse `MM_MPERSIST` expands `RORB`/`AGGTCA` (`OR = 4.36`/`1.64`, `RORB` `Δlog2OR = −1.369`). `RORA`/`RORB` + `GFI1` HC-repression (`OR_SC_vs_HC = 3.24`) remain conserved across species.

2. **AP2 human fetal cochlear transfer (`docs/ap2_human_resultat.md`, prereg `983a758`, JSON `results/ap2_human_transfer_20261204-025240.json`, `GRCh38`):**
   - Verdict: **PARTIAL** (`H1_TRANSFER` **PASS**, `H2_CONTROLS` **FAIL**, `H3_MOTIF_CONSERVATION` **PASS**).
   - Zero-leakage RNA-only annotation automatically excluded PCW11 (`0` HC clusters) and yielded `142,524` consensus `GRCh38` peaks across PCW 14–16. Mouse 3-seed `planb` achieves `ρ = +0.2382` `[+0.2332, +0.2432]` (`H1` PASS) but fails `H2` because GC content (`ρ = −0.3492`) and naive mean openness (`ρ = −0.3292`) exceed main correlation in magnitude on sparse, imbalanced PCW16 (`2,078 SC : 113 HC`; `H2` passes on balanced PCW14 at `ρ = +0.1080`).
   - `H3` confirms conserved human fetal SC-vs-HC TF grammar: `SOX2` (`OR = 1.4656`), `SOX9` (`1.5079`) SC-enriched; `ATOH1` (`0.6347`), `POU4F3` (`0.6390`) HC-enriched; AP-1 (`FOS::JUN` `0.6874`, `JUNB` `0.2550`) depleted.

**Decision:** AP2 status updates from "Not started" to **PARTIAL (fetal PCW 14–16, `E-MTAB-16331`)** with the binding caveat that PCW 11–16 is fetal/permissive and **not** adult human cochlea, and that zero-shot CNN specificity on pooled human peaks is not established without GC/depth-matched controls. `planb`, `results/ap3/*`, `orakel_300` (`NO-GO`), and `chr6`/`chr18` remain untouched.

## 2026-12-04: Review Note — `H1` Per-Timepoint Disclosure, ATOH1 Odds Ratio, and the Rules Filename

A read-through of the Phase 4 merges against the stored provenance JSON. Thirteen headline
numbers across `konvertering_oppnar`, `konvertering_tf`, `regen_grammar`, and `ap2_human_transfer`
were checked field by field and all matched. Three items were corrected.

1. **`H1_TRANSFER` passed only on the merged consensus.** The pre-registration (`983a758`,
   section 4, point 4) required secondary per-timepoint replication, and
   `results/ap2_human_transfer_20261204-025240.json` records
   `per_timepoint_replication.PCW14.H1_TRANSFER = false` and `PCW16.H1_TRANSFER = false`
   (`ρ = +0.1080` and `ρ = +0.1926`, both under the required `ρ ≥ 0.20`). The secondary table in
   `docs/ap2_human_resultat.md` already showed this, but neither the criteria summary row nor
   `docs/HANDOFF_BRIEF.md` stated it, so a reader of the wet-lab brief would not have learned
   that the headline `ρ = +0.2382` does not replicate within either timepoint. Both now say so.
   The verdict is unchanged: `H1` **PASS** as written, overall **PARTIAL**.

2. **A number carried the wrong label.** `docs/konvertering_oppnar_resultat.md` described the
   `tDC_TILL_HC` ATOH1 enrichment as a "14.7-fold enrichment" alongside `47.48%` vs `5.81%`.
   `14.66` is the **odds ratio** (`json: atoh1_union.odds_ratio`); the ratio of the two
   proportions is `8.17×`. The value was right, the name was not, and it sat next to the two
   percentages that produce the other figure. Now labelled `OR = 14.66`, matching the table in
   the same document and the handoff brief.

3. **Stale references to the former rules filename.** The rules moved in `07c7eab` as a
   content-identical rename (`CLAUDE.md => METHODOLOGY.md`, zero diff). Forward-pointing
   references in `NOTICE.md` and `docs/fas2_mogen_syntes.md` were updated to the current name.
   References inside **pre-registrations and earlier dated log entries were deliberately left
   untouched** — editing a pre-registered document after the fact is indistinguishable from
   moving a goalpost, even when only a filename is involved (Rule 4). Where those documents say
   `CLAUDE.md`, they mean the file now named `METHODOLOGY.md`; the entry of 2026-11-24 about
   `AGENTS.md` being a symlink is a record about the files themselves and is accurate as written.

No thresholds, criteria, verdicts, or result values were changed. `368` tests pass, `ruff` clean.

## 2026-12-04: Provenance JSON Was Not Readable by a Strict Parser

Found during review, not during a run. Python's `json` module writes `NaN`, `Infinity` and
`-Infinity` as bare literals. Python accepts them on read, and so does `jq`, which is why
this survived every check so far. They are **not** part of the JSON standard:
`JSON.parse` rejects the entire file, and so does any other conforming reader. The
repository is public and aimed at external reviewers, so a provenance report that cannot be
loaded is not provenance.

**Extent:** `5` of `153` tracked result JSON files
(`ap3_v3_audit_20261202-022735`, `regen_grammar_20261204-013936`,
`representationstest_20261124-110227`, `representationstest_20261124-110352`,
`tf_mogen_20261202-143529`). Confirmed rejected by `node -e "JSON.parse(...)"`.

**Fix, in three parts:**

1. `src/otoswitch/jsonio.py` writes `null` where a value is not finite, with
   `allow_nan=False` as a guard so a future miss raises instead of writing an unreadable
   file. Nine tests (`tests/test_jsonio.py`), including one that reproduces the exact
   defect: Python reads the file back, a strict parser does not.
2. The four scripts that produced those files now use it: `regen_grammar.py`,
   `kartlagg_tf_mogen.py`, `audit_ap3_och_mogen_grammatik.py`, `representationstest.py`.
3. `scripts/migrera_json_giltighet.py` rewrote the five existing files. It verifies the
   result itself: it reloads each file and asserts that **every finite value is identical**
   and that the only differences are non-finite to `null`, aborting without writing if any
   finite number would change.

**Hashes, so the change is auditable rather than silent:**

| file | non-finite | sha256 before | sha256 after |
|---|---:|---|---|
| `ap3_v3_audit_20261202-022735.json` | 2 | `42e3133826…` | `20549536d8…` |
| `regen_grammar_20261204-013936.json` | 98 | `d70153c85e…` | `ff82810a46…` |
| `representationstest_20261124-110227.json` | 6 | `5d6426eb6d…` | `f075a86700…` |
| `representationstest_20261124-110352.json` | 6 | `c4b956771b…` | `367e59f134…` |
| `tf_mogen_20261202-143529.json` | 187 | `f41d7c85af…` | `b06a5cb108…` |

No reported result changed: `RG2 best_rho` is still `0.5473842553902725` and `POU4F3`
`or_hc_vs_sc` still `43.38460427961888`. All `153` files now parse strictly.

**One document had to follow.** `docs/regen_grammar_resultat.md` printed `inf` for
`FOS::JUN` and `GFI1` in `MM_MPERSIST`. The provenance now says `null`, so the table says
`undefined` with the reason: the GC-matched background has **zero** hits (`4/591` vs
`0/591`, and `7/591` vs `0/591`). An unbounded ratio from a zero denominator must not be
read as strong enrichment, and printing `inf` next to finite odds ratios invited exactly
that reading.

**Why this was not caught earlier:** every check in this project used Python or `jq`, and
both accept the literals. A format defect is invisible to a reader that tolerates it.

## 2026-12-08: Two Conflated Attributions in the Handoff Brief

Found by auditing the summary against the provenance rather than the numbers against each
other. Every number was individually correct; two were attached to the wrong measurement.

1. **`ρ = +0.4442` was placed inside the `chr6`/`chr18` bullet.** It is `R3` from
   `docs/radata_resultat.md`: the frozen model against our own re-derived coverage on the
   **validation** chromosomes `chr13`/`chr9` (`n = 38,234`), not a second measurement on the
   test set (`n = 37,210`). Given how carefully this project tracks which held-out set has
   been spent, putting a validation-set number inside a test-set bullet is the worst
   possible place for that slip.
2. **`ρ = 0.459` and `+0.4696` were printed as one result.** `0.459` is the frozen `planb`
   on GSE157398 across all chromosomes; `+0.4696` is the **retrained** matched arm
   `A_deras` on GSE157398 peaks restricted to `chr4`/`chr19` (`n = 10,228`). Different
   models, different region sets.

Both lines are corrected and now state the distinction explicitly. **No result value
changed**, and every other document already stated these numbers correctly in context: the
conflation existed only in `docs/HANDOFF_BRIEF.md`, which is the one document written for
external readers and the one linked in outside correspondence.

**Why the earlier reviews missed it.** Every check so far compared a reported number to its
source JSON, and both numbers passed that test because both exist and are right. What was
wrong was the sentence they sat in. A number can be verified and still be making a false
claim, and only reading the claim rather than the digits catches that.

## 2026-12-12 — GSE135406 Müller glia damage response: DR3 fails, no panel

Dr Tao proposed retinal Müller glia as a source of damage-responsive elements, on the
reasoning that they are functionally similar to cochlear supporting cells. `GSE135406`
was downloaded, pre-registered (`711206d`), amended before running (`fe36a38`) and run
(`25adcd0`). `DR1` and `DR2` pass numerically; `DR3_SPECIFICITY` fails and the panel is
not produced.

The decisive control was running the identical pipeline on two baselines against each
other, `ldP00` versus `devP60`, where no injury difference is claimed: 14,609 regions,
58.4 % of the 25,023 that the NMDA contrast returns. The two control libraries are the
tightest cluster in the dataset (`r = 0.924`) while every other arm is diffuse even
internally (`ld` vs `ld`: `r = 0.356`), so any region where `devP60` is reproducibly low
reads as induced.

Two of our own criteria were defective and both are recorded rather than quietly retuned:

1. `DR1`/`DR2` originally demanded BH-FDR `< 0.05` on a 2-versus-2 per-timepoint contrast.
   At 2 degrees of freedom, BH significance at rank 200 of 99,300 needs `|t| >= 99.6`,
   i.e. a within-group sd under `0.01`. The criteria could not pass whatever the biology
   did. Fixed before running by promoting the already pre-registered permutation null to
   the primary significance test and adding a per-replicate reproducibility requirement.
2. `DR3.2` asked for a correlation with "the per-region difference in mean library depth",
   which is a constant across regions, and its first implementation used the fraction of a
   region's signal in the injured arm, which is circular with `log2FC`. It returned
   `rho = +0.7465`, an apparent depth catastrophe that does not exist. The corrected
   abundance trend is `rho = -0.0592`, so normalisation is sound and the failure is
   specific to the baseline.

`DR4`, which would have tested the retina-to-cochlea grammar premise, never ran. Nothing
about Dr Tao's underlying reasoning has been tested or refuted. Three untaken options are
listed in `docs/skaderespons_glia_resultat.md`; each needs its own pre-registration.

### Correction, same day: the `DR3` failure above was wrong

The failure verdict rested on using `ldP00` as a null baseline, which §1 of the same
pre-registration had already declared invalid: GEO labels it `condition: Light damage`.
If it is injured tissue, its 14,609 regions against `devP60` are an expected injury
signal, not artefacts, and the 55 % concordance figure reads the same way. The
contradiction was between our own documents and our own code.

Two unambiguous controls were then built and both clear it:

- **Replicate-split null.** The eight NMDA libraries split into two groups of four, each
  holding one replicate per timepoint, so the groups differ only by replicate: **4 and 38
  regions** against 25,023, i.e. `0.0015`. The pipeline is specific.
- **Promoter rate.** The identical machinery on the 20,281 promoters gives **8.44 %**
  against **25.20 %** distal, `OR = 3.654`, `p < 1e-300`. A technical difference between
  `devP60` and the injured libraries would move promoters at least as much. The signal is
  enhancer-like, not batch.

Three of the five pre-registered control arms turned out to be defective: the depth test
(degenerate, then circular), the promoter depletion test (degenerate, since `DR_CAND`
excludes promoters) and the `ldP00` baseline test (not a null). The permutation arm was
sound and had already passed at `0.0244` in the very first run.

**Corrected verdict: `DR1`, `DR2`, `DR3` pass.** `DR4_GRAMMAR`, the criterion that tests
the retina-to-cochlea premise, is unblocked and has not yet run, so nothing has been
claimed about transfer in either direction. The lesson recorded for the method: a control
arm needs its own validity check before its verdict is trusted, and a pre-registration that
declares a sample unusable must not then be implemented using it.

### Second correction, same day: three figures in the correction above were themselves wrong

Double-checking the corrected verdict found three errors in it. The verdict stands; the
evidence behind it is weaker than stated and one claim was invented.

1. **The promoter enrichment was inflated by a ceiling effect.** Hit rate falls
   monotonically with baseline accessibility (82.1 % in the lowest decile to 1.1 % in the
   highest) and promoters sit far higher than distal peaks (median 11.06 against 3.12 CPM),
   so a two-fold induction is harder to reach there for arithmetic reasons. The unadjusted
   `OR = 3.654` becomes **`OR = 1.445`** under Mantel-Haenszel across 20 baseline strata,
   with distal exceeding promoter in 20 of 20 strata (sign test `p = 1.91e-06`). Real and
   consistent, about a third of the claimed size. `DR3.3` now gates on the adjusted figure.
2. **A claim was attributed to the publication that it does not make.** The 99.9 % overlap
   between insults was explained as "consistent with the published finding of a shared
   injury programme in this tissue". PubMed `33004674` reports conserved and
   species-specific networks **across species** and transitions between glial quiescence,
   reactivity and neurogenesis, not convergence of two mouse insults. Withdrawn; the
   overlap is an unexplained measurement. The same abstract notes that in mice a dedicated
   network *suppresses* neurogenic competence and restores quiescence, which is a caveat
   for any element intended to stay active after injury.
3. **The paper title was wrong.** *"Comparative transcriptomic and epigenomic analysis
   identifies key regulators of injury response and neurogenic competence in retinal glia"*
   is the GEO `!Series_title`. The paper is Hoang et al., *"Gene regulatory networks
   controlling vertebrate retinal regeneration"*, Science 370(6519):eabb8598, 2020. Both
   strings are genuine; they were conflated. Fixed in the manifest, which now carries
   `geo_series_title` and `paper_title` separately, and in the pre-registration.

**New constraint on the deliverable.** The median `DR1` region carries 4.5 raw reads across
the two `devP60` libraries, with 48.0 % below 1.0 CPM, because the pre-registered baseline
filter selects low-baseline regions by construction. The set-level verdict is unaffected,
but individual elements cannot be picked for a 3-to-5 panel on `DR1` membership alone. An
absolute coverage requirement is to be pre-registered before the panel is assembled.

## 2026-12-13 — `DR4_GRAMMAR` fails: the cross-tissue grammar is real but not damage-specific

`DR4` asked whether retinal damage-responsive elements carry cochlear supporting-cell motif
grammar. It fails in all eight like-for-like comparisons, across both PWM thresholds, both
region lengths and both cochlear cohorts: six margins are negative and the two positive ones
are `+0.031` and `+0.076`, against a required `+0.10`.

The substantive finding is in *why*. There is strong motif-grammar correlation between mouse
Müller glia distal open chromatin and mouse cochlear supporting-cell enhancers: at 300 bp and
`0.70 x max`, `rho = +0.5752` against `MM_KLASS2` with permutation `p = 0.0000`, higher than
the `+0.5474` recorded for regenerative adult zebrafish supporting cells against the same
cohort. **But baseline-matched non-induced Müller glia regions reach `+0.5446` on the same
comparison.** The similarity belongs to glial open chromatin generally; damage-responsiveness
adds `+0.031`.

That separates two claims. Dr Tao's reasoning that cochlear supporting cells and Müller glia
share regulatory logic is consistent with what is measured here, with a substantial effect
size. The step from there to selecting *damage-responsive* elements on grammar grounds is not
supported.

Two further defects of our own, both recorded:

1. **The comparison arm was not length-matched.** The fourth amendment added a 300 bp
   sensitivity arm for the retinal set and omitted it for the control, so an interim reading
   compared a 300 bp foreground against a 500 bp control and reported an apparent margin of
   `+0.247`. With the control at matched length it is `+0.0307`. The interim figure had been
   explicitly withheld from the verdict because the threshold choice became visible only after
   the numbers; that caution was right, and the fix showed it would not have survived anyway.
2. **The primary PWM threshold is mechanically defective** (prereg §12). At `0.80 x max`, ten
   of 33 `MM_MPERSIST` motifs have zero hits on both sides and the vector holds only 19 unique
   values with a largest tied block of 12, so a third of it is information-free. Two genuine
   cochlear cohorts correlate at only `+0.2816` there, below the `0.40` the criterion demands,
   so the primary threshold could not be met by its own positive control. The eight motifs lost
   between `0.70` and `0.80` include `NFIB`, the central finding of the paper behind this
   deposit. This is the fourth criterion in this pre-registration that could not pass whatever
   the biology did. It no longer changes the verdict, since the margin fails at `0.70` too.

Running total for this pre-registration: of the control arms and gates written into it, the
`DR1` FDR gate, the depth sub-test, the promoter depletion test, the `ldP00` baseline null, the
1:1 matching control, the primary PWM threshold and the length matching of the comparison arm
were all defective. Every defect was on our side; none was in the deposited data.

## 2026-12-13 — Audit of claims: one error in the handoff brief, one overstatement of mine

Asked to verify everything before anything further goes to Dr Tao, I audited my own recent
statements and the one document he has a link to.

**Error in `docs/HANDOFF_BRIEF.md`, corrected.** The brief described `GSE157398` as
"External **bulk** ATAC". It is **scATAC-seq**: GEO gives the series title *"Mapping the
regulatory landscape of auditory hair cells from single cell multi-omics data"* with four
samples, `Cochlea-scRNAseq-Apex/Base` and `Cochlea-scATACseq-Apex/Base`, and
`docs/extern_validering_resultat.md` already said "scATAC-seq, P2 mouse cochlea, 1,367 cells".
Every other document in the repo had it right; the mislabel existed only in the one document
written for external readers, which is the second time that has happened to this file.

The corrected line now also carries the caveat the brief omitted: the result was reinstated
after a pre-registered permutation test (`p = 0.005` against both nulls), but the sharpest
null's maximum over 200 draws was `+0.4599` against an observed `+0.4709`, a margin of
`0.011`, and eight cell-typing variants span `+0.404` to `+0.488`.

**Overstatement of mine, withdrawn.** I described that result to the user as "the oracle
transfers to another lab's data at `rho = 0.47` with controls near zero". The controls I
quoted (naive `0.021`, wrong contrast `-0.004`, GC `-0.129`) are not the sharpest null. With
null B the margin is `0.011`, and the project's own documents call marker-based cell typing
from sparse scATAC a fragile tool. The result is genuine and thin, not clean and strong.

**Two further corrections to figures I gave the user.** I reported "73 PASS against 82 FAIL
of 155 criteria". That counted `pass` fields, and 35 criterion names occur more than once in
the same file, so the distinct count is **41 PASS against 46 FAIL over 87 criterion-runs**,
or 28 always-PASS, 43 always-FAIL and 1 mixed over 72 distinct criterion names. The ratio I
drew the conclusion from holds at 47 % either way; the count and the word "criteria" did not.
I also attributed `P1` to `GSE310785`; `P1` is `GSE157398`, and `GSE310785` is the separate
Notch and conversion work.

**Checked and found correct:** the brief's `rho = 0.459` for `GSE157398` traces to
`docs/extern_validering_resultat.md`; `GSE150010` is bulk ATAC as the brief says (16 ATAC
libraries, no single-cell indication in GEO); `402` tests pass; ten commits on 2026-12-12 and
13; no correspondence is tracked in the repo.

### Same day, continued: cohort size confounded the `DR4` margins, and our own guard was weaker than its rule

A subsampling test, run because a headline comparison looked suspicious, showed that cohort
size dominates this rank correlation. The same foreground against `MM_KLASS2` at 300 bp and
`0.70 x max` gives `+0.5752` at n = 25,023, a mean of `+0.4113` at n = 4,995 and a mean of
`-0.0151` at n = 591. At the size of `MM_MPERSIST` the statistic reads about zero.

**Consequences.** The `DR4` margins compared a 25,023-region foreground against a
3,980-region control, a 6.3-fold difference on the axis that drives the number, so every
margin figure in the first and second versions of `docs/dr4_grammatik_resultat.md` was
confounded. Recomputed with the foreground subsampled to the control's size over 12
independent draws, **seven of eight margins are negative**, and the one that is not sits at
the sensitivity threshold with a CI straddling the `rho >= 0.40` requirement, contradicted by
the matched-length cell for the same cohort. The verdict was and remains FAIL, and it does not
rest on the margins: at the pre-registered primary threshold the `rho` requirement fails on
its own, `+0.1549` and `+0.1611` at full n, `+0.1538` and `+0.3301` at matched n, against
`>= 0.40`.

**Three claims withdrawn.** That `+0.5752` beats the `+0.5474` recorded for regenerative adult
zebrafish supporting cells: refuted, since at the zebrafish cohort's own size this foreground
gives `+0.4113`. That it beats the cochlear cohorts' mutual agreement of `+0.3741`: meaningless,
since that figure is itself attenuated by `MM_MPERSIST`'s 591 regions. That damage-
responsiveness "adds `+0.0307`": at matched n the same cell gives `-0.1803`.

**And the guard did not enforce its own rule.** METHODOLOGY 16.3 names "length, threshold,
stratum and n", but `otoswitch.jamfor.STANDARDKRAV` held only length and threshold. The rule
was written and then implemented short of what it says, which is the failure class the rule
exists to describe, one level up. `n` is now required by default, with a test covering the
actual 25,023-against-3,980 case, and `scripts/dr4_grammatik.py` records the mismatch instead
of passing over it.

**Also recorded:** the statistic is noisy at this cohort size. Individual draws span `-0.106`
to `+0.689` within one cell, and standard errors on the means run `0.04` to `0.09`, so single
figures from this analysis are approximate.

### 2026-12-13 — Why corrections kept arriving, and the check that is no longer manual

Asked why every request to look again turned up something new, I checked instead of
answering from impression. The pattern is not new to this week: `docs/decisions.md` carries
audit or correction entries dated 2026-11-23, 11-24, 11-25, 11-30, 12-02, 12-03 and 12-13,
and the 12-03 entry is titled *"Audit of Today's Reporting Against Stored Results"* — the same
audit as today's, ten days earlier. The need recurred seven times; the ordering never changed.

**Cause, in order of weight.** First, figures were reported at the moment they existed and
verified afterwards, so every check landed as a correction to something already said. Second,
verification was improvised rather than enumerated: things were noticed when they looked odd,
and noticing depends on attention, which is why asking produced findings. Third, audits were
treated as a recurring event rather than a precondition.

**`scripts/granska_siffror.py`.** The manual check of document figures against stored result
files was performed by hand four times on 2026-12-13 alone. It is now a script: it reads the
result files a document references and looks for every number in the document among their
stored values.

On first use it found what the manual pass had missed. `docs/dr4_grammatik_resultat.md` had
16 numbers with no stored source: the entire cohort-size test and every confidence interval,
computed in a scratchpad script and in inline Python, written into a committed document and
never stored. The manual pass had checked the matched-n table against its JSON, carefully, and
missed that half the document's figures had no source at all. That is the difference between
noticing and working through a list.

Closed by promoting the size test to `scripts/kohortstorlekstest.py`, storing confidence
intervals in `scripts/dr4_matchad_n.py`, storing the method ceiling (`--bara-tak`), and making
`scripts/dr4_grammatik.py` record `n_permutations`. Both recomputations reproduced every
figure exactly, the scripts being deterministic at seed 42. The document now reads **0 of 110
numbers without a stored source**.

**Known limits.** The screen is crude: across all result documents it flags 1,131 of 4,762
numbers, and a sample shows most are parameters, prose quantities and parsing debris rather
than errors. It narrows what a human must look at; it does not judge. It also cannot catch a
figure that is wrong in the result file itself, nor a correct figure supporting a wrong claim.

**Concrete backlog, not fixed here.** Seven result documents reference no result file and so
cannot be checked at all: `extern_permutationstest_resultat.md`,
`extern_validering_resultat.md`, `klustring_resultat.md`, `klustring_resultat_v2.md`,
`planb_resultat.md`, `qc_mognadsmal_resultat.md`, `robusthet_celltypning_resultat.md`.
`extern_validering_resultat.md` is the document today's `P1` figures were quoted from.

### 2026-12-13 — The seven documents without a source reference, and what the check found

All seven result documents that `scripts/granska_siffror.py` could not check now carry a
`**Result JSON:**` line, so the count of uncheckable documents is **0 of 24**, from seven.
Each mapping was tested rather than assumed, by measuring the unmatched-figure rate with the
candidate file attached: `klustring_resultat_v2` 2 of 26, `klustring_resultat` 4 of 33,
`robusthet_celltypning` 6 of 28, `extern_permutationstest` 8 of 30, and two at 56 % that
needed investigating.

**`docs/extern_validering_resultat.md` checked out.** Its apparent problems were all
reconcilable:

- It reports both 106,254 and 105,254 peaks. Both are correct: the first is the deposit, the
  second the analysed set. Verified against `data/raw/GSE157398/peaks.bed`, which has exactly
  106,254 lines, and the three filters in `scripts/external_validation.py` reconcile the two
  exactly: `−48` circularity, `−10` for `chrY` which the chromosome filter does not admit, and
  `−942` for peaks with no signal in either analysed group. For reference, 878 peaks carry no
  reads in any of the 1,367 cells, and the 942 are those empty across the 910 cells in the two
  groups, so the larger set contains the smaller. The reconciliation is now in the document,
  and the script records all three filters instead of only the first.
- `rho = 0.459` is the mean of three seeds (`0.4709`, `0.4527`, `0.4532` → `0.4589`, sd
  `0.0104`), reported as `+0.459 ± 0.010`. Correct, and derived rather than stored, which is
  why the check flagged it.
- PMID `33837132` verifies as Wang et al., *"Mapping the regulatory landscape of auditory hair
  cells from single-cell multi-omics data"*, Genome Research 31(10):1885-1899, matching both
  the document's own citation and the GEO series title.

**A correction to my own reporting, again.** I told the user `P1` gave "`rho = 0.4709` and
`0.4527` over two seeds". There are three seeds, and the figure that belongs in a summary is
their mean, `0.459`. `0.4709` is the first seed, used for the permutation test. The handoff
brief had `0.459` right all along.

**Two bugs in the new checker, found by using it.** It crashed on documents outside the
project directory (`relative_to`), and the fix for that was applied by a blind text
replacement that also hit the new function's own body, making it call itself until the
recursion limit. Both fixed. The second is worth recording: a mechanical replace that rewrote
the definition it was creating, which is the same class of slip the tool exists to catch in
documents, one level up in the code.

### 2026-12-13 — Audit of the safeguards: most of them were not mechanisms

Asked whether every safeguard is in place, the answer was no, and the audit is recorded
rather than the reassurance.

Of rule 16's five points only 16.3 existed as code. **Neither checking tool ran
automatically**: `otoswitch.jamfor` and `scripts/granska_siffror.py` executed only when
invoked by hand, which is the attention-dependence rule 16 exists to remove. Of roughly
thirteen defects found on 2026-12-12 and 13, three had a mechanism, none of the three ran
unprompted, and two kinds had none at all.

**Closed.** `granska_siffror.py --krav-kalla` now runs in CI on every push, failing when a
result document cites no result file and reporting the untraceable-figure count without
blocking, which is a gate that passes today and catches regressions. `scripts/granska_citat.py`
checks dataset and publication claims against GEO and PubMed; it flags a document that calls an
accession "bulk" where GEO shows single cell, and warns when a GEO series title and its paper's
title differ. Tested against the actual failure: the pre-correction handoff brief is caught,
the corrected one and today's three new documents pass.

**Still open, and named as weak:** 16.1 (positive and null demonstration per control arm),
16.2 (ceiling before threshold), 16.4 (measurement before verdict) and 16.5 (read the criterion
against itself) are prose. Every conceptual defect this week — the invalid `ldP00` null, the
ceiling effect, the degenerate tests, the unbuildable matching, the size confound — fell under
those four. They are the next things to mechanise, and until then they should be named as weak
points rather than cited as controls. Rule 17 records this.

### 2026-12-13 — Triage of the flagged figures, and the screen's own defects

The screen was run on the whole corpus before it had a single test, which is the mistake it
exists to catch. Triaging its output found three defects in the screen itself, all by
inspecting what it flagged:

1. **Magnitudes did not match signed values.** A table printing `0.0041` where the JSON stores
   `-0.0041`, the sign living in a neighbouring column, was flagged. Verified on
   `docs/omtraning_resultat.md`, whose `0.0041` is stored as `-0.0041` in a file the document
   does reference.
2. **Thousand separators were split at the second comma**, so `1,492,972` was read as `1,492`
   and `972`.
3. **The Unicode minus `−` (U+2212) was not recognised as a sign**, so `−0.2527` was read as
   `0.2527`. The documents use it as often as the ASCII hyphen.

All three are fixed and pinned by 21 tests in `tests/test_granska_siffror.py`, hermetic in a
data-free tree.

**Triage result.** Of 5,011 figures screened, 1,218 are flagged. The structure matters more
than the count:

- About 325 are result-like in form (`0.xxx` or `0.xxxx`), which is the category worth reading.
- **87 % of those exist in some result file, just not one the document references.** That is an
  incomplete `**Result JSON:**` line, not a missing figure, and it is the bulk of the work.
- About 41 appear nowhere in `results/` and are the genuine candidates for untraceable figures,
  spread thinly at 3 to 5 per document across 18 documents.
- The rest are parameters, prose quantities, percentages and external references.

**The count is not yet a stable measure.** It moved 1,224 → 983 → 1,218 as the tokeniser was
corrected, so it should not be quoted as a quantity of errors. The structure above is what the
triage establishes. The next concrete work is completing the source references, which should
clear most of the 87 %, and then reading the ~41 individually.

### 2026-12-13 — The "87 % are incomplete references" claim is withdrawn; the screen now reports its own power

Asked to complete the missing source references, the first step was a script suggesting
candidate files by how many of a document's unmatched figures each would explain. Its output
refuted the method. For `ap1_resultat.md`, four different files each explained 2 of 2,
including `ap2_human_transfer` and `ap3_v3_audit`, which have nothing to do with AP1; for
`ap3_generering_v2_resultat.md`, today's retinal-glia `dr4_grammatik` explained 5 of 11
figures from a generation analysis of 2026-11-30.

**Measured coincidence rate.** With 98,536 stored value strings, a *random* three-decimal
value occurs somewhere in `results/` **98.1 %** of the time, and a four-decimal value
**46.8 %**. The earlier finding that "87 % of result-like flags exist in some result file, so
they are incomplete references" is therefore withdrawn: 87 % is close to what chance alone
produces. Completing references by numeric matching would have written noise into the record
as provenance, and was not done.

**The screen's power depends on how much it is checked against, and now says so.** Measured
per document: `skaderespons_glia_resultat.md` with one source file has a 2 % random-match rate
at three decimals, `regen_grammar_resultat.md` with one large file 54 %, and
`dr4_grammatik_resultat.md` with five files **71 %**. So "0 of 110 unmatched" for that document
is weak evidence at three decimals and moderate at four, not the clean result it appeared to
be. Worse, **adding source files makes the screen weaker**, so the action approved on the
strength of the 87 % figure would have degraded the tool. `granska_siffror.py` now prints the
random-match rate beside every result.

**Triage, re-targeted by signal strength rather than count.** Ranking by low coincidence and
non-zero unmatched figures gives 42 documents, the strongest being `urval_resultat.md` (0 %
coincidence, 7 unmatched), `extern_permutationstest_resultat.md` (1 %, 5) and
`extern_validering_resultat.md` (2 %, 9). Spot-checking the top case: `urval_resultat.md`
references one of five `urval_*.json` files, and its `+0.0539` occurs nowhere in `results/`,
while `+5.0609` from the same table row is in `ap3_generering_*.json`. So the table draws on a
sibling analysis and that one figure is genuinely unstored. Several others are derived
quantities — `+0.459` is the mean of three stored seeds — which the screen cannot recognise and
will always flag.

**Not done:** resolving the individual figures, which is per-figure archaeology across 42
documents. It is bounded and real, and it is the remaining work.

### 2026-12-13 — First document resolved: the figures were right, the storage was not

Working down the signal-ranked list, `docs/urval_resultat.md` was the strongest case: 0 %
random-match rate against its one source file, 7 unmatched result-like figures.

**Resolved by exact reproduction.** The document's per-stratum table reports medians of the
*selected* candidates, not of each stratum as a whole, and `scripts/urval.py` printed those to
stdout without storing them. Replaying the pre-registered ordering (`margin`, `dsox`, `a5`,
`seq_sha`, where `margin = a3 - a3_need`) on the tracked source
`results/ap3/godkanda_20261130-180317.csv` reproduces all six figures exactly: stratum 1
`n = 6`, `+0.0539`, `+5.0609`; stratum 2 `n = 10`, `+0.0746`, `+5.0565`; stratum 3 `n = 14`,
`+0.0781`, `+5.0578`. The overall median `0.074828` equals the stored
`median_margin_selection` to six decimals, and the stratum sizes `6 / 55 / 229` match
`strata_sizes` exactly.

So the figures were correct and the record was incomplete. `scripts/urval.py` now stores
`per_stratum_figures`, and the document carries the reconciliation.

**Two mistakes made while fixing it, both caught.** An initial reconstruction grouped by
stratum rather than by selection and so matched only stratum 1, which located the error in the
reconstruction rather than in the document. And the first version of the storage fix reused the
dict key `per_stratum`, which already held `PER_STRATUM = 10`; in a Python dict literal the
later key wins, so it would have silently overwritten a stored field. `ruff` caught it as
`F601`.

**Pattern, and what remains.** The cause here is figures printed but not stored, which is
likely the dominant category across the remaining 41 documents. An attempt to survey it
mechanically by matching print-format patterns was too crude to support a claim and no number
from it is reported. 1 of 42 documents is resolved; the rest is the same archaeology, one
document at a time.

### 2026-12-13 — The archaeology, quantified: 224 figures have no verifiable stored source

`scripts/klassa_siffror.py` sorts each unmatched result-like figure into `derived`,
`sibling`, `chance` or `unstored`. Run across all 42 result documents it first reported
`derived=147, sibling=36, chance=60, unstored=25`.

**The `sibling` category was sound and is cleared.** All 36 came from documents reporting
figures from several runs of their own analysis while referencing only one. Fifteen sibling
files were added across eleven documents and the category is now **0**. The cost in screening
power is modest: the affected documents sit at 2 to 14 % random-match at three decimals and
0 to 1 % at four, so they remain real checks. One confirmed case: `+0.7465` in
`skaderespons_glia_resultat.md` is the circular depth proxy from the first run, which the
document cites as our own bug, and only the later run was referenced.

**The `derived` category was worthless and has been replaced.** Its combinatorial pairwise
sweep explains **91.7 %** of *random* targets for a document with 191 stored values, against
16.7 % at 66 and 9.2 % at 55. It now accepts a derivation only when the operands appear on the
same line as the claim, which the document itself therefore states. That takes `derived` from
147 to **8**, all of them inspected and plausible, for example `0.0012 = 0.7786 - 0.7798`.

**The honest residue is larger than the first pass suggested.** With the bogus derivations
removed, the counts are `derived=8, sibling=0, chance=186, unstored=38`. Since a random
three-decimal value occurs somewhere in `results/` 98.1 % of the time, `chance` means no real
source, so **224 result-like figures across the corpus cannot be traced to a stored result
file**. My own first estimate of that residue, 78, was wrong by a factor of three because the
false `derived` category was absorbing them.

**What this is and is not.** It is not 224 errors: the two figures resolved so far were both
correct, and `urval_resultat.md`'s six reproduced exactly from a tracked source. It is 224
figures a reader cannot check without re-deriving them. The structural cause is scripts
printing what they do not store, already fixed in `scripts/urval.py` and
`scripts/external_validation.py`.

**Remaining:** re-derivation document by document, as done for `urval_resultat.md`, or an
explicit note that a figure is unverifiable, as done for `+0.462` in
`extern_permutationstest_resultat.md`.

### 2026-12-13 — Verifying the brief before contacting Dr Tao: a factual error in it

Scope narrowed to what a message to Dr Tao rests on, rather than all 42 result documents:
the brief he has a link to, the damage-response and grammar results, and the oracle claims.
Each headline figure in the brief's section 1 was checked against stored results.

**Eight of eleven verified directly.** `ρ = 0.4442` and `n = 38,234` in `radata_jamfor`,
`ρ = 0.3462` and `n = 7,882` in `notch_p1p2`, the off-peak drop `0.1057` in `radata_jamfor`,
class 2 at `0.7702` against pool `0.5028` in `notch_p2_diagnos`, and `n = 37,210` in
`planb_eval`. `ρ = 0.459` is the mean of three stored seeds, verified earlier.

**`ρ = 0.408` is correct; my check was not.** The stored value is `0.4084` in `planb_eval`,
`replikat_idr`, `seed_variance` and `mogen_orakel`, and `projektlage_20261202.md` records
`I0` reproducing it with `Δ = 0.0000`. The ad-hoc verification used a tolerance of `5e-5`
where a three-decimal figure needs `5e-4`; `scripts/klassa_siffror.py` scales its tolerance
to the printed precision and would have matched it.

**A real error in the brief, corrected.** It read "our own alignment of `231,259,538` SRA
reads". The figure appeared in five documents with three different labels — "read pairs",
"raw reads", "SRA reads" — and in no result file. The pipeline's own fastp records settle it
exactly: before filtering `462,519,076` reads, i.e. **`231,259,538` read pairs**; after
filtering `451,558,906` reads, i.e. **`225,779,453` pairs**, which equals the sum over the
eight bowtie2 logs to the digit. So the figure is pairs, not reads, and the **alignment
processed `225,779,453`**, not `231,259,538`, which is what was downloaded. Both the brief and
`projektlage_20261202.md` are corrected, and `scripts/radata_lasrakning.py` stores the counts,
refusing to write if fastp's post-filter count disagrees with bowtie2's input.

This is the first error found in the brief that changes a stated quantity rather than a label,
and it was in the document already sent outside the project.

### 2026-12-13 — The documents a message to Dr Tao rests on are now accounted for

Scope: the brief he has a link to, the damage-response pre-registration and result, the
grammar result, and the external validation. Not all 42 result documents; the rest are
internal analyses no message touches, and the 224-figure residue stays recorded for later.

| document | state |
|---|---|
| `dr4_grammatik_resultat.md` | clean |
| `skaderespons_glia_resultat.md` | clean |
| `skaderespons_glia_prereg.md` | **clean**, after storing the data-gate figures |
| `extern_validering_resultat.md` | every figure accounted for |
| `regen_grammar_resultat.md` | two figures, both explained in the document |
| `HANDOFF_BRIEF.md` | provenance runs through its cited documents, stated there |

**`extern_validering_resultat.md`: all ten resolved, none wrong.** Six were the mean and sd
across the three stored seeds, which the source file does not summarise: huvudsignal
`(0.4709, 0.4527, 0.4532)` → `+0.4589`, sd `0.0104`; naive `(0.0210, -0.0343, 0.0025)` →
`-0.0036`, sd `0.0282`; wrong contrast `(-0.0043, -0.0375, 0.0174)` → `-0.0081`, sd `0.0277`.
`scripts/extern_validering_proveniens.py` stores them and refuses to write unless the headline
is still `+0.459` with sd `0.010`. Three more are in the permutation result, now referenced.
`0.416` is in `seed_variance`; `0.335` is `kontroll_naiv_medelaktivitet.spearman_rho = 0.3345`
in `planb_eval`; and `1,367` cells was **counted** from `data/raw/GSE157398/barcodes.tsv`,
which has exactly 1367 lines.

**`skaderespons_glia_prereg.md` reached zero in all four categories.** Its section 1 depths and
replicate concordances, and the counts in amendments 10 and 11, were measured in ad-hoc
commands and never stored. `scripts/skaderespons_datagrind.py` stores them with three
self-checks. Reproducing them also located a basis question: computed on the canonical-filtered
subset the figures are `0.92-6.24 M` and lowest `r = 0.4983`, against the recorded `0.96-6.34`
and `0.510`. Section 1 describes the deposit, so all 119,718 peaks is the right basis, and on
that basis the stored figures reproduce exactly.

**`regen_grammar_resultat.md`:** `Δρ = +0.8786` is
`0.40037148733285705 - (-0.47827424239674143)` from the stored full-precision values, and
`1,000` is the script constant `N_PERMUTATIONS`, which the result file does not record. Both
are now stated in the document.

**The brief lists no result files on purpose**, the corrected read counts excepted. The screen
loses power as the referenced set grows — five source files match 71 % of random three-decimal
values by chance against 2 % with one — so attaching twenty would make it meaningless. Its
eleven headline figures were each verified against their own analysis instead.

### 2026-12-13 — Second audit of the safeguards: two verification tools had no tests

Asked again whether every mechanism is in place, the honest answer was again no, and the gap
had moved.

**What runs by itself.** CI now carries five gates: linting, figure provenance
(`granska_siffror.py --krav-kalla`), the test suite, a check that every result file carries
provenance, and a check that no API key is committed.

**The gap found this time.** Of the five verification tools in the repository, two had no
tests: `scripts/granska_citat.py`, which catches a dataset described as the wrong assay and a
GEO series title cited as a paper's, and `scripts/klassa_siffror.py`, **whose output I quoted
as "224 result-like figures cannot be traced"**. Quoting a number from an untested tool is the
same failure as quoting one from an unstored measurement, and the classifier's first `derived`
implementation had already been found misleading once.

**Closed.** 22 tests for the classifier and 11 for the citation checker, all hermetic and
verified in a data-free tree. The citation checker's tests inject the GEO and PubMed answers
instead of calling them, so they run in CI like any other; the tool itself still cannot, since
it needs network. The classifier's tests pin the narrow derivation rule, including the
measurement that condemned the combinatorial version: with operands confined to one line, a
random target finds an explanation under 25 % of the time, against 91.7 % before.

**Still prose, and still named as weak:** 16.1 (a positive and a null demonstration per control
arm), 16.2 (ceiling before threshold), 16.4 (measurement before verdict) and 16.5 (read the
criterion against itself). Every conceptual defect this week fell under those four. 16.4 is
about how results are stated and is not mechanisable; the others are, at least partly, and are
the next thing to build.

### 2026-12-13 — Rule 13 mechanised, and it passes: 104 criteria, none without a failure scenario

`scripts/granska_prereg.py` checks that every gating criterion in every pre-registration
states its failure scenario, which rule 13 requires and which was prose until now. It runs in
CI.

**The result is good news, and it is now verified rather than assumed: 104 gating criteria
across all pre-registrations, 0 without a stated failure scenario.**

Getting there took three rounds of correcting the checker, each by reading what it flagged
rather than believing it:

1. Eight criteria flagged. All eight were headings that say outright they are not gates:
   `(descriptive, no threshold)`, `(diagnostic, no threshold)`, "Is Reported, Does Not Gate".
   Rule 13 does not apply to a reported quantity with no threshold.
2. Two remained. One was a second `D7` heading reading "Remains Without Threshold", which the
   exemption pattern missed because it looked for "no threshold". The other was
   "### A5 Is an Arm We Did Not Know We Had", a narrative heading the criterion pattern
   mistook for a criterion because it begins with a capitalised token.
3. Tightening the criterion pattern to require a separator after the name, and broadening the
   exemption, takes it to 0 of 104.

**The rule 16.1 check is a note, not a gate.** 23 of 38 pre-registrations name no positive
control, and `urval_prereg.md` names no control of any kind — but it is a deterministic
selection procedure, which does not need one. No text check can tell a control arm carrying a
verdict from a procedure, so absence is reported and never failed. Overstating 23 of 38 as
deficient would have been noise.

**Tested before quoting, this time.** 15 hermetic tests pin both exclusions, since getting
them wrong is exactly what produced the false alarms. The repository now has 473 tests, and
six of six verification tools have tests.

### 2026-12-13 — Why every check finds something: the defects are in what was just built

Asked a third time, and the two earlier answers — that figures were reported before being
verified, and that verification was improvised rather than enumerated — were true but
explained only why checks arrive *late*, not why they keep finding things. The measurable
answer is different.

**Today added roughly a sixth of the codebase**: 20 new code and test files, `+12,080` lines
across 25 commits, in a project of 118 Python files.

**The settled parts held.** Thirty figures in older material were checked today:
`urval_resultat.md`'s six per-stratum values reproduced exactly from a tracked source;
`extern_validering_resultat.md`'s ten were all accounted for; eleven headline figures in the
brief verified, one of them only after correcting the tolerance in my own check;
`regen_grammar_resultat.md`'s two were correct derivations. **Of those thirty, zero numbers
were wrong.** Two labels were: `GSE157398` called bulk where it is single cell, and
`231,259,538` called reads where it is read pairs.

**Almost every actual error was in today's own work**, and a large share of it in the checking
machinery: `granska_siffror.py` alone needed five fixes (a crash outside the project root, a
self-recursion introduced by a blind text replacement, magnitudes not matching signed values,
thousand separators split at the second comma, the Unicode minus not read as a sign);
`klassa_siffror.py` two (a worthless `derived` category, a crash on a thousand separator);
`granska_prereg.py` two rounds of false positives; `jamfor.py` two (missing `n`, bool compared
as a number); `urval.py` one silent dict-key collision.

**So the discovery rate tracks the production rate, not the checking rate.** Each new artefact
carries a defect rate, and a tool built to find defects is itself a new artefact with its own.
Six verification tools were added today; each needed its own tests, and each had bugs before
they were written. That is a regress of our own making.

**The practical conclusion is to stop adding mechanisms.** The marginal checker now costs more
than it catches: seven CI gates, 473 tests and six tested tools already cover the failure modes
that actually occurred. What remains is not more machinery but finishing the bounded work
already measured — the 224 untraceable figures — and, when something is to be sent, verifying
that specific thing rather than building another general check first.
