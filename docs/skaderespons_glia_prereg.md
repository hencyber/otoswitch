# Pre-Registration: Damage-Responsive Elements in Retinal Müller Glia (`GSE135406`)

**Date:** 2026-12-12
**Branch:** `develop`
**Status:** Pre-registered BEFORE writing selection code and BEFORE measuring any induction,
specificity or motif enrichment (Rule 4 & Rule 5). The data-gate measurements in §1 were made
first and are reported as recorded facts, not as thresholds chosen to be passed.
**Genome build:** `mm10` (GRCm38, *Mus musculus*). Zebrafish arm (`GRCz10`) is out of scope here.
**AlphaGenome usage:** None (`contains_alphagenome_output: false`).
**Result JSON (the amendments quote measured figures from these):** `results/skaderespons_glia_20261212-222023.json`, `results/skaderespons_glia_20261212-224125.json`, `results/dr4_grammatik_20261212-233834.json`, `results/metodtak_20261213-011505.json`, `results/kohortstorlekstest_20261213-005847.json`, `results/dr4_matchad_n_20261213-011349.json`, `results/skaderespons_datagrind_20261213-101654.json`


---

## 1. Data-Gate Verification (`GSE135406`)

`GSE135406`, whose GEO series title is *"Comparative transcriptomic and epigenomic analysis
identifies key regulators of injury response and neurogenic competence in retinal glia"* and whose
linked paper is Hoang et al., *"Gene regulatory networks controlling vertebrate retinal
regeneration"*, Science 370(6519):eabb8598, 2020, PMID `33004674`, was
proposed by Dr Litao Tao on the reasoning that cochlear supporting cells and retinal Müller glia
are functionally similar. Downloaded by `scripts/download_gse135406.py` with a SHA256 manifest.

All 40 ATAC libraries are FACS-sorted GFP+ Müller glia. The mouse arm (20 libraries,
`GlastCreERT2/Sun1-sGFP CD1`) is used here. Sample conditions were read from the GEO SOFT
`characteristics` fields, not inferred from filenames.

| Arm | n | GEO `condition` | GEO `time` |
|---|---:|---|---|
| `devP60` | 2 | Control | P60 |
| `ldP00` | 2 | Light damage | **Adult** |
| `ld` | 8 | Light damage | 10, 16, 24, 36 hr |
| `nmda` | 8 | NMDA treatment | 3, 6, 12, 48 hr |

**Peak set:** 119,718 peaks, every one exactly **500 bp**, with `GRCm38` coordinates and
peak-type annotation. 119,581 on canonical chromosomes (`chr1`–`chr19`, `chrX`, `chrY`);
20,281 (16.9 %) annotated `promoter`; 99,300 canonical non-promoter peaks.

**Measured library depth and replicate concordance** (Pearson on `log1p` CPM):

| Arm | Depth (M reads in peaks) | Replicate *r* |
|---|---:|---:|
| `devP60` | 4.05 – 4.85 | 0.947 |
| `nmda` 3–48 hr | 2.41 – 6.34 | 0.832 – 0.950 |
| `ldP00`, `ld` 10 hr | 1.52 – 2.32 | 0.810 – 0.841 |
| `ld` 16, 24, 36 hr | 0.96 – 2.15 | **0.510 – 0.584** |

Depth varies 6.61-fold across the 20 libraries. These figures, and the counts in amendments 10 and 11, were measured ad hoc when first written and are now stored in [`results/skaderespons_datagrind_20261213-101654.json`](../results/skaderespons_datagrind_20261213-101654.json), whose script refuses to write if the cap of 28 reads, the depth range or the lowest concordance has moved. The three shallowest libraries in the series are
all in the light-damage arm (0.96, 1.16, 1.24 M). Depth does not fully explain the poor
concordance, however: the 36 hr pair is mid-depth at 1.97 and 2.15 M and still only reaches
`r = 0.584`, so the light-damage arm is noisy for reasons beyond sequencing depth alone.

**Two ambiguities, recorded rather than resolved by assumption:**

1. `ldP00` is named for hour 0 but GEO labels it `condition: Light damage`, `time: Adult`. It is
   therefore **not** treated as an uninjured control. The only libraries whose `condition` field
   reads `Control` are `devP60` R1/R2, and those are the baseline. `ldP00` is instead used as a
   **baseline-concordance control** (§4.3).
2. The NMDA arm has no hour-0 library of its own, so every NMDA contrast is against `devP60`,
   which was collected under the developmental rather than the light-damage protocol.

**Data-Gate Decision: PASS, with a stated asymmetry.** Per-peak raw counts exist for all 20
libraries, so induction can be measured quantitatively rather than as peak presence or absence.
The light-damage arm at 16–36 hr is the least reproducible part of the series, and the criteria in
§5 are written to reflect that rather than to pretend otherwise.

---

## 2. Scientific Question

Which distal, damage-responsive open-chromatin elements in adult mouse Müller glia are
(a) induced by injury, (b) specific rather than generically accessible, and (c) built from a
cis-regulatory grammar that resembles mouse cochlear supporting-cell enhancers?

The output is a ranked list from which **3 to 5 elements** are to be selected for wet-lab testing,
each **500 bp as deposited**, with no trimming. Element length and count follow the AAV budget
supplied by Dr Tao for a Cre/loxP AND-gate construct: two minimal promoters (2 × 300 bp), a
loxP-flanked GFP (~1200 bp) and Cre (~1000 bp) total 2800 bp, leaving ~1000 bp for two enhancers
after ~1000 bp for polyA and nuclear-localization signals. That this matches the deposited peak
width exactly is a coincidence, and a convenient one: it removes any choice about where a core ends.

**Why NMDA is weighted ahead of light damage.** Dr Tao's cochlear damage model is DTR-mediated
hair-cell ablation, which kills a specific cell population fairly synchronously rather than
stressing the whole tissue. On the retinal side, NMDA excitotoxicity is the closer analogue;
light damage additionally carries an oxidative component that DTR will not reproduce. This
argument was made before the §1 replicate measurements were taken, and the measurements happen to
point the same way. **Both reasons are stated so the weighting can be judged on the biology alone
if the QC is later disputed.**

**Caveat carried forward explicitly (Rule 12, and to avoid the quiet downgrading of a stated
commitment):** a response in both insults was promised as a requirement, and it remains one in
`DR2`. It is tested at a threshold matched to the measured noise of the light-damage arm, not at
the same threshold as NMDA. This is a power limitation of the deposited data, not a biological
finding, and it is reported as such.

---

## 3. Region Cohorts

All cohorts are the deposited 500 bp peaks, restricted to canonical chromosomes.

- **`DR_CAND` (candidate universe):** 99,300 canonical non-promoter peaks. Promoters are excluded
  because Rule 2 names promoters and CpG-rich regions as open in almost all cell types, and because
  the deliverable is a standalone enhancer placed upstream of a minimal promoter, so a
  promoter-type region is not the wanted object in the first place.
- **`DR_PROM` (generic-accessibility control):** the 20,281 promoter peaks, scored identically.
- **`MM_KLASS2`:** `data/processed/klass2_lika_toppar.bed` (`n = 4,378`), neonatal P1 SC-selective
  / HC-closed cochlear enhancers that decommission by P21.
- **`MM_MPERSIST`:** distal `M_PERSIST` windows (`n = 591`, `train` split of
  `data/processed/peak_matrix_v2.parquet`), mature persistent cochlear supporting-cell enhancers,
  derived exactly as in `docs/regen_grammar_prereg.md`.

**Held-out budget is not touched.** No oracle is evaluated in this analysis, so `chr6`/`chr18`
(test) and `chr13`/`chr9` (val) remain unspent. The oracle appears only as a secondary annotation
in `DR5`, where its scores are stratified by overlap with its own training windows.

---

## 4. Normalization, Statistics and Mandatory Negative Controls (Rule 2)

### 4.1 Normalization
Counts are converted to CPM using each library's total counts in peaks, then `log2(CPM + 1)`.
Induction is `log2FC = mean(log2(CPM+1), injured) - mean(log2(CPM+1), devP60)`. Because depth
varies 6.61-fold, `DR3` tests directly whether induction tracks depth.

### 4.2 Statistics
Per-peak two-sided Welch *t*-tests on `log2(CPM+1)` across replicates, Benjamini-Hochberg FDR
across the 99,300 candidates, computed separately per insult. Motif work uses the 38 JASPAR PWM
files in `data/motifs/` and `data/motifs_mogen/`, scanned by `otoswitch.motifscan.scan` at
`0.80 × max_score` (with `0.70 × max_score` as sensitivity), presence/absence per 500 bp region,
Fisher's exact test with BH-FDR, and Haldane-Anscombe `+0.5` smoothing for `log2(OR)`.

### 4.3 Four Mandatory Negative Controls
1. **Permuted condition labels:** condition labels shuffled across libraries (`seed = 42`,
   1,000 permutations), the entire `DR1` pipeline re-run, counting how many regions clear the same
   thresholds.
2. **GC-matched genomic background:** random 500 bp `mm10` windows outside all called peaks,
   matched 1:1 to foreground GC within caliper `±0.02` (`seed = 42`).
3. **Promoter arm (`DR_PROM`):** the wrong-region-class control for generic accessibility.
4. **Baseline-concordance control (`ldP00`):** a region called induced against `devP60` but equally
   high in `ldP00` is flagged, since `ldP00` is an adult light-damage-protocol library rather than
   an uninjured control. The fraction of `DR1` hits so flagged is reported.

---

## 5. Pre-Registered Criteria and Failure Scenarios (Rule 13)

### `DR1_INDUCTION` — are there discrete damage-responsive distal elements at all?
- **Requirement:** at least **200** regions in `DR_CAND` with NMDA `log2FC >= 1.0` at any timepoint
  versus `devP60`, BH-FDR `< 0.05`, and baseline `devP60` CPM below the `DR_CAND` median (induced,
  not already open).
- **This criterion fails if** fewer than 200 such regions exist, meaning the Müller glia injury
  response is not resolvable as discrete distal elements at the deposited sequencing depth, and no
  element list should be produced from this dataset.

### `DR2_BOTH_INSULTS` — does the response corroborate across insults?
- **Requirement:** at least **50** of the `DR1` regions also show light-damage `log2FC >= 0.5` at
  any timepoint with BH-FDR `< 0.10`. The lower effect and FDR thresholds are set in advance from
  the measured light-damage replicate concordance (`r = 0.510 – 0.584` at 16–36 hr, §1), not from
  the result.
- **This criterion fails if** fewer than 50 regions corroborate, in which case the response is
  NMDA-specific and must be described to collaborators as such rather than as a general damage
  programme. A failure here does not void `DR1`; it narrows the claim.

### `DR3_SPECIFICITY` — is it a damage signal or an artefact? (Rule 2)
- **Requirement:** all three must hold.
  1. **Permutation:** the 1,000 label permutations yield a median of `< 5 %` as many regions
     clearing the `DR1` thresholds as the true labels do.
  2. **Depth:** `|Spearman rho|  < 0.15` between per-region `log2FC` and the per-region
     difference in mean library depth between the contrasted groups.
  3. **Promoters:** the `DR1` set is depleted of promoter-type regions relative to all 119,581
     canonical peaks (Fisher `OR < 1.0`, `p < 0.05`), confirming the signal is not generic
     accessibility.
- **This criterion fails if** permuted labels produce a comparable number of hits, if induction
  tracks sequencing depth, or if the induced set is promoter-enriched. Any of these means the
  `DR1` list is an artefact and nothing is sent to the wet lab.

### `DR4_GRAMMAR` — does retinal damage grammar resemble cochlear supporting-cell grammar?
- **Requirement:** across the non-redundant JASPAR PWMs, using smoothed `log2(OR)` versus the
  GC-matched background, Spearman rank correlation between the `DR1` set and the better-matching
  cochlear cohort `X ∈ {MM_KLASS2, MM_MPERSIST}` satisfies `rho >= 0.40`, two-sided `p < 0.05`
  and 1,000-permutation `p < 0.05`, **and** exceeds the same correlation computed for a
  non-induced, GC-matched and baseline-matched subset of `DR_CAND` by `> 0.10`.
- **Baseline and directionality note (Rule 13 addendum):** `DR1` is defined by induction, not by
  motif content, so no TF motif is pre-determined by the cohort definition. The non-induced
  comparison set is matched on GC and baseline accessibility so that the contrast cannot be
  produced by accessibility alone.
- **This criterion fails if** the induced retinal elements do not correlate with either cochlear
  cohort, or correlate no better than matched non-induced regions. That is the direct test of the
  retina-to-cochlea transfer premise, and a failure means the premise is unsupported and the
  element list should not be presented as cochlea-relevant.

### `DR5_ORACLE` — secondary, oracle-dependent annotation
- **Requirement:** the `results/planb/model_best.pt` oracle (1 kb, channels `P1SC`, `P1HC`,
  `P21cSC`, `P21uSC`) scores the `DR1` set higher on `P1SC` and `P21cSC` than the matched
  non-induced set, and this holds **within the stratum of regions that do not overlap any oracle
  training window**.
- **This criterion fails if** the difference exists only in the overlapping stratum, which would
  make it memorisation rather than transfer. `DR5` is explicitly not allowed to change the `DR1`
  to `DR4` ranking; it is reported alongside it.

---

## 6. Deliverable and Slot Allocation

Conditional on `DR1`, `DR3` and `DR4` passing, the ranked list yields a proposed panel of 3 to 5
elements, each 500 bp as deposited:

1. **1 slot:** top-ranked natural element, unmodified, as the positive control for whether retinal
   damage grammar functions in cochlea at all.
2. **1 to 2 slots:** further natural elements drawn from *different* grammar classes, so that a
   failure identifies which class failed rather than only that the panel failed.
3. **1 to 2 slots:** elements composed from verified natural parts (for example a multimerised
   damage core, or a damage core paired with a silencing module). These require no generative
   model and are therefore **not** gated by Rule 1.

Model-generated sequences remain behind the Rule 1 stage-gate and are not part of this panel.
Selection criteria go to Dr Tao before the panel is locked, as he offered.

---

## 7. Compute and Reproducibility (Rules 7, 10, 14, 15)

- Raw downloads live in gitignored `data/raw/GSE135406/` with `MANIFEST.json` (SHA256, git commit,
  timestamp) and are never committed. The extracted matrix is
  `data/processed/gse135406_mouse.parquet`.
- Genome build is `mm10`/`GRCm38` throughout, as deposited. No liftover is performed; if any
  comparison later requires `mm39`, the liftover is logged separately (Rule 7).
- Result JSON is written with `otoswitch.jsonio.dumps`, so it is strictly valid for parsers that
  reject `Infinity` and `NaN`, and contains `git_commit`, `timestamp_utc`, `genome_builds`,
  `contains_alphagenome_output: false`, input SHA256 hashes, every control arm and every criterion
  outcome.
- Tests are hermetic against synthetic `tmp_path` fixtures (Rule 15); they test the selection code,
  never the presence of the downloaded data.

---

## 8. Amendment, 2026-12-12 (before any selection code was written)

**Defect found in `DR1` and `DR2` as pre-registered above.** The criteria asked for
BH-FDR `< 0.05` on a per-timepoint contrast. Every timepoint has 2 replicates and the
control arm has 2 libraries, so a per-timepoint Welch test carries 2 degrees of freedom.
Reaching BH significance at rank 200 of 99,300 tests then requires `|t| >= 99.6`, which at
`log2FC = 1.0` means a within-group standard deviation below `0.01`. For comparison, an
unrealistically clean `sd = 0.05` yields `p = 2.5e-3`, against the `1.0e-4` required.

**The criteria were therefore unpassable regardless of the biology.** That is the same failure
class as `R0`, where the gate used promoters as markers and so measured accessibility rather than
cell identity: the test does not interrogate what it was written to interrogate. Recorded here,
with the arithmetic, rather than silently retuned after seeing results.

**Amended `DR1_INDUCTION`.** Significance is calibrated by permutation instead of by a parametric
null, which is the statistically appropriate choice at this replicate count and was already
pre-registered as control `4.3.1`. It is promoted from control to primary. A region enters the
`DR1` set when all of:
1. Pooled NMDA (8 libraries, 4 timepoints) versus `devP60` (2 libraries) gives `log2FC >= 1.0`.
2. `log2FC >= 1.0` holds in **both replicates separately** of at least one NMDA timepoint, so a
   single outlier library cannot carry a region.
3. Baseline `devP60` CPM is below the `DR_CAND` median.
- **PASS** requires at least **200** such regions **and** an empirical FDR `<= 0.05`, defined as
  the median region count from the 1,000 label permutations divided by the observed count.
- **This criterion fails if** fewer than 200 regions qualify, or if permuted labels yield more
  than 5 % as many, meaning the injury response is not resolvable as discrete distal elements at
  the deposited depth and no element list is produced.

**Amended `DR2_BOTH_INSULTS`.** Identically restructured: pooled light damage at 10, 16, 24 and
36 hr (8 libraries; `ldP00` stays a control per §4.3.4) versus `devP60`, `log2FC >= 0.5`, the same
per-replicate reproducibility requirement, and empirical FDR `<= 0.10`. At least **50** of the
`DR1` regions must qualify. The thresholds remain looser than `DR1` for the reason already given
in §2: the measured replicate concordance of that arm, not the result.

**Unchanged:** `DR3`, `DR4`, `DR5`, every cohort definition, all four control arms, the deliverable
and the slot allocation. Per-timepoint `log2FC` values are still computed and reported; they are
no longer the basis of the significance call.

---

## 9. Second amendment, 2026-12-12: `DR3.2` and `DR3.3` replaced with valid controls

**The first run's `DR3` failure was produced by an invalid control of our own making.**
§1 of this pre-registration states that `ldP00` must **not** be treated as an uninjured control,
because GEO labels it `condition: Light damage`. The implementation then used `ldP00` versus
`devP60` as a "baseline versus baseline" control and read its 14,609 regions as artefacts. If
`ldP00` is injured tissue, that contrast contains a real injury difference and those regions are
expected, so the control was never a null. The 55 % `ldP00` concordance figure is interpreted the
same way: damage-responsive regions should be high in a damaged library.

**Replacement control, `DR3.4` (unambiguous null).** Split the eight NMDA libraries into two
groups of four, each holding one replicate from every timepoint. The groups share timepoint,
protocol and biology by construction and differ only by replicate, so any region recovered is
purely technical. **Measured: 4 regions in one direction and 38 in the other, against 25,023 for
the real contrast**, i.e. at most `0.0015` of the observed count. The pipeline is specific; the
25,023 are not replicate noise.

**Replacement control, `DR3.3` (promoter rate).** As written, this test asked whether the `DR1`
set is depleted of promoters, but `DR_CAND` excludes promoters by construction, so `DR1` contains
zero and the test was degenerate. The meaningful form applies the identical machinery to the
20,281 promoter peaks and compares rates. **Measured: 25.20 % of distal candidates versus 8.44 %
of promoters, Fisher `OR = 3.654`, `p < 1e-300`.** A purely technical difference between `devP60`
and the injured libraries would move promoters at least as much as distal regions, since promoters
are the most robustly accessible class. It does not, so the signal is enhancer-like rather than
generic accessibility or batch.

**Corrected `DR3_SPECIFICITY` verdict: PASS**, on four valid sub-tests: permutation null `0.0244`,
abundance trend `-0.0592`, replicate-split null `<= 0.0015`, promoter enrichment `OR = 3.654`.
The superseded `ldP00` gate is removed from the criterion and retained only as a reported figure.

**Consequence:** `DR4_GRAMMAR` and `DR5_ORACLE` are no longer gated shut and are to be run. They
were never run under the incorrect verdict, so no result from them is being revised.

---

## 10. Third amendment, 2026-12-12: the promoter test is adjusted for baseline

**The promoter comparison in §9 was confounded.** Hit rate falls monotonically with baseline
accessibility, from 82.1 % in the lowest baseline decile to 1.1 % in the highest, and promoters
sit far higher than distal peaks (median baseline 11.06 against 3.12 CPM). A two-fold induction is
harder to reach from a high baseline, so the unadjusted `OR = 3.654` is inflated by a ceiling
effect rather than measuring enhancer specificity.

**Adjusted estimate:** Mantel-Haenszel across 20 baseline strata of 5 percentile width gives
**`OR = 1.445`**, with distal exceeding promoter in **20 of 20 strata** (sign test
`p = 1.91e-06`). The enrichment is real and consistent but roughly a third of what the unadjusted
figure suggested. `DR3.3` is therefore gated on the Mantel-Haenszel estimate and the sign test,
not on the unadjusted Fisher test, which is retained as a reported figure only.

`DR3_SPECIFICITY` still passes. The verdict is unchanged; the strength of the evidence behind one
of its four sub-tests is not.

**Recorded coverage limitation of the `DR1` set.** The pre-registered baseline filter selects
low-baseline regions by construction, and this records how low: the median `DR1` region carries
**4.5 raw reads** averaged over the two `devP60` libraries, with a median baseline of 1.03 CPM
against 3.12 for all distal candidates, and 48.0 % below 1.0 CPM. A two-fold change at that
coverage is a shift of a few reads and sits within Poisson noise for any single region.

This does not affect the set-level verdict, which the replicate-split null establishes
independently at `0.0015`. It does bear directly on §6: **individual elements cannot be chosen for
a 3-to-5 element panel on `DR1` membership alone.** Any element proposed for wet-lab testing must
additionally clear an absolute coverage requirement in the injured condition, to be pre-registered
before the panel is assembled rather than chosen once the ranking is visible.

**Attribution correction.** Earlier sections of this document cite
*"Comparative transcriptomic and epigenomic analysis identifies key regulators of injury response
and neurogenic competence in retinal glia"* as the paper title alongside PubMed `33004674`. That
string is the **GEO series title** (`!Series_title`). The paper is Hoang et al., *"Gene regulatory
networks controlling vertebrate retinal regeneration"*, Science 370(6519):eabb8598, 2020. Both
strings are genuine and they are not interchangeable.

**Withdrawn claim.** An earlier version of the result document explained the 99.9 % overlap
between the two insults as "consistent with the published finding of a shared injury programme in
this tissue". The abstract of PubMed `33004674` does not say that. It reports conserved and
species-specific networks **across species**, and transitions between glial quiescence,
reactivity and neurogenesis; in mice specifically it reports a dedicated network that *suppresses*
neurogenic competence and restores quiescence. The overlap figure stands as a measurement with no
published support attached to it, and the mouse quiescence-restoration finding is a caveat for any
element meant to stay active after injury.

---

## 11. Fourth amendment, 2026-12-13: `DR4` scope, and §6 withdrawn as unsupportable

Three structural checks were run before pre-registering `DR4`, so that its control arms are not
discovered to be unbuildable after the fact, as happened twice above.

### 11.1 The §6 deliverable cannot be met from this dataset

A coverage requirement for panel elements was derived from Poisson noise rather than from the
data's outcome. Simulating two control and two injured replicates with a true `log2FC` of 1.0,
power plateaus near 28–31 % at every coverage, which is a boundary effect of requiring both
replicates to exceed the true value, while the **false-alarm rate** falls steeply with coverage:
`3.50 %` at 5 total control reads, `2.17 %` at 10, `0.55 %` at 20, `0.14 %` at 30, `0.01 %` at 60.
For picking 3 to 5 elements the governing quantity is the false-alarm rate, so `>= 30` total reads
in the two `devP60` libraries was the indicated requirement.

**No `DR1` region meets it.** `DR1` requires baseline below the candidate median of `3.117` CPM,
and at `devP60` depths of 4.00 M and 4.76 M that median corresponds to roughly 28 total reads.
The maximum total control coverage among regions below the median is **28 reads, verified
directly**. At `>= 20` reads, 1,970 regions survive, at a `0.55 %` false-alarm rate.

"Induced, not already open" and "enough reads to be individually reliable" are therefore mutually
exclusive in this control arm. The requirement in §5 is not arbitrary: Dr Tao's construct uses the
damage enhancer to drive GFP, so an element already open in uninjured tissue would leak.

**§6 is withdrawn.** Individual natural elements cannot be selected for wet-lab testing from this
deposit's mouse ranking, and no such list will be produced or sent. This supersedes the slot
allocation in §6 and the panel language in §2.

### 11.2 `DR4` is unaffected and proceeds

Motif enrichment across roughly 25,000 regions is a property of the set, not of any region, so it
does not require per-element reliability. `DR4` is the criterion that tests Dr Tao's premise that
cochlear supporting cells and Müller glia share regulatory logic, and it remains answerable.

### 11.3 The `DR4` control arm is stratified, not 1:1 matched

§5 specified "a non-induced, GC-matched and baseline-matched subset of `DR_CAND`". **That control
cannot be built.** At low baseline almost everything with signal qualifies as induced, leaving few
non-induced regions: in the lowest `DR1` baseline decile there are 2,056 `DR1` regions against 257
available partners, a ratio of `0.12`, and deciles 1 through 7 all fall below `1.0`.

Replaced by **baseline-stratified comparison over quintiles**, which is buildable: the five
quintiles hold 796, 1,504, 2,670, 4,568 and 14,976 non-induced regions against roughly 5,000
`DR1` regions each. Enrichment is computed within each quintile and combined by Mantel-Haenszel,
the same adjustment §10 applied to the promoter test. GC matching against genomic background is
retained per cohort.

### 11.4 Length

Retinal regions are 500 bp as deposited; the cochlear cohorts `MM_KLASS2` and `MM_MPERSIST` are
300 bp cores as defined in `docs/regen_grammar_prereg.md`. Motif presence depends on length, so
each cohort's `log2(OR)` is computed against a GC-matched background **of its own length**, which
makes the per-cohort enrichment length-internal before any cross-cohort ranking. As a sensitivity
analysis the retinal set is additionally scored at 300 bp centred cores, so the comparison can be
made like-for-like. Both are reported; disagreement between them is itself a finding.

### 11.5 Unchanged `DR4` criterion

The `rho >= 0.40` threshold, the 1,000-permutation test and the requirement that the induced set
exceed the stratified non-induced comparison by `> 0.10` all stand as written in §5. Only the
construction of the comparison arm and the length handling are amended.

---

## 12. Fifth amendment, 2026-12-13: the primary PWM threshold is defective, recorded after the fact

**This one was found after the run, not before it, and the verdict is not being changed because
of it.**

§4.2 fixes `0.80 × max_score` as the primary scanning threshold and `0.70 × max_score` as
sensitivity. `docs/regen_grammar_prereg.md` made the opposite choice, with `0.70` primary,
stating the reason: long 15–18 bp dimeric PWMs return zero hits at the stricter threshold. That
reason was not carried across into this pre-registration, and it should have been.

**Measured degeneracy at `0.80 × max`, over the 33 non-redundant motifs:**

| Cohort | Motifs with zero hits in both foreground and background |
|---|---:|
| `MM_MPERSIST` | **10 of 33** |
| `MM_KLASS2` | 5 of 33 |
| `MM_MPERSIST` at `0.70` | 2 of 33 |
| `MM_KLASS2` at `0.70` | 1 of 33 |

When both sides are empty, Haldane-Anscombe smoothing turns the table into `(0.5, 0.5, 0.5, 0.5)`,
so the odds ratio is exactly 1 and `log2_or_smooth` is exactly `0.0`. Verified directly: all ten
empty `MM_MPERSIST` motifs carry `0.0`.

The tie burden is larger than the empty count alone. The full 33-motif `MM_MPERSIST` vector at
`0.80` holds only **19 unique values**, with the largest tied block spanning **12 motifs**, so 14
of 33 entries share a rank with something else. At `0.70` it holds 24 unique values with 9 tied.
Spearman over a vector where a third of the entries share one rank is mechanically capped, which
is the direct explanation for the low cochlear-versus-cochlear ceiling below.

**The threshold exceeds its own positive control.** The two cochlear cohorts, both genuine mouse
cochlear supporting-cell enhancer sets, correlate with each other at `rho = +0.2816` (`p = 0.112`)
at `0.80` and `rho = +0.3741` (`p = 0.032`) at `0.70`. The §5 criterion demands `rho >= 0.40` of a
cross-tissue comparison. At the primary threshold **no pair in this analysis could reach it, the
positive control included**. That is the third criterion in this pre-registration that could not
pass whatever the biology did, after the `DR1` FDR gate (§8) and the 1:1 matching control (§11.3).

**The eight motifs lost at `0.80` but present at `0.70`** are `NFIB`, `NR2F1`, `PROX1`, `RFX1`,
`RFX3`, `RXRA`, `THRA`, `THRB`: nuclear receptors with long `AGGTCA` dimeric sites, and the long
RFX palindromes. `NFIB` is the central finding of the paper behind this deposit, whose abstract
reports that disrupting nuclear factor I, which maintains and restores quiescence, makes adult
mouse Müller glia proliferate. The primary threshold discards the most relevant TF family for this
biology.

**What is not being done.** The `0.70` arm is not promoted to primary. The defect was established
only after the numbers were visible, and choosing the threshold now would be selecting the
threshold that gives the preferred answer, which is the specific failure this whole discipline
exists to prevent. The pre-registered primary verdict stands as the verdict.

**Resolution, to be pre-registered separately before anything further is claimed.** Fix the
threshold on an independent, mechanical criterion, namely the fraction of motifs left structurally
empty, set before any correlation is computed, and re-test on data not used here, for example the
zebrafish arm of this deposit or an independent cochlear cohort. Until that is done, the `0.70`
result is a recorded observation and not a finding.
