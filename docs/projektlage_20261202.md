# Project Status 2026-12-02

**What this document is:** an up-to-date, source-cited summary of what OtoSwitch has shown,
what failed, and what a wet lab would test. It **supersedes** `docs/experiment_som_saknas.md`
(2026-11-24), which was written prior to all of the below and also carries two outdated figures (`4,567`
class 2 peaks and sha256 `d2d00364…`; the actual set is `4,378`, sha256 `d2c845d1…`,
corrected in `docs/granskning_20261124.md`).

**What it is not:** a lab protocol, nor a claim that anything is ready for the clinic.
I am a bioinformatician. Every number below carries its source file, and every claim not measured
in this repo stands without a number.

**Reading guide if you only have five minutes:** sections 1, 6, and 7.

---

## 1. The question, and where the project stands

> Is it possible to design a ~200–350 bp synthetic enhancer that is active in a damaged adult cochlear
> supporting cell, silences itself in the hair cell it creates, and is silent in CNS and *stria
> vascularis*?

The project is divided into three work packages behind a strict stage-gate (project rule 1). Status:

| package | question | status |
|---|---|---|
| **AP1** | can a model predict cochlear chromatin from sequence? | **yes, with a custom model** — AlphaGenome 2 failed |
| **AP2** | human data | **not started** — no human inner-ear cell type exists to condition on |
| **AP3** | generative design | **run on the 1 kb oracle**, 30 hypotheses exist; **stopped** for the 300 bp oracle |

What is available to take to a lab today is **30 in-silico hypotheses** with measured
computational margin, and a **validated region set** telling you where to measure. What does not
exist is a single wet-lab measurement.

---

## 2. What holds, with sources

### 2.1 The oracle works, and transfers across three labs

| measurement | ρ | n | source |
|---|---:|---:|---|
| AlphaGenome 2, `log2(P1SC/P1HC)` | 0.239 | — | `docs/ap1_resultat_v2.md` — **NO-GO**, threshold was 0.30 |
| Custom model (`planb`, 1 kb, 4 channels) on `chr6`/`chr18` | **0.408** | 37,210 | `docs/planb_resultat.md` — all three criteria PASS |
| External validation, GSE157398 (Waldhaus/Wang) | 0.459 | — | `docs/extern_validering_resultat.md` |
| **New 2026-12-02:** GSE310785, 10x multiome scATAC, third lab | **0.3462** [+0.3263; +0.3659] | 7,882 | `docs/notch_subpop_resultat.md` |

The last row is the strongest transfer the project has, because it switches **both** lab and
method (bulk-ATAC → scATAC in 10x ARC) **and** cell state (sorted P1/P21 cells → P0 explants).
It beats all four control arms — naive mean activity, wrong contrast, GC content, and permuted
labels — with **paired** bootstrap, where every CI excludes zero.

**And it is measured without leakage.** The windows come from the oracle's own training matrix, so the criterion
was computed solely on the validation chromosomes `chr13`/`chr9`. The diagnostic shows why it was
worth the effort and why it hid nothing: `ρ_train = 0.3559` vs `ρ_val = 0.3462` —
memorization inflates the figure by `0.0097`. This also makes the earlier figure `0.459`, which
was computed across all chromosomes, interpretable for the first time.

`chr6`/`chr18` have been used twice (the AP1 evaluation and `orakel_300`) and are otherwise untouched.

**Binding caveat for every ρ in the table** (`docs/sjalvgranskning.md` item 6): all are
measured on peak-anchored windows. Outside peak anchoring, `ρ` drops by `0.1057` and the margin against the
naive arm is halved (`docs/slumpregioner_resultat.md`). The pre-registered criterion `R1` failed
there, and the consequence is that no ρ in the project may be reported without this line beside it.

### 2.2 The ground truth is stable — replicates are measured, not assumed

`docs/idr_resultat.md`, pre-registration `21fe3f7`. Outcome **GO**.

- `I0`: reproduces the published `ρ = 0.4084` with `Δ = 0.0000` (`n = 37,210`).
- `I1`: replicate overlap `11.78×–26.86×` above within-chromosome random level across all four populations.
- `I3a`/`I3b`: filtering to reproducible peaks **increases** the correlation (`+0.5137`, `+0.5449`).

The IDR tool itself failed its own validation gate (`V1`, `V2`), so no IDR figure is reported
for GSE150010. That stands as FAIL and is not renamed.

### 2.3 The class 2 regions are validated in three independent datasets

`data/processed/klass2_lika_toppar.bed` — **4,378** peaks, sha256 `d2c845d1c06112f5…`, definition
in `docs/klass2_genomtackande_prereg.md` (`ef05308`). Conditions: reproducible in both P1SC replicates,
within 200 kb of a gene in the paper's Dataset S4D, signal above the median, and
`log2((P1SC + floor)/(P1HC + floor)) ≥ 0.585`.

| validation | outcome | source |
|---|---|---|
| Eh5/Eh7 (canonical class 2) included, Eh1/Eh3 (class 1) excluded | PASS | `docs/klass2_genomtackande_resultat.md` |
| SOX2 motif enriched 35.3% vs background 26.3% | `p = 0.001` | same |
| SC-enriched in H3K4me1 in an independent dataset | `+0.669` | same |
| **New:** SC-selective in GSE310785 scATAC, `+1.5856` vs pool `+0.0895` | `p ≈ 4 × 10⁻²⁵³` | `docs/notch_subpop_resultat.md` |

The last row is the first time the set was tested against data it was not derived from. It held.

**Caveat accompanying the set:** its **cell-type selectivity** is established. Its ability to
predict **maturation behavior** is not — replication of that failed (`docs/replikering_h3k4me1_resultat.md`).
The set may be used as a region selection, not as a predictor.

### 2.4 The converting cell exists, and it is characterized

Via the authors' own annotation on the gEAR portal (GSE310785 / `sciadv.aed3887`): a
transdifferentiating Deiters-cell population (`rDC`) constitutes **5.69%** of Notch-inhibited cells vs
**0.44%** in vehicle. All 3,566 annotated cells match the barcodes in the GEO h5 files.

On the class 2 axis, `rDC` lies **between** supporting cell and hair cell: `SC → tDC` is `+0.58` and
`tDC → HC` is `+0.79`, both specific against a GC-matched pool (`p < 10⁻⁴³`). The cell has shut down
part of its class 2 program but not all of it — measured on the exact elements the design is about.

---

## 3. What failed, and what each failure means

This section exists because it is the information a wet-lab group needs most. All
thresholds were committed before execution; the git timestamps are the proof (project rule 4).

| gate | outcome | what the failure means |
|---|---|---|
| **AP1 Test 1** (AlphaGenome 2) | **NO-GO** (`ρ = 0.239 < 0.30`) | AG2 beats all controls but falls short of the threshold. The model has an `organ of Corti supporting cell` condition; the problem is not the cell type |
| **`orakel_300`** (300 bp, 3 seeds) | **NO-GO** | `O2` `+0.4755` and `O4` `+0.1733` PASS; `O1` and `O3` FAIL |
| **`G1`** fine-tuning generalizes | **FAIL** (`−0.1793`) | fine-tuning is **contrast-specific** and **destroys** maturation discrimination (`0.6856 → 0.5063`) |
| **`T1`** target variable was the bottleneck | **FAIL** (`−0.0000`) | the target makes literally no difference — it was the fine-tuning |
| **`A1_P21_KOLLAPS`** | **FAIL** (17/30, `p = 0.292`) | candidates are lower in `P21cSC` than `P21uSC` (30/30) but not below the natural mature median |
| **`B2_NGUYEN_RETENTION`** | **FAIL** (`p = 0.0894`) | the H3K4me1 part replicates strongly (`+1.026` vs `−0.642`, `p = 3.19 × 10⁻⁵²`); the DMR part does not |
| **`MOGEN_TF_TRIANGULERING`** | **FAIL** | `P21SC_CUTAC` replicates give `r = 0.4167` — QC failure, not biology |
| **`N2`** converting subpopulation | **FAIL** | our marker panel did not find the cell. The authors' annotation did. Panel's fault |
| **`P2`** class 2 opens in converting cell | **FAIL** | **the criterion measured the wrong thing** — see below |

### 3.1 `orakel_300`'s NO-GO rests on exactly one informative sub-criterion

`docs/avgorbarhet_resultat.md` computed resolution post hoc, and it does not change the outcome, but
it changes what it *says*:

| sub-criterion | AUROC | requirement | SE | 95% CI | interpretation |
|---|---:|---|---:|---|---|
| `vs_K_slump_300` | 0.7474 | ≥ 0.85 | 0.0439 | [0.661; 0.833] | **genuine FAIL** — CI excludes the requirement |
| `vs_BRAIN_open` | 0.6343 | ≥ 0.70 | — | [0.544; 0.723] | **indeterminate** |
| `vs_K_blandad_300` | 0.8250 | ≥ 0.80 | 0.0390 | [0.749; 0.901] | PASS, but `0.64 SE` — unresolved |
| `O1 Arm B` | — | — | — | — | required `1.64×` the expected effect; `n = 1,659` needed, `263` available |

`NO-GO` stands (the pre-registration requires all four). But **only one** of the sub-gates carries
information, and three proposed remediations thus proved pointless to execute.

### 3.2 `P2` is the most instructive failure, and it is my own fault

`P2` required class 2 cores to be **more** open in the converting cell than in the
supporting cell. Outcome: `−0.5815` in `log2(tDC/SC)` vs `−0.2052` for GC-matched control,
`p = 5.2 × 10⁻⁹¹`. FAIL.

Three explanations were tested before interpretation (`scripts/notch_p2_diagnos.py`):

1. **Selection artifact?** No. Rematching on `SC_DMSO` signal instead of GC — identical baseline
   `0.7702` — gives `−0.3760` vs `−0.3763`. The artifact's magnitude is `ρ = −0.054`.
2. **The baseline?** Class 2 was **already open** in the supporting cells (`0.7702` vs pool `0.5028`;
   `67.9%` above the pool median). The criterion's failure scenario assumed a closed starting point.
3. **The region set's definition?** Condition 4 is **SC selectivity**. `P2` therefore asked
   SC-identity elements to open further in cells leaving SC identity.

The outcome stands as FAIL. The **pre-registered interpretation** — "a heavy negative verdict on
the design strategy" — is retracted, because the criterion could not support it. The lesson is
written into project rule 13.

---

## 4. The new finding, and the constraint it places on the design

At P0, class 2 is open in supporting cells (`0.7702` vs pool `0.5028`), and yet they do not convert
without Notch inhibition (`rDC` `0.44%` in vehicle vs `5.69%` in CompE).

> **Open class 2 is not sufficient for conversion.**

This does not rule out AP3, which targets *mature* supporting cells where the elements are closed. But it is a
testable prediction with a consequence for the construct: **an enhancer that merely reopens class 2
should not be sufficient.** A Notch-release step was needed in cells where the elements were already open.

This is the only substantive biological novelty the project has produced, and it is negative for the
simplest version of the design logic.

---

## 5. What can be tested in the lab today

### 5.1 The 30 candidates

`results/ap3/urval_vatlabb_20261130-194343.csv` — 30 rows, `docs/urval_v3_resultat.md`
(**DELIVERABLE**, U1/U2/U3′ PASS).

| stratum | count | margin median | A1 median |
|---|---:|---:|---:|
| 1 SOX site | 8 | +0.0531 | +5.0115 |
| 2 sites | 10 | +0.0723 | +5.0133 |
| 3 sites | 12 | +0.0826 | +5.0160 |

Every row is **recomputed from its own sequence** and deviates by less than the measurement precision δ: largest
deviation is `0.58 × δ`, and GC, copy number, coverage, and repeat deviate by exactly `0`.

The stratification across motif copy number is deliberate: the list is a **dose-response series**, so a
wet lab can see whether activity tracks copy number. That is a harder test of the model than 30
independent constructs would be.

**What the list is not:** 30 validated constructs. They are 30 in-silico hypotheses scored with
the 1 kb oracle. `A1_P21_KOLLAPS` failed for them (17/30 below natural mature median, `p = 0.292`), and
`orakel_300` is `NO-GO`, so no new generation has been run.

### 5.2 And one thing the model provably does, which a designer should know

`A2_SOX_SMUGGLING` **PASS**: the model **causally** uses SOX2 sites below the nominal
threshold. When `[0.65; 0.80) × max` hits are ablated on top of the `0.80` ablation, `78.3%` of
remaining activity drops (median `+1.1175`) vs `+0.2588` for an equal number of randomized bases —
`4.3×` more, `p = 1.54 × 10⁻¹⁶`, CMH `OR = 2.43`.

A candidate with "one SOX site" has in practice on average **2.0** causally active sites. That
means the stratum label in the CSV underestimates motif content, and that should be noted in every
interpretation of a dose-response curve.

### 5.3 The motif signature of mature, persistent SC enhancers

`B1_MOTIV_SIGNATUR` **PASS**: 9 canonical 6-mers with FDR `< 0.05`, all directionally consistent
against GC-matched random. Strongest **`AGGTCA`** (`27.2%` vs `13.6%`, `OR = 2.39`,
`FDR = 1.23 × 10⁻⁵`) — the core motif for nuclear receptors — plus AP-1 (`GACTCA`, `AGTCAC`).

The shift from neonatal transient to mature persistent SC enhancers is thus marked by
**reduced SOX content** and enrichment of NR/AP-1. That is a concrete clue as to which factors a
mature-active enhancer should speak to, and it is independent of the design.

However, the TF triangulation intended to name the factors failed its QC gate
(`P21SC_CUTAC` replicate `r = 0.4167`), so no individual factors are validated. Four reached 2/3:
`ATF3`, `RORB`, `NR2F2`, `ESRRA`.

---

## 6. The measurement that is still missing

The specification from 2026-11-24 stands, and is now **confirmed by a measurement rather than by a
literature search**.

### 6.1 Why no public dataset suffices — now measured, not merely searched

`docs/qc_mognadsmal_resultat.md`. Replicate concordance (Spearman, 4,000 random
`train` windows):

| sample | consensus windows | both replicates `> 0` |
|---|---:|---:|
| `P1_SC_H3K4me1` | 0.7143 | 2,993 / 4,000 |
| `P21_SC_H3K4me1` | 0.7478 | 2,485 / 4,000 |
| `P1_SC_CUTAC` | 0.5710 | 1,511 / 4,000 |
| **`P21_SC_CUTAC`** | **0.2667** | **296 / 4,000** |

`P21_SC_CUTAC` is the exact sample the project needs — accessibility in **mature** cochlear
supporting cells — and its two replicates agree to `ρ = 0.27`, with signal in both replicates in
`7.4%` of windows. This cannot be normalized away: Spearman is rank-based, and restricting
to windows where both have signal makes it **worse** (`0.2185`).

A systematic GEO sweep found no replacement: E-utilities against `db=gds` returned `66`
hits for `cochlea AND ATAC AND mouse[orgn]`, `37` for `cochlea AND H3K27ac`, `14` for
`"inner ear" AND H3K27ac`, and `0` for `"supporting cell" AND H3K27ac`; all mouse series in the
H3K27ac hits were inspected at sample level (`docs/externa_data_mognadsaxeln.md`). The conclusion is
therefore not "we didn't find anything" but "what exists is measured to be insufficient."

### 6.2 The original experiment

**H3K27ac (and if possible ATAC) on sorted cochlear supporting cells at P1, P6, and P21, with ≥ 3
replicates, deposited as bigWig and BAM.**

Both halves have been published separately: Nguyen et al. (GSE224563) has the sorting at P1/P8/P21
with four CUT&Tag marks, Tao et al. (GSE150010) has H3K27ac CUT&RUN on sorted P1 supporting cells.
No one has combined them. Criteria `K0`–`K4` are implemented, tested, and committed in
`src/otoswitch/criteria.py` (32 tests), and `K0` has already been run on real data
(`Eh5 +3.551`, `Eh7 +4.140`, `Eh1 −4.009`, `Eh3 −8.838`).

**The deposition requirement is the cheapest and most important.** Peak calls sank the project twice: a
peak without a call in the comparison sample receives the value `0` instead of its actual coverage, which produced
22,000–28,000 "differential" peaks vs the paper's 6,208, and a binary presence rule excluded
**Eh5 and Eh7** — the canonical class 2 enhancers — because one replicate had a weak call
(`signalValue 2.87` vs `37.4`). Continuous coverage costs disk space, not bench work.

### 6.3 A second, new, and cheaper experiment

This is new since 2026-11-24 and follows directly from section 4.

GSE310785 shows that **the entire setup works**: cochlear explants + Notch inhibitor + 10x
multiome yield an identifiable converting population (`rDC`, `n = 139`), and our oracle
transfers to those data (`ρ = 0.3462`).

**The same setup at a mature age** would decide the project's premise without new
antibody development and without sorting: same protocol, same analysis, a different age. It
would provide, in a single run:

1. accessibility in mature supporting cells — the measurement section 6.1 shows is missing,
2. whether class 2 is closed there (the premise), and
3. whether a converting population arises at all at that age.

Point 3 is the one that decides whether AP3's target cell exists. Our `P1` is already measured in that system, so
the oracle does not need to be re-validated.

**What I cannot judge:** whether explants from a mature cochlea survive, whether cell counts suffice,
and what it costs. Those are questions for someone who does this. I note only that the setup is
published and that the analysis on our side is built and run on that exact data type.

---

## 7. Why a wet lab would want to test this

Four reasons, and none of them is "the model is good."

1. **The region coordinates are not speculative.** The class 2 set is validated in three independent
   datasets, most recently in one it was not derived from. That is where to measure, regardless of whether
   the design holds.
2. **The hypotheses are falsifiable in a single run.** 30 sequences, 200–350 bp, stratified across
   motif copy number, every row recomputed within measured precision. An MPRA or reporter series gives an
   answer — and the dose-response structure makes the answer interpretable even if the level is wrong.
3. **The project's own gates have failed, and the failures are specific.** The nine gates and criteria
   listed in section 3 failed, each time with a written-out reason. That is a better starting point than an untested positive
   narrative, because every failure points to a measurement.
4. **There is a new, negative prediction to test.** Open class 2 is not sufficient for conversion
   (section 4). If a construct that merely reopens class 2 works in the lab, our conclusion is
   wrong and that is valuable to know. If it does not work, it was predicted.

---

## 8. What is not claimed

- **Nothing about adult cells.** All measurements are P0, P1, P6/P8, or P21. `ρ = 0.3462` applies to
  P0 explants against an oracle trained on P1/P21.
- **Nothing that the 30 candidates work.** They are synthetic and have not been measured anywhere.
- **Nothing human.** AP2 has not been started. AlphaGenome 2 has zero inner-ear cell types among its
  human conditions.
- **`orakel_300` is `NO-GO`.** No 300 bp generation has been run, and none will be started on a failed
  oracle (project rule 1).
- **The class 2 set is not a maturation predictor.** Its cell-type selectivity is established; its
  maturation behavior is not.
- **No clinical relevance is claimed.** This is computational work pointing to an experiment.

---

## 9. Open weakness that remains

`docs/sjalvgranskning.md` item 1: **we have never seen raw data.** All ground truth comes from
`narrowPeak` files produced by the paper's authors, so every number inherits their methodological choices. Item 2
(replicate concordance) is now measured and gave `GO`, but item 1 requires recomputing coverage from
bigWig or raw FASTQ. That is heavy and has not been done.

Item 6 (evaluation regions are selected using ground truth) is measured: degradation outside
peaks is a `ρ` drop of `0.1057`. It applies on top of everything measured on peak-anchored windows, including
`P1` above.

---

# Update 2026-12-03

Added the next day. Nothing above is retracted; below is what has been added and what has
changed status.

## Self-audit item 1 is resolved

`docs/radata_resultat.md`. `231,259,538` read pairs fetched from AWS SRA Open Data,
`vdb-validate` passed on all eight runs, custom `bowtie2` alignment against the project's own
`mm10.fa`, and custom coverage matrix over the existing `505,637` consensus windows.
Overlap rate `82–98%`, TSS enrichment `3.38×`.

| criterion | outcome |
|---|---|
| `R1` signal per population | **PASS**, `73.2`–`91.0%` of the computed ceiling |
| `R2` contrast | **PASS**, `ρ = +0.6750`, `68.2%` of the ceiling |
| `R3` model against independent ground truth | **PASS**, `+0.4442` against ours vs `+0.3973` against theirs |
| `R0` pipeline gate | **FAIL** — my choice of promoters as markers (rule 2) |

`R0`'s failure is diagnosed: promoters are open in both cell types (`3.09×` the average),
so a raw coverage measure compresses the ratio toward zero right there. Pipeline error is ruled out by
measurement. The consequence is written out: `R1`–`R3` are protected by post-hoc diagnostics, not by their gate.

**Two things turned out worse than the project believed.** Replicate concordance from the reads is
only `0.38`–`0.61` — peak calls concealed dispersion. And their `P1HC_2` has `419,011` peaks from
`12.1` million read pairs, the series' smallest library with the most peaks.

## The new ground truth is good for measuring, not for training

`docs/omtraning_resultat.md` and `docs/malvarianter_resultat.md`. Five arms tested across two
pre-registered runs, evaluated on GSE157398 (different lab):

| target | ensemble ρ, external |
|---|---:|
| `signalValue` (theirs) | **+0.4696** |
| custom coverage, winsorized | +0.4282 |
| custom coverage, raw | +0.4275 |
| background-corrected coverage | +0.4097 |

Every coverage variant is **better within the dataset** (against both ground truths) and **worse across
the lab boundary**. Four candidate explanations were tested; all four were refuted: general
accessibility, target noise, my own asymmetric winsorization (`−0.0008` [−0.0074; +0.0048]),
and lab-specific background (`−0.0181`).

**Remaining as the sole named, untested explanation:** peak anchoring (item 6 below in section 9).

**Consequence for the reader:** `planb` remains the project's oracle, the 30 candidates are
unchanged, and `orakel_300` is still `NO-GO`.

## What this changes for a wet lab: nothing, and that is the point

Section 6 above — the missing measurement — stands unchanged. Two days of work have made
the computational side more rigorous and ruled out six explanations, but it has not moved the
binding constraint by a millimeter.

`P21_SC_CUTAC` gives replicate `ρ = 0.2667`. Our own best, from reads we aligned ourselves, is
`0.3832`. There is no accessibility measurement in mature cochlear supporting cells that bears the weight
of the project's question, and no model architecture, no training target, and no statistics will solve
that.

The test set `chr6`/`chr18` still stands untouched at two uses. `chr3`/`chr16` and
`chr4`/`chr19` are now consumed as held-out sets.

---

# Update 2026-12-03 (part 2): what opens in the converting cell

Two parallel, pre-registered analyses on `GSE310785` (P0 explants, `139` `tDC_CompE` cells
vs `1,632` `SC_CompE` and `671` `HC_CompE`; `chr6`/`chr18` excluded in the chromatin analysis).

## Chromatin opening in `tDC_CompE`: `K1`–`K3` FAIL, `K4` PASS

`docs/konvertering_oppnar_resultat.md` (pre-registration `d8fc72b`, JSON
`results/konvertering_oppnar_20261203-172355.json`). Identical outcome in primary mode `max` and
sensitivity mode `alla`:

| criterion | outcome | key metric (`max`) |
|---|---|---|
| `K1_OVER_SLUMP` | **FAIL** | `4,705` opening vs perm `p95 = 3,914.55` (`1.20×`, req `≥ 2.0×`; `p_emp = 0.00498`) |
| `K2_REPLIKAT` | **FAIL** | `ρ = +0.0942` [+0.0869; +0.1013] above perm `p99 = +0.0167`, but `Fisher OR = 1.8245 < 2.0` (`p = 3.56e-90`) |
| `K3_TRANSIENT_KLASS` | **FAIL** | `tDC_UNIK = 3,534` vs perm `p95 = 3,301.80` (`1.07×`), `FDR_median = 87.0%` (`FDR_p95 = 93.4%`) |
| `K4_RNA_KOPPLING` | **PASS** | `OPPNAR_ALLA` RNA median `0.0000` vs control `−0.1288` (`p = 9.48e-12`) |

- **No strong, reproducible transient class at `log2 ≥ +1.0`.** With `139` cells,
  cell-label permutation (`N = 200`) generates a median of `3,076.0` false `tDC_UNIK` windows — roughly
  `87–93%` of the set is sampling noise. Only in the extreme tail (`log2 ≥ +2.0`) does
  opening lie clearly above chance (`313` vs perm `p95 = 132.05`, `2.37×`).
- **Early ATOH1 activation dominates reproducible opening.** `tDC_TILL_HC` (`1,171`
  windows vs perm median `589.5`) is strongly enriched for ATOH1 CUT&RUN binding: `47.48%`
  union vs `5.81%` in GC- and baseline-matched control (`OR = 14.66`, `p = 1.22e-126`;
  replicate intersection `36.98%` vs `2.90%`, `OR = 19.62`, `p = 9.42e-108`).
- **Class 2 does not open upon conversion:** `OPPNAR_ALLA` shows no enrichment of class 2 cores
  (`2.15%` vs `2.17%`, `OR = 0.99`, `p = 1.0`).

## Transcription factors in `tDC_CompE`: `T1`–`T4` PASS

`docs/konvertering_tf_resultat.md` (pre-registration `0a24bec`, JSON
`results/konvertering_tf_20261203-172329.json`, `3,566` cells with `100%` barcode match).
Replicate concordance is strong (`ρ = 0.7483` across 33 project TFs; `ρ = 0.8817` genome-wide
with `97.22%` sign consistency), and permutation (`N = 500`) yields `0.064` falsely significant
panel genes on average vs `18` observed.

- **The hair-cell program rises monotonically (`TF_TILL_HC`):** `Pou4f3` (`+3.96`), `Atoh1` (`+2.72`),
  `Gfi1` (`+2.14`, clearly higher in `HC_CompE` with `tDC/HC = −2.20`), and the bZIP repressor `Bach2`
  (`+1.35`).
- **Maturation and AP-1/NR factors shut down upon conversion (`TF_STANG`):** `12` of `25`
  maturation candidates are significant (`10` conversion-specific), dominated by downregulation:
  `Rora` (`−2.30`), `Atf3` (`−1.82`), `Nr4a1` (`−1.75`), `Rorb` (`−1.58`), `Sox9` (`−1.52`),
  `Thra` (`−0.81`), `Junb` (`−0.68`), and `Jun` (`−0.50`), plus `Ikzf2` (`−1.70`).
- **Weak transient signal in the project panel:** `T3` passes formally via `Nfib` (`+0.53` vs SC,
  `+2.36` vs HC) and `Nr2f2` (`+0.44` vs SC, `+0.77` vs HC, but weaker than the drug effect
  `+0.72` in `SC_CompE vs SC_DMSO`).

## Design consequence and stage-gate

The results give a consistent picture across both chromatin and RNA: in P0 conversion there is no
strong, naturally self-silencing `tDC_UNIK` enhancer class at `log2 ≥ +1.0`. Opening is driven by
early ATOH1 binding toward the hair-cell state, while mature AP-1/NR factors switch off and
the repressors `Gfi1`/`Bach2` switch on toward the hair cell. A self-silencing enhancer can therefore not
be harvested as a ready-made transient class from P0 conversion, but requires active HC repression on top of
SC activators.

**Wave 2 (`konv-grammatik`) is not run (project rule 1).** Because `K1_OVER_SLUMP`, `K2_REPLIKAT`,
and `K3_TRANSIENT_KLASS` failed and `tDC_UNIK` at `log2 ≥ +1.0` consists of `87.0%`
sampling noise, there is no approved region set for motif-grammar characterization. The caveat
from section 8 remains: all of this is measured in neonatal P0 explants, not adult supporting cells.
`chr6`/`chr18` remain untouched at two uses.

---

# Update 2026-12-04: Cross-Species Regenerative Grammar (GSE273764) and Human Fetal Benchmark (E-MTAB-16331)

Two additional pre-registered cross-species analyses were executed and merged into `develop` and `main`, extending the computational synthesis to adult regenerative zebrafish supporting cells (`danRer11`) and human fetal cochlea (`GRCh38`). `planb`, the 30-candidate shortlist, `orakel_300` (`NO-GO`), and `chr6`/`chr18` (two uses) remain unchanged.

## Cross-species regenerative SC cis-grammar (`GSE273764`): `RG0`–`RG3` PASS

`docs/regen_grammar_resultat.md` (pre-registration `868702f`, JSON `results/regen_grammar_20261204-013936.json`, `danRer11` vs `mm10`, 33 non-redundant JASPAR CORE PWMs, `contains_alphagenome_output: false`):

| criterion | outcome | key metric |
|---|---|---|
| `RG0_DATA_QC` | **PASS** | `SC_SEL = 4,995`, `HC_SEL = 4,996`; `max \|ΔGC\| = 0.00196`; `POU4F3` HC/SC `OR = 43.38` (`FDR = 1.43e-145`), `ATOH1` `OR = 1.39` (`FDR = 2.03e-04`) |
| `RG1_SC_ENRICHMENT` | **PASS** | 6 PWMs pass vs `GC_BG`, `DINUC_SHUF`, and `HC_SEL` at `0.80× max`: `SOX2`, `SOX9`, `RORA`, `RORB`, `FOS::JUN`, `GFI1` |
| `RG2_CROSS_SPECIES_CONCORDANCE` | **PASS** | `ZF_12MPF_SC_SEL` vs `MM_KLASS2`: `ρ = +0.5474` (`p = 9.78e-04`, `perm_p = 0.0050`), vs `HC_SEL` control `ρ = −0.0705` (`Δρ = +0.6179`); vs `MM_MPERSIST` `ρ = +0.4004` (`0.80×` sensitivity `+0.2173` NS) |
| `RG3_MATURE_GAP_MOTIFS` | **PASS** | 3 divergent module hits vs `MM_MPERSIST`: `SOX2` (`Δlog2OR = +0.922`), `SOX9` (`+0.858`), `RORB` (`−1.369`) |

- **Regenerative adult zebrafish SCs mirror neonatal mouse Class 2 enhancers:** Across ~450 Myr of divergence, `12 mpf` zebrafish SCs preserve a `SOX2`/`SOX9` + `ROR` + `AP-1 (CRE)` + `GFI1`-silenced grammar matching neonatal mouse `MM_KLASS2` (`ρ = +0.5474`; within-species `12 mpf` vs `14 dpf` `ρ = +0.7579`, `p = 3.26e-07`).
- **Divergence at maturity:** While adult zebrafish SCs retain `SOX2`/`SOX9` (`OR = 2.38`/`2.21` vs `1.26`/`1.22` in mouse `MM_MPERSIST`), non-regenerative mature mouse `MM_MPERSIST` concentrates `RORB`/`AGGTCA` (`OR = 4.36`/`1.64` vs `1.64`/`1.04` in zebrafish). `RORA`/`RORB` activation paired with `GFI1` HC-silencing (`OR_SC_vs_HC = 3.24`) is conserved across both species.

## AP2 human fetal cochlear cross-species transfer (`E-MTAB-16331`): PARTIAL (`H1` & `H3` PASS, `H2` FAIL)

`docs/ap2_human_resultat.md` (pre-registration `983a758`, JSON `results/ap2_human_transfer_20261204-025240.json`, `GRCh38` consensus `n = 142,524` peaks across PCW 14–16, zero-leakage RNA-only cell typing, `contains_alphagenome_output: false`):

| criterion | outcome | key metric |
|---|---|---|
| `H1_TRANSFER` | **PASS** | 3-seed mouse `planb` consensus Spearman `ρ = +0.2382` `[+0.2332, +0.2432]` (`n = 142,524`) |
| `H2_CONTROLS` | **FAIL** | Beats wrong contrast (`Δρ = +0.0522`) and permuted labels (`Δρ = +0.2366`), but fails against GC content (`ρ = −0.3492`, `Δρ = −0.1110`) and naive mean openness (`ρ = −0.3292`, `Δρ = −0.0910`) |
| `H3_MOTIF_CONSERVATION` | **PASS** | Top 10% SC vs HC peaks: `SOX2` `OR = 1.4656` (`FDR = 6.34e-53`), `SOX9` `OR = 1.5079` (`FDR = 1.81e-46`), `ATOH1` `OR = 0.6347` (`FDR = 3.90e-52`), `POU4F3` `OR = 0.6390` (`FDR = 1.82e-07`); AP-1 depleted (`FOS::JUN` `0.6874`, `JUNB` `0.2550`) |

- **Why `H2` failed (Rule 2 working as intended):** PCW11 was automatically excluded by the pre-registered cell gate (`0` HC clusters). On balanced PCW14 (`334 SC : 113 HC`), `planb` beats all four controls (`H2` PASS, `ρ = +0.1080`), whereas on sparse, imbalanced PCW16 (`2,078 SC : 113 HC`, `18.4:1`), constitutive high-GC promoters persist in the small HC pool while low-GC distal enhancers drop out, making GC content and naive openness correlate more strongly in magnitude with `log2(SC/HC)` than the CNN. Zero-shot mouse-to-human CNN specificity cannot be claimed from pooled correlation alone.
- **Binding developmental caveat:** `E-MTAB-16331` profiles **fetal** human cochlea (PCW 11–16), not adult human cochlea. The depletion of AP-1 (`FOS::JUN`, `JUNB`) and strong `SOX2`/`SOX9` vs `ATOH1`/`POU4F3` axis reflect permissive fetal development rather than mature adult cochlear lock-in. The wet-lab bottleneck in section 6 stands unchanged.
