# Self-Audit: Where Would a Reviewer Sink Us?

Written 2026-11-22 after Plan B passed its pre-registered criteria. The purpose is not
to defend the result, but to find everything that would be struck down in independent review
before someone else finds it.

Ordered by severity, not by ease of remediation.

---

## 1. We have never seen raw data — RESOLVED 2026-12-03

**The problem.** All ground truth comes from `narrowPeak` files produced by the paper's authors.
We have not seen a single sequencing read. Peak calls were made with unknown parameters, and
`signalValue` is a fold-enrichment metric from their peak caller — not quantitative coverage.

Median signalValue is 5.05, but the maximum is 5,505. We bin with `max` over 1,000 bp, which
makes single extreme values heavily weighted.

**What it means.** Every number in the project inherits their methodological choices. If their peak calling is
biased toward one cell type, our "cell-type signal" is partly their artifact.

**Remediation.** Fetch bigWig or raw FASTQ data and recompute coverage ourselves. Heavy, but it is
the difference between analyzing data and analyzing someone else's summary of data.

**RESOLVED 2026-12-03** (`docs/radata_resultat.md`, pre-registration `f94120b`,
result `results/radata_jamfor_20261203-074024.json`).

bigWig and BAM do not exist — the GEO FTP listing of `GSM4519366/suppl/` has only
`narrowPeak.gz`. Raw FASTQ was therefore fetched: `231,259,538` read pairs, `vdb-validate` passed,
custom `bowtie2` alignment against the project's own `mm10.fa`, coverage over the existing
`505,637` consensus windows.

- **`R1` PASS:** `73.2`–`91.0%` of the computed ceiling per population.
- **`R2` PASS:** the contrast `ρ = +0.6750`, `68.2%` of the ceiling. One third of rank variance
  is pipeline-dependent — previously unknown.
- **`R3` PASS, with a gain:** the model yields `+0.4442` against our ground truth vs `+0.3973` against theirs
  (paired `−0.0470`). The model had therefore **not** learned the `narrowPeak` signature.
- **`R0` FAIL:** the pipeline gate failed on my own choice of promoters as markers (rule 2:
  promoters are open in all cell types). Pipeline error ruled out by TSS enrichment `3.38×`,
  overlap rate `82–98%`, and return of the contrast distally (`−0.9591`, `n = 137,386`).
  `R1`–`R3` are therefore protected by post-hoc diagnostics, not by their gate.
- **`R4`, new limitation:** replicate Spearman from the reads is only `0.38`–`0.61`.
  Peak calls conceal dispersion.

**Remaining from item 1:** two pipelines agreeing does not prove either is right, and
*where* we measure still inherits their peak calls (item 6).

## 2. Replicate concordance has never been measured — MEASURED 2026-12-02

**The problem.** P1SC has 174,997 peaks in replicate 1 and 141,370 in replicate 2 — a 19% difference.
We normalized and took the average without ever measuring whether the replicates agree on
*which* regions are open.

**What it means.** The model may partly have learned replicate-specific noise. And our
"ground truth" may be less stable than the correlation figures suggest.

**Remediation.** IDR (Irreproducible Discovery Rate) between replicates, and restrict ground truth to
reproducible peaks. Standard in the field. We skipped it.

**MEASURED 2026-12-02** (`docs/idr_resultat.md`, pre-registration `21fe3f7`, `results/replikat_idr_20261202-022408.json`).
`V1` (`recall = 0.5296`, `precision = 0.9481`) and `V2` (`58` quantiles, `min = 0.5564 < 0.70`) **failed**
as planned, because `idr` 2.0.3 is not applicable to the quantized tie lattice in
`GSM4519350` (where `48.6%` of peaks share exact `signalValue`). Primary testing therefore proceeded
via overlap and consensus metrics (`I0`–`I4`):

- **`I1` PASS:** replicate overlap `11.78×–26.86×` above within-chromosome random level in all four
  populations (`P1SC 13.80×`, `P1HC 11.78×`, `P21cSC 26.86×`, `P21uSC 13.31×`; all `>` `noll_max`).
- **`I0` PASS:** `T0_publicerat` (`n = 37,210`) reproduces `ρ = +0.4084` (`Δ = 0.0000`).
- **`I3a` & `I3b` PASS:** filtering to reproducible peaks **increases** the correlation.
  The naive arm simultaneously flips sign, but that is a property of the ground truth, not of
  the model (see correction below): the paired margin may therefore not be cited.

| set | n | ρ model | ρ naive | paired difference `[95% CI]` |
|---|---:|---:|---:|---|
| `T0_publicerat` | 37,210 | +0.4084 | +0.3345 | +0.0739 `[+0.0648; +0.0824]` |
| **`T1_reproducerbar`** | 11,118 | **+0.5137** | −0.1348 | **+0.6485** `[+0.6284; +0.6685]` |
| **`T2_strikt`** | 7,086 | **+0.5449** | −0.1947 | **+0.7396** `[+0.7152; +0.7637]` |
| `I4_komplement` | 30,124 | +0.3143 | +0.2788 | +0.0355 `[+0.0263; +0.0447]` |

**Correction 2026-12-02** (`docs/idr_resultat.md` section 4.1): the margin `+0.6485` / `+0.7396`
measures the selection rule, not the model. `P1HC`-only windows constitute `49.8%` of `T0` but only
`6.5%` / `10.2%` of `T1` / `T2`, and the correlation between measured **total** signal and
measured contrast therefore reverses in the ground truth itself: `+0.4310` → `−0.2329` → `−0.2527`, computed
without the model. What stands is `I3a`: ρ rises `+0.4084` → `+0.5449` despite the contrast
range shrinking `6.9×` (median `|contrast|` `9.450` → `1.370`) — range restriction that
pulls in the opposite direction.

**Outcome: `GO` (ground truth is stable).** Single-replicate windows (`I4_komplement`, `55%–78%` of
supported windows in `I2`) dilute the cell-type signal rather than carry it. Remaining limitation:
item 1 (peak calls instead of bigWig/raw data) and item 6 (random-region arm degradation)
remain unchanged.

## 3. A single training run, a single seed — RESOLVED 2026-11-22

**The problem.** ρ = 0.426 and the difference +0.198 vs AG2 come from **one** model, trained with
**one** random seed. We know nothing about run-to-run variance.

**What it means.** If run-to-run variance is ±0.05, the result is still clear. If it is
±0.15, it is not. We cannot answer.

**Remediation — completed.** Three independent training runs, `scripts/seed_variance.py`:

| seed | ρ full test | naive arm | ρ comparison regions |
|---|---|---|---|
| 20261122 | +0.4084 | +0.3345 | +0.4255 |
| 20261123 | +0.4253 | +0.3096 | +0.4485 |
| 20261124 | +0.4143 | +0.3301 | +0.4323 |

| metric | mean ± sd | range |
|---|---|---|
| ρ, full test set | **+0.416 ± 0.009** | [0.408, 0.425] |
| difference vs AG2 | **+0.208 ± 0.012** | [0.198, 0.221] |

Run-to-run variance is **±0.01** — an order of magnitude smaller than the +0.21 effect. All three
seeds pass both ρ ≥ 0.35 and difference > 0.

Worth noting: the seed we originally reported (20261122) was the **worst** of the three.
We happened to report the pessimistic run, not the most favorable one.

## 4. No independent dataset — RESOLVED 2026-11-22

**The problem.** Training and test come from the same study, same lab, same protocol. We
split by chromosome, which prevents sequence leakage — but not batch or protocol effects.

**What it means.** We have shown generalization across the *genome*, not across *experiments*. That
is the weaker of the two, and the stronger is what decides whether the model is useful.

**Remediation — completed.** GSE157398 (Waldhaus/Wang, Mass General Brigham) against the training data
from Segil, USC. Different lab, different method, same genome build. See `extern_validering_resultat.md`.

ρ = **0.459 ± 0.010** across three seeds — **higher** than internally (0.416), and all control arms
collapse to zero (naive −0.004, wrong contrast −0.008, permutation −0.006). The model
generalizes across experiments, not only across the genome.

Remaining caveat: the HC direction in the cell-typing validation step has only an 8 percent
margin. That is the analysis's weakest point and is written out in the result report.

## 5. The AG2 comparison could disadvantage AG2 — RESOLVED 2026-11-22

**The problem.** AG2 predicts at 1 bp resolution. We averaged over 1,000 bp windows
to match our model's output format. `mean` is a choice — `max` or sum over the peak's
core could have given AG2 a better score.

**What it means.** Our headline result is "our model beats theirs." We have not shown that
the comparison is robust to how their predictions are aggregated. That is exactly what a reviewer
from DeepMind would attack first.

**Remediation — completed.** `scripts/sensitivity_aggregation.py`, 1,809 shared windows:

| AG2 aggregation | ρ(AG2) | difference | 95% CI | conclusion |
|---|---|---|---|---|
| mean | +0.228 | +0.198 | [+0.142, +0.256] | holds |
| **max** | **+0.241** | +0.185 | [+0.131, +0.236] | holds |
| sum | +0.228 | +0.198 | [+0.145, +0.253] | holds |
| centre (200 bp) | +0.238 | +0.188 | [+0.132, +0.241] | holds |

Plan B remains at 0.426. AG2's best variant is `max` (0.241) — still far below.
**The conclusion is robust to the aggregation choice.** The objection is answered, not explained away.

## 6. Evaluation regions are selected using ground truth — MEASURED 2026-11-30

**The problem.** Consensus windows were built from peaks in *all* samples, including
the test chromosomes, and we evaluate only where measured signal exists.

**What it means.** The model never saw test sequences or test labels during training —
that is clean. But *where* we measure is determined by the ground truth. That is common practice in the field, and it must
still be stated explicitly, not left implicit.

**Remediation.** Declare in every report. Supplement with an arm over random regions without
regard to peaks.

**MEASURED 2026-11-30** (`docs/slumpregioner_resultat.md`, pre-registration `aacc427`). The objection
held, and more than I expected:

| arm | model | naive | paired difference |
|---|---|---|---|
| peak-anchored, n = 37,204 | +0.4048 | +0.3164 | +0.0884 [+0.0803; +0.0963] |
| **random with signal, n = 4,185** | **+0.2991** | +0.2530 | **+0.0461 [+0.0219; +0.0706]** |
| random, all, n = 20,000 | +0.0641 | +0.0441 | +0.0200 [+0.0092; +0.0310] |

**A quarter of the correlation (+0.1057) disappears outside peak-anchored windows, and
the margin against naive halves.** The pre-registered criterion R1 — non-overlapping
marginal CIs — **failed**. The paired bootstrap still excludes zero in all three arms, so
the model is not merely an openness detector; but R1 stands as failed, because that was the
test pre-registered.

The consequence is binding: every ρ in the project must be reported with the random-region arm beside it.

## 7. The margin against the naive arm is small

**The problem.** 0.408 vs 0.335 on the full test set. The difference is 0.073.

**What it means.** With n = 37,210 it is statistically unambiguous, but a large part of the model's
ability is "where is chromatin open," not "in which cell type." Reporting 0.408 without
putting 0.335 next to it would be misleading.

**Remediation.** None — this is a fact about the result, not an error. It must appear in every
summary.

## 8. Coordinates were not verified against gene identity — RESOLVED 2026-11-22

Three of ten gene coordinates were wrong, of which Gfi1 was on the **wrong chromosome** (it was the paralog
Gfi1b). Cause: `fetch_regions.py` trusted UCSC's fuzzy search. My own
sanity check only looked at gene length and therefore could not detect the wrong gene of the right
size.

Fixed: every hit is now confirmed against `ncbiRefSeqCurated` with exact match on gene name,
and strand/TSS are stored. Scope documented in `decisions.md` — conclusions stand, but
region set B contained three inner-ear genes plus one blood-cell locus, not four.

## 9. Optional stopping in criterion 3

Documented in `planb_resultat.md`. Repeated here so it is not forgotten: n was expanded
after a non-significant outcome.

---

## What we did right, by contrast

Not to praise ourselves, but to know what does not need redoing:

- Thresholds and control arms pre-registered in git before every run
- Four to five control arms on every claim, including the one that exposed that ρ = 0.737
  was not cell-type specific
- Chromosome-held split with a hard guard in code against test leakage
- Provenance on every number: sha256 on data, git commit and genome build in every result file
- Primary sources read instead of summaries, which corrected four errors in the background material
- Own errors documented in the same file as the results, not silent edits

## Prioritization

| no. | action | cost | credibility lift |
|---|---|---|---|
| ~~3~~ | ~~three training seeds~~ | **done** | sd ±0.01, conclusion holds |
| ~~5~~ | ~~sensitivity analysis of AG2 aggregation~~ | **done** | robust, conclusion holds |
| ~~4~~ | ~~GSE157398 as external test set~~ | **done** | ρ=0.459, generalizes across labs |
| ~~2~~ | ~~IDR between replicates~~ | **done** | **GO**: I1 11.78×–26.86×; T1 ρ=+0.5137, T2 ρ=+0.5449 (IDR inapplicable) |
| 1 | recompute coverage from raw data | weeks | high but heavy |
| ~~6~~ | ~~random-region arm~~ | **done** | R1 FAILED: ρ drops 0.1057 outside peaks |

Items 3 and 5 should be done before any of this is called a result outside the repo.


---

## 10. The model had never met a negative class — RESOLVED 2026-11-25

Plan B was trained on `peak_matrix.parquet`, i.e., peaks only. It had never seen a closed
region, and we had never evaluated it on one. The claim ρ = 0.4255 was therefore about
relative signal **among** peaks — conditioned on already knowing where they are.

That was not a theoretical objection. The project's goal requires an oracle that can score a
**designed** sequence, and a ranker of known peaks is not sufficient for that.

**Tested** (`docs/bakgrundstest_resultat.md`, pre-registration `330b4d6`): 6,391 open vs 6,391
closed 1 kb windows on chr6/chr18, where closed means zero overlap with any peak in any of
thirty measurement files.

| arm | AUROC |
|---|---|
| the model | **0.9594** [0.9562; 0.9627] |
| GC content | 0.7910 [0.7837; 0.7984] |
| permuted | 0.4957 |

The model generalizes to a region class it was never trained on. The gap is closed.

**But not over-interpreted:** random genome is an easy negative, and the hard task —
distinguishing a sequence that looks like an enhancer from one that functions — is still untested and
requires MPRA data.

---

## 11. AP3 v3 collapses in `P21cSC`, smuggles sub-threshold SOX2, and lacks a mature oracle — MEASURED 2026-12-02

**The problem.** AP3 v3 was optimized on `A1 = log2(P1SC / P1HC)` and penalized only against
`P21uSC` via the copy-number cap D9a (`SOX2` at `≥ 0.80 × max`), without testing whether candidates
retained activity in mature cochlear supporting cells (`P21cSC`) or whether the optimizer bypassed D9a
just below `0.80 × max`. At the same time, it was unknown whether the frozen `SmallCNN` oracle
(`results/planb/model_best.pt`) carried a sufficient `P21cSC` signal at all.

**What was measured (`docs/ap3_v3_audit_resultat.md` & `docs/mogen_orakel_resultat.md`).**

1. **AP3 v3's `P21cSC` collapse (`A1_P21_KOLLAPS` FAIL):** In `urval_30`, `30/30`
   (**100.0%**, `p = 9.31e-10`) are lower in `P21cSC` (`median 0.111`) than in `P21uSC` (`median 0.265`;
   `log2(P21cSC/P21uSC) = −1.125`), a 26-fold drop from `P1SC` (`2.896`). Of `urval_30`,
   `17/30` (`56.7%`, `p = 0.292`) lie below the `M_PERSIST_300bp` median, and in
   `godkanda_285`, `188/285` (**66.0%**, `p = 3.82e-08`) lie below `0.1203` (`P21cSC`
   median `0.083`). Critically, even natural `M_PERSIST` 300 bp cores only reach
   **`P21cSC = 0.120`** (`0.1203`, lower than GC-matched random sequences `K_slump_300` at `0.378`).
2. **Sub-threshold SOX2 smuggling (`A2_SOX_SMUGGLING` PASS):** The optimizer bypasses D9a's
   `0.80 × max` cap by placing degenerate SOX2 sites in the `[0.65; 0.80) × max` band
   (`godkanda_285` vs `klass2`: CMH **`OR = 2.43`**, `χ² = 9.16`, `p = 2.47e-03`; `urval_30`
   CMH `OR = 3.60`, `p = 3.07e-03`). Causal ablation of `[0.65; 0.80) × max` on top of
   `≥ 0.80` ablation drops **`78.3%`** of remaining `A1` in `godkanda_285` (`n = 110`,
   median `+1.1175` vs length-matched random ablation `+0.2588`, Wilcoxon `p = 1.54e-16`).
3. **`NO-GO` on mature oracle (`results/mogen_orakel_20261202-022712.json`):** Evaluation of
   `results/planb/model_best.pt` on `chr6`/`chr18` shows real separation beyond neonatal
   `P1SC` and utricle (`M2_NEONATAL_SEP` PASS `+0.1799` / `+0.3125`, `M3_UTR` PASS
   `ρ = +0.2141`, secondary `M4_EXT` PASS `ρ = +0.1766`), **but the primary criterion `M1_HC`
   fails** (`K_HC = log2(P21cSC / P1HC)`: Arm A **`ρ = +0.2182 < 0.30`**, Arm B
   `ρ = +0.1576`).

**Consequence.** AP3 v3's candidates cannot be assumed to be active in mature cochlear supporting cells, and
under Rule 1 a new `ap3-mogen` generator may not be started on top of the current `SmallCNN` until
a dedicated mature oracle / improved 300 bp representation exists and the missing experiment
(`docs/experiment_som_saknas.md`) is addressed.

---

## 12. Phase 3 (`tf-mogen` and `orakel-300`): strong lift but double pre-registered stage-gate stop — MEASURED 2026-12-02

**The problem.** After Phase 2, two things were needed: an orthogonal biological triangulation of which
specific transcription factors (among `AGGTCA`, AP-1, and mature SC candidates) drive
`M_PERSIST`, and a dedicated `300 bp` replicate-clean ensemble oracle addressing flank dilution,
random collapse, single-replicate noise, and `P21cSC` channel starvation before an `ap3-v4` generator could be started.

**What was measured (`docs/tf_mogen_resultat.md` & `docs/orakel_300_resultat.md`).**

1. **TF triangulation (`MOGEN_TF_TRIANGULERING = FAIL`, `results/tf_mogen_20261202-143529.json`):**
   - **Strengths:** `T0_SCRNA_QC` (`GSE137299`, Kolla et al. 2020) passes with strong cell-type purity
     (P1: `n_SC = 883`, `n_HC = 875`, SC/HC `12.6×`, HC/SC `142.8×`; P7: `n_SC = 81`, `n_HC = 235`,
     SC/HC `8.9×`, HC/SC `249.2×`; `Gfi1 = 0.0%` in P7-SC vs `60.0%` in P7-HC). Four factors
     — **`ATF3`** (`MA1988.2` TRE `TGACTCA`, `OR = 3.58`/`2.12`, `FDR = 3.67e-06`/`1.84e-04`,
     `37.0%` P7-SC), **`RORB`** (`MA1150.2`, `OR = 2.13`/`2.17`, `34.6%` P7-SC,
     `log2FC = +2.00` P1→P7), **`NR2F2`** (`MA1111.2`, `OR = 3.32`/`2.60`, `17.3%` P7-SC), and
     **`ESRRA`** (`MA0592.4`, `OR = 4.30`/`2.46`, `6.2%` P7-SC) — pass both `TF1_PWM` (at
     `0.80` and `0.70 × max` in 300 bp) and `TF3_UTTRYCK` (`DELVIS` 2/3; with `RORA` on the
     `0.70` FDR boundary `5.52e-02` in 300 bp, `1.04e-03` in 1,000 bp, `87.7%` P7-SC).
   - **Why the stage-gate failed:** **`T0_TSS_QC` FAIL** because `P21SC_CUTAC` (`GSE224563`,
     `GSM7026038 = 2.45 MB`) reaches only replicate Spearman **`r = 0.4167 < 0.50`** (the other five
     assays reach `0.8335–0.9731`), and **0/27** factors are classified as `VALIDERAD_MOGEN_AKTIVATOR`.
     Layer 2 (`TF2_PROMOTOR`) required `P21SC_H3K4me1 >= P1HC_H3K4me1`, a condition that fails
     `23/27` TF promoters in `GSE224563` including established SC markers such as `SOX2` (`4.57` vs
     `6.50`), `PROX1` (`2.77` vs `6.64`), and `SOX9` (`1.23` vs `5.58`).
2. **300 bp replicate-clean ensemble oracle (`NO-GO`, `results/orakel_300_eval_20261202-150245.json`):**
   - **Strengths:** On `chr6`/`chr18`, the 3-seed ensemble (`SmallCNN300`, `249,537` windows in
     `matrix_300_repro.parquet`) rises sharply over the old `SmallCNN`: `T0_300_repro` reaches **`+0.6089`**,
     `O1` Arm A (`K_HC`) **`ρ = +0.4500`** (beats all 4 controls), **`O2_K_UTR` PASS** with
     **`ρ = +0.4755`** (beats all 4 controls), **`O4_EXT_MOGNAD` PASS** with **`ρ = +0.1733`**
     (`+0.2516` over neonatal `P1SC/P1HC`), `M_PERSIST_TEST` reverses the earlier random collapse to
     **`3.1068×`** (`3.11×`) median ratio over `K_slump_300` (`0.4447` vs `0.1432`), and separates
     well from dinucleotide-shuffled DNA (`vs_K_blandad_300` `AUROC = 0.8250 ≥ 0.80`) and
     GC-matched `M_TRANSIENT_TEST` (`AUROC = 0.7347 ≥ 0.65`). All three seeds have `same_sign = True`.
   - **Why the stage-gate failed (`NO-GO`):**
     - **`O1_K_HC_REPRO` FAIL** on random 300 bp windows (`Arm B_300`): only **`n = 263`** of
       `20,000` random 300 bp windows received reproducible signal in both replicates, so `Δnaiv` was
       `+0.0810` with confidence interval **`[−0.0798; +0.2470]`** (includes 0, although the larger
       diagnostic `Arm B_300_raw` `n = 1,738` reaches `+0.1403` `[+0.0700; +0.2065]`).
     - **`O3_SLUMP_OCH_PERSIST` FAIL** on two sub-criteria: `vs_K_slump_300` **`AUROC = 0.7474
       < 0.85`** (continued tail overlap between `M_PERSIST_TEST` and closed GC-matched DNA) and
       `vs_BRAIN_open` **`AUROC = 0.6343 < 0.70`** (insufficient separation from brain-open regions
       via the regression ratio alone).

**Consequence.** Both pre-registrations are reported objectively as `FAIL` / `NO-GO` without changing
thresholds (Rule 4). Under Rule 1 (strict stage-gate), **no** `ap3-v4` generator has been started
on the failed oracle. The next scientific step is the wet-lab experiment in
`docs/experiment_som_saknas.md`, supplemented computationally with a dedicated 300 bp
brain-exclusivity classifier and harder negative-contrast training if `O3` is to reach `≥ 0.85 / 0.70`.
