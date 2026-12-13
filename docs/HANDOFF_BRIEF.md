# OtoSwitch — Wet-Lab Handoff Brief

**Date:** 2026-12-03 | **Source:** [`docs/projektlage_20261202.md`](projektlage_20261202.md) | **Scope:** Pre-registered mouse cochlear computational study (zero wet-lab data yet; nothing human or clinical).

**Goal:** Test whether sequence-to-chromatin modeling can guide ~200–350 bp synthetic enhancers that are active in damaged mature cochlear supporting cells (SCs), self-silence upon hair-cell (HC) conversion, and remain silent in CNS and *stria vascularis*.

---

![Cross-lab oracle transfer, data bottleneck, and 30-sequence SOX dose-response panel](figures/fig1_crosslab_and_bottleneck.png)

> **Figure provenance.** This is a summary; its figures live in the documents it cites, each of
> which carries its own `**Result JSON:**` line. Result files are deliberately **not** listed
> here, the read counts in section 1 being the one exception because that line was corrected
> here: `scripts/granska_siffror.py` loses power as the referenced value set grows (a document
> with five source files matches 71 % of random three-decimal values by chance, against 2 % with
> one), so attaching twenty would make the check meaningless. Instead the eleven headline figures
> in section 1 were each verified against their own analysis's stored result on 2026-12-13, and
> that check is recorded in `docs/decisions.md`.

## 1. What Held Up

- **Custom 1 kb chromatin oracle (`planb`) transfers across three labs and methods:**
  - Held-out `chr6`/`chr18` (GSE150010 bulk ATAC): **ρ = 0.408** (`n = 37,210`; all criteria PASS).
  - Re-derived ground truth from our own alignment of **`225,779,453` read pairs** (`231,259,538` pairs, i.e. `462,519,076` reads, were downloaded; fastp filtered out `2.37 %`; counts in [`results/radata_lasrakning_20261213-100843.json`](../results/radata_lasrakning_20261213-100843.json)): on the validation chromosomes `chr13`/`chr9` (`n = 38,234`) the same frozen model scores **ρ = +0.4442** against our coverage versus **+0.3973** against the published peak calls, a paired gain of `+0.0470` (`R3`). This is a different held-out set from the line above and is not a second measurement on `chr6`/`chr18`.
  - External **scATAC** (GSE157398, Waldhaus/Wang; 1,367 FACS-sorted cells, `mm10`): frozen `planb` **ρ = 0.459** (all chromosomes). Reinstated after a pre-registered permutation test (`p = 0.005` against both nulls), with a stated caveat: the sharpest null's maximum over 200 draws was `+0.4599` against an observed `+0.4709`, a margin of `0.011`, and marker-based cell typing from sparse scATAC is fragile. Eight cell-typing variants span `+0.404` to `+0.488`. A separately **retrained** matched arm (`A_deras`) reaches **+0.4696** on GSE157398 peaks restricted to `chr4`/`chr19` (`n = 10,228`); the two are different models on different region sets and should not be read as one number.
  - Third lab, 10x multiome scATAC in P0 explants (GSE310785, held-out `chr13`/`chr9`): **ρ = 0.3462** `[+0.3263; +0.3659]` (`n = 7,882`), beating all four negative controls (naive mean, wrong contrast, GC, permuted labels) by paired bootstrap.
  - *Binding caveat:* All ρ values are peak-anchored; off-peak, ρ drops by **0.1057** and the margin over the naive baseline halves.
- **Validated class 2 region set (`data/processed/klass2_lika_toppar.bed`, 4,378 peaks, `mm10`, sha256 `d2c845d1…`):** Includes canonical `Eh5`/`Eh7`, excludes `Eh1`/`Eh3`, enriched for SOX2 (`35.3%` vs `26.3%`, `p = 0.001`), SC-enriched in independent H3K4me1 (`+0.669`), and SC-selective in GSE310785 scATAC (`+1.5856` vs pool `+0.0895`, `p ≈ 4 × 10⁻²⁵³`). Validated for cell-type selectivity only — **not** as a maturation predictor.
- **Mature persistent SC motif signature (`B1_MOTIV_SIGNATUR` PASS):** 9 canonical 6-mers (`FDR < 0.05`) enriched in mature persistent vs neonatal transient SC enhancers, led by nuclear-receptor **`AGGTCA`** (`27.2%` vs `13.6%`, `OR = 2.39`, `FDR = 1.23 × 10⁻⁵`) and AP-1 (`GACTCA`, `AGTCAC`), alongside reduced SOX content.
- **New negative biological prediction:** In P0 explants (GSE310785), class 2 is already open in SCs (`0.7702` vs pool `0.5028`), yet cells do not convert without Notch inhibition (`rDC`: `0.44%` vehicle vs `5.69%` CompE). **Open class 2 is not sufficient for conversion.** Furthermore, in converting `tDC_CompE` cells (`n = 139`), there is no strong transient `tDC_UNIK` enhancer class (`87.0%` sampling noise at `log2 ≥ +1.0`); reproducible opening is driven by early ATOH1 binding (`47.48%` vs `5.81%`, `OR = 14.66`), while mature AP-1/NR TFs (`Rora`, `Atf3`, `Nr4a1`, `Rorb`, `Sox9`) switch off and HC repressors (`Gfi1`, `Bach2`) switch on. A self-silencing enhancer must therefore pair SC activators with active HC repression rather than harvesting a native transient class.

![GSE310785 tDC_CompE chromatin opening vs class 2 and matched scRNA-seq TF shifts](figures/fig2_tdc_conversion_dynamics.png)

## 2. What Failed Honestly (Pre-Registered Gates)

- **AlphaGenome 2 (`AP1 Test 1`):** **NO-GO** (`ρ = 0.239 < 0.30`); beats controls but misses threshold despite having an `organ of Corti supporting cell` condition.
- **300 bp oracle (`orakel_300`):** **NO-GO** (`vs_K_slump_300` AUROC `0.7474` `[0.661; 0.833]` vs `≥ 0.85`). No 300 bp generative run was started.
- **Fine-tuning & maturation gates:** Fine-tuning is contrast-specific and destroys maturation discrimination (`G1` FAIL: `0.6856 → 0.5063`; `T1` FAIL: `−0.0000`). Candidate collapse in mature SCs failed (`A1_P21_KOLLAPS` FAIL: `17/30` below natural mature median, `p = 0.292`).
- **Conversion chromatin gates (`K1`–`K3` FAIL; `K4` PASS):** No reproducible transient enhancer class at `log2 ≥ +1.0` (`K1` `1.20× < 2.0×`; `K2` `OR = 1.8245 < 2.0`; `K3` `FDR_median = 87.0%`). Wave 2 motif grammar was halted per stage-gate.
- **Data bottleneck (measured, not assumed):** Public mature SC accessibility (`P21_SC_CUTAC`, GSE224563) has replicate concordance **ρ = 0.2667** (`296/4,000` windows with signal in both replicates); our own raw-read re-alignment maxes out at **ρ = 0.3832**. No model architecture fixes this.

## 3. Ready-to-Test In-Silico Shortlist (30 Dose-Response Candidates)

**File:** [`results/ap3/urval_vatlabb_20261130-194343.csv`](../results/ap3/urval_vatlabb_20261130-194343.csv) (30 synthetic 300 bp sequences, scored with the 1 kb `planb` oracle; every row recomputed from its own sequence within `0.58 × δ`; `n_gfi1 = 0`).

| Stratum | Count | Margin median (`a3 − a3_need`) | A1 median |
|---|---:|---:|---:|
| 1 SOX site | 8 | +0.0531 | +5.0115 |
| 2 SOX sites | 10 | +0.0723 | +5.0133 |
| 3 SOX sites | 12 | +0.0826 | +5.0160 |

- **Purpose & explicit limitation:** A **SOX dose-response test panel** (MPRA or reporter assay) to check whether wet-lab activity tracks SOX copy number — informative even if absolute activity is miscalibrated. **Important:** all 30 sequences have `n_gfi1 = 0` and failed `A1_P21_KOLLAPS`, so they test the 1 kb oracle's SOX grammar rather than representing finished self-silencing adult constructs.
- **Critical caveat (`A2_SOX_SMUGGLING` PASS):** The oracle causally uses sub-threshold SOX2 sites (`[0.65; 0.80) × max`; ablating them drops `78.3%` of remaining activity, `4.3×` random, `p = 1.54 × 10⁻¹⁶`). A nominal "1 SOX site" candidate averages **2.0** causally active sites; interpret dose-response curves accordingly.

## 4. Two Proposed Wet-Lab Experiments

1. **Sorted mature SC epigenomics (original missing measurement):** **H3K27ac (and ideally ATAC)** in sorted mouse cochlear SCs at **P1, P6, and P21**, **≥ 3 replicates**, deposited as **continuous bigWig and BAM** (peak calls alone previously dropped canonical `Eh5`/`Eh7`). Pre-registered evaluation criteria `K0`–`K4` are already implemented and tested in `src/otoswitch/criteria.py`.
2. **Mature cochlear explant + Notch inhibition + 10x Multiome (cheaper, single-run alternative):** Replicates the published GSE310785 setup at a mature age without sorting or new antibodies. Resolves three questions in one run: (i) mature SC accessibility, (ii) whether class 2 is closed at maturity, and (iii) whether a converting `rDC` population arises at all (deciding whether AP3's target state exists). *(Explant viability and cell yield at mature age must be judged by the wet lab.)*

## 5. Cross-Species & Human Fetal Update (2026-12-04)

- **Zebrafish regenerative SC cis-grammar (`GSE273764`, `danRer11`, `RG0`–`RG3` PASS; [`docs/regen_grammar_resultat.md`](regen_grammar_resultat.md)):** Adult regenerative zebrafish SCs (`12 mpf`, `n = 4,995`) correlate most strongly with neonatal mouse Class 2 enhancers (`ρ = +0.5474`, `p = 9.78 × 10⁻⁴`, `perm_p = 0.0050`, `Δρ = +0.6179` over HC control) rather than non-regenerative mature mouse `M_PERSIST` (`ρ = +0.4004`; `0.80×` sensitivity `+0.2173` NS).
- **The mammalian "mature gap":** Regenerative adult zebrafish SCs retain `SOX2`/`SOX9` (`OR = 2.38`/`2.21` vs mouse `M_PERSIST` `1.26`/`1.22`, `Δlog2OR = +0.922`/`+0.858`), whereas mature mouse `M_PERSIST` expands monomeric `RORB`/`AGGTCA` (`OR = 4.36`/`1.64` vs zebrafish `1.64`/`1.04`, `RORB` `Δlog2OR = −1.369`); `RORA`/`RORB` + `GFI1` HC-silencing (`OR_SC_vs_HC = 3.24`) form the conserved cross-species bridge.
- **Human fetal cochlear transfer (`E-MTAB-16331`, `GRCh38`, PCW 14–16 — VERDICT: PARTIAL; [`docs/ap2_human_resultat.md`](ap2_human_resultat.md)):** Zero-shot mouse `planb` reaches `ρ = +0.2382` `[+0.2332, +0.2432]` (`n = 142,524`, `H1` **PASS**) — but `H1` **fails at each timepoint on its own** (`PCW14 ρ = +0.1080`, `PCW16 ρ = +0.1926`, both under the pre-registered `ρ ≥ 0.20`), so the pooled pass rests on the merged peak set and not on within-timepoint replication. It also **fails `H2_CONTROLS`** because GC content (`ρ = −0.3492`) and naive mean openness (`ρ = −0.3292`) exceed main correlation on sparse, imbalanced PCW16 pseudobulk (`2,078 SC : 113 HC`; `H2` passes on balanced PCW14 at `ρ = +0.1080`).
- **Conserved human fetal TF grammar (`H3` PASS):** Top 10% human fetal SC vs HC peaks conserve `SOX2` (`OR = 1.4656`, `FDR = 6.34 × 10⁻⁵³`) and `SOX9` (`OR = 1.5079`, `FDR = 1.81 × 10⁻⁴⁶`) in SC and `ATOH1` (`OR = 0.6347`, `FDR = 3.90 × 10⁻⁵²`) and `POU4F3` (`OR = 0.6390`, `FDR = 1.82 × 10⁻⁷`) in HC, while AP-1 (`FOS::JUN` `OR = 0.6874`, `JUNB` `OR = 0.2550`) is depleted.
- **Binding caveat:** `E-MTAB-16331` is **fetal** human cochlea (PCW 11–16; PCW11 auto-excluded with 0 HC clusters), not adult human cochlea; zero-shot CNN specificity on pooled human peaks is not established without GC/depth-matched controls, and the adult mature-SC experimental bottleneck in Section 4 remains unchanged.
