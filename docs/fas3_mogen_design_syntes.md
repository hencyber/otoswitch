# Phase 3 Synthesis: TF Triangulation, 300 bp Replicate-Clean Oracle, and Stage-Gate Stop Before AP3 v4

**Date:** 2026-12-02  
**Branch:** `develop` (after merge of `swarm/tf-mogen` [`aee66b5`] and `swarm/orakel-300` [`4bb48c2`])  
**Genome build:** `mm10` (`contains_alphagenome_output: false` in all reports)  
**Summary status:** Both Wave 1 tracks deliver a major methodological and biological lift — TF triangulation identifies four specific `AGGTCA`/TRE factors (`ATF3`, `RORB`, `NR2F2`, `ESRRA`, plus borderline `RORA`) with both 300 bp PWM enrichment and P7 supporting-cell expression, and the `300 bp` ensemble leap effectively doubles `K_HC` (`+0.4500`) and `K_UTR` (`+0.4755`) while turning the random collapse into a `3.11×` median advantage over `K_slump_300`. Despite this, both pre-registered stage-gates fail (`MOGEN_TF_TRIANGULERING = FAIL` due to `P21SC_CUTAC` replicate QC `r = 0.4167` and the `TF2_PROMOTOR` rule; `orakel-300` **`NO-GO`** due to `O1` `Arm B_300` `n = 263` as well as `O3` `vs_K_slump_300` `AUROC = 0.7474 < 0.85` and `vs_BRAIN_open` `AUROC = 0.6343 < 0.70`). Under **Rule 1**, **no** `ap3-v4` generator is started on a `NO-GO` oracle.

---

## 1. TF triangulation in `M_PERSIST` (`train`, `GSE137299` & `data/motifs_mogen/`)

**Sources:** [`docs/tf_mogen_prereg.md`](tf_mogen_prereg.md) (`9e2086b`), [`docs/tf_mogen_resultat.md`](tf_mogen_resultat.md) (`aee66b5`), [`results/tf_mogen_20261202-143529.json`](../results/tf_mogen_20261202-143529.json).

To determine which specific TF paralogs/isoforms correspond to the `AGGTCA` and `GACTCA` enrichment in mature cochlear `M_PERSIST` enhancers (`n = 591` distal windows on `train`, `0` windows from `chr6`, `chr18`, `chr9`, `chr13`), 27 JASPAR CORE matrices were fetched to `data/motifs_mogen/` and tested across three layers: PWM enrichment in 300 bp (`TF1_PWM`), promoter activity in sorted SCs (`TF2_PROMOTOR`), and mRNA expression in P7-SCs in `GSE137299` (`TF3_UTTRYCK`, Kolla et al. 2020).

| Criterion | Requirement | Outcome | Status |
|---|---|---|---|
| `T0_TSS_QC` | Spearman `r ≥ 0.50` in 6 promoter assays + 4 ref promoters `>` genome median | 5/6 assays pass (`0.8335–0.9731`), but `P21SC_CUTAC` gives **`r = 0.4167 < 0.50`** (`GSM7026038 = 2.45 MB`) | **FAIL** |
| `T0_SCRNA_QC` | `n_P7_SC ≥ 50` and SC/HC ratios `≥ 3.0×` at P1 and P7 | P1: `n_SC = 883`, `n_HC = 875` (`12.6×` / `142.8×`); P7: `n_SC = 81`, `n_HC = 235` (`8.9×` / `249.2×`) | **PASS** |
| `MOGEN_TF_TRIANGULERING` | `≥ 1` NR/AP-1 factor `VALIDERAD_MOGEN_AKTIVATOR` (3/3), `GFI1` not validated, both QC `PASS` | `0` `VALIDERAD_MOGEN_AKTIVATOR` (4 `DELVIS` 2/3 pass `TF1_PWM` + `TF3_UTTRYCK`), `GFI1` = `EJ_STODD`, `T0_TSS_QC` = `FAIL` | **FAIL** |

### The four top 2/3 candidates (`TF1_PWM = 1` + `TF3_UTTRYCK = 1`) and ruled-out factors

| TF (JASPAR) | Family / Motif | `TF1_PWM` `OR` `0.80` (`FDR`) / `0.70` (`FDR`) | `TF3_UTTRYCK` P7-SC `%` (`mean`, `log2FC` P1→P7) | `TF2_PROMOTOR` (`P21SC_H3K4me1` vs `P1HC`; `P6SC_K4me3`) |
|---|---|---|---|---|
| **`ATF3`** (`MA1988.2`, 7 bp) | AP-1 (`TGACTCA`) | **`3.58`** (`3.67e-06`) / **`2.12`** (`1.84e-04`) | **`37.0%`** (`0.66`, `+0.41`, `SC/HC = 1.68`) | `0` (`5.53` vs `7.66`; `0.88`) |
| **`RORB`** (`MA1150.2`, 10 bp) | NR (`AATTAGGTCA`) | **`2.13`** (`1.88e-02`) / **`2.17`** (`5.67e-04`) | **`34.6%`** (`0.33`, **`+2.00`**) | `0` (`5.46` vs `3.49`; `1.95`; failed on `CUTAC` `6.27 < 6.48`) |
| **`NR2F2`** (`MA1111.2`, 7 bp) | NR (`AAGGTCA`) | **`3.32`** (`2.69e-04`) / **`2.60`** (`1.55e-08`) | **`17.3%`** (`0.13`, `0.00`) | `0` (`2.99` vs `4.97`; `2.18`) |
| **`ESRRA`** (`MA0592.4`, 9 bp) | NR (`TCAAGGTCA`) | **`4.30`** (`5.09e-03`) / **`2.46`** (`3.20e-02`) | **`6.2%`** (`0.08`, `+0.29`, `19.6%` HC) | `0` (`2.27` vs `10.03`) |
| `RORA` (`MA0072.2`, 11 bp) *(borderline)* | NR (`AGGTCA`) | `3.41` (`3.32e-02`) / `2.19` (`5.52e-02`; `1,000 bp`: `1.04e-03`) | **`87.7%`** (`1.46`, `+0.87`, `SC/HC = 1.28`) | `0` (`1.59` vs `2.94`; `1.63`) |

- **Methodological lesson on JASPAR matrices:** `FOS::JUN` (`MA1126.2`) and `FOSL2::JUNB` (`MA1139.2`) encode palindromic CRE (`ATGACGTCAT`, `OR = 0.40–0.50`) rather than TRE (`TGACTCA`, `ATF3_MA1988.2`, `OR = 3.58`), even though `JUNB` (`81.5%`), `JUN` (`84.0%`), and `FOS` (`48.1%`) are strongly expressed in P7-SCs. Likewise, short half-site matrices for `AGGTCA` (`RORB`, `NR2F2`, `ESRRA`, `RORA`) capture the signal whereas `15–18 bp` DR dimer matrices (`THRB`, `THRA`, `NR2F1`, `RARA`) yield `0–0.2%` hits.
- **Why `TF2_PROMOTOR` failed all four:** The rule `P21SC_H3K4me1 >= P1HC_H3K4me1` at `± 2 kb` around TSS fails `23/27` TF promoters in `GSE224563`, including canonical SC markers such as `SOX2` (`4.57` vs `6.50`), `PROX1` (`2.77` vs `6.64`), and `SOX9` (`1.23` vs `5.58`), combined with the poor replicate reproducibility in `P21SC_CUTAC` (`r = 0.4167`). By contrast, `GSE137299` clearly shows which factors lack support in P7-SCs and can be ruled out: `ESRRB` (`0.0%`), `RFX1` (`0.0%`), `RFX3` (`1.2%`), `RARB` (`1.2%`), `BACH2` (`1.2%`), `RXRA` (`2.5%`), and negative control `GFI1` (`0.0%` SC vs `60.0%` HC), as well as that `SOX2` (`OR = 0.65`, `FDR = 2.37e-02`) and `SOX9` (`OR = 0.49`, `FDR = 1.10e-03`) are significantly **depleted** in `M_PERSIST` vs `M_TRANSIENT_GC`.

---

## 2. The 300 bp ensemble leap (`orakel_300`) and why `NO-GO` still stands

**Sources:** [`docs/orakel_300_prereg.md`](orakel_300_prereg.md) (`b1a71a1`), [`docs/orakel_300_resultat.md`](orakel_300_resultat.md) (`4bb48c2`), [`results/orakel_300_eval_20261202-150245.json`](../results/orakel_300_eval_20261202-150245.json).

By addressing Phase 2's four root causes — `300 bp` consensus windows without `700 bp` flank (`data/processed/matrix_300_repro.parquet`, `249,537` windows), replicate masking of single-replicate peaks, `40,000` true closed genomic negatives + online dinucleotide shuffling (`p = 0.15`), and inverse-prevalence-balanced MSE + pairwise contrast MSE in the 3-seed ensemble `SmallCNN300` (`874,182` parameters, RTX 4070) — the following performance was obtained on strictly held-out `chr6` and `chr18` (`N_boot = 2000`, `same_sign = True` across all 3 seeds):

| Criterion / Diagnostic | Previous `SmallCNN` (`1,000 bp`, Phase 2) | **`orakel_300` Ensemble (`300 bp`)** | Pre-registered requirement (`b1a71a1`) | Status |
|---|---|---|---|---|
| `T0_300_repro` (`P1SC/P1HC`, `n = 9,384`) | — *(1 kb `T2_strikt`: `+0.5449`)* | **`+0.6089`** (`T0_300_raw`: `+0.5208`) | *(diagnostic)* | — |
| `O1` Arm A (`K_HC`, `n = 6,513`) | `+0.2182` | **`+0.4500`** (`Δnaiv = +0.1915`, all 4 `> 0`) | `ρ ≥ 0.35` & `> 4` controls | **PASS** (part 1) |
| **`O1` Arm B_300** (`n = 263` of `20,000`) | `+0.1576` *(1 kb, `n = 3,690`)* | **`+0.2849`** (`Δnaiv = +0.0810 [−0.0798; +0.2470]`) | `Δnaiv, Δneonatal > 0` (`CI_lo > 0`) | **FAIL** (part 2) |
| **`O2_K_UTR`** (`P21cSC/P21uSC`, `n = 6,555`) | `+0.2141` | **`+0.4755`** (all 4 controls `> 0`) | `ρ ≥ 0.25` & `> 4` controls | **PASS** |
| **`O4_EXT_MOGNAD`** (`GSE224563`, `n = 9,722`) | `+0.1766` (`+0.0155` `>` neonatal) | **`+0.1733`** (**`+0.2516`** `>` neonatal) | `ρ ≥ 0.15` & `> naiv, GC, neonatal` | **PASS** |
| `O3.1a` `vs_K_slump_300` (`n = 46` vs `230`) | — *(collapse)* | **`0.7474`** `[0.6822; 0.8107]` | `AUROC ≥ 0.85` | **FAIL** |
| `O3.1b` Median ratio `vs_K_slump_300` | `0.120 / 0.378` (`0.32×`) | **`3.1068×`** (`3.11×`, `0.4447` vs `0.1432`) | `> 2.0×` | **PASS** |
| `O3.2` `vs_K_blandad_300` (`n = 230`) | — | **`0.8250`** `[0.7554; 0.8831]` | `AUROC ≥ 0.80` | **PASS** |
| `O3.3` `vs_M_TRANSIENT_TEST` (`n = 44`) | — | **`0.7347`** `[0.6294; 0.8384]` | `AUROC ≥ 0.65` & `CI_lo > 0.55` | **PASS** |
| `O3.4` `vs_BRAIN_open` (`n = 3,769`) | — | **`0.6343`** `[0.5442; 0.7232]` | `AUROC ≥ 0.70` | **FAIL** |

### Why the `NO-GO` outcome still stands (Rule 1 and Rule 4)

1. **No `ap3-v4` generator run:** Despite the large lift on `K_HC` (`+0.4500`), `K_UTR` (`+0.4755`), `O4` (`+0.2516` over neonatal), and the reversal against random and dinucleotide-shuffled DNA (`3.11×` median ratio, `AUROC = 0.8250`), two of four pre-registered gate criteria failed (`O1` and `O3`). Relaxing thresholds post hoc would violate **Rule 4**, and starting design generation on top of a `NO-GO` oracle would violate **Rule 1**.
2. **What the two failures concretely mean for any AP3 design:**
   - `vs_K_slump_300` stopping at `AUROC = 0.7474 < 0.85` means that even though the *median* of `M_PERSIST_TEST` sits `3.11×` above `K_slump_300`, the distribution still has an overlapping tail where closed GC-matched background regions can receive competitive `P21cSC` scores — a dangerous failure mode for a sequence optimizer.
   - `vs_BRAIN_open` stopping at `AUROC = 0.6343 < 0.70` reflects the same structural difficulty discovered already in Phase 1 (`docs/decisions.md` 2026-11-25): a regression model trained on broad activity cannot alone guarantee CNS silence (`Rule 11`: zero activity in CNS) via a simple channel ratio at the 300 bp level.
   - `O1` `Arm B_300` getting only `n = 263` reproducible hits among `20,000` random 300 bp windows (vs `n = 1,738` in `Arm B_300_raw`, where `Δnaiv = +0.1403` `[+0.0700; +0.2065]` clearly excludes zero) also shows that a random-region arm at 300 bp with a strict two-replicate filter requires larger background sampling than `20,000` windows to achieve adequate statistical power.

---

## 3. Next scientifically sound steps

1. **Primary biological test in the wet lab ([`docs/experiment_som_saknas.md`](experiment_som_saknas.md)):** No computational oracle can resolve the absence of public `H3K27ac` data (and reproducible ATAC coverage as `bigWig`/BAM) in sorted cochlear supporting cells at P1, P6, and P21. That experiment (`K0–K4` in `src/otoswitch/criteria.py`) remains the project's decisive prerequisite for the entire class 2 premise.
2. **If `orakel_300` is to be pushed toward `GO` for eventual mature 300 bp screening (requires new pre-registration):**
   - **Dedicated 300 bp brain-exclusivity classifier:** In Phase 1, the CNS screening problem (where the regression model failed in `C3`) was only solved when exclusivity was modeled with a separate binary classifier (`AUROC = 0.8614` at 1 kb, `0.7827` on 300 bp cores with GC control). The same separate architecture at `300 bp` between cochlea-exclusive and brain-active/promiscuous peaks is the direct route to lifting `vs_BRAIN_open` above `0.70`.
   - **Stronger discrimination against closed GC-matched DNA (`O3.1 ≥ 0.85`):** Increase the share or contrast weight of GC-matched and CpG-matched closed genomic negatives in training / hard-negative mining on `train` so the tail overlap against `K_slump_300` disappears without harming `O2`/`O4`.
   - **Adequately powered random `Arm B_300` pool:** Pre-register the number of random 300 bp windows by minimum reproducible `n` (e.g., sample until `n ≥ 1,000` reproducible open windows are obtained on `chr6`/`chr18`) so `Arm B_300` does not fail on sampling power alone.
   - **Biological motif steering for mature SC enhancers:** In any future generator, motif steering should build on the mature signals established in `tf-mogen` and `ap3_v3_audit` (**`ATF3_MA1988.2` TRE `TGACTCA`** and **`AGGTCA` half-sites: `RORB_MA1150.2`, `NR2F2_MA1111.2`, `RORA_MA0072.2`**, with a sub-threshold-proof `SOX2` cap down to `0.65 × max`), not on `FOS::JUN` CRE dimers or unvalidated `P21SC_CUTAC` promoter filtering.
