# Results: Triangulation of Mature Cochlear Supporting-Cell Transcription Factors (`M_PERSIST` on `train`)

**Pre-registration:** [`docs/tf_mogen_prereg.md`](tf_mogen_prereg.md) (commit `9e2086b`, committed before script/motif retrieval `38c6f6b` and before execution).
**Results JSON:** `results/tf_mogen_20261202-143529.json` (`timestamp_utc`: `2026-12-02T13:35:29+00:00`, `genome_build`: `mm10`, `contains_alphagenome_output`: `false`).
**Data-leakage guard (Layer 1):** `split == "train"` in `data/processed/peak_matrix_v2.parquet` (`430,607` windows, `385,794` distal `> 2 kb` from RefSeq TSS, `0` windows on `chr6`, `chr18`, `chr9`, `chr13`). Cohorts: `M_PERSIST` (`n = 591`), 1:1 GC-matched `M_TRANSIENT_GC` (`n = 590`), `M_TRANSIENT_ALL` (`n = 10,703`), `RANDOM_GC` (`n = 591`).

---

## Summary of Pre-registered Criteria

| Criterion | Requirement | Measured outcome | Status |
|---|---|---|---|
| **`T0_TSS_QC`** | Replicate Spearman `r >= 0.50` across all 6 primary promoter assays + 4 ref promoters above genome median | 5/6 assays pass (`r = 0.8335–0.9731`), but **`P21SC_CUTAC` has `r = 0.4167 < 0.50`** (`GSM7026038` = `2.45 MB`) | **FAIL** |
| **`T0_SCRNA_QC`** | `n_P7_SC >= 50` and SC and HC marker ratios `>= 3.0×` at both P1 and P7 | P1: `n_SC=883`, `n_HC=875`, ratios `12.6×` / `142.8×`; P7: `n_SC=81`, `n_HC=235`, ratios **`8.9×` / `249.2×`** | **PASS** |
| **`MOGEN_TF_TRIANGULERING`** | At least 1 NR/AP-1 factor meets all 3 layers (`VALIDERAD_MOGEN_AKTIVATOR`), `GFI1` not validated, and both QC `PASS` | **`0` factors** classified as `VALIDERAD_MOGEN_AKTIVATOR` (4 factors pass `TF1_PWM` + `TF3_UTTRYCK` but fail `TF2_PROMOTOR`); `GFI1` = `EJ_STODD`; `T0_TSS_QC` = `FAIL` | **FAIL** |

> **Main scientific conclusion (without post-hoc threshold adjustment):** Under the strictly pre-registered requirements, `MOGEN_TF_TRIANGULERING` fails (0 factors pass all 3 layers simultaneously). However, the triangulation yields a very clear diagnostic: **four factors — `RORB`, `NR2F2`, `ESRRA` (`AGGTCA`) and `ATF3` (`TGACTCA`) — pass both `TF1_PWM` (at `0.80` and `0.70 × max` in 300 bp) and `TF3_UTTRYCK` in clean P7 supporting cells** (with `RORA` right on the `0.70` FDR boundary at `5.52e-02` in 300 bp and `1.04e-03` in 1,000 bp, plus `87.7%` expression in P7-SC). All of them fail `TF2_PROMOTOR` due to the strict condition `P21SC_H3K4me1 >= P1HC_H3K4me1` — a condition that in `GSE224563` also fails canonical supporting-cell markers such as `SOX2`, `PROX1`, and `SOX9`.

---

## 1. Quality Controls (`T0_TSS_QC` and `T0_SCRNA_QC`)

### 1.1 `T0_TSS_QC` (`± 2 kb` around canonical RefSeq TSS in `mm10`, `26,193` genes, `31,613` unique TSS windows)

| Assay | Replicate Spearman `r` | Requirement | Status |
|---|---:|---:|---|
| `P6SC_H3K4me3` (`GSE150010_histones`) | `0.9731` | `>= 0.50` | PASS |
| `P21cSC_H3K4me1` (`GSE150010_histones`) | `0.8924` | `>= 0.50` | PASS |
| `P1HC_H3K4me1` (`GSE224563`) | `0.8822` | `>= 0.50` | PASS |
| `P21SC_H3K4me1` (`GSE224563`) | `0.8590` | `>= 0.50` | PASS |
| `P1HC_CUTAC` (`GSE224563`) | `0.8335` | `>= 0.50` | PASS |
| **`P21SC_CUTAC` (`GSE224563`)** | **`0.4167`** | `>= 0.50` | **FAIL** |

- **Active SC promoters (`P6SC_H3K4me3 > 0`, `n = 15,231`):** `median_active_P21SC_H3K4me1 = 2.357` (all genes: `1.382`), `median_active_P21SC_CUTAC = 3.386` (all genes: `1.968`).
- **Reference promoters (`ACTB`, `SOX2`, `LFNG`, `FGFR3`):** All 4 lie above the genome median in both `P21SC_H3K4me1` (`4.57–15.51`) and `P21SC_CUTAC` (`4.35–12.10`).

### 1.2 `T0_SCRNA_QC` (`GSE137299`, Kolla et al. 2020)

| Stage | Total cells | `n_SC` | `n_HC` | SC markers (`SC / HC`) | HC markers (`HC / SC`) | Status |
|---|---:|---:|---:|---:|---:|---|
| **P1** | 14,043 | 883 | 875 | `1.356 / 0.107` (**`12.6×`**) | `1.724 / 0.012` (**`142.8×`**) | PASS |
| **P7** | 3,377 | **81** | 235 | `1.123 / 0.126` (**`8.9×`**) | `1.801 / 0.007` (**`249.2×`**) | PASS |

- **P7-SC gene median:** `0.0841` across the `14,121` genes detected in `>= 1%` of P7-SC (`0.0226` across all `21,500` rows in the matrix).
- **Purity confirmation:** The hair-cell repressor `Gfi1` has `0.0%` detection (`mean = 0.00`) in P7-SC versus `60.0%` (`mean = 0.76`) in P7-HC (`SC/HC = 0.01`), whereas `Prox1` (`19.1×`), `Sox2` (`13.9×`), and `Sox9` (`6.9×`) are strongly SC-enriched.

---

## 2. Complete Triangulation Table (All 27 Candidate and Reference TFs)

For dimers (`FOS::JUN`, `FOSL2::JUNB`), promoter and expression metrics refer to the limiting component gene (`min` of the component genes).

| TF | Family | JASPAR | `TF1_PWM` (300 bp `0.80`/`0.70`) | OR `0.80` (FDR) | OR `0.70` (FDR) | `TF2_PROM` | `P21SC_K4me1` (`P1HC`) | `P21SC_CUTAC` (`P1HC`) | `TF3_UTTRYCK` | P7-SC % (mean) | `log2FC` P1→P7 | Classification |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **`RORB`** | Nucl. rec. | `MA1150.2` (10 bp) | **1** | `2.13` (`1.88e-02`) | `2.17` (`5.67e-04`) | 0 | `5.46` (`3.49`) | `6.27` (`6.48`) | **1** | `34.6%` (`0.33`) | `+2.00` | `DELVIS` (2/3) |
| **`NR2F2`** | Nucl. rec. | `MA1111.2` (7 bp) | **1** | `3.32` (`2.69e-04`) | `2.60` (`1.55e-08`) | 0 | `2.99` (`4.97`) | `6.19` (`6.99`) | **1** | `17.3%` (`0.13`) | `0.00` | `DELVIS` (2/3) |
| **`ESRRA`** | Nucl. rec. | `MA0592.4` (9 bp) | **1** | `4.30` (`5.09e-03`) | `2.46` (`3.20e-02`) | 0 | `2.27` (`10.03`) | `19.15` (`8.42`) | **1** | `6.2%` (`0.08`) | `+0.29` | `DELVIS` (2/3) |
| **`ATF3`** | AP-1/bZIP | `MA1988.2` (7 bp) | **1** | `3.58` (`3.67e-06`) | `2.12` (`1.84e-04`) | 0 | `5.53` (`7.66`) | `11.79` (`4.36`) | **1** | `37.0%` (`0.66`) | `+0.41` | `DELVIS` (2/3) |
| `RORA` | Nucl. rec. | `MA0072.2` (11 bp) | 0 | `3.41` (`3.32e-02`) | `2.19` (`5.52e-02`) | 0 | `1.59` (`2.94`) | `4.31` (`5.83`) | **1** | **`87.7%`** (`1.46`) | `+0.87` | `DELVIS` (1/3) |
| `RARB` | Nucl. rec. | `MA1552.2` (13 bp) | 0 | `nan` (`1.00`) | `inf` (`7.48e-01`) | **1** | `6.60` (`4.58`) | `4.23` (`1.62`) | 0 | `1.2%` (`0.02`) | `-1.21` | `DELVIS` (1/3) |
| `THRB` | Nucl. rec. | `MA1576.2` (18 bp) | 0 | `nan` (`1.00`) | `nan` (`1.00`) | 0 | `3.26` (`3.53`) | `8.22` (`8.59`) | **1** | `16.0%` (`0.12`) | `-0.57` | `DELVIS` (1/3) |
| `THRA` | Nucl. rec. | `MA1969.2` (18 bp) | 0 | `nan` (`1.00`) | `nan` (`1.00`) | 0 | `2.41` (`9.56`) | `4.52` (`6.19`) | **1** | `19.8%` (`0.22`) | `-1.01` | `DELVIS` (1/3) |
| `NR2F1` | Nucl. rec. | `MA1538.1` (15 bp) | 0 | `nan` (`1.00`) | `inf` (`1.00`) | 0 | `1.66` (`1.12`) | `1.81` (`3.06`) | **1** | `72.8%` (`1.16`) | `-0.16` | `DELVIS` (1/3) |
| `RARA` | Nucl. rec. | `MA0730.1` (17 bp) | 0 | `inf` (`1.00`) | `inf` (`1.00`) | 0 | `15.79` (`27.21`) | `13.40` (`12.07`) | **1** | `13.6%` (`0.15`) | `+0.32` | `DELVIS` (1/3) |
| `NR1D1` | Nucl. rec. | `MA1531.2` (14 bp) | 0 | `nan` (`1.00`) | `inf` (`1.00`) | 0 | `4.35` (`10.16`) | `14.46` (`5.12`) | **1** | `24.7%` (`0.25`) | `+1.56` | `DELVIS` (1/3) |
| `NR4A1` | Nucl. rec. | `MA1112.3` (8 bp) | 0 | `1.33` (`1.00`) | `1.04` (`1.00`) | 0 | `4.40` (`15.14`) | `3.55` (`3.35`) | **1** | `51.9%` (`0.77`) | `-0.05` | `DELVIS` (1/3) |
| `FOS::JUN` | AP-1/bZIP | `MA1126.2` (10 bp) | 0 | `0.50` (`7.76e-01`) | `0.78` (`1.00`) | 0 | `3.32` (`5.99`) | `5.58` (`7.55`) | **1** | `48.1%` (`0.92`) | `+0.22` | `DELVIS` (1/3) |
| `FOSL2::JUNB` | AP-1/bZIP | `MA1139.2` (10 bp) | 0 | `0.40` (`7.76e-01`) | `0.55` (`8.06e-01`) | 0 | `1.77` (`3.40`) | `3.27` (`8.01`) | **1** | `6.2%` (`0.06`) | `+0.44` | `DELVIS` (1/3) |
| `JUNB` | AP-1/bZIP | `MA1140.3` (11 bp) | 0 | `0.50` (`1.00`) | `0.33` (`9.18e-01`) | 0 | `6.25` (`11.09`) | `15.24` (`9.86`) | **1** | `81.5%` (`1.54`) | `+0.74` | `DELVIS` (1/3) |
| `FOS` | AP-1/bZIP | `MA1951.2` (13 bp) | 0 | `inf` (`1.00`) | `inf` (`1.00`) | 0 | `3.32` (`5.99`) | `5.58` (`7.55`) | **1** | `48.1%` (`0.92`) | `+1.04` | `DELVIS` (1/3) |
| `NFIB` | Mature SC | `MA1643.2` (17 bp) | 0 | `nan` (`1.00`) | `nan` (`1.00`) | 0 | `2.08` (`3.29`) | `8.22` (`7.91`) | **1** | `22.2%` (`0.20`) | `-1.07` | `DELVIS` (1/3) |
| `NFIX` | Mature SC | `MA1528.2` (14 bp) | 0 | `inf` (`1.00`) | `1.25` (`1.00`) | 0 | `8.64` (`7.85`) | `3.18` (`2.13`) | **1** | `18.5%` (`0.13`) | `+0.13` | `DELVIS` (1/3) |
| `SOX9` | Mature SC | `MA0077.2` (8 bp) | 0 | `0.49` (`1.10e-03`) | `0.60` (`1.76e-03`) | 0 | `1.23` (`5.58`) | `2.71` (`8.52`) | **1** | `53.1%` (`0.65`) | `-0.89` | `DELVIS` (1/3) |
| `PROX1` | Mature SC | `MA0794.1` (12 bp) | 0 | `nan` (`1.00`) | `0.00` (`1.00`) | 0 | `2.77` (`6.64`) | `4.84` (`9.06`) | **1** | `34.6%` (`0.38`) | `-1.00` | `DELVIS` (1/3) |
| `SOX2` | Reference | `MA0143.5` (7 bp) | 0 | `0.65` (`2.37e-02`) | `0.68` (`2.03e-02`) | 0 | `4.57` (`6.50`) | `12.10` (`6.17`) | **1** | `67.9%` (`0.87`) | `-0.72` | `DELVIS` (1/3) |
| `ESRRB` | Nucl. rec. | `MA0141.4` (10 bp) | 0 | `5.03` (`7.34e-01`) | `4.34` (`3.02e-02`) | 0 | `0.45` (`2.88`) | `5.98` (`2.30`) | 0 | `0.0%` (`0.00`) | `0.00` | `EJ_STODD` (0/3) |
| `RXRA` | Nucl. rec. | `MA0512.2` (14 bp) | 0 | `nan` (`1.00`) | `1.00` (`1.00`) | 0 | `7.80` (`22.71`) | `2.26` (`6.94`) | 0 | `2.5%` (`0.02`) | `-0.67` | `EJ_STODD` (0/3) |
| `BACH2` | AP-1/bZIP | `MA1470.2` (19 bp) | 0 | `nan` (`1.00`) | `nan` (`1.00`) | 0 | `0.42` (`0.64`) | `0.00` (`1.17`) | 0 | `1.2%` (`0.01`) | `+0.19` | `EJ_STODD` (0/3) |
| `RFX1` | Mature SC | `MA0509.3` (16 bp) | 0 | `nan` (`1.00`) | `1.00` (`1.00`) | 0 | `3.39` (`4.96`) | `11.74` (`5.20`) | 0 | `0.0%` (`0.00`) | `-1.56` | `EJ_STODD` (0/3) |
| `RFX3` | Mature SC | `MA0798.3` (16 bp) | 0 | `1.00` (`1.00`) | `1.00` (`1.00`) | 0 | `0.33` (`2.42`) | `8.34` (`6.61`) | 0 | `1.2%` (`0.01`) | `-1.28` | `EJ_STODD` (0/3) |
| `GFI1` | Neg. ref. | `MA0038.3` (11 bp) | 0 | `1.17` (`1.00`) | `1.28` (`1.00`) | 0 | `9.20` (`14.59`) | `0.68` (`6.98`) | 0 | `0.0%` (`0.00`) | `-0.45` | `EJ_STODD` (0/3) |

*(Note: In the `1,000 bp` windows, `RORA` reaches BH-FDR `1.80e-04` (`OR = 3.87`) at `0.80` and `1.04e-03` (`OR = 2.39`) at `0.70`, while `RORB`, `NR2F2`, and `ATF3` are significant in `1,000 bp` as well. `SOX2` and `SOX9` are significantly **depleted** in `M_PERSIST` vs `M_TRANSIENT_GC` at both thresholds, consistent with reduced `SOX` dependence in mature enhancers.)*

---

## 3. Biological and Methodological Diagnostics per Layer

### 3.1 Layer 1 (`TF1_PWM`): Why Short Half-Site and TRE Matrices Capture the Signal While Dimers Miss
1. **Nuclear receptors (`AGGTCA`):** The short monomer/half-site matrices `NR2F2` (`7 bp`, `AAGGTCA`), `ESRRA` (`9 bp`, `TCAAGGTCA`), and `RORB` (`10 bp`, `AATTAGGTCA`) (as well as `RORA` `11 bp` in `1,000 bp` and at `0.80` in `300 bp`) capture the `AGGTCA` enrichment in `M_PERSIST` with `OR = 2.13–4.30`. The long 15–18 bp heterodimer/homodimer matrices (`THRB` 18 bp `TGACCTTACGTGACCTTA`, `THRA` 18 bp, `NR2F1` 15 bp `AAGGTCATTGACCTT`, `RARA` 17 bp) instead yield `0–0.2%` hits in both `M_PERSIST` and controls at `0.70–0.80 × max`, showing that `M_PERSIST` carries **half-site/monomeric `AGGTCA` sites** rather than strict 15–18 bp direct repeats.
2. **AP-1 / bZIP (`GACTCA` vs `ATGACGTCAT`):** `ATF3` (`MA1988.2`, `7 bp`, consensus **`TGACTCA`**) is strongly enriched in `M_PERSIST` (`11.7%` vs `3.6%`, `OR = 3.58`, `FDR = 3.67e-06`), whereas `FOS::JUN` (`MA1126.2`, `10 bp`) and `FOSL2::JUNB` (`MA1139.2`, `10 bp`) have JASPAR consensus **`ATGACGTCAT`** (palindromic CRE motif with central `CG`) and yield `OR = 0.40–0.50`. The active AP-1 signature in `M_PERSIST` is thus the canonical **TRE site (`TGACTCA`)**, not the CRE site (`ATGACGTCAT`).

### 3.2 Layer 2 (`TF2_PROMOTOR`): Why `P21SC >= P1HC` on `H3K4me1` and `P21SC_CUTAC` Did Not Work as a Guard
1. **`P21SC_CUTAC` lacks replicate reproducibility:** `T0_TSS_QC` reveals that `P21SC_CUTAC` has Spearman `r = 0.4167` between replicates (`GSM7026038` is only `2.45 MB`), confirming the risk identified before execution in `docs/tf_mogen_prereg.md`.
2. **`P21SC_H3K4me1 < P1HC_H3K4me1` across the entire promoter set:** Among the 27 TF genes, `23/27` have lower `P21SC_H3K4me1` (`median = 3.32`) than `P1HC_H3K4me1` (`median = 5.99`), including established supporting-cell markers such as **`SOX2`** (`4.57` vs `6.50`), **`PROX1`** (`2.77` vs `6.64`), and **`SOX9`** (`1.23` vs `5.58`). Requiring `P21SC_H3K4me1 >= P1HC_H3K4me1` at `± 2 kb` around TSS therefore false-negatives genuine supporting-cell factors.
3. **Chromatin status in sorted SC without the HC subtraction:** `RORB`, `NR2F2`, `ATF3`, `THRB`, `THRA`, `RARA`, `NR1D1`, `NR4A1`, `FOS`, and `JUNB` all have active SC promoters in `GSE150010` (`P6SC_H3K4me3 = 0.76–3.00` and `P21cSC_H3K4me1 = 0.19–1.21`) **and** lie above the median of active SC promoters in `GSE224563` `P21SC_H3K4me1` (`> 2.357`) and `P21SC_CUTAC` (`> 3.386`). (Only `ESRRA` sits just below `2.357` on `P21SC_H3K4me1 = 2.27`, and `RORA` sits below at `1.59` despite strong `P6SC_H3K4me3 = 1.63`.)

### 3.3 Layer 3 (`TF3_UTTRYCK`): Clear Winners and Clearly Ruled-Out Factors in P7-SC
- **Clearly ruled out (not expressed in P7-SC):** `ESRRB` (`0.0%`, absent from P7 matrix), `RFX1` (`0.0%`), `RFX3` (`1.2%`), `RARB` (`1.2%`), `BACH2` (`1.2%`), `RXRA` (`2.5%`), plus the negative control `GFI1` (`0.0%` SC vs `60.0%` HC). These can be ruled out as drivers of `M_PERSIST` at P7.
- **Most strongly supported among PWM-enriched (`TF1_PWM = 1` + `TF3_UTTRYCK = 1`):**
  1. **`ATF3`** (`AP-1 / TRE`): `37.0%` P7-SC (`mean = 0.66`, `log2FC = +0.41`, `SC/HC = 1.68`), active SC promoter (`P6SC_H3K4me3 = 0.88`, `P21cSC_H3K4me1 = 0.63`, `P21SC_H3K4me1 = 5.53`), strongest PWM enrichment among all 27 factors (`OR = 3.58` at `0.80`, `FDR = 3.67e-06`). (Alongside highly expressed AP-1 components such as `JUNB` `81.5%`, `JUN` `84.0%`, and `FOS` `48.1%`, which bind the same `TGACTCA` TRE motif even though JASPAR's dimer ID encodes CRE!)
  2. **`RORB`** (`AGGTCA`): `34.6%` P7-SC (`mean = 0.33`, strongest P1→P7 increase **`log2FC = +2.00`**), strong SC promoter (`P6SC_H3K4me3 = 1.95`, `P21cSC_H3K4me1 = 1.21`, `P21SC_H3K4me1 = 5.46`), consistent PWM enrichment (`OR = 2.13`/`2.17`, `FDR = 1.88e-02`/`5.67e-04`).
  3. **`NR2F2`** (`AGGTCA`): `17.3%` P7-SC (`mean = 0.13`), active SC promoter (`P6SC_H3K4me3 = 2.18`, `P21cSC_H3K4me1 = 0.23`, `P21SC_H3K4me1 = 2.99`), highly significant PWM (`OR = 3.32`/`2.60`, `FDR = 2.69e-04`/`1.55e-08`). (Its paralog partner **`NR2F1`** is at `72.8%` in P7-SC, `mean = 1.16`.)
  4. **`ESRRA`** (`AGGTCA`): `6.2%` P7-SC (`mean = 0.08`, though higher in HC at `19.6%`), strong PWM (`OR = 4.30`/`2.46`).
  5. **Borderline cases with strong P7 expression (`RORA`, `NR4A1`, `THRB`, `THRA`, `NR1D1`):** **`RORA`** has `87.7%` expression in P7-SC (`mean = 1.46`, `log2FC = +0.87`, `SC/HC = 1.28`) and strong `1,000 bp` PWM (`OR = 3.87`, `FDR = 1.80e-04`), while `NR4A1` has the highest SC selectivity among nuclear receptors at P7 (`51.9%`, `SC/HC = 3.95`).

---

## Decision Log

1. **Strict git order, zero leakage, and no moved goalposts:** `docs/tf_mogen_prereg.md` was committed separately (`9e2086b`), followed by code, tests, and `data/motifs_mogen/` (`38c6f6b`), prior to the live run (`results/tf_mogen_20261202-143529.json`). No thresholds were modified after observing results; both `T0_TSS_QC` and `MOGEN_TF_TRIANGULERING` are reported as **FAIL** per pre-registration.
2. **New insight on JASPAR matrix choice for the next step (mature SC design):**
   - `FOS::JUN` (`MA1126.2`) and `FOSL2::JUNB` (`MA1139.2`) represent the CRE motif (`ATGACGTCAT`) in JASPAR CORE rather than the 7 bp TRE motif (`TGACTCA`) captured by `ATF3` (`MA1988.2`) that corresponds to the `GACTCA` enrichment in `M_PERSIST`.
   - Short half-site matrices for `AGGTCA` (`RORB`, `NR2F2`, `RORA`, `ESRRA`) capture the mature enhancer signature, whereas long `15–18 bp` DR dimer matrices (`THRB`, `NR2F1`, `RARA`) are overly restrictive at `0.70–0.80 × max`.
3. **Recommendation for AP3 / Plan B follow-up (Rules 1, 12):**
   - Use the **TRE motif (`ATF3_MA1988.2` / `TGACTCA`)** and **`RORB_MA1150.2` / `NR2F2_MA1111.2` / `RORA_MA0072.2`** as empirically grounded motifs in mature `M_PERSIST` enhancers, where `RORB` (`log2FC = +2.00` P1→P7), `RORA` (`87.7%` P7-SC), `ATF3` (`37.0%` P7-SC, `SC/HC = 1.68`), and `NR2F2`/`NR2F1` have strong transcriptional support in clean P7 supporting cells.
   - Do **not** use `GSE224563` `P21SC_CUTAC` (`r = 0.4167`) or `P21SC_H3K4me1 >= P1HC_H3K4me1` as a hard promoter filter in future pre-registrations; instead base promoter activity on `P6SC_H3K4me3` (`r = 0.9731`), `P21cSC_H3K4me1` (`r = 0.8924`), and `P21SC_H3K4me1` (`r = 0.8590`) against active promoter level.
