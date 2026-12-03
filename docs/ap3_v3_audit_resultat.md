# Results: Audit of AP3 v3 (P21cSC and Sub-Threshold SOX2) and Biological Mapping of Persistent Mature Cochlear Supporting-Cell Enhancers

**Pre-registration:** [`docs/ap3_v3_audit_prereg.md`](ap3_v3_audit_prereg.md) (commit `4114308`, committed prior to scripts/tests `0076465` / `4952ee4` and prior to execution).
**Result JSON:** `results/ap3_v3_audit_20261202-022735.json` (`timestamp_utc`: `2026-12-02T01:27:35+00:00`, `genome_build`: `mm10`, `contains_alphagenome_output`: `false`).
**Canonical configuration:** `device = cuda`, `batch = 512`, locked `chr19` flank `ea015a80b613ee7b...` (verified against `reference_lock.json`).
**Data-leakage barrier (Part 2):** `split == "train"` in `data/processed/peak_matrix_v2.parquet` (`430,607` windows across `16` chromosomes; `0` windows on `chr6`, `chr18`, `chr9`, `chr13`).

---

## Summary of Pre-Registered Criteria

| Criterion | Requirement | Measured Outcome | Status |
|---|---|---|---|
| **`A1_P21_KOLLAPS`** | > 50% `P21cSC < P21uSC` (`p < 0.05`) **and** > 50% below natural mature median (`p < 0.05`) in `urval_30` + same direction in `godkanda_285` | `urval_30`: **100.0%** (`30/30`, `p = 9.31e-10`) < `P21uSC`, but **56.7%** (`17/30`, `p = 0.292`) < `M_PERSIST` median `0.120`; `godkanda_285`: **97.2%** (`277/285`) < `P21uSC`, **66.0%** (`188/285`, `p = 3.82e-08`) < `M_PERSIST` median | **FAIL** |
| **`A2_SOX_SMUGGLING`** | Higher fraction of extra `[0.65, 0.80)` SOX2 hits than natural `klass2` at the same `h80` copy number **and** ablation of `≥ 0.65` drops residual `A1` more than length-matched random ablation (`p < 0.01`) | `godkanda_285` vs `klass2`: CMH `OR = 2.43` (`p = 2.47e-03`); among 110 with sub-hits, residual `A1` drops median **`+1.1175`** vs random **`+0.2588`** (paired diff `+1.0101` `[+0.8402; +1.1901]`, Wilcoxon `p = 1.54e-16`) | **PASS** |
| **`B1_MOTIV_SIGNATUR`** | At least one JASPAR motif or one canonical 6-mer with BH-FDR `< 0.05` in `M_PERSIST` vs GC-matched `M_TRANSIENT` (and directional consistency against `RANDOM_GC`) | **9 canonical 6-mers** (300 bp) and **7** (1,000 bp) with FDR `< 0.05`, all directionally consistent against `RANDOM_GC`; top: **`AGGTCA`** (`27.2%` vs `13.6%`, `OR = 2.39`, `FDR = 1.23e-05`) | **PASS** |
| **`B2_NGUYEN_RETENTION`** | Higher `log2(P21SC/P1SC)` H3K4me1 in `GSE224563` (`p < 0.01`) **and** higher overlap with `DMR_de_novo_SC-specific` or `DMR_pre-established` (`p < 0.01`) | `log2(P21SC/P1SC)`: **`+1.026`** vs **`−0.642`** (`p = 3.19e-52`), but `DMR_de_novo_SC-specific`: `7/591` (`1.18%`) vs `2/590` (`0.34%`), `OR = 3.52`, `p = 0.0894` (`DMR_pre-established`: `1/591` vs `3/590`, `p = 0.938`) | **FAIL** |

---

## 1. Part 1 — Quantitative Audit of AP3 v3

### 1.1 Four-Channel Evaluation (`P1SC`, `P1HC`, `P21cSC`, `P21uSC` on `expm1` Scale)

All 300 bp cores were embedded in the locked `chr19` flank and scored on `cuda` (`batch = 512`) with `results/planb/model_best.pt`. The natural mature median (`M_PERSIST_300bp`, central 300 bp of the `591` distal `M_PERSIST` windows on `train`) was measured at **`P21cSC = 0.1203`**; the corresponding median for the `4,378` natural Class 2 cores is **`0.1297`**.

| Cohort | n | P1SC med | P1HC med | **P21cSC med** | P21uSC med | `log2(P21c/P21u)` | `P21c < P21u` | `< M_PERSIST med` | `< klass2 med` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`urval_30`** | 30 | 2.896 | 0.080 | **0.111** | 0.265 | −1.125 | **100.0%** (30/30) | 56.7% (17/30) | 60.0% (18/30) |
| **`godkanda_285`** | 285 | 2.446 | 0.066 | **0.083** | 0.223 | −1.210 | **97.2%** (277/285) | **66.0%** (188/285) | 68.4% (195/285) |
| **`klass2_4378`** | 4,378 | 1.181 | 0.300 | **0.130** | 0.348 | −1.243 | 96.6% | 46.7% | 50.0% |
| **`M_PERSIST_300bp`** | 591 | 0.372 | 0.339 | **0.120** | 0.215 | −0.861 | 95.1% | 49.9% | 58.9% |
| **`M_TRANSIENT_GC`** | 590 | 0.755 | 0.283 | **0.103** | 0.234 | −1.254 | 96.8% | 62.0% | 67.5% |
| **`K_blandad_300`** | 300 | 0.234 | 0.333 | **0.102** | 0.183 | −0.790 | 93.7% | 66.7% | 75.3% |
| **`K_slump_300`** | 300 | 0.725 | 0.947 | **0.378** | 0.502 | −0.317 | 95.3% | 23.0% | 25.0% |

Per stratum (`n_sox` at `0.80 × max`):

| Stratum | `urval_30` (n) | P21cSC med | P21uSC med | `P21c < P21u` | `godkanda_285` (n) | P21cSC med | P21uSC med | `P21c < P21u` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **1 site** | 8 | 0.102 | 0.333 | 100.0% (8/8) | 8 | 0.102 | 0.333 | 100.0% (8/8) |
| **2 sites** | 10 | 0.092 | 0.199 | 100.0% (10/10) | 46 | 0.073 | 0.208 | 100.0% (46/46) |
| **3 sites** | 12 | 0.159 | 0.295 | 100.0% (12/12) | 231 | 0.084 | 0.229 | 96.5% (223/231) |

**Interpretation of `A1_P21_KOLLAPS` (FAIL):**
1. All `30/30` wet-lab candidates (`100.0%`, binomial `p = 9.31e-10`) and `277/285` approved candidates (`97.2%`, `p = 1.62e-71`) have lower predicted `P21cSC` than `P21uSC`, with a 26-fold drop from `P1SC` (`2.896`) to `P21cSC` (`0.111`) in `urval_30`.
2. Despite this, `A1_P21_KOLLAPS` formally **fails** on `urval_30`: `17/30` (`56.7%`, binomial `p = 0.292`) lie below the `M_PERSIST` median of `0.1203` (median difference `−0.0097`, 95% CI `[−0.0529; +0.0418]`, Mann-Whitney `p = 0.338`), whereas `godkanda_285` sits significantly lower (`0.0831`, `66.0%` below `0.1203`, `p = 3.82e-08`; median difference `−0.0372`, 95% CI `[−0.0492; −0.0236]`).
3. **Oracle diagnosis:** Note that even genuine `M_PERSIST_300bp` cores receive only `P21cSC = 0.120` in this `SmallCNN` oracle — lower than GC-matched random sequences `K_slump_300` (`0.378`, where `P1HC` is also higher: `0.947` vs `0.339`)! That the current `SmallCNN` oracle underpredicts `P21cSC` in `300 bp + fixed neutral flank` means both that AP3 v3 candidates lack mature cochlear signal (`0.083–0.111`) **and** that the `P1SC/P1HC` optimization oracle in its current form cannot separate mature persistent cores from background on the `P21cSC` channel (`0.120` vs `M_TRANSIENT_GC` `0.103`).

---

### 1.2 Sub-Threshold SOX2 Smuggling (`SOX2_MA0143.5`, max score = `12.680`)

Mean number of SOX2 hits per sequence across the threshold sweep (`0.85` down to `0.60 × max`), stratified by copy number at `0.80 × max` (`h80 ∈ {1, 2, 3}`):

| Cohort & stratum | n | `0.85` | `0.80` | `0.75` | `0.70` | `0.65` | `0.60` | Fraction with extra `[0.65, 0.80)` | Fisher vs `klass2` (`OR`, `p`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **`godkanda_285`, h80=1** | 8 | 1.000 | 1.000 | 1.875 | 1.875 | 2.000 | 2.000 | **75.0%** (6/8) | `OR = 5.64`, `p = 2.51e-02` |
| `klass2`, h80=1 | 927 | 0.771 | 1.000 | 1.173 | 1.173 | 1.409 | 1.468 | 34.7% (322/927) | ref |
| **`godkanda_285`, h80=2** | 46 | 2.000 | 2.000 | 2.326 | 2.326 | 2.674 | 2.761 | **47.8%** (22/46) | `OR = 2.07`, `p = 4.64e-02` |
| `klass2`, h80=2 | 114 | 1.649 | 2.000 | 2.167 | 2.167 | 2.342 | 2.395 | 30.7% (35/114) | ref |
| **`godkanda_285`, h80=3** | 231 | 2.961 | 3.000 | 3.260 | 3.260 | 3.463 | 3.489 | **35.5%** (82/231) | `OR = 2.20`, `p = 5.01e-01` |
| `klass2`, h80=3 | 10 | 2.200 | 3.000 | 3.000 | 3.000 | 3.200 | 3.200 | 20.0% (2/10) | ref |
| **`urval_30`, h80=1/2/3`** | 8/10/12 | 1.0/2.0/3.0 | 1/2/3 | 1.88/2.40/3.17 | 1.88/2.40/3.17 | 2.00/2.90/3.33 | 2.00/2.90/3.33 | **75.0 / 60.0 / 33.3%** (16/30) | CMH **`OR = 3.60`**, `p = 3.07e-03` |
| `K_blandad`, h80=1/2 | 50/4 | 0.72/2.00 | 1.0/2.0 | 1.08/2.00 | 1.08/2.00 | 1.20/2.00 | 1.24/2.00 | 18.0% / 0.0% | lower than `klass2` |

Pooled Cochran-Mantel-Haenszel test across strata `h80 ∈ {1, 2, 3}` for `godkanda_285` vs `klass2`: **`OR = 2.43`**, `χ² = 9.16`, **`p = 2.47e-03`** (`< 0.01`). The tighter D9a throttles the `0.80` copy number (especially strata 1 and 2), the more strongly sub-threshold sites accumulate in `[0.65, 0.80)`.

**Causal ablation of `[0.65, 0.80) × max` (5 deterministic draws per sequence):**

| Cohort | n (with sub) | `A1` after `≥0.80` abl (med) | `A1` after `≥0.65` abl (med) | **Drop in residual `A1` (`d_rest_A1`)** | **Random control (`d_rest_slump`)** | Fraction of residual `A1` dropped | Paired diff mean `[95% CI]` | Wilcoxon `p` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`urval_30` (with sub)** | 16 | +1.900 | +0.719 | **+1.055** | +0.338 | **70.5%** | +0.991 `[+0.489; +1.434]` | `1.10e-03` |
| **`godkanda_285` (with sub)** | 110 | +1.707 | +0.379 | **+1.118** | +0.259 | **78.3%** | **+1.010** `[+0.840; +1.190]` | **`1.54e-16`** |
| `klass2` (h80∈{1,2,3}, with sub) | 359 | +2.112 | +0.981 | +0.985 | +0.143 | 51.1% | +0.950 `[+0.860; +1.046]` | `< 1e-30` |

**Interpretation of `A2_SOX_SMUGGLING` (PASS):** The model causally uses the smuggled `[0.65, 0.80)` SOX2 sites: when ablated on top of the `0.80` ablation, **`78.3%`** of residual `A1` drops in `godkanda_285` (median `+1.1175`), `4.3×` more than an equal number of random bases outside SOX2 sites (`+0.2588`). A candidate in stratum 1 (`1` site at `0.80`) has on average `2.0` causally active SOX2 sites at `0.65`.

---

## 2. Part 2 — Biological Mapping of Persistent Mature Cochlear SC Enhancers (`train` Chromosomes Only)

From `430,607` `train` windows, distal filtering (`> 2 kb` from all RefSeq TSSs) yielded `385,794` windows:
- **`M_PERSIST`:** `591` windows (`GC_full` median `0.459`, `GC_core` `0.477`).
- **`M_TRANSIENT` (all):** `10,703` windows (`GC_full` median `0.428` — markedly more AT-rich than `M_PERSIST`, demonstrating that GC matching is necessary).
- **`M_TRANSIENT_GC`:** `590` unique windows GC-matched 1:1 within `±0.02` (`GC_full` median `0.459`, `GC_core` `0.477`).
- **`RANDOM_GC`:** `591` distal non-peak windows on the same `train` chromosomes (`GC_full` median `0.459`).

### 2.1 The 9 JASPAR Motifs and Unbiased 6-mer Enrichment

**JASPAR motifs (300 bp core, `M_PERSIST` vs `M_TRANSIENT_GC`):**

| Motif | Scale | `M_PERSIST` | `M_TRANSIENT_GC` | `M_TRANSIENT_ALL` | `RANDOM_GC` | OR vs `TG` | Fisher `p` | BH-FDR |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| **`SOX2_MA0143.5`** | 300 bp, `0.65` | **32.5%** | **43.4%** | 48.5% | 25.5% | **0.63** | `1.23e-04` | **`1.11e-03`** |
| **`SOX2_MA0143.5`** | 300 bp, `0.80` | **15.1%** | **21.4%** | 25.4% | 12.7% | **0.65** | `5.28e-03` | **`4.75e-02`** |
| `HES1_MA1099.3` | 300 bp, `0.65` | **9.3%** | 5.8% | 5.6% | 7.3% | 1.68 | `2.70e-02` | `1.21e-01` |
| `HES1_MA1099.3` | 1,000 bp, `0.65` | **23.5%** | 17.3% | 16.4% | 20.3% | 1.47 | `9.26e-03` | `8.33e-02` |
| `HEY1_MA0823.1` | 300 bp, `0.80` | 1.2% | 0.2% | 0.4% | 0.7% | 7.06 | `6.94e-02` | `2.27e-01` |
| `ATOH1_MA1467.3` | 300 bp, `0.80` | 6.8% | 5.9% | 6.2% | 7.6% | 1.15 | `6.33e-01` | `9.50e-01` |
| `GFI1_MA0038.3` | 300 bp, `0.80` | 1.2% | 1.0% | 0.6% | 0.3% | 1.17 | `1.00` | `1.00` |

Note: `SOX2` is significantly **depleted** in `M_PERSIST` compared with neonatal `M_TRANSIENT_GC`, yet remains above `RANDOM_GC` (`32.5%` vs `25.5%`).

**Unbiased 6-mer enrichment (`2,080` canonical RC-collapsed 6-mers, top in 300 bp core):**

`9` canonical 6-mers reach BH-FDR `< 0.05` in the 300 bp core (and `7` in the 1,000 bp window); **all 9** are directionally consistent against `RANDOM_GC`:

| Canonical 6-mer | `M_PERSIST` | `M_TRANSIENT_GC` | `RANDOM_GC` | OR vs `TG` | Fisher `p` | BH-FDR | Perm `p` | Biological counterpart |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| **`AGGTCA`** | **27.2%** | 13.6% | 18.4% | **2.39** | `5.92e-09` | **`1.23e-05`** | `0.001` | Nuclear receptor half-site (ESRRB/NR2F/ROR/THRB) |
| **`GACTCA`** | **23.0%** | 12.5% | 13.7% | **2.08** | `3.03e-06` | **`3.15e-03`** | `0.001` | AP-1 half-site (`TGA(C/G)TCA`) |
| **`CCTTTC`** | 23.0% | **35.1%** | 23.7% | **0.55** | `5.16e-06` | **`3.58e-03`** | `0.001` | Polypyrimidine/SOX flank (depleted in `M_PERSIST`) |
| **`AAAGGA`** | 25.7% | **37.5%** | 31.5% | **0.58** | `1.53e-05` | **`7.96e-03`** | `0.001` | Depleted in `M_PERSIST` |
| **`CTTTCA`** | 19.5% | **30.2%** | 20.3% | **0.56** | `2.13e-05` | **`8.85e-03`** | `0.001` | SOX-like (`TGAAAG`, depleted in `M_PERSIST`) |
| **`AGTCAC`** | **24.5%** | 14.9% | 16.4% | **1.85** | `3.96e-05` | **`1.37e-02`** | `0.001` | AP-1/bZIP variant |
| **`CCCCCA`** | 13.7% | **22.5%** | 24.4% | **0.55** | `8.29e-05` | **`2.46e-02`** | `0.002` | Poly-C (depleted in `M_PERSIST`) |
| **`CCAAAA`** | **19.5%** | 11.4% | 19.1% | **1.89** | `1.42e-04` | **`3.69e-02`** | `0.001` | Enriched vs `TG` (close to `RANDOM_GC`) |
| **`GGATAC`** | 5.2% | **11.2%** | 7.6% | **0.44** | `1.94e-04` | **`4.48e-02`** | `0.001` | Depleted in `M_PERSIST` |

In 1,000 bp, **`AGGTCA`** again tops the list (`58.0%` vs `45.4%`, `OR = 1.66`, `FDR = 1.90e-02`, `perm_p = 0.001`). **Interpretation:** The shift from neonatal transient SC enhancers to mature persistent SC enhancers is marked by **reduced SOX content** and strong enrichment of **nuclear receptors (`AGGTCA`)** and **AP-1 motifs (`GACTCA` / `AGTCAC`)**. `B1_MOTIV_SIGNATUR` = **PASS**.

---

### 2.2 Histone Marks in `GSE150010_histones` (Genome-Normalized Signal)

| Histone mark | `M_PERSIST` med (mean) | `M_TRANSIENT_GC` med (mean) | `RANDOM_GC` med (mean) | Median diff `P − TG` `[95% CI]` | Mann-Whitney `p` (`P` vs `TG`) |
|---|---:|---:|---:|---|---|
| `P1SC_H3K4me1` | 0.000 (0.370) | **0.661** (0.797) | 0.000 (0.091) | **−0.661** `[−0.743; −0.559]` | `1.16e-41` |
| `P6SC_H3K4me1` | 0.227 (0.496) | 0.414 (0.575) | 0.000 (0.064) | −0.187 `[−0.289; −0.107]` | `1.40e-05` |
| **`P21cSC_H3K4me1`** | **0.776** (0.799) | 0.125 (0.361) | 0.000 (0.086) | **+0.650** `[+0.580; +0.795]` | **`8.20e-27`** |
| `P21uSC_H3K4me1` | 0.000 (0.195) | 0.141 (0.360) | 0.000 (0.067) | −0.141 `[−0.203; −0.104]` | `2.29e-10` |
| `P1SC_H3K27ac` | 0.000 (0.110) | **0.122** (0.203) | 0.000 (0.029) | −0.122 `[−0.143; −0.063]` | `1.59e-17` |
| `P1HC_H3K27ac` | 0.000 (0.122) | 0.013 (0.117) | 0.000 (0.128) | −0.013 `[−0.049; +0.046]` | `9.04e-01` |
| `P1HC_H3K27me3` | 0.000 (0.107) | 0.000 (0.107) | 0.000 (0.071) | 0.000 `[0.000; 0.000]` | `1.39e-02` |
| `P1SC_H3K27me3` | 0.000 (0.026) | 0.000 (0.011) | 0.000 (0.036) | 0.000 `[0.000; 0.000]` | `1.16e-02` |

Contrast ratios:
- `log2((P21cSC_H3K4me1 + 0.01) / (P21uSC_H3K4me1 + 0.01))`: `M_PERSIST` median **`+1.824`** (mean `+2.562`) vs `M_TRANSIENT_GC` **`0.000`** (mean `−0.054`), `p = 2.17e-52`.
- `M_PERSIST` is thus built up *de novo* from P1→P6→P21 (`0.000 → 0.227 → 0.776`) rather than merely being residual neonatal peaks, and at P1 is still H3K27ac-silent in SC (`0.000` vs `0.122`).

---

### 2.3 Independent P1→P8→P21 H3K4me1 (`GSE224563` bigWig & DMR)

**Genome-normalized H3K4me1 CUT&Tag (`bigWig`):**

| Stage / metric | `M_PERSIST` med | `M_TRANSIENT_GC` med | `M_TRANSIENT_ALL` med | `RANDOM_GC` med | `p` (`P` vs `TG`) |
|---|---:|---:|---:|---:|---:|
| `P1SC` | 2.541 | 6.930 | 5.247 | 0.579 | `2.00e-45` |
| `P8SC` | 5.654 | 6.143 | 4.839 | 0.572 | `7.65e-04` |
| **`P21SC`** | **7.659** | 3.780 | 2.859 | 0.298 | **`5.28e-07`** |
| `P1HC` | 0.748 | 1.328 | 0.832 | 0.155 | `4.25e-08` |
| **`log2(P21SC / P1SC)`** | **`+1.0262`** | **−0.6423** | −0.7137 | −0.6833 | **`3.19e-52`** (95% CI diff `[+1.447; +1.906]`) |
| `log2(P8SC / P1SC)` | **+0.6209** | −0.1689 | — | — | `9.97e-41` |

**Overlap with Nguyen et al. DMR (`GSE224563_dmr`):**

| DMR set | `M_PERSIST` (n=591) | `M_TRANSIENT_GC` (n=590) | `RANDOM_GC` (n=591) | `OR` vs `TG` (`p`) | `OR` vs `RANDOM_GC` (`p`) |
|---|---:|---:|---:|---|---|
| **`DMR_de_novo_SC-specific`** | **1.18% (7)** | 0.34% (2) | 0.17% (1) | **3.52** (`8.94e-02`) | **7.07** (`3.47e-02`) |
| `DMR_de_novo_HC-specific` | 0.34% (2) | 0.00% (0) | 0.68% (4) | `inf` (`2.50e-01`) | 0.50 (`8.91e-01`) |
| `DMR_de_novo_common` | 2.03% (12) | 1.69% (10) | 1.02% (6) | 1.20 (`4.17e-01`) | 2.02 (`1.17e-01`) |
| `DMR_pre-established` | 0.17% (1) | 0.51% (3) | 0.00% (0) | 0.33 (`9.38e-01`) | `inf` (`5.00e-01`) |

**Interpretation of `B2_NGUYEN_RETENTION` (FAIL):** Continuous `bigWig` validation in a completely independent study strongly replicates `M_PERSIST` (`P1SC 2.54 → P8SC 5.65 → P21SC 7.66`, `log2(P21SC/P1SC) = +1.026` vs `−0.642`, `p = 3.19e-52`), confirming that `M_PERSIST` is not a GSE150010 artifact. However, the DMR sub-criterion fails (`p = 0.0894 > 0.01` at `7` vs `2` hits), so `B2_NGUYEN_RETENTION` remains **FAIL** according to the pre-registration.

---

### 2.4 Nearest Genes (`M_PERSIST` vs `M_TRANSIENT_GC`)

- **`M_PERSIST`** (`591` windows, `539` unique nearest genes): median distance from window midpoint to nearest RefSeq TSS **`23,028 bp`** (`tss_mid_dist`, IQR `9,576 – 53,564 bp`; edge distance `tss_edge_dist` median `22,528 bp`). Most frequent genes: `Cldn14` (4), `Il1b` (4), `Sipa1l1` (3), `Kalrn` (3), `Mxi1` (3), `Rell1` (3), `Gm19345` (3), `Mtus1` (3), followed by e.g. `Erbb2` (2), `Ebf1` (2), `Btg1` (2), `Enah` (2), `Adcy10` (2). (`Cldn14` encodes a tight-junction protein in organ of Corti supporting cells and `Erbb2` is a classic supporting-cell receptor.)
- **`M_TRANSIENT_GC`** (`590` windows, `398` unique genes): median distance to midpoint **`49,848 bp`** (`tss_mid_dist`, IQR `17,787 – 114,704 bp`; `tss_edge_dist` median `49,348 bp`), top genes `Tram2` (9), `Kcnq5` (8), `Rp1` (7), `Xkr4` (6), `Sox17` (5), `St18` (5), `Myo1b` (5), `Col9a1` (5), `Prex2` (5), `Eya1` (5).
- **`M_TRANSIENT_ALL`** (`10,703` windows, `4,795` unique genes): median distance to midpoint **`62,463 bp`** (`tss_mid_dist`; `tss_edge_dist` median `61,963 bp`), top genes `Tenm3` (19), `Robo2` (16), `Map3k7` (16), `Nrxn1` (15), `Ptprd` (15), `Jag1` (14).

---

## Decision Log

1. **Git ordering and zero leakage were strictly followed:** `docs/ap3_v3_audit_prereg.md` was committed in `4114308` prior to code/tests (`0076465`), followed by a one-time bug fix for a missing `gc_core` column in the random control DataFrame (`4952ee4`) before the production run (`2026-12-02T01:27:35+00:00`). No criteria or thresholds were modified after execution.
2. **Consequences for AP3 generation:**
   - **The SOX2 ceiling D9a (`0.80 × max`) must be supplemented with sub-threshold control down to `0.65 × max`** (or direct measurement of `dSOX_65`), because otherwise the optimizer smuggles in degenerate `[0.65, 0.80)` SOX2 sites accounting for **`78%`** of residual `A1`.
   - **AP3 v3's candidates cannot be assumed to be active in mature cochlear supporting cells (`P21cSC`)**: `100%` of wet-lab candidates have `P21cSC < P21uSC`, and furthermore the current `SmallCNN` oracle underpredicts `P21cSC` even on genuine `M_PERSIST` enhancers (`0.120` vs `0.378` for `K_slump_300`). A new model/training or improved representation for `P21cSC` is needed before `P21cSC`-selective design can be driven.
   - **Biological lead for mature cochlear supporting-cell design:** Natural `M_PERSIST` enhancers (`591` windows on `train`, confirmed by increasing `H3K4me1` P1→P8→P21 in Nguyen et al. `p = 3.19e-52`) have **lower** SOX2 density than transient neonatal elements and are instead strongly enriched for **`AGGTCA`** (nuclear receptors, `OR = 2.39`) and **AP-1 (`GACTCA`/`AGTCAC`)**.
