# Phase 2 Synthesis: Replicate Stability, AP3 v3 Audit, and Mature Cochlear Enhancer Grammar

**Date:** 2026-12-02  
**Branch:** `develop` (after merge of `swarm/replikat`, `swarm/mogen-orakel`, and `swarm/motiv-audit`)  
**Genome build:** `mm10` (`contains_alphagenome_output: false` in all reports)  
**Summary status:** The ground truth is stable (**`GO`**), AP3 v3's candidates show a sharp `P21cSC` drop and sub-threshold SOX2 smuggling, natural persistent mature cochlear supporting-cell enhancers (`M_PERSIST`) carry a distinct nuclear-receptor/AP-1 grammar (`AGGTCA`/`GACTCA`) with depleted `SOX2`, and the current `SmallCNN` oracle fails the pre-registered mature oracle criterion **`M1_HC` (`NO-GO`)**. No `ap3-mogen` generator has therefore been run.

---

## 1. Replicate check (`GO` — ground truth is stable, `idr 2.0.3` inapplicable)

**Sources:** [`docs/idr_prereg.md`](idr_prereg.md) (`21fe3f7`), [`docs/idr_resultat.md`](idr_resultat.md) (`73d229c`), [`results/replikat_idr_20261202-022408.json`](../results/replikat_idr_20261202-022408.json).

Self-audit item 2 tested whether the large peak-count differences between replicates in `GSE150010` (`P1SC`: `174,997` vs `141,370`; `P1HC`: `112,658` vs `419,011`) rendered Plan B's ground truth unstable.

- **Tool validation and tie lattice (`V1`/`V2` FAIL):** `idr` 2.0.3 failed in `V1` (continuous, `gap = 1.0`: `recall = 0.5296`, `precision = 0.9481`) and in `V2` (58 quantiles, `min(recall, precision) = 0.5564 < 0.70`). Diagnostics showed that the tool works on continuous data (`recall = 0.9224` at `gap = 2.0`, `0.9898` at `gap = 3.0`), but collapses to `recall = 0.4932–0.5120` when data is placed on `GSM4519350`'s actual quantized lattice where `48.6%` of peaks share the exact same `signalValue`. Per the pre-registration, `idr` 2.0.3 is therefore inapplicable to `GSE150010`, and evaluation proceeded via interval and consensus metrics `I0–I4`.
- **Replicate overlap (`I1` PASS):** All four populations overlap between replicates `11.78×–26.86×` more often than within-chromosome random with preserved length distribution (`P1SC: 13.80×` [`0.6544` vs `0.0481` max], `P1HC: 11.78×` [`0.6800` vs `0.0591`], `P21cSC: 26.86×` [`0.4454` vs `0.0174`], `P21uSC: 13.31×` [`0.5464` vs `0.0418`]).
- **Single-replicate support and test outcomes (`I2`, `I0`, `I3a`, `I3b` PASS):** Across `505,637` consensus windows (`samstämmighet = 1.000000`), `54.95%–78.04%` of supported windows lack a peak call in the second replicate. Despite this, the model's correlation improves when single-replicate windows are filtered out:

| Set (`log2(P1SC / P1HC)`, `chr6`/`chr18`) | n | `modell` `ρ` | `naiv` `ρ` | `GC` `ρ` | Paired difference (`modell − naiv`) `[95% CI]` |
|---|---:|---:|---:|---:|---|
| `T0_publicerat` (`I0` PASS) | 37,210 | **+0.4084** | +0.3345 | +0.0696 | +0.0739 `[+0.0648; +0.0824]` |
| `T1_reproducerbar` (`I3a`/`I3b` PASS) | 11,118 | **+0.5137** | −0.1348 | −0.2803 | **+0.6485** `[+0.6284; +0.6685]` |
| `T2_strikt` (`I3a`/`I3b` PASS) | 7,086 | **+0.5449** | −0.1947 | −0.3161 | **+0.7396** `[+0.7152; +0.7637]` |
| `I4_komplement` *(diagnostic)* | 30,124 | +0.3143 | +0.2788 | +0.0649 | +0.0355 `[+0.0263; +0.0447]` |

**Conclusion:** The single-replicate windows in `T0` dilute the cell-type signal rather than carry it; the high naive baseline (`+0.3345`) comes from the complement, whereas the naive baseline collapses (`−0.1348` / `−0.1947`) on reproducible peaks. The same pattern appears in the unthresholded diagnostic `I5_diagnos_p21` for `log2(P21cSC / P1HC)` (`T0 +0.2182` → `T2_strikt +0.4885`) and `log2(P21cSC / P21uSC)` (`T0 +0.2141` → `T2_strikt +0.4509`). Item 2 is closed as **`GO`**, while item 1 (peak calls instead of raw bigWig/FASTQ) and item 6 (random-region arm degradation) remain.

---

## 2. Audit of AP3 v3: `P21cSC` collapse and sub-threshold SOX2 smuggling

**Sources:** [`docs/ap3_v3_audit_prereg.md`](ap3_v3_audit_prereg.md) (`4114308`), [`docs/ap3_v3_audit_resultat.md`](ap3_v3_audit_resultat.md) (`4952ee4`), [`results/ap3_v3_audit_20261202-022735.json`](../results/ap3_v3_audit_20261202-022735.json).

The audit evaluated the `285` approved AP3 v3 candidates and the wet-lab shortlist `urval_30` embedded in the locked `chr19` flank (`cuda`, `batch = 512`):

1. **`P21cSC` collapse (`A1_P21_KOLLAPS` FAIL):**
   - In `urval_30`, **100.0%** (`30/30`, binomial `p = 9.31e-10`) have lower `P21cSC` (`median 0.111`) than `P21uSC` (`median 0.265`, `log2(P21cSC/P21uSC) = −1.125`), a 26-fold drop from `P1SC` (`2.896`). In `godkanda_285`, `P21cSC < P21uSC` holds for **97.2%** (`277/285`, `P21cSC` median `0.083` vs `P21uSC` `0.223`).
   - Against the natural mature median (`M_PERSIST_300bp`, central 300 bp of `591` distal `M_PERSIST` windows on `train`, `P21cSC = 0.1203`), however, the pre-registered `A1` criterion formally fails on `urval_30`: **56.7%** (`17/30`, `p = 0.292`) lie below `0.1203` (whereas `godkanda_285` lies significantly below: **66.0%**, `188/285`, `p = 3.82e-08`).
   - **Critical oracle observation:** Even natural `M_PERSIST_300bp` cores only reach `P21cSC = 0.120`, which is *lower* than GC-matched random sequences `K_slump_300` (`0.378`, where `P1HC` is also high: `0.947`).
2. **Sub-threshold SOX2 smuggling (`A2_SOX_SMUGGLING` PASS):**
   - When D9a capped the number of `SOX2_MA0143.5` hits at `≥ 0.80 × max` (`h80 ∈ {1, 2, 3}`), the optimizer instead accumulated extra hits in the `[0.65; 0.80) × max` band: in `godkanda_285` vs natural `klass2` across `h80` strata, the Cochran-Mantel-Haenszel test yielded **`OR = 2.43`** (`χ² = 9.16`, `p = 2.47e-03`; `urval_30` CMH `OR = 3.60`, `p = 3.07e-03`; in stratum `h80 = 1`, `75.0%` of candidates carry sub-hits vs `34.7%` in `klass2`, `OR = 5.64`).
   - Causal ablation of `[0.65; 0.80) × max` on top of `≥ 0.80` ablation shows that these smuggled sites drive most of the remaining selectivity: among the `110` candidates in `godkanda_285` carrying sub-hits, **`78.3%`** of remaining `A1` drops (median drop `d_rest_A1 = +1.1175` vs length-matched random control `+0.2588`; paired difference `+1.0101` `[+0.8402; +1.1901]`, Wilcoxon `p = 1.54e-16`; in `urval_30`, `n = 16`, `70.5%` drops, `p = 1.10e-03`).

**Consequence:** Every future motif cap (equivalent to D9a) must monitor or include hits down to at least `0.65 × max` (or directly cap `dSOX_65`), and AP3 v3 candidates cannot be assumed to have activity in mature cochlear supporting cells.

---

## 3. Cis-grammar and epigenetics of persistent mature cochlear enhancers

**Sources:** [`docs/ap3_v3_audit_resultat.md`](ap3_v3_audit_resultat.md), [`results/ap3_v3_audit_20261202-022735.json`](../results/ap3_v3_audit_20261202-022735.json).

To map what actually characterizes enhancers that remain open or are established in mature `P21cSC`, only the `train` split of `data/processed/peak_matrix_v2.parquet` (`430,607` windows across 16 chromosomes; `0` windows from `chr6`, `chr18`, `chr9`, `chr13`) was analyzed. After distal filtering (`> 2 kb` from all RefSeq TSSs), `M_PERSIST` (`n = 591`, `GC_full = 0.459`) was compared against 1:1 GC-matched neonatal `M_TRANSIENT_GC` (`n = 590`, `GC_full = 0.459`; the full `M_TRANSIENT` set of `10,703` windows is substantially more AT-rich at `GC = 0.428`) and distal `RANDOM_GC` (`n = 591`).

- **Motif shift from SOX2 to nuclear receptors and AP-1 (`B1_MOTIV_SIGNATUR` PASS):**
  - Among `2,080` canonical 6-mers in the 300 bp core, **`9`** reach BH-FDR `< 0.05` (and `7` in 1,000 bp), all directionally consistent against `RANDOM_GC`. The top motif is **`AGGTCA`** (`27.2%` vs `13.6%`, **`OR = 2.39`**, `Fisher p = 5.92e-09`, `FDR = 1.23e-05`, `perm_p = 0.001`; nuclear-receptor half-site for ESRRB/NR2F/ROR/THRB), followed by AP-1 motifs **`GACTCA`** (`23.0%` vs `12.5%`, `OR = 2.08`, `FDR = 3.15e-03`) and **`AGTCAC`** (`24.5%` vs `14.9%`, `OR = 1.85`, `FDR = 1.37e-02`).
  - Conversely, **`SOX2_MA0143.5`** is significantly **depleted** in `M_PERSIST` relative to `M_TRANSIENT_GC` (`32.5%` vs `43.4%`, **`OR = 0.63`**, `FDR = 1.11e-03` at `0.65 × max`; `15.1%` vs `21.4%`, `OR = 0.65`, `FDR = 4.75e-02` at `0.80 × max`), as are SOX-flank/polypyrimidine 6-mers `CCTTTC` (`OR = 0.55`) and `CTTTCA` (`OR = 0.56`).
- **De novo establishment and strong H3K4me1 retention in an independent study (`B2_NGUYEN_RETENTION` FAIL on the DMR sub-criterion):**
  - In `GSE150010_histones`, `H3K4me1` in `M_PERSIST` grows from P1 (`0.000`) → P6 (`0.227`) → P21cSC (`0.776`), vs falling signal in `M_TRANSIENT_GC` (`0.661 → 0.414 → 0.125`; `P21cSC` `p = 8.20e-27`), and is silent in `P1SC_H3K27ac` (`0.000` vs `0.122`, `p = 1.59e-17`).
  - In independent CUT&Tag (`GSE224563`, Nguyen et al., genome-normalized `bigWig`), `M_PERSIST` replicates with strongly increasing `H3K4me1` (`P1SC 2.541 → P8SC 5.654 → P21SC 7.659`) while `M_TRANSIENT_GC` loses signal (`6.930 → 6.143 → 3.780`). The contrast `log2(P21SC / P1SC)` is **`+1.0262`** vs **`−0.6423`** (**`p = 3.19e-52`**, 95% CI for difference `[+1.447; +1.906]`).
  - Despite this strong continuous replication, the pre-registered `B2` criterion fails because it required `p < 0.01` also in the authors' discrete DMR lists: `DMR_de_novo_SC-specific` gives `7/591` (`1.18%`) vs `2/590` (`0.34%`), `OR = 3.52`, `p = 0.0894 > 0.01` (and `DMR_pre-established` `1/591` vs `3/590`, `p = 0.938`).
- **Nearest genes:** `M_PERSIST` (`539` unique nearest genes, median TSS distance `23,028 bp` vs `49,848 bp` in `M_TRANSIENT_GC`) is topped by e.g. `Cldn14` (4 hits, tight-junction protein in organ of Corti supporting cells) and `Erbb2` (2).

---

## 4. Stage-gate outcome on `mogen-orakel`: **`NO-GO`** and path forward

**Sources:** [`docs/mogen_orakel_prereg.md`](mogen_orakel_prereg.md) (`fc7884d`), [`docs/mogen_orakel_resultat.md`](mogen_orakel_resultat.md) (`e7c6c36`), [`results/mogen_orakel_20261202-022712.json`](../results/mogen_orakel_20261202-022712.json), [`docs/experiment_som_saknas.md`](experiment_som_saknas.md).

Evaluation of the frozen `SmallCNN` oracle (`results/planb/model_best.pt`) on held-out `chr6` and `chr18` (`N = 2000` paired bootstrap, random windows normalized against `505,637` consensus windows) yielded:

| Criterion | Test set | Measured outcome | Requirement | Status |
|---|---|---|---|---|
| `M0` | `T0` (`log2(P1SC/P1HC)`, `n = 37,210`) | `ρ = +0.4084` | `+0.4084 ± 0.002` | **PASS** |
| **`M1_HC`** | `K_HC` (`log2(P21cSC/P1HC)`) | **Arm A `ρ = +0.2182`** (`n = 33,211`), **Arm B `ρ = +0.1576`** (`n = 3,690`); beats naive (`+0.2205` / `+0.1353`) | Arm A `ρ ≥ 0.30` & `> naive` in A and B | **FAIL** |
| `M2_NEONATAL_SEP` | Paired `> neonatal` (`P1SC/P1HC`) | `K_HC +0.1799`, `K_UTR +0.3125` | Excludes 0 (+) | **PASS** |
| `M3_UTR` | `K_UTR` (`log2(P21cSC/P21uSC)`) | Arm A `ρ = +0.2141` (`n = 21,558`), Arm B `+0.1478`; beats naive (`+0.1995`) & neonatal (`+0.3125`) | Arm A `ρ ≥ 0.20` & `> naive, neonatal` | **PASS** |
| `M4_EXT` *(sec.)* | `M_EXT` (`GSE224563` H3K4me1, `n = 39,054`) | `ρ = +0.1766`; `> naive` (`+0.3134`) & `> GC` (`+0.3209`), but only `+0.0155` over neonatal & `+0.0082` over `P21uSC` | `ρ > 0.15` & `> naive, GC` | **PASS** |

**Why no `ap3-mogen` generator was run:** Under Rule 1 (`AGENTS.md` / `CLAUDE.md`), a strict stage-gate governs: without an approved oracle on `M1_HC`, we lack a sufficiently strong and specific predictor of mature cochlear supporting-cell accessibility. The audit further confirms that the current oracle in `300 bp + fixed neutral flank` scores natural `M_PERSIST_300bp` cores (`P21cSC = 0.120`) lower than GC-matched random sequences (`0.378`), while `M_EXT` shows its `GSE224563` correlation barely separates `P21cSC` from `P1SC` (`+0.0155`) or `P21uSC` (`+0.0082`).

**Scientific path forward:**
1. **Primary experimental gap ([`docs/experiment_som_saknas.md`](experiment_som_saknas.md)):** `H3K27ac` (and if possible ATAC) as continuous `bigWig`/BAM on sorted cochlear supporting cells at P1, P6, and P21 with `≥ 3` replicates to distinguish active enhancer remodeling from broader H3K4me1 retention and provide quantitative ground truth without peak-caller artifacts.
2. **Dedicated training and 300 bp embedding for `P21cSC`:** `P21cSC` has the lowest consensus signal in `GSE150010` (`0.65–0.76` vs `1.58–3.01` in `P1SC`) and requires weighted/balanced training or a 300 bp-adapted architecture that does not collapse `P21cSC` below random sequences, calibrated directly against the `M_PERSIST` motifs (`AGGTCA`, AP-1) on `train`.
3. **Stricter motif control in future design:** Combine `AGGTCA`/AP-1 positive steering with a sub-threshold-proof SOX2 cap down to `0.65 × max` so that `78%` of the effect is not smuggled back in via degenerate motif hits.
