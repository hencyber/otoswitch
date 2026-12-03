# Results: Native 300 bp Replicate-Clean Ensemble Oracle (`orakel_300`, `O1–O4`)

**Pre-registration:** [`docs/orakel_300_prereg.md`](orakel_300_prereg.md), commit `b1a71a1` (committed before code and execution).  
**Code & tests:** [`scripts/build_matrix_300.py`](../scripts/build_matrix_300.py), [`scripts/train_orakel_300.py`](../scripts/train_orakel_300.py), [`scripts/eval_orakel_300.py`](../scripts/eval_orakel_300.py), [`tests/test_orakel_300.py`](../tests/test_orakel_300.py) (`882ef32`).  
**Trained weights (Commit 3):** `results/orakel_300/seed{20261122,20261123,20261124}/model_best.pt` (`5d64cbb`).  
**Evaluation report:** [`results/orakel_300_eval_20261202-150245.json`](../results/orakel_300_eval_20261202-150245.json) (`timestamp_utc`: `2026-12-02T14:02:45+00:00`).  
**Genome build:** `mm10` (`contains_alphagenome_output = false`, device `cuda` — NVIDIA GeForce RTX 4070 Laptop GPU).  
**Overall outcome:** **`NO-GO`** (`O2_K_UTR` and `O4_EXT_MOGNAD` **PASS**; **`O1_K_HC_REPRO`** and **`O3_SLUMP_OCH_PERSIST`** **FAIL** under pre-registered thresholds; same positive sign across all 3 seeds).

---

## 1. Matrix and Training (`matrix_300_repro.parquet` + `SmallCNN300`)

- **Matrix (`data/processed/matrix_300_repro.parquet`, sha256 `2d1f4ac2...`):** `249,537` windows of `300 bp` (`209,537` reproducible consensus windows + `40,000` true closed genomic negatives with `0 bp` overlap against all 34 peak/bed files).
  - `train`: `199,956` (`169,956` consensus + `30,000` closed negatives)
  - `val` (`chr9`, `chr13`): `25,363` (`20,363` consensus + `5,000` closed negatives)
  - `test` (`chr6`, `chr18`): `24,218` (`19,218` consensus + `5,000` closed negatives)
- **`train`-exclusive normalization constants:** `P1SC: [9.2659; 4.4889]`, `P1HC: [3.1491; 3.5009]`, `P21cSC: [1.7387; 2.2181]`, `P21uSC: [6.4123; 3.7136]`, `BRAIN_P0_ATAC: [4.3454; 4.7102]`, `BRAIN_P0_H3K27ac: [3.6371; 3.6604]`.
- **`train`-exclusive class weights (50/50 pos vs zero per channel):** `P1SC (1.100 / 1.424)`, `P1HC (1.389 / 1.075)`, `P21cSC (2.594 / 0.729)`, `P21uSC (1.317 / 1.019)`, `BRAIN_P0_ATAC (1.490 / 0.858)`, `BRAIN_P0_H3K27ac (1.765 / 0.715)`.
- **Training history (`874,182` parameters, 15 epochs, `batch_size = 256`, RAM pre-encoding + GPU augmentation):**

| Seed | RAM encoding (s) | Best epoch | Best `val_loss` | Mean time/epoch (s) | Total training time (s) |
|---|---:|---:|---:|---:|---:|
| `20261122` | 7.062 | 11 | 0.27213 | 28.629 | 429.437 |
| `20261123` | 7.165 | 10 | 0.27174 | 29.093 | 436.396 |
| `20261124` | 5.146 | 8 | 0.27263 | 37.738 | 566.068 |

---

## 2. Diagnostics (`T0_300`) and Main Results `O1`, `O2`, `O4` (Ensemble & Individual Seeds)

All tests run on held-out `chr6` and `chr18` (`N_boot = 2000`, `seed = 20261122`).

### 2.1 Diagnostic `T0_300` (`log2(P1SC / P1HC)`)

| Model | `T0_300_raw` (`n = 16,229`) | `T0_300_repro` (`n = 9,384`) |
|---|---:|---:|
| **3-seed ensemble** | **+0.5208** | **+0.6089** |
| `seed20261122` | +0.5011 | +0.5876 |
| `seed20261123` | +0.4968 | +0.5830 |
| `seed20261124` | +0.5035 | +0.5941 |

### 2.2 `O1_K_HC_REPRO` (`log2(P21cSC / P1HC)`) — **FAIL**

| Arm (Ensemble) | n | `modell` `ρ` [95% CI] | `naiv` | `GC` | `fel kontrast (P21uSC/P1HC)` | `neonatal (P1SC/P1HC)` | `permuterad` |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Arm A (repro)** | 6,513 | **+0.4500** [+0.4288; +0.4704] | +0.2585 | +0.2134 | +0.3202 | +0.1561 | −0.0097 |
| **Arm B_300 (repro)** | 263 | **+0.2849** [+0.1724; +0.3962] | +0.2039 | +0.1333 | +0.2054 | +0.1170 | +0.1021 |
| **Arm B_300_raw** *(diagnostic)* | 1,738 | **+0.1374** [+0.0927; +0.1835] | −0.0029 | −0.0143 | +0.1209 | +0.0530 | −0.0175 |

| Paired difference (`modell − kontroll`) on `O1` (Ensemble) | Arm A Δρ [95% CI] | >0 | Arm B_300 Δρ [95% CI] | >0 | Arm B_300_raw Δρ [95% CI] | >0 |
|---|---:|---|---:|---|---:|---|
| vs `naiv` | **+0.1915** [+0.1647; +0.2193] | **yes** | +0.0810 **[−0.0798; +0.2470]** | **NO** | **+0.1403** [+0.0700; +0.2065] | **yes** |
| vs `GC` | **+0.2366** [+0.2088; +0.2649] | **yes** | +0.1516 [−0.0209; +0.3195] | no | **+0.1516** [+0.0827; +0.2201] | **yes** |
| vs `fel kontrast` | **+0.1298** [+0.1121; +0.1468] | **yes** | **+0.0795** [+0.0004; +0.1553] | **yes** | +0.0164 [−0.0129; +0.0455] | no |
| vs `neonatal` | **+0.2939** [+0.2691; +0.3197] | **yes** | **+0.1679** [+0.0448; +0.2932] | **yes** | **+0.0844** [+0.0357; +0.1325] | **yes** |

*Reason for `O1` FAIL:* Arm A exceeds `ρ ≥ 0.35` by a wide margin (`+0.4500`, more than double the old `SmallCNN`'s `+0.2182`) and beats all four controls. In `Arm B_300`, however, only `263` of `20,000` random 300 bp windows landed in a reproducibly open state in at least one population, resulting in a wide confidence interval against `naiv` (`[−0.0798; +0.2470]`). On the larger diagnostic `Arm B_300_raw` (`n = 1,738`), the margin against both `naiv` (`+0.1403`) and `neonatal` (`+0.0844`) positively excludes zero.

### 2.3 `O2_K_UTR` (`log2(P21cSC / P21uSC)`, Arm A, `n = 6,555`) — **PASS**

| Arm (Ensemble) | `ρ` [95% CI] | Paired difference (`modell − kontroll`) [95% CI] | Excludes 0 (+) |
|---|---:|---:|---|
| `modell` | **+0.4755** [+0.4564; +0.4946] | — | — |
| `kontroll_naiv` | +0.4245 [+0.4056; +0.4436] | **+0.0510** [+0.0349; +0.0681] | **yes** |
| `kontroll_gc` | +0.3605 [+0.3381; +0.3822] | **+0.1150** [+0.0943; +0.1364] | **yes** |
| `kontroll_fel_kontrast` | −0.4755 [−0.4946; −0.4564] | **+0.9511** [+0.9129; +0.9893] | **yes** |
| `kontroll_neonatal` | −0.2603 [−0.2841; −0.2356] | **+0.7358** [+0.6977; +0.7724] | **yes** |
| `kontroll_permuterad` | +0.0063 | — | — |

### 2.4 `O4_EXT_MOGNAD` (`GSE224563` H3K4me1 `bigWig` `±500 bp`, `n = 9,722`) — **PASS**

| Arm (Ensemble) | `ρ` [95% CI] | Paired difference (`modell − kontroll`) [95% CI] | Excludes 0 (+) |
|---|---:|---:|---|
| `modell` (`P21cSC / P1SC`) | **+0.1733** [+0.1539; +0.1919] | — | — |
| `kontroll_naiv` | +0.1196 [+0.1001; +0.1383] | **+0.0537** [+0.0362; +0.0720] | **yes** |
| `kontroll_gc` | +0.0643 [+0.0452; +0.0850] | **+0.1090** [+0.0905; +0.1265] | **yes** |
| `kontroll_neonatal` (`P1SC/P1HC`) | −0.0783 [−0.0990; −0.0586] | **+0.2516** [+0.2168; +0.2883] | **yes** |
| `kontroll_fel_kontrast` (`P21uSC/P1SC`) | +0.1776 [+0.1587; +0.1978] | −0.0043 [−0.0136; +0.0050] | no *(not thresholded in O4)* |
| `kontroll_permuterad` | −0.0102 | — | — |

---

## 3. `O3_SLUMP_OCH_PERSIST` (`chr6`/`chr18`) — **FAIL**

Selection tier: primary thresholds met (`M_PERSIST_TEST`: `n = 46` at `P21cSC > 2.0`; `K_slump_300`: `n = 230`, `5:1` GC-matched; `K_blandad_300`: `n = 230`, `5:1` exact Altschul-Erickson; `M_TRANSIENT_TEST`: `n = 44`, `1:1` GC-matched; `BRAIN_open`: `n = 3,769`).

| Subtest (Ensemble) | Metric | Outcome [95% CI] | Pre-registered requirement | Status |
|---|---|---|---|---|
| 1a. `vs_K_slump_300` (`pred_P21cSC`) | AUROC | **0.7474** [0.6822; 0.8107] | `≥ 0.85` | **FAIL** |
| 1b. `vs_K_slump_300` (`pred_P21cSC`) | Median ratio | **3.1068×** (`0.4447` vs `0.1432`) | `> 2.0×` | **PASS** |
| 2. `vs_K_blandad_300` (`pred_P21cSC`) | AUROC | **0.8250** [0.7554; 0.8831] (`median_blandad = 0.1147`) | `≥ 0.80` | **PASS** |
| 3. `vs_M_TRANSIENT_TEST` (`P21cSC/P1SC`) | AUROC | **0.7347** [0.6294; 0.8384] | `≥ 0.65` & `CI_lo > 0.55` | **PASS** |
| 4. `vs_BRAIN_open` (`P21cSC/BRAIN_P0_ATAC`) | AUROC | **0.6343** [0.5442; 0.7232] | `≥ 0.70` | **FAIL** |

---

## 4. Comparison of Individual Seeds Against the 3-Seed Ensemble

| Metric | `seed20261122` | `seed20261123` | `seed20261124` | **3-seed ensemble** |
|---|---:|---:|---:|---:|
| `O1` Arm A `ρ` (`P21cSC/P1HC`) | +0.4207 | +0.4362 | +0.4270 | **+0.4500** |
| `O1` Arm B_300 `ρ` (`n = 263`) | +0.2602 | +0.2990 | +0.2656 | **+0.2849** |
| `O1` Arm B_300 Δ`naiv` | +0.0703 (CI < 0) | +0.0911 (CI < 0) | +0.0698 (CI < 0) | +0.0810 (CI < 0) |
| `O2` Arm A `ρ` (`P21cSC/P21uSC`) | +0.4606 | +0.4612 | +0.4614 | **+0.4755** |
| `O3.1` AUROC `vs_K_slump_300` | 0.7612 | 0.7327 | 0.7115 | 0.7474 |
| `O3.1` Median ratio `vs_K_slump_300` | 2.9569× | 2.6668× | 2.9235× | **3.1068×** |
| `O3.2` AUROC `vs_K_blandad_300` | 0.8012 | 0.8251 | 0.7857 | **0.8250** |
| `O3.3` AUROC `vs_M_TRANSIENT` | 0.7115 | 0.7530 | 0.7045 | 0.7347 |
| `O3.4` AUROC `vs_BRAIN_open` | 0.6379 | 0.6428 | 0.6070 | 0.6343 |
| `O4_EXT_MOGNAD` `ρ` (`n = 9,722`) | +0.1724 | +0.1637 | +0.1578 | **+0.1733** |
| `same_sign` | `True` | `True` | `True` | `True` |

---

## 5. Stage-Gate `O1–O4` Summary and Scientific Interpretation

| Criterion | Pre-registered requirement (`b1a71a1`) | Measured outcome (Ensemble) | Status |
|---|---|---|---|
| **`O1_K_HC_REPRO`** | Arm A `ρ ≥ 0.35` & >4 controls; Arm B_300 > naive, neonatal | Arm A `ρ = +0.4500` (all >0), but Arm B_300 `Δnaiv = +0.0810` `[−0.0798; +0.2470]` | **FAIL** |
| **`O2_K_UTR`** | Arm A `ρ ≥ 0.25` & >4 controls | `ρ = +0.4755`, all 4 controls exclude 0 (+) | **PASS** |
| **`O3_SLUMP_OCH_PERSIST`** | `slump ≥ 0.85` & `>2×`, `blandad ≥ 0.80`, `trans ≥ 0.65` (CI>0.55), `brain ≥ 0.70` | `slump 0.7474` (`3.11×`), `blandad 0.8250`, `trans 0.7347`, `brain 0.6343` | **FAIL** |
| **`O4_EXT_MOGNAD`** | `ρ ≥ 0.15` & > naive, GC, neonatal | `ρ = +0.1733`, vs naive `+0.0537`, GC `+0.1090`, neonatal `+0.2516` | **PASS** |

1. **Clear progress from addressing the four root causes, but insufficient for `GO`:**
   - 300 bp focusing, replicate masking, closed genomic negatives, and inverse-prevalence weighting raised `O1` Arm A from `+0.2182` to **`+0.4500`**, `O2` (`K_UTR`) from `+0.2141` to **`+0.4755`**, reversed the collapse against random sequences into a **`3.11×`** median advantage (`0.4447` vs `0.1432`), achieved strong discrimination against dinucleotide-shuffled DNA (`AUROC = 0.8250`) and GC-matched `M_TRANSIENT_TEST` (`AUROC = 0.7347`), and lifted the margin over neonatal `P1SC/P1HC` on `GSE224563` H3K4me1 from `+0.0155` to **`+0.2516`**.
2. **Remaining weaknesses triggering `NO-GO`:**
   - **`O3.1` & `O3.4`:** The model retains overlap between distal `M_PERSIST_TEST` and a tail of closed GC-matched regions (`AUROC = 0.7474 < 0.85`) as well as weak separation from brain-open test regions (`AUROC = 0.6343 < 0.70`).
   - **`O1` Arm B_300:** Only `263` of `20,000` random 300 bp windows received reproducible signal in both replicates, causing `Arm B_300` to lose statistical power against `naiv` (`95% CI [−0.0798; +0.2470]`), even though the larger raw `Arm B_300_raw` (`n = 1,738`) beat `naiv` (`+0.1403`).
   - In `O4`, `P21cSC/P1SC` (`+0.1733`) essentially matches utricular maturation `P21uSC/P1SC` (`+0.1776`), confirming that the `GSE224563` H3K4me1 axis largely carries shared P1→P21 supporting-cell maturation rather than pure cochlea-unique `H3K4me1` difference.

---

## Decision Log

- **2026-12-02 (Commit 1, `b1a71a1`):** Pre-registered `docs/orakel_300_prereg.md` before code and training.
- **2026-12-02 (Commit 2, `882ef32`):** Implemented `build_matrix_300.py`, `train_orakel_300.py`, `eval_orakel_300.py`, and `tests/test_orakel_300.py`; `--dry-run`, `ruff check`, and `pytest` green.
- **2026-12-02 (Commit 3, `5d64cbb`):** Built `matrix_300_repro.parquet` (`249,537` windows) and trained 3 seeds (`20261122`, `20261123`, `20261124`) on RTX 4070 without touching `test`.
- **2026-12-02 (Commit 4):** Evaluated `chr6`/`chr18` (`orakel_300_eval_20261202-150245.json`). Decision: **`NO-GO`** without post-hoc threshold adjustment. No AP3 design is started on the current model.
