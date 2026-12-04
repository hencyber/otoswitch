# Results: Mapping of Opening Regions in Converting Supporting Cells (`tDC_CompE`)

- **Pre-registration:** `docs/konvertering_oppnar_prereg.md` (commit `d8fc72b`)
- **Code commit at run:** `485e28f` (`scripts/konvertering_oppnar.py`)
- **JSON report:** `results/konvertering_oppnar_20261203-172355.json`
- **Region table:** `data/processed/konvertering_regioner.parquet` (`sha256: 3082556e2c00de29cf7fcf36937787df8cfb803ca5c948e2ed896210404ed568`)
- **Genome build:** `mm10` · `contains_alphagenome_output: false` · `chr6_chr18_excluded: true` (`459,255` consensus windows after excluding `46,382` windows on `chr6`/`chr18`)

---

## 1. Summary and Outcomes for `K1–K4`

The pre-registered mapping yields a **sharp and unambiguous negative primary verdict** across all three primary criteria (`K1–K3`) and a **positive biological validation** on the secondary transcriptional criterion (`K4`). The outcome is **identical** in primary mode `max` and secondary mode `alla`:

| Criterion | Role | Outcome (`max`) | Outcome (`alla`) | Decisive metric (`max`) |
|---|---|---|---|---|
| **`K1_OVER_SLUMP`** | Primary | **FAIL** | **FAIL** | `4,705` opening vs. perm `p95 = 3,914.55` (`1.20×`, requires `≥ 2.0×`; `p_emp = 0.00498`, beats drug) |
| **`K2_REPLIKAT`** | Primary | **FAIL** | **FAIL** | `rho = +0.0942` (CI `[+0.0869, +0.1013] > perm p99 = +0.0167`), but `Fisher OR = 1.8245 < 2.0` (`p = 3.56e-90`) |
| **`K3_TRANSIENT_KLASS`** | Primary | **FAIL** | **FAIL** | `tDC_UNIK = 3,534` vs. perm `p95 = 3,301.8` (`1.07×`, `fdr_median = 87.0%`, `fdr_p95 = 93.4%`) |
| **`K4_RNA_KOPPLING`** | Secondary | **PASS** | **PASS** | `OPPNAR_ALLA` RNA `Δmedian` vs. control: `0.0000` vs. `-0.1288`, one-sided MWU `p = 9.48e-12` |

**Main conclusions:**
1. **At `log2 ≥ +1.0`, `tDC_UNIK` is dominated by sampling noise from `139` cells.** Without the cell-label permutation, `3,534` `tDC_UNIK` windows would have looked like a large transient class. The permutation null (`N = 200`, identical cell counts `57 + 82`) produces a median of **`3,076.0`** (`p95 = 3,301.8`, `max = 3,422.0`) false `tDC_UNIK` windows from pure regression to the mean. Roughly **87–93%** of `tDC_UNIK` at `log2 ≥ +1.0` is therefore noise, and only a small excess (~`300–450` windows) is real.
2. **The clearest genuine opening signal in `tDC_CompE` consists of early ATOH1-bound hair-cell activators (`tDC_TILL_HC`), not self-shutting elements.** `tDC_TILL_HC` has `1,171` windows vs. permutation median `589.5` (`p95 = 648.2`, `fdr_median = 50.3%`) and a strong enrichment of ATOH1 CUT&RUN binding (`47.48%` union vs. `5.81%` in matched control, **`OR = 14.66`**, `p = 1.22e-126`; `36.98%` replicate-consistent intersection ATOH1, `OR = 19.62`, `p = 9.42e-108`). Even the small excess in `tDC_UNIK` is ATOH1-enriched (`18.62%` vs. `6.85%`, `OR = 3.11`, `p = 3.12e-51`).
3. **In the extreme tail (`log2 ≥ +2.0`), the signal lies clearly above chance:** `313` windows vs. `perm_median = 102.5`, `perm_p95 = 132.05`, `perm_max = 149.0` (`2.37× p95` in `max`; `285` vs. `perm_p95 = 86.0`, `3.31× p95` in `alla`).

---

## 2. Input Data and Pseudobulk Depth (`GSE310785`, `mm10`)

| Population | Cells | scATAC peak counts (total) | scRNA UMIs (total) |
|---|---:|---:|---:|
| `SC_CompE` | `1,632` | `10,851,733` | `7,213,619` |
| `SC_DMSO` | `881` | `7,519,024` | `4,416,297` |
| `HC_CompE` | `671` | `4,062,162` | `4,243,191` |
| `HC_DMSO` | `238` | `1,492,972` | `1,748,746` |
| `tDC_CompE` | `139` | `889,796` | `567,091` |

Number of valid consensus windows (`tDC_CompE + SC_CompE ≥ 20` raw counts, excluding `chr6`/`chr18`):
- **Primary mode (`max`):** `82,523` of `459,255` windows.
- **Secondary mode (`alla`):** `97,615` of `459,255` windows.

---

## 3. Class Distribution and Cell-Label Permutation (`N = 200`)

### Primary Mode (`max`)

| Region group | Observed | Perm median | Perm p95 | Perm max | `p_emp` | `FDR_median` | `FDR_p95` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `OPPNAR_ALLA` (`d_SC ≥ +1.0`, repl.) | `4,705` | `3,670.0` | `3,914.55` | `4,006` | `0.00498` | `0.7800` | `0.8320` |
| `OPPNAR_LOG2_GE_2` (`d_SC ≥ +2.0`, repl.) | `313` | `102.5` | `132.05` | `149` | `0.00498` | `0.3275` | `0.4219` |
| **`tDC_UNIK`** | `3,534` | `3,076.0` | `3,301.80` | `3,422` | `0.00498` | `0.8704` | `0.9343` |
| **`tDC_TILL_HC`** | `1,171` | `589.5` | `648.20` | `683` | `0.00498` | `0.5034` | `0.5535` |
| **`tDC_STANG`** | `16,090` | `13,273.5` | `14,785.40` | `15,380` | `0.00498` | `0.8250` | `0.9189` |
| `OVRIG` (`tDC_OFORANDRAD` pool) | `61,728` (`21,016`) | — | — | — | — | — | — |

### Secondary Mode (`alla`, Sensitivity Check)

| Region group | Observed | Perm median | Perm p95 | Perm max | `p_emp` | `FDR_median` | `FDR_p95` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `OPPNAR_ALLA` (`d_SC ≥ +1.0`, repl.) | `4,821` | `3,536.0` | `3,870.20` | `3,987` | `0.00498` | `0.7335` | `0.8028` |
| `OPPNAR_LOG2_GE_2` (`d_SC ≥ +2.0`, repl.) | `285` | `62.0` | `86.00` | `103` | `0.00498` | `0.2175` | `0.3018` |
| **`tDC_UNIK`** | `3,574` | `2,989.0` | `3,264.70` | `3,375` | `0.00498` | `0.8363` | `0.9135` |
| **`tDC_TILL_HC`** | `1,247` | `557.0` | `623.00` | `678` | `0.00498` | `0.4467` | `0.4996` |
| **`tDC_STANG`** | `17,290` | `14,110.0` | `15,861.35` | `16,644` | `0.00498` | `0.8161` | `0.9174` |

---

## 4. Replicate Check (`CompE_rep1` vs `CompE_rep2`) and Drug Control (`SC_CompE` vs `SC_DMSO`)

### 4.1 Replicate Check Before Class Filtering

| Mode | `rho_rep` (95% CI) | Perm `p99` (`max`) | `rep1` opens | `rep2` opens | Overlap (Jaccard) | Fisher OR (`p`) |
|---|---|---|---:|---:|---:|---|
| `max` | `+0.0942` (`[+0.0869, +0.1013]`) | `+0.0167` (`+0.0222`) | `10,153` | `9,501` | `1,810` (`0.1014`) | `1.8245` (`3.56e-90`) |
| `alla` | `+0.0992` (`[+0.0924, +0.1053]`) | `+0.0180` (`+0.0217`) | `10,937` | `10,152` | `1,901` (`0.0991`) | `1.9997` (`3.84e-124`) |

Replicate signal is clearly above the permutation null (`p_emp = 0.00498`), but the overlap ratio at `d_SC ≥ +1.0` does not reach the `OR ≥ 2.0` threshold (`1.8245` in `max`, `1.9997` in `alla`).

### 4.2 Drug Control (`SC_CompE` vs `SC_DMSO`, Mode `max`)

| Group | `n` | Median `d_SC` (`tDC/SC_CompE`) | Median `d_HC` (`tDC/HC_CompE`) | Median `d_drug` (`SC_CompE/SC_DMSO`) |
|---|---:|---:|---:|---:|
| `tDC_UNIK` | `3,534` | `+1.3058` | `+1.2686` | `+0.0649` |
| `tDC_TILL_HC` | `1,171` | `+1.2825` | `+0.0747` | `+0.0903` |
| `OPPNAR_ALLA` | `4,705` | `+1.2934` | `+1.0218` | `+0.0679` |
| `tDC_STANG` | `16,090` | `-1.8843` | `-1.6757` | `+0.1680` |
| `tDC_OFORANDRAD_pool` | `21,016` | `+0.0133` | `+0.0778` | `+0.0747` |

The drug effect in non-converting `SC_CompE` is near zero (`+0.0649` to `+0.0903`), confirming that the change in `tDC_CompE` is not a general CompE drug artifact.

---

## 5. Biological Cross-Referencing Against GC- and Baseline-Matched `tDC_OFORANDRAD` (Mode `max`)

Matching quality for `tDC_UNIK`, `tDC_TILL_HC`, and `OPPNAR_ALLA` is tight (GC mean differs by `0.0000`, log2 baseline differs by `0.015–0.019`). For `tDC_STANG` (`n = 16,090` from a pool of `21,016`), matching is looser (`GC 0.4716` vs. `0.4813`, `base 2.5787` vs. `2.7860`) due to group size.

| Cross-reference | `tDC_UNIK` vs. ctrl (`n = 3,534`) | `tDC_TILL_HC` vs. ctrl (`n = 1,171`) | `OPPNAR_ALLA` vs. ctrl (`n = 4,705`) | `tDC_STANG` vs. ctrl (`n = 16,090`) |
|---|---|---|---|---|
| **Class 2 cores** | `2.57%` vs. `2.24%` (`OR 1.16`, `p = 0.39`) | `0.85%` vs. `1.96%` (`OR 0.43`, `p = 0.034`) | `2.15%` vs. `2.17%` (`OR 0.99`, `p = 1.0`) | `3.57%` vs. `3.26%` (`OR 1.10`, `p = 0.13`) |
| **ATOH1 CUT&RUN (union)** | `18.62%` vs. `6.85%` (`OR 3.11`, `p = 3.1e-51`) | **`47.48%` vs. `5.81%` (`OR 14.66`, `p = 1.2e-126`)** | `25.80%` vs. `6.76%` (`OR 4.80`, `p = 2.0e-145`) | `3.73%` vs. `8.71%` (`OR 0.41`, `p = 2.7e-78`) |
| **ATOH1 CUT&RUN (intersection)** | `12.11%` vs. `3.65%` (`OR 3.64`, `p = 2.1e-41`) | **`36.98%` vs. `2.90%` (`OR 19.62`, `p = 9.4e-108`)** | `18.30%` vs. `3.49%` (`OR 6.20`, `p = 3.2e-127`) | `1.78%` vs. `4.50%` (`OR 0.39`, `p = 1.7e-45`) |
| **`BRAIN_P0_ATAC > 0` (exact / overlap)** | `34.0%` / `44.3%` (ctrl `33.8%` / `43.4%`) | `31.8%` / `40.7%` (ctrl `31.0%` / `40.5%`) | `33.5%` / `43.4%` (ctrl `32.7%` / `42.6%`) | `30.1%` / `40.9%` (ctrl `39.2%` / `49.6%`) |
| **`P21cSC` v2 (`> 0`) / `radata` med** | `28.7%` / `18.82` (ctrl `29.8%` / `19.48`) | `24.3%` / `18.01` (ctrl `26.8%` / `18.65`) | `27.6%` / `18.53` (ctrl `29.1%` / `19.33`) | `30.7%` / `18.96` (ctrl `37.6%` / `21.02`) |
| **`P21uSC` v2 med / `radata` med** | `0.88` / `22.93` (ctrl `0.99` / `23.93`) | `0.99` / `24.45` (ctrl `0.88` / `22.66`) | `0.88` / `23.35` (ctrl `0.99` / `23.75`) | `0.99` / `24.08` (ctrl `1.13` / `26.61`) |
| **scRNA `d_SC` (nearest gene ±50 kb)** | `-0.0081` vs. `-0.1175` (`p = 1.41e-5`, `n = 2,315`) | `0.0000` vs. `-0.1067` (`p = 4.60e-10`, `n = 770`) | **`0.0000` vs. `-0.1288` (`p = 9.48e-12`, `n = 3,085`)** | `-0.1812` vs. `-0.1189` (`p = 7.91e-7`, `n = 10,061`) |
| **Spearman `rho(ATAC, RNA)`** | `+0.0281` | `+0.0972` | `+0.0432` | `+0.0078` |

*Note that the control's `rna_d_sc` median sits around `-0.11` to `-0.13` due to a higher zero-expression fraction (dropout) in `139` `tDC_CompE` cells compared to `1,632` `SC_CompE` cells; comparison against the GC- and baseline-matched control neutralizes this depth asymmetry.*

### 5.1 Examples of Top-Ranked Genes (Mode `max`, Linked Within `± 50 kb`)

- **`tDC_TILL_HC` (strongly ATOH1-bound early hair-cell activators):** `Mreg` (`ATAC +3.56`, `RNA +3.03`), `Syt7` (`ATAC +3.04`, `RNA +2.13`), `Rtn4rl2` (`ATAC +2.80`, `RNA +3.70`), `Scn11a` (`ATAC +2.72`, `RNA +2.91`), `Casz1` (`ATAC +2.67`, `RNA +4.49`), `Dpysl4` (`ATAC +2.55`, `RNA +1.47`) — all `15/15` top genes in `tDC_TILL_HC` overlap ATOH1 CUT&RUN!
- **`tDC_UNIK` (excess in the tail, where most are also ATOH1-bound):** `Barhl1` (`ATAC d_SC +2.91`, `d_HC +1.24`, `RNA d_SC +2.14`, `d_HC -3.43`, ATOH1+), `Btbd11` (`ATAC d_SC +2.81`, `d_HC +1.05`, `RNA d_SC +1.95`, `d_HC +0.64`, ATOH1+), `Wnt10a` (`ATAC d_SC +2.81`, `d_HC +1.98`, `RNA d_SC +1.28`, `d_HC +1.47`, ATOH1+). Mode `alla` also shows `Jag2` (`ATAC d_SC +2.89`, `RNA d_SC +3.15`, ATOH1+).
- **`tDC_STANG` (SC identity that closes):** `Otoa` (`ATAC d_SC -4.64`, `RNA d_SC -1.54`, ATOH1-), `Stx6` (`ATAC -4.22`, `RNA -1.01`), `Akap13` (`ATAC -4.26`, `RNA -0.82`).

---

## 6. Remaining Caveats

1. **Neonatal P0 explants, not adult cochlea.** The opening elements in `tDC_CompE` are predominantly closed in adult `P21cSC` (`24–29%` above `0` in `peak_matrix_v2`, lower than matched background).
2. **High false-positive rate at `log2 ≥ +1.0`.** With `139` cells, `tDC_UNIK` at `d_SC ≥ +1.0` is dominated by sampling noise (`FDR_median = 87%`). If the region table `konvertering_regioner.parquet` is used in future hypothesis generation, it should be filtered to the low-FDR tail (`d_SC ≥ +2.0` and/or ATOH1/RNA-supported peaks), not the entire `tDC_UNIK` list.
3. **Consensus windows (`peak_matrix.parquet`, `1,000 bp`).** Completely novel peaks outside the project's `505,637` consensus windows are not visible here.
4. **Brain background:** `~32–44%` of opening windows have measurable `BRAIN_P0_ATAC` signal; any future design must explicitly filter out CNS-active elements.

---

## Decision Log

- **2026-12-03 — Pre-registration locked (`d8fc72b`):** `docs/konvertering_oppnar_prereg.md` committed prior to any run with four criteria (`K1–K4`), `chr6`/`chr18` exclusion (T6), and `N = 200` cell-label permutations.
- **2026-12-03 — Code and hermetic tests locked (`485e28f`):** `scripts/konvertering_oppnar.py` and `tests/test_konvertering_oppnar.py` committed before the live run; `--dry-run`, `ruff`, and the full `pytest` suite passed.
- **2026-12-03 — Live run and design consequence:** `K1_OVER_SLUMP = FAIL`, `K2_REPLIKAT = FAIL`, `K3_TRANSIENT_KLASS = FAIL`, `K4_RNA_KOPPLING = PASS` in both `max` and `alla`. **Decision:** There is *no* robust, low-FDR class of naturally self-shutting `tDC_UNIK` enhancers at `log2 ≥ +1.0` in `GSE310785`; reproducible opening in `tDC_CompE` is driven primarily by early ATOH1-bound hair-cell activators (`tDC_TILL_HC`, `OR = 14.7–19.6` for ATOH1). For a future self-shutting design, this implies that shut-off in hair cells will likely have to be engineered actively (e.g., via GFI1/hair-cell repressor motifs) rather than harvested as a ready-made `tDC_UNIK` class from P0 conversion. `orakel_300` remains `NO-GO`.
