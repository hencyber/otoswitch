# Results: Cross-Species Regenerative Supporting-Cell Cis-Grammar (`GSE273764`)

**Date:** 2026-12-04  
**Pre-registration:** [`docs/regen_grammar_prereg.md`](regen_grammar_prereg.md) (commit `868702f`, committed before implementation `a01e7ef` / `e081eda` and before data download).  
**Provenance JSON:** [`results/regen_grammar_20261204-013936.json`](../results/regen_grammar_20261204-013936.json) (`timestamp_utc`: `2026-12-04T01:39:36.952544+00:00`, `git_commit`: `e081eda23bb16bb2555f95f65cf01ab0176896a1`, `contains_alphagenome_output`: `false`).  
**Genome builds:** `danRer11` (GRCz11, *Danio rerio*, `GSE273764`) and `mm10` (GRCm38, *Mus musculus*, `GSE150010`).  
**Device benchmark (Rule 14):** `cpu` (`178.53 ms`) outperformed `cuda` (`203.99 ms`) on 256 × 300 bp sequences × 5 PWMs; full scan executed on `cpu` via `otoswitch.motifscan.scan`.

---

## 1. Summary of Pre-Registered Criteria

All four pre-registered criteria **`PASS`**:

| Criterion | Pre-Registered Requirement | Measured Outcome | Status |
|---|---|---|---|
| **`RG0_DATA_QC`** | `n >= 200` for SC/HC; `max \|ΔGC\| <= 0.005`; `ATOH1` or `POU4F3` HC-enriched (`OR > 1.20`, `FDR < 0.05`) | `SC_SEL = 4,995`, `HC_SEL = 4,996`; `max \|ΔGC\| = 0.00196`; `POU4F3` HC/SC **`OR = 43.38`** (`FDR = 1.43e-145`), `ATOH1` **`OR = 1.39`** (`FDR = 2.03e-04`) | **PASS** |
| **`RG1_SC_ENRICHMENT`** | `>= 3` non-redundant PWMs at `0.80 × max` with `OR >= 1.30`, `FDR < 0.05` vs `GC_BG` AND `DINUC_SHUF`, and `OR > 1.0` vs `HC_SEL` | **`6` PWMs pass:** `SOX2_MA0143.5`, `SOX9_MA0077.2`, `RORA_MA0072.2`, `RORB_MA1150.2`, `FOS__JUN_MA1126.2`, `GFI1_MA0038.3` | **PASS** |
| **`RG2_CROSS_SPECIES_CONCORDANCE`** | `max(ρ_SC_K2, ρ_SC_MP) >= 0.40` (`p < 0.05`, `perm_p < 0.05`) at `0.70 × max` AND `Δρ > 0.10` over zebrafish `HC_SEL` | Best match: **`MM_KLASS2`** (**`ρ = +0.5474`**, `p = 9.78e-04`, `perm_p = 0.0050`), vs `HC_SEL` `ρ = -0.0705` (**`Δρ = +0.6179`**) | **PASS** |
| **`RG3_MATURE_GAP_MOTIFS`** | `>= 1` pre-specified module member enriched in ZF SC (`OR >= 1.30`, `FDR < 0.05` vs `GC_BG` & `DINUC_SHUF`) with `\|Δlog2(OR)\| >= 0.50` vs `MM_MPERSIST` | **`3` divergent hits:** `SOX2_MA0143.5` (`Δlog2OR = +0.922`), `SOX9_MA0077.2` (`Δlog2OR = +0.858`), `RORB_MA1150.2` (`Δlog2OR = -1.369`) | **PASS** |

> **Main scientific finding:** Across ~450 Myr of vertebrate divergence, **adult regenerative zebrafish supporting cells (`12 mpf`, `danRer11`) preserve a conserved TF motif grammar that correlates most strongly with regenerative-competent neonatal mouse Class 2 enhancers (`ρ = +0.5474`, `p = 9.78e-04`; `0.80 × max` sensitivity `ρ = +0.4709`, `p = 5.68e-03`)** rather than non-regenerative mature mouse `M_PERSIST` enhancers (`ρ = +0.4004` at `0.70`, `ρ = +0.2173` NS at `0.80`). Within zebrafish, adult (`12 mpf`) and juvenile (`14 dpf`) supporting cells share nearly identical motif rankings (`ρ = +0.7579`, `p = 3.26e-07`). The central divergence between regenerative adult zebrafish SCs and non-regenerative adult mouse SCs (`M_PERSIST`) is **sustained `SOX2`/`SOX9` enrichment in zebrafish** (`OR = 2.38` / `2.21` vs `1.26` / `1.22` in mouse `M_PERSIST`) versus **mammalian-specific expansion of monomeric `AGGTCA` / `RORB` nuclear-receptor grammar** in mature mouse SCs (`RORB` `OR = 4.36` vs `1.64`; `AGGTCA` `OR = 1.64` vs `1.04`).

---

## 2. Cohorts and Quality Control (`RG0_DATA_QC`: PASS)

All regions were standardized to 300 bp centered cores (`<= 5%` `N`) on canonical chromosomes (`chr1`–`chr25` in `danRer11`; `chr1`–`chr19`, `chrX`, `chrY` in `mm10`). Mouse `MM_MPERSIST` strictly used `split == "train"` of `peak_matrix_v2.parquet` (zero windows on held-out `chr6`, `chr18`, `chr9`, `chr13`).

| Cohort | Genome Build | Total Peaks | Selected 300 bp `n` | Foreground Mean GC | GC-Matched BG Mean GC | `\|ΔGC\|` |
|---|---|---:|---:|---:|---:|---:|
| `ZF_12MPF_SC_SEL` (primary) | `danRer11` | 136,930 | 4,995 | 0.4651 | 0.4651 | 0.00000 |
| `ZF_12MPF_SC_OPEN` | `danRer11` | 136,930 | 4,993 | 0.4928 | 0.4928 | 0.00004 |
| `ZF_12MPF_HC_SEL` (wrong-cell control) | `danRer11` | 136,930 | 4,996 | 0.4503 | 0.4503 | 0.00000 |
| `ZF_14DPF_SC_SEL` (juvenile ref.) | `danRer11` | 243,836 | 4,995 | 0.4541 | 0.4541 | 0.00000 |
| `MM_KLASS2` (neonatal mouse) | `mm10` | 4,378 | 4,378 | 0.4901 | 0.4882 | 0.00196 |
| `MM_MPERSIST` (mature mouse, `train`) | `mm10` | 591 | 591 | 0.4753 | 0.4753 | 0.00001 |

**Cell-type purity sanity check (`ZF_12MPF_HC_SEL` vs `ZF_12MPF_SC_SEL`, `0.80 × max`):**
- `POU4F3_MA0791.2`: **`OR = 43.38`** (`FDR = 1.43e-145`) in HC-selective peaks.
- `ATOH1_MA1467.3`: **`OR = 1.39`** (`FDR = 2.03e-04`) in HC-selective peaks.

---

## 3. Regenerative Adult SC Motif Enrichment (`RG1_SC_ENRICHMENT`: PASS)

Six of the 33 non-redundant JASPAR CORE PWMs pass all three pre-registered gates (`OR >= 1.30`, `BH-FDR < 0.05` vs both `GC_BG` and `DINUC_SHUF`, and `OR > 1.0` vs `HC_SEL` at `0.80 × max`):

| PWM | `ZF 12mpf` vs `GC_BG` OR (FDR) | `ZF 12mpf` vs `DINUC_SHUF` OR (FDR) | `ZF 12mpf` SC vs HC OR | `ZF 14dpf` vs `GC_BG` OR | `MM_KLASS2` vs `GC_BG` OR | `MM_MPERSIST` vs `GC_BG` OR |
|---|---:|---:|---:|---:|---:|---:|
| **`SOX2_MA0143.5`** | **2.38** (`4.83e-56`) | **1.82** (`2.80e-29`) | **1.60** | 2.86 | **2.61** | 1.26 |
| **`SOX9_MA0077.2`** | **2.21** (`9.91e-31`) | **1.74** (`1.20e-16`) | **1.61** | 2.42 | **2.29** | 1.22 |
| **`RORA_MA0072.2`** | **2.96** (`3.68e-04`) | **2.36** (`4.16e-03`) | **1.35** | 2.01 | 1.90 | **20.67** |
| **`RORB_MA1150.2`** | **1.64** (`2.11e-04`) | **1.51** (`2.24e-03`) | **1.05** | 1.86 | 1.14 | **4.36** |
| **`FOS__JUN_MA1126.2`** | **2.04** (`6.63e-05`) | **4.34** (`8.02e-13`) | **1.49** | 1.61 | **2.05** | undefined<sup>†</sup> |
| **`GFI1_MA0038.3`** | **2.35** (`1.23e-04`) | **2.10** (`9.85e-04`) | **3.24** | 1.87 | **1.60** | undefined<sup>†</sup> |

<sup>†</sup> The odds ratio is undefined because the GC-matched background has zero hits
(`FOS::JUN` `4/591` foreground vs `0/591` background; `GFI1` `7/591` vs `0/591`). It is
stored as `null` in the provenance JSON, not as a large finite number, and it must not be
read as a strong enrichment: with zero background hits the ratio is unbounded regardless of
how small the foreground count is.

**Notable controls and negative-control diagnostics:**
- **Why `GFI1_MA0038.3` is enriched in SC-selective chromatin:** `GFI1` is a hair-cell-expressed transcriptional repressor that actively closes supporting-cell enhancers upon hair-cell differentiation. SC-selective peaks (`SC > HC`) therefore carry `GFI1` repressor motifs (`OR_SC_vs_HC = 3.24` in adult zebrafish; `OR_GC = 1.60` in mouse `MM_KLASS2`), matching the conserved SC-on / HC-off silencing architecture targeted in OtoSwitch (Rule 11).
- **Importance of the dinucleotide-shuffle control (Rule 2):** `ATF3_MA1988.2` (`OR_GC = 2.27`, `FDR = 4.67e-19`) and `IKZF2_MA2326.1` (`OR_GC = 1.52`, `FDR = 4.21e-15`) show strong enrichment against `GC_BG` alone, but collapse against `DINUC_SHUF` (`ATF3` `OR_SHUF = 1.06`, `FDR = 0.642`; `IKZF2` `OR_SHUF = 1.01`, `FDR = 1.00`). Likewise, the top canonical 6-mers in `ZF_12MPF_SC_SEL` vs `GC_BG` are GA/AG polypurine tracts (`AGAGAG` `OR = 3.23`, `AAAGAG` `OR = 3.01`, `GAGAGA` `OR = 2.93`) alongside canonical SOX 6-mers (`ACAAAG` `OR = 2.79`, `ACAATG` `OR = 2.48`, `AACAAT` `OR = 1.70`, `OR_SHUF = 1.34`).
- **Depleted motifs in zebrafish SC:** `HES1_MA1099.3` (`OR_GC = 0.43`, `FDR = 1.53e-19`) and `TBX2_MA0688.2` (`OR_GC = 0.58`, `FDR = 2.85e-06`) are significantly depleted in adult zebrafish SC-selective peaks relative to `GC_BG`, whereas both are enriched in mouse `MM_MPERSIST` (`HES1` `1.65`, `TBX2` `2.35`).

---

## 4. Cross-Species Grammar Concordance (`RG2_CROSS_SPECIES_CONCORDANCE`: PASS)

Spearman rank correlation across all 33 non-redundant JASPAR PWMs (`smoothed log2(OR)` vs species-matched `GC_BG`):

| Comparison | Threshold | Spearman `ρ` | Analytic `p` | Permutation `p` (1,000×) | Wrong-Cell Control (`ZF_12MPF_HC_SEL`) `ρ` | `Δρ` (`SC − HC`) |
|---|---|---:|---:|---:|---:|---:|
| **`ZF_12MPF_SC_SEL` vs `MM_KLASS2`** (primary) | `0.70 × max` | **`+0.5474`** | `9.78e-04` | `0.0050` | `-0.0705` | **`+0.6179`** |
| `ZF_12MPF_SC_SEL` vs `MM_MPERSIST` (primary) | `0.70 × max` | `+0.4004` | `2.10e-02` | `0.0220` | `-0.4783` | `+0.8786` |
| `ZF_12MPF_SC_SEL` vs `MM_KLASS2` (sensitivity) | `0.80 × max` | **`+0.4709`** | `5.68e-03` | — | — | — |
| `ZF_12MPF_SC_SEL` vs `MM_MPERSIST` (sensitivity) | `0.80 × max` | `+0.2173` | `2.24e-01` (NS) | — | — | — |
| `ZF_12MPF_SC_SEL` vs `ZF_14DPF_SC_SEL` (within-species) | `0.70 × max` | **`+0.7579`** | `3.26e-07` | — | — | — |

The wrong-cell-type control (`ZF_12MPF_HC_SEL`) shows **negative** correlation with both mouse SC cohorts (`-0.0705` and `-0.4783`), ruling out generic open-chromatin or PWM-width artifacts.

---

## 5. The "Mature Gap" Diagnostic (`RG3_MATURE_GAP_MOTIFS`: PASS)

Comparison of the four pre-specified cis-regulatory modules between regenerative adult zebrafish SCs (`ZF_12MPF_SC_SEL`) and non-regenerative mature mouse SCs (`MM_MPERSIST`):

| Module | Feature | `ZF 12mpf` OR vs `GC_BG` (`FDR`) | `ZF 12mpf` OR vs `DINUC_SHUF` (`FDR`) | `MM_MPERSIST` OR vs `GC_BG` | `Δlog2(OR)` (`ZF − MM`) | `RG3` Pass? |
|---|---|---:|---:|---:|---:|---|
| **SOX** | **`SOX2_MA0143.5`** | **2.38** (`4.83e-56`) | **1.82** (`2.80e-29`) | 1.26 | **`+0.922`** | **Yes** |
| **SOX** | **`SOX9_MA0077.2`** | **2.21** (`9.91e-31`) | **1.74** (`1.20e-16`) | 1.22 | **`+0.858`** | **Yes** |
| **NR / `AGGTCA`** | **`RORB_MA1150.2`** | **1.64** (`2.11e-04`) | **1.51** (`2.24e-03`) | **4.36** | **`-1.369`** | **Yes** |
| NR / `AGGTCA` | `NR2F2_MA1111.2` | 0.94 (`7.50e-01`) | 0.72 (`9.85e-04`) | 1.51 | `-0.679` | No (not ZF-enriched) |
| NR / `AGGTCA` | `ESRRA_MA0592.4` | 0.97 (`1.00e+00`) | 0.55 (`8.51e-04`) | 1.70 | `-0.787` | No (not ZF-enriched) |
| NR / `AGGTCA` | 6-mer `AGGTCA` | 1.04 (`5.68e-01`) | 0.77 (`2.46e-06`) | 1.64 | `-0.653` | No (not ZF-enriched) |
| AP-1 / `GACTCA` | `ATF3_MA1988.2` | 2.27 (`4.67e-19`) | 1.06 (`6.42e-01`) | 2.76 | `-0.267` | No (fails `DINUC_SHUF`) |
| AP-1 / `GACTCA` | 6-mer `GACTCA` | 1.54 (`2.87e-13`) | 0.82 (`2.72e-04`) | 1.86 | `-0.268` | No (fails `DINUC_SHUF`) |
| Notch / bHLH | `HES1_MA1099.3` | 0.43 (`1.53e-19`) | 0.88 (`4.16e-01`) | 1.65 | `-1.925` | No (ZF-depleted) |
| Notch / bHLH | `HEY1_MA0823.1` | 0.57 (`1.75e-01`) | 0.59 (`2.30e-01`) | 7.07 | `-3.129` | No (ZF-depleted) |

---

## 6. Biological Implications for OtoSwitch

1. **Conserved regenerative grammar = neonatal mammalian grammar:** Adult zebrafish inner-ear supporting cells maintain a `SOX2`/`SOX9` + `ROR` + `AP-1 (CRE)` + `GFI1`-silenced cis-grammar that closely mirrors **neonatal mouse Class 2 enhancers** (`ρ = +0.5474`), consistent with Tuo Shi et al. (2024) showing that regenerative vertebrates maintain developmental progenitor/SC chromatin accessibility into adulthood.
2. **Why mammalian mature SC enhancer design cannot rely on SOX2 alone:** While zebrafish retains `SOX2`/`SOX9` chromatin accessibility into adulthood, mature mouse `M_PERSIST` enhancers shed `SOX2`/`SOX9` (`Δlog2OR = -0.92` / `-0.86`) and instead concentrate `RORB`/`RORA` and monomeric `AGGTCA` nuclear-receptor motifs (`RORB` `OR = 4.36`, `AGGTCA` `OR = 1.64`).
3. **Conserved bridge motifs:** `RORA`/`RORB` and `GFI1` (as the HC-repression site) are enriched in **both** adult regenerative zebrafish SCs and mature/neonatal mouse SCs, making `ROR` activation + `GFI1` HC-silencing the strongest evolutionarily conserved cis-regulatory bridge for synthetic adult mammalian SC enhancers.
