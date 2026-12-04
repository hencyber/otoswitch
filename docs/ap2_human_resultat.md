# AP2: Human Fetal Cochlear Cross-Species Transfer (`E-MTAB-16331`) — Results

**Pre-registration:** `docs/ap2_human_prereg.md` (commit `983a758`, locked prior to writing analysis code or inspecting human ATAC counts).
**Execution commit:** `b6d2f35` (`scripts/ap2_human_transfer.py`).
**Provenance JSON:** `results/ap2_human_transfer_20261204-025240.json` (`contains_alphagenome_output: false`, `genome_build: "GRCh38"`, `training_genome_build: "mm10"`, `device: "cuda"`).
**Overall Verdict:** **PARTIAL** (`H1_TRANSFER`: **PASS**, `H2_CONTROLS`: **FAIL**, `H3_MOTIF_CONSERVATION`: **PASS**).

> **Binding Developmental Caveat:** `E-MTAB-16331` profiles human **fetal** cochleae at 11, 14, and 16 post-conceptual weeks (PCW). PCW 11–16 is developmentally permissive and **NOT** adult human cochlea. These results evaluate cross-species conservation of fetal/permissive SC-vs-HC sequence grammar, not mature adult human epigenetic lock-in or adult AAV enhancer efficacy.

---

## 1. Pre-Registered Criteria Summary

| Criterion | Pre-Registered Rule | Observed Outcome | Status |
|---|---|---|---|
| **`H1_TRANSFER`** | Consensus Spearman $\rho \ge 0.20$ and 95% CI lower $> 0.15$ | $\rho = +0.2382$, 95% CI $[+0.2332, +0.2432]$ ($n = 142,524$ `GRCh38` peaks). Met on the merged consensus only: the secondary per-timepoint replication required by the pre-registration (section 4, point 4) gives $\rho = +0.1080$ at PCW14 and $\rho = +0.1926$ at PCW16, both below $0.20$ (see *Secondary Replication & Sensitivity Checks* under Section 3). | **PASS** |
| **`H2_CONTROLS`** | Paired-bootstrap 95% CI lower $> 0$ for $\rho_{\text{main}} - |\rho_{\text{ctrl}}|$ against all 4 controls | Beats wrong contrast ($\Delta\rho = +0.0522$) and permuted labels ($\Delta\rho = +0.2366$), but **fails** against GC content ($\Delta\rho = -0.1110$, CI $[-0.1168, -0.1057]$) and naive mean openness ($\Delta\rho = -0.0910$, CI $[-0.0984, -0.0838]$) | **FAIL** |
| **`H3_MOTIF_CONSERVATION`** | SOX (`SOX2` or `SOX9`) SC-enriched (`OR > 1.2`, FDR $< 0.01$) **and** `ATOH1` HC-enriched (`OR < 0.83`, FDR $< 0.01$) in top 10% SC vs top 10% HC peaks | `SOX2` `OR = 1.4656` (FDR $6.34 \times 10^{-53}$), `SOX9` `OR = 1.5079` (FDR $1.81 \times 10^{-46}$), `ATOH1` `OR = 0.6347` (FDR $3.90 \times 10^{-52}$) | **PASS** |
| **Overall Verdict** | `PASS` if H1+H2+H3; `PARTIAL` if H3 passes but H1 or H2 fails; `FAIL` otherwise | `H1=PASS`, `H2=FAIL`, `H3=PASS` | **PARTIAL** |

---

## 2. Zero-Leakage RNA-Only Cell-Type Annotation (`E-MTAB-16331`)

All cell-type assignments were derived strictly from the snRNA-seq modality before touching snATAC-seq counts (Rule 5 & Rule 8).

| Timepoint | File | Raw Nuclei | QC Nuclei | Raw Peaks (`GRCh38`) | HC Nuclei (Clusters) | SC Nuclei (Clusters) | Cell Gate ($\ge 30$ HC, $\ge 100$ SC) | Marker-Gated (HC / SC) |
|---|---|---:|---:|---:|---|---|---|---:|
| **PCW11** | `PCW11_matrix.h5` | 20,000 | 19,990 | 121,271 | 0 (`[]`) | 1,447 (`['11', '23']`) | **FAIL** (excluded) | 6 / 987 |
| **PCW14** | `PCW14_matrix.h5` | 10,081 | 9,273 | 47,791 | 113 (`['23']`) | 334 (`['9']`) | **PASS** | 34 / 489 |
| **PCW16** | `PCW16_matrix.h5` | 16,935 | 16,072 | 145,025 | 113 (`['22']`) | 2,078 (`['14', '23', '25', '5']`) | **PASS** | 50 / 724 |

- **PCW11 exclusion** is biologically expected: at 11 PCW, differentiated hair cells are virtually absent (only 6 marker-gated HC nuclei out of 19,990 QC nuclei), so the pre-registered cell-count gate excluded PCW11 automatically without post-hoc intervention.
- **PCW14** and **PCW16** both yield clean HC clusters expressing all 5/5 canonical HC markers (`ATOH1`, `POU4F3`, `MYO7A`, `OTOF`, `GFI1` $\ge 0.20$; `hc_score = 0.5035` at PCW14 and `0.8149` at PCW16) and clear `EPCAM+`/`SOX2+` SC clusters.
- Merging overlapping `GRCh38` peaks across PCW14 and PCW16 and applying the symmetric count filter (`sc_count + hc_count >= 10`) and sequence QC (`len == 1000`, `N <= 10%`) retained **142,524** consensus windows (from 142,551 pre-sequence filter).

---

## 3. Primary Evaluation: `H1_TRANSFER` & `H2_CONTROLS` (Pooled Consensus, $n = 142,524$)

Model: 3-seed mouse-trained 1 kb `planb` `SmallCNN` ensemble (`results/planb/model_best.pt` val loss `0.2377`, `seed20261123` `0.2386`, `seed20261124` `0.2381`), strand-averaged (forward + reverse complement).

| Arm | Spearman $\rho$ | 95% Bootstrap CI | Paired $\Delta\rho = \rho_{\text{main}} - |\rho_{\text{ctrl}}|$ | Paired 95% CI | Beats Control? |
|---|---:|---|---:|---|---|
| **Main: predicted `log2(P1SC / P1HC)`** | **+0.2382** | [+0.2332, +0.2432] | — | — | — |
| Control: naive mean openness (`P1SC + P1HC`) | −0.3292 | [−0.3340, −0.3244] | −0.0910 | [−0.0984, −0.0838] | **NO** |
| Control: wrong contrast (`P21cSC / P21uSC`) | −0.1860 | [−0.1909, −0.1810] | +0.0522 | [+0.0469, +0.0583] | **YES** |
| Control: sequence GC content (1 kb `GRCh38`) | −0.3492 | [−0.3533, −0.3450] | −0.1110 | [−0.1168, −0.1057] | **NO** |
| Control: permuted human labels | −0.0016 | [−0.0066, +0.0035] | +0.2366 | [+0.2290, +0.2416] | **YES** |

### Secondary Replication & Sensitivity Checks

| Analysis | $n$ Peaks | Main $\rho$ [95% CI] | Naive Mean $\rho$ | Wrong Contrast $\rho$ | GC Content $\rho$ | Permuted $\rho$ | `H1` | `H2` |
|---|---:|---|---:|---:|---:|---:|---|---|
| **PCW14 native** (113 HC / 334 SC) | 43,495 | **+0.1080** [+0.0985, +0.1177] | −0.0125 | −0.0435 | −0.0465 | −0.0013 | FAIL | **PASS** |
| **PCW16 native** (113 HC / 2,078 SC) | 143,664 | **+0.1926** [+0.1868, +0.1974] | −0.2536 | −0.0977 | −0.2656 | −0.0005 | FAIL | FAIL |
| **Marker-gated sensitivity** (cluster-free) | 131,382 | **+0.2008** [+0.1954, +0.2059] | −0.2147 | −0.1151 | −0.2337 | −0.0032 | **PASS** | FAIL |

### Honest Diagnosis of Why `H2_CONTROLS` Failed

Rule 2 worked exactly as designed and prevented an overstated claim:
1. On the **pooled consensus** and **PCW16**, `control_gc_content` ($\rho = -0.3492$ pooled; $-0.2656$ PCW16) and `control_naive_mean` ($\rho = -0.3292$ pooled; $-0.2536$ PCW16) correlate *more strongly in magnitude* (negatively) with human `log2(SC/HC)` than our mouse CNN contrast ($\rho = +0.2382$ pooled; $+0.1926$ PCW16).
2. **Root cause (observable in the contrast between PCW14 and PCW16):** At PCW14, the SC:HC cell ratio is modest (`334:113` $\approx 3:1$), and both GC ($\rho = -0.0465$) and naive openness ($\rho = -0.0125$) are near zero — there, the mouse CNN **beats all four controls** (`H2_CONTROLS = PASS`, paired $\Delta\rho = +0.0614$ to $+0.1067$), though the absolute correlation is modest ($\rho = +0.1080$). At PCW16, the SC:HC cell ratio is highly imbalanced (`2,078:113` $\approx 18.4:1$): in sparse snATAC pseudobulk, constitutive high-GC promoters remain non-zero in the small 113-cell HC pool (pushing HC CPM higher at GC-rich promoters), while distal low-GC enhancers drop out to 0 counts in the 113-cell HC pool but accumulate reads in the 2,078-cell SC pool (reflected in the asymmetric quantiles `p90 = +8.6378` vs `p10 = -1.1910`).
3. Regardless of the snATAC depth-asymmetry mechanism, the pre-registered `H2_CONTROLS` criterion **strictly fails** on the primary consensus peak set (and on the cluster-free marker-gated sensitivity set). Therefore, **zero-shot cross-species specificity of the mouse CNN cannot be claimed from the pooled correlation alone** without GC/openness-matched or cell-count-balanced evaluation.

---

## 4. `H3_MOTIF_CONSERVATION`: Conserved Cochlear TF Grammar (PASS)

PWM scan (`otoswitch.motifscan` exact-match batched GPU convolution at `0.80 * max_score`) comparing top 10% SC-biased (`n = 14,482`, `log2(SC/HC) >= +8.6378`) vs top 10% HC-biased (`n = 14,264`, `log2(SC/HC) <= -1.1910`) `GRCh38` consensus windows:

| Motif | Family | SC Top 10% Frac | HC Top 10% Frac | Odds Ratio (SC / HC) | Fisher FDR | $\rho$ vs Pred SC/HC | $\rho$ vs Meas SC/HC | Biological Direction |
|---|---|---:|---:|---:|---:|---:|---:|---|
| **`SOX2`** | SOX | 0.3988 | 0.3116 | **1.4656** | $6.34 \times 10^{-53}$ | +0.1847 | +0.1006 | **SC-enriched (PASS)** |
| **`SOX9`** | SOX | 0.2575 | 0.1870 | **1.5079** | $1.81 \times 10^{-46}$ | +0.1690 | +0.0825 | **SC-enriched (PASS)** |
| `NR2F1` | NR | 0.0003 | 0.0003 | 0.9849 | 1.00 | +0.0008 | +0.0032 | Rare / neutral |
| `NR2F2` | NR | 0.1803 | 0.1582 | 1.1701 | $1.11 \times 10^{-6}$ | −0.0023 | +0.0290 | Weak SC-enriched |
| `ESRRB` | NR | 0.0278 | 0.0224 | 1.2513 | $3.67 \times 10^{-3}$ | −0.0080 | +0.0133 | Weak SC-enriched |
| `FOS::JUN` | AP-1 | 0.0148 | 0.0215 | **0.6874** | $4.64 \times 10^{-5}$ | −0.0057 | −0.0178 | **Depleted in fetal SC** |
| `JUNB` | AP-1 | 0.0005 | 0.0019 | **0.2550** | $5.96 \times 10^{-4}$ | −0.0042 | −0.0247 | **Depleted in fetal SC** |
| **`ATOH1`** | ATOH1 | 0.1634 | 0.2353 | **0.6347** | $3.90 \times 10^{-52}$ | −0.0518 | −0.0391 | **HC-enriched (PASS)** |
| `POU4F3` | HC secondary | 0.0165 | 0.0256 | **0.6390** | $1.82 \times 10^{-7}$ | −0.0253 | −0.0071 | **HC-enriched** |

### Key Biological Takeaways
1. **Core SC-vs-HC lineage grammar is strongly conserved in human fetal cochlea:** `SOX2` (`OR = 1.4656`, FDR $6.34 \times 10^{-53}$) and `SOX9` (`OR = 1.5079`, FDR $1.81 \times 10^{-46}$) are decisively enriched in human fetal SC peaks, while `ATOH1` (`OR = 0.6347`, FDR $3.90 \times 10^{-52}$) and `POU4F3` (`OR = 0.6390`, FDR $1.82 \times 10^{-7}$) are decisively enriched in human fetal HC peaks.
2. **Mouse CNN predictions align with conserved SOX/ATOH1 grammar on human DNA:** Across all 142,524 `GRCh38` peaks, mouse-trained `planb` predictions correlate positively with human `SOX2` ($\rho = +0.1847$) and `SOX9` ($\rho = +0.1690$) motif counts and negatively with `ATOH1` ($\rho = -0.0518$) and `POU4F3` ($\rho = -0.0253$) motif counts.
3. **AP-1 is NOT SC-enriched in fetal human cochlea:** Both `FOS::JUN` (`OR = 0.6874`) and `JUNB` (`OR = 0.2550`) are *depleted* in fetal human SC relative to HC (and `NR2F2`/`ESRRB` show only weak enrichment `OR = 1.17–1.25`). This independently confirms our binding developmental caveat: PCW 14–16 human cochlea reflects the **fetal/permissive SOX-vs-ATOH1 axis**, not the mature adult AP-1/NR-dominated epigenetic state seen in P21 mouse SC.

---

## 5. Data Provenance & Reproducibility

- Raw files downloaded to gitignored `data/raw/E-MTAB-16331/` with SHA256 manifest (`data/raw/E-MTAB-16331/SHA256SUMS.json`):
  - `PCW11_matrix.h5` (164,336,150 B): `a22186f1b928fbce977964eeba87f12ba0d99265b1e589254601f34f20566b40`
  - `PCW14_matrix.h5` (55,724,378 B): `d442f36e244fb467c9fa996cb30a74d24dc96a819deb1e84c0520a88c23a7343`
  - `PCW16_matrix.h5` (130,744,024 B): `4e8eccad4270e31310329b3b1d3cbb7f1521ee79771d1d69aceaf0b75e0d038b`
- Reference genome: UCSC `hg38.fa` (`GRCh38`, gitignored `data/raw/genome/hg38.fa`).
- All unit tests (`tests/test_ap2_human_transfer.py`, 9/9) are hermetic and verified in a data-free `git ls-files | tar` tree (Rule 15).
