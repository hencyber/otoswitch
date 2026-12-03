# Pre-registration: Transcription Factors During Supporting-to-Hair-Cell Conversion in GSE310785

> *English translation of the original Swedish pre-registration (original timestamped commit preserved in git history). No thresholds, numbers, or criteria were modified.*

Written 2026-12-03, **before** any computation on the scRNA-seq expression matrix in `GSE310785`.
Genome build: **`mm10`**. `contains_alphagenome_output: false`.
`chr6`/`chr18` are not touched (no oracle or test-set budget is consumed).

---

## 1. Purpose and Caveats

This step analyzes the paired **scRNA-seq modality** (`feature_types == "Gene Expression"`) in the 10x Multiome dataset `GSE310785` across the exact `3,566` author-annotated cells in `data/raw/gEAR_notch/annoterad_delmangd.h5ad`. The question is concrete:

> Which transcription factors (TFs) turn on (transiently or permanently) or turn off when a CompE-treated supporting cell enters conversion (`tDC_CompE`), particularly among the project's `35` JASPAR CORE motif entries (`8` in `data/motifs/` + `27` in `data/motifs_mogen/`)?

### Mandatory Caveats (Apply Regardless of Outcome)

1. **Neonatal explants, not adult tissue.** `GSE310785` consists of **P0 cochlear explants** treated with the Notch inhibitor CompE or vehicle (DMSO). Nothing in this analysis shows how mature (P21+) supporting cells respond. Absence of change in a maturation factor may simply be because the factor is not yet expressed at P0.
2. **Small sample size in the transition population.** `tDC_CompE` comprises **`n = 139` cells** (`CompE_rep1`: `57`, `CompE_rep2`: `82`). Statistical power for weak or sparsely expressed TFs is limited; negative results must always be read alongside detection fraction (`pct`) and replicate size.
3. **Genome build `mm10`.** All four `.h5` files are programmatically checked against `genome == "mm10"`.
4. **`tDC_DMSO` (`n = 5`) is excluded from statistical tests.** The five cells in `DMSO_rep1` are included in the 100% barcode-mapping check across all `3,566` cells, but are too few for statistical comparisons (same rule as `T2` in `docs/notch_subpop_prereg.md`).
5. **A negative outcome is a valid finding (Project Rule 1).** No thresholds are moved after computation.

---

## 2. Input Data, Barcode Mapping, and Normalization

### Cell Populations (Verified from `annoterad_delmangd.h5ad` Metadata)

Role mapping follows `scripts/notch_p1p2.py` exactly (`DC`/`PC`/`IPhC/BC` → `SC`; `IHC`/`OHC` → `HC`; `rDC` → `tDC`), combined with `treatment`:

| Population | `CompE_rep1` | `CompE_rep2` | `DMSO_rep1` | `DMSO_rep2` | Total | Use |
|---|---:|---:|---:|---:|---:|---|
| `SC_DMSO` | 0 | 0 | 686 | 195 | 881 | Drug control |
| `SC_CompE` | 729 | 903 | 0 | 0 | 1,632 | Primary reference + drug control |
| `tDC_CompE` | 57 | 82 | 0 | 0 | 139 | Converting target population |
| `HC_CompE` | 226 | 445 | 0 | 0 | 671 | Transience / hair-cell reference |
| `HC_DMSO` | 0 | 0 | 211 | 27 | 238 | Descriptive reference |
| `tDC_DMSO` | 0 | 0 | 5 | 0 | 5 | Barcode check only (not tested) |
| **Total** | **1,012** | **1,430** | **902** | **222** | **3,566** | **100% match required** |

### Barcode Mapping

- `obs_names` in `annoterad_delmangd.h5ad` are split at the last `_` into bare barcode + suffix.
- The cross-tabulation between `orig.ident` and suffix must be strictly 1-to-1 (assertion).
- All `3,566` barcodes must be found in their respective `.h5` file in `data/raw/GSE310785/` (assertion of **100% match**, zero drop allowed).
- Only rows with `feature_types == "Gene Expression"` (`32,285` genes, identical gene list and order across all four `.h5` files, `genome == "mm10"`) are extracted. `var_names_make_unique()` is applied (none of the `33` project TF genes have duplicates).

### Normalization

Per cell across the entire `Gene Expression` modality (`32,285` genes) prior to any gene selection:

1. Total-count normalization to `10,000` (CP10k, equivalent to `scanpy.pp.normalize_total(..., target_sum=1e4)`).
2. Natural logarithm `log1p(x)` (equivalent to `scanpy.pp.log1p`).

Normalization is performed on all `32,285` genes so that the scale is never affected by which genes are studied.

---

## 3. The Project's 35 JASPAR CORE Factors and Dimer Parsing

The two motif indices give `8 + 27 = 35` motif entries:

- **`data/motifs/index.json` (8 entries):** `ATOH1`, `POU4F3`, `GFI1`, `SOX2`, `HES1`, `HEY1`, `IKZF2`, `TBX2`.
- **`data/motifs_mogen/index.json` (27 entries):**
  - Nuclear receptors (13): `THRB`, `THRA`, `RORA`, `RORB`, `ESRRB`, `ESRRA`, `NR2F1`, `NR2F2`, `RXRA`, `RARA`, `RARB`, `NR1D1`, `NR4A1`.
  - AP-1 / bZIP (6): `FOS::JUN`, `FOSL2::JUNB`, `JUNB`, `FOS`, `ATF3`, `BACH2`.
  - Mature SC / Ref (8): `RFX1`, `RFX3`, `NFIB`, `NFIX`, `SOX9`, `PROX1`, `SOX2`, `GFI1`.

Rules for mapping to mouse genes:

1. Dimers with `::` are split into their constituent genes (`FOS::JUN` → `Fos`, `Jun`; `FOSL2::JUNB` → `Fosl2`, `Junb`).
2. Each constituent name is mapped to a mouse gene symbol via standard capitalization (`part.capitalize()`).
3. `SOX2` and `GFI1` appear in both indices; `FOS` and `JUNB` appear both as monomers and in dimers. In total, the `35` motif entries yield **`33` unique mouse genes**, all `33` of which have been verified to exist uniquely and exactly in `GSE310785` `Gene Expression` (without inspecting expression values).
4. In addition to the `33` project TF genes, an **unbiased genome-wide analysis** is performed across all genes expressed in `≥ 1%` of cells in at least one of the two compared groups, reporting the **top 30** up, **top 30** down, and **top 30** transient (`TF_UNIK`-like) genes.

---

## 4. Statistical Contrasts, Replicate Requirement, and Permutation

### Three Contrasts

| Contrast | Comparison | Biological question |
|---|---|---|
| **Conversion (primary)** | `tDC_CompE` vs `SC_CompE` | Which genes turn on or off in cells that actually convert under CompE? |
| **Transience / hair cell** | `tDC_CompE` vs `HC_CompE` | Which genes have a transient peak in `tDC_CompE` compared to mature hair cells? |
| **Drug control** | `SC_CompE` vs `SC_DMSO` | Which genes are already altered by CompE in non-converting supporting cells? |

### Test and Effect Size

- **Hypothesis test:** Two-sided Wilcoxon rank-sum test (Mann–Whitney U) per gene on `log1p(CP10k)`.
- **Multiple testing:** Benjamini–Hochberg (BH-FDR). Computed separately for (a) the `33` unique project TF genes (`fdr_panel`) and (b) all genome-wide tested genes (`fdr_genom`). Classification of project TFs uses `fdr_panel < 0.05`; unbiased top-30 lists use `fdr_genom < 0.05`.
- **Effect size:**
  - `log2FC = log2((mean_CP10k_A + eps) / (mean_CP10k_B + eps))` with fixed pseudocount `eps = 0.01` (CP10k units).
  - `delta_log1p = mean(log1p_A) - mean(log1p_B)` as a complementary measure.
  - `pct_A`, `pct_B`: fraction of cells (`%`) with expression `> 0`.

### Replicate Consistency

For `tDC_CompE` vs `SC_CompE` and `tDC_CompE` vs `HC_CompE`, `log2FC` is computed separately within `CompE_rep1` and `CompE_rep2`. A change counts as **replicate-consistent** only if `log2FC` has **strictly the same sign** in both replicates (`> 0` in both for up, `< 0` in both for down).

### Cell-Label Permutation (`N = 500`, Negative Control)

Within each `CompE` replicate (`CompE_rep1` and `CompE_rep2` separately, to preserve replicate structure and group sizes), cell labels are permuted between `tDC_CompE` and `SC_CompE` **`N = 500` times** (fixed seed `RANDOM_SEED = 20261122`). For each permutation, the exact same two-sided rank-sum test, BH-FDR over the `33` project TF genes, and replicate consistency check are computed. This yields:

1. Empirical permutation p-value per project TF: `p_perm = (1 + count(|z_perm| >= |z_obs|)) / (N + 1)`.
2. Null distribution for the number of falsely significant project TFs per permutation (mean, median, 99th percentile).

---

## 5. Classification of Each TF

Each of the `33` project TF genes is assigned to exactly one class based on `fdr_panel < 0.05` and replicate consistency:

| Class | Definition |
|---|---|
| **`TF_UNIK`** | Significantly higher in `tDC_CompE` than in **both** `SC_CompE` (`fdr_panel < 0.05`, `log2FC > 0`, replicate-consistent) **and** `HC_CompE` (`fdr_panel < 0.05`, `log2FC > 0`, replicate-consistent). |
| **`TF_TILL_HC`** | Significantly higher in `tDC_CompE` than in `SC_CompE` (`fdr_panel < 0.05`, `log2FC > 0`, replicate-consistent), but **not** significantly higher than in `HC_CompE` (remains high or rises further in hair cells). |
| **`TF_STANG`** | Significantly lower in `tDC_CompE` than in `SC_CompE` (`fdr_panel < 0.05`, `log2FC < 0`, replicate-consistent). |
| **`OFORANDRAD`** | Meets none of the criteria above. |

In addition to the class, the drug control `SC_CompE` vs `SC_DMSO` (`fdr_panel`, `log2FC`) is reported for every TF, along with an explicit flag (`compe_specifik_forandring`) indicating whether the change in `tDC_CompE` vs `SC_CompE` is not merely explained by an equally strong or stronger general CompE effect in the same direction in `SC_CompE` vs `SC_DMSO`.

---

## 6. Pre-registered Criteria (`T1–T4`)

All criteria follow Project Rule 13 with biological justification and a concrete failure scenario.

### `T1_KANONISK_SANITY` — Does the pipeline capture known conversion biology without permutation inflation?

- **Requirement:**
  1. Both `Atoh1` and `Pou4f3` are significantly upregulated in `tDC_CompE` vs `SC_CompE` (`fdr_panel < 0.05`, `log2FC > 0`, replicate-consistent) and classified as `TF_UNIK` or `TF_TILL_HC`.
  2. At least one of the Notch effectors `Hes1` or `Hey1` is significantly downregulated in the drug control `SC_CompE` vs `SC_DMSO` (`fdr_panel < 0.05`, `log2FC < 0`).
  3. Cell-label permutation (`N = 500`) yields on average `< 1.0` falsely significant project TF, and the observed number of significant project TFs in `tDC_CompE` vs `SC_CompE` exceeds the 99th percentile of the permutation distribution (`p_perm_antal < 0.01`).
- **Biological justification and definition note (Rule 13):** `Atoh1` and `Pou4f3` are the driving factors of the hair-cell program (and partly how the authors identified the transition cells `rDC`), whereas CompE by mechanism inhibits Notch target genes (`Hes1`/`Hey1`). `T1` is therefore a necessary technical and biological sanity check — not a new discovery.
- > *This criterion fails if* barcode mapping between `annoterad_delmangd.h5ad` and `GSE310785` is misaligned, normalization distorts the signal, or the permutation null produces as many significant TFs as the true cell labels. If `T1` fails, all biological interpretation of `T2–T4` stops.

### `T2_REPLIKAT` — Is the conversion profile reproducible between `CompE_rep1` and `CompE_rep2`?

- **Requirement:**
  1. The Spearman correlation between `log2FC(tDC_CompE / SC_CompE)` in `CompE_rep1` (`n = 57` vs `729`) and `CompE_rep2` (`n = 82` vs `903`) across the `33` project TF genes is `ρ > 0.50` (`p < 0.01`).
  2. Across all genome-wide significant genes in `tDC_CompE` vs `SC_CompE` (`fdr_genom < 0.05` in pooled analysis), Spearman `ρ > 0.60` and at least `80%` of genes have the same sign in both replicates.
- **Biological justification:** With `57` and `82` transition cells per replicate, a dissection or batch difference could easily create false hits in a pooled analysis. The replicate requirement ensures that TF rankings reflect a reproducible cell state.
- > *This criterion fails if* the conversion signal in `tDC_CompE` is driven by a single replicate or drowned in technical variation between `CompE_rep1` and `CompE_rep2`. Then individual TF classifications must not be used for motif design.

### `T3_TRANSIENT_TF` — Does any of the project's 33 TF genes have a genuinely transient peak (`TF_UNIK`)?

- **Requirement:** At least **1** of the `33` project TF genes is classified as `TF_UNIK` (significantly higher in `tDC_CompE` than in both `SC_CompE` and `HC_CompE`, `fdr_panel < 0.05` and replicate-consistent in both contrasts) **and** has `p_perm < 0.01` in the cell-label permutation.
- **Biological justification:** A self-shutting enhancer can exploit either a transient conversion activator (`TF_UNIK`) or a combination of SC activator and HC repressor (`Gfi1`). `T3` tests whether the project's current 35-motif panel contains a transient conversion factor at all. A negative outcome is informative and points toward either relying on SC activator + `Gfi1` repression or seeking new transient TFs in the unbiased top-30 list.
- > *This criterion fails if* all activated project TFs are equally high or higher in `HC_CompE` (landing in `TF_TILL_HC`), or if no project TF reaches a replicate-consistent significant peak in `tDC_CompE`.

### `T4_MOGNA_FAKTORER` — Do the mature SC factors (`data/motifs_mogen/`) change during conversion?

- **Requirement:** Among the `25` unique constituent genes in `data/motifs_mogen/` excluding the references `Sox2` and `Gfi1` (`Thrb`, `Thra`, `Rora`, `Rorb`, `Esrrb`, `Esrra`, `Nr2f1`, `Nr2f2`, `Rxra`, `Rara`, `Rarb`, `Nr1d1`, `Nr4a1`, `Fos`, `Jun`, `Fosl2`, `Junb`, `Atf3`, `Bach2`, `Rfx1`, `Rfx3`, `Nfib`, `Nfix`, `Sox9`, `Prox1`):
  1. At least **3** genes show a replicate-consistent significant change in `tDC_CompE` vs `SC_CompE` (`fdr_panel < 0.05`, `p_perm < 0.01`, either direction: `TF_UNIK`, `TF_TILL_HC`, or `TF_STANG`).
  2. At least **1** of these changes is conversion-specific (not solely explained by a significant drug effect in the same direction with `|log2FC_CompE_vs_DMSO| >= |log2FC_tDC_vs_SC|`).
- **Biological justification:** These `25` factors were selected as candidates for mature supporting cells. At P0, some may already be active supporting-cell regulators (e.g., `Sox9`, `Prox1`, `Nr2f1`, AP-1) and turn off or on during fate conversion, while late maturation factors may sit near zero. Both directions are therefore allowed, and baseline levels (`pct` in `SC_DMSO` and `SC_CompE`) are always reported alongside the outcome.
- > *This criterion fails if* the `25` maturation factors are either not appreciably expressed in P0 explants or do not differ specifically between converting (`tDC_CompE`) and non-converting (`SC_CompE`) supporting cells.

---

## 7. What May Not Be Claimed Regardless of Outcome

- Nothing about **adult** (P21+) supporting cells based on `GSE310785`.
- Nothing about chromatin accessibility or actual TF binding: this analysis measures solely **mRNA expression** (transcriptome), not ChIP-seq or footprinting.
- No new AP3 candidates are generated here (Project Rule 1).
