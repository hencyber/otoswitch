# Pre-registration: Native 300 bp Replicate-Clean Ensemble Oracle (`orakel_300`) and Stage-Gate `O1–O4`

> *English translation of the original Swedish pre-registration (original timestamped commit preserved in git history). No thresholds, numbers, or criteria were modified.*

**Written:** 2026-12-02, before code implementation, matrix construction, training, and test evaluation (**Rule 4**, committed separately as Commit 1 before scripts are written).  
**Genome build:** `mm10` (GRCm38; all coordinates in code and artifacts explicitly refer to `mm10`).  
**Data-leakage guard:** `contains_alphagenome_output = false`. Test chromosomes **`chr6`** and **`chr18`** (`split == "test"`, carrying *Atoh1* and *Pou4f3* respectively) and validation chromosomes **`chr9`** and **`chr13`** (`split == "val"`) are kept strictly separate from `train` (remaining chromosomes `chr1–chr19, chrX` excluding `chr6, chr18, chr9, chr13`). All normalization constants and loss weights are computed **solely on `split == "train"`**.

---

## 1. Background and Scientific Root Causes to Address

The Phase 2 synthesis (`docs/fas2_mogen_syntes.md`) showed that the previous `1,000 bp` oracle (`SmallCNN` on `peak_matrix.parquet` / `peak_matrix_v2.parquet`) failed the mature criterion `M1_HC` (`NO-GO`) due to four interconnected deficiencies:

1. **700 bp flank dilution:** AP3 design cores are `300 bp`, but the oracle was trained on `1,000 bp` windows where 70% consisted of surrounding flank.
2. **Blindness to closed and dinucleotide-shuffled DNA:** The training matrix contained almost exclusively open consensus peaks, causing the model to assign high scores to GC-matched random sequences (`K_slump_300` `P21cSC = 0.378` vs `0.120` for natural `M_PERSIST_300bp` cores).
3. **Single-replicate noise:** `55%–78%` of supported windows lacked a peak call in one replicate (`T0`), which diluted the cell-type and maturation signal (`T0 +0.4084` vs `T2_strikt +0.5449`).
4. **`P21cSC` channel starvation:** `P21cSC` has the lowest consensus signal and lowest fraction of positive peaks in `GSE150010`, causing unweighted MSE to be dominated by `P1SC` and brain channels.

This pre-registration locks the design of a native **`300 bp` replicate-clean ensemble oracle** (`SmallCNN300`, 3 seeds) and a strict stage-gate **`O1–O4`** on completely held-out `chr6` and `chr18`. A `NO-GO` outcome is a fully valid scientific finding; no thresholds are adjusted after the fact.

---

## 2. Assumptions

- **Reproducibility in `GSE150010` & `ENCODE_brain_mm10`:** Genuine open regulatory elements have peak calls (`signalValue ≥ 2.0`) with `≥ 1 bp` overlap between both biological replicates, whereas single-replicate peaks mainly represent technical threshold noise and are masked from the training loss.
- **Closed genomic negatives:** Genomic 300 bp regions with `0 bp` overlap against all 34 available narrowPeak/bed files in `GSE150010`, `GSE150010_histones`, and `ENCODE_brain_mm10` lack measurable chromatin activity in all six training populations (`pop = 0.0`, `pop_valid = True`).
- **Sequence encoding at 300 bp:** Core TF motifs and their local cooperative grammar (including nuclear receptors/`AGGTCA`, AP-1/`GACTCA`, and `SOX2`) fit within 300 bp around the summit (`summit ± 150 bp`).
- **Independent external mark:** `GSE224563` H3K4me1 CUT&Tag (`P21_SC` vs `P1_SC`) reflects genuine maturation switching at cochlear SC enhancers over `± 500 bp` around the window center.

---

## 3. Matrix Design (`data/processed/matrix_300_repro.parquet`, `PEAK_WIDTH = 300` bp)

- **Populations (`POPS_6`):**
  1. `P1SC`: `GSM4519366_P1SC_ATACseq_1.narrowPeak.gz`, `GSM4519367_P1SC_ATACseq_2.narrowPeak.gz` (`GSE150010`)
  2. `P1HC`: `GSM4519349_P1HC_ATACseq_1.narrowPeak.gz`, `GSM4519350_P1HC_ATACseq_2.narrowPeak.gz` (`GSE150010`)
  3. `P21cSC`: `GSM4519384_P21cSC_ATACseq_1.narrowPeak.gz`, `GSM4519385_P21cSC_ATACseq_2.narrowPeak.gz` (`GSE150010`)
  4. `P21uSC`: `GSM4519388_P21uSC_ATACseq_1.narrowPeak.gz`, `GSM4519389_P21uSC_ATACseq_2.narrowPeak.gz` (`GSE150010`)
  5. `BRAIN_P0_ATAC`: `ENCFF198WWJ.bed.gz`, `ENCFF552XOK.bed.gz` (`ENCODE_brain_mm10`)
  6. `BRAIN_P0_H3K27ac`: `ENCFF676TSV.bed.gz`, `ENCFF792TCD.bed.gz` (`ENCODE_brain_mm10`)
- **Chromosome filter and split:** Canonical chromosomes only `^chr([0-9]+|X)$` (`mm10`).
  - `test`: `chr6`, `chr18`
  - `val`: `chr9`, `chr13`
  - `train`: remaining `chr1–chr19, chrX`
- **Reproducible summits and 300 bp consensus windows:**
  - Each peak file is filtered to `signalValue ≥ 2.0`.
  - A peak in replicate 1 is reproducible iff it overlaps by `≥ 1 bp` (`r2.start < r1.end` and `r2.end > r1.start`) with at least one peak (`signalValue ≥ 2.0`) in replicate 2 of the same population (symmetrically for replicate 2 against replicate 1).
  - Summit calculation: `start + peak` if `peak ≥ 0` (narrowPeak), otherwise `start + (end - start) // 2` (ENCODE bed).
  - All reproducible summits across all 6 populations are sorted by `(chrom, summit)` and greedily selected into **non-overlapping `300 bp` windows** (`[summit - 150, summit + 150)` with `start ≥ 0`, `end ≤ chrom_size`, `start ≥ last_end`).
- **Leakage-safe normalization:**
  - For each population and replicate, the raw window-maximum `signalValue` is computed over the consensus windows.
  - The per-replicate normalization constant `m_rep` is computed **SOLELY over `train`-chromosome consensus windows (`split == "train"`)** as the mean of the window-maximum signal (excluding any closed negatives). The constant is saved in `matrix_300_repro.meta.json` and applied to `train`, `val`, and `test`: `s_rep = raw_sig / m_rep`.
- **Per-channel replicate masking (`pop`):**
  - `has1 = (raw_sig_r1 > 0)`, `has2 = (raw_sig_r2 > 0)`.
  - `pop_raw = 0.5 * (s_r1 + s_r2)` (unfiltered replicate mean, for `T0_300` diagnostics).
  - `pop = 0.5 * (s_r1 + s_r2)` when *both* replicates have a peak (`has1 & has2`), otherwise `0.0`.
  - `pop_valid = True` when *both* replicates have a peak (`has1 & has2`) OR *neither* replicate has a peak (`~has1 & ~has2`); `False` when exactly *one* replicate has a peak (`has1 ^ has2`). The `pop_valid` column is used to mask ambiguous single-replicate peaks out of the training loss.
- **True closed 300 bp genomic negatives (`is_closed_neg = True`):**
  - Sampled with fixed seed (`20261122`) to **`30,000` (`train`)**, **`5,000` (`val`)**, and **`5,000` (`test`)** mutually non-overlapping 300 bp windows with no `N` (`0` `N` bases), within `[100,000, chrom_size - 100,000 - 300)` and with **`0 bp` overlap against all 34** narrowPeak/bed files in `GSE150010` (8 files), `GSE150010_histones` (22 files), and `ENCODE_brain_mm10` (4 files), regardless of `signalValue`.
  - All 6 channels have `pop = 0.0`, `pop_raw = 0.0`, and `pop_valid = True`.
- **Existing matrices untouched:** `peak_matrix.parquet` and `peak_matrix_v2.parquet` are never modified.

---

## 4. Model Architecture, Augmentation, Loss Function, and Training

- **Architecture (`SmallCNN300`, 6 output channels `POPS_6`, input `(B, 4, 300)`):**
  - **3 pooling stages (`300 → 150 → 75 → 37`):**
    1. `Conv1d(4 → 128, k=15, padding=7) + BatchNorm1d + GELU + MaxPool1d(2)` (`→ 150`)
    2. `Conv1d(128 → 128, k=5, padding=2) + BatchNorm1d + GELU + MaxPool1d(2)` (`→ 75`)
    3. `Conv1d(128 → 128, k=5, padding=2) + BatchNorm1d + GELU + MaxPool1d(2)` (`→ 37`)
  - **3 dilated convolution blocks (`pool = 0`, channel widths `128 → 192 → 256`):**
    4. `Conv1d(128 → 192, k=5, d=1, padding=2) + BatchNorm1d + GELU`
    5. `Conv1d(192 → 256, k=5, d=2, padding=4) + BatchNorm1d + GELU`
    6. `Conv1d(256 → 256, k=5, d=4, padding=8) + BatchNorm1d + GELU`
  - **Head:** concatenated `AdaptiveAvgPool1d(1) + AdaptiveMaxPool1d(1)` (`256 + 256 = 512`) → `Dropout(0.2)` → `Linear(512, 6)`.
- **Target scale:** `y = log1p(pop)` (unitless after `train` normalization).
- **Online augmentation (`train` only):**
  - 50% reverse complement (`x[:, ::-1, ::-1]` in one-hot space).
  - With `p = 0.15` per open window (windows with at least one positive channel in `y > 0`), the sequence is replaced online with a **dinucleotide-shuffled copy** (vectorized dinucleotide-preserving resampling from the window's own 4×4 transition matrix) and the target is set to **`y = 0.0`**, **`valid = True`** across all 6 channels.
- **Loss function (weights computed solely on `train`):**
  1. **Masked inverse-prevalence-balanced MSE in `log1p` space:**  
     For each channel $c \in \{0,\dots,5\}$, computed over valid (`valid_train[:, c] == True`) training windows:  
     $N_{\text{pos},c} = \sum \mathbb{I}(y_{\text{train},c} > 0 \land v_c)$, $N_{\text{neg},c} = \sum \mathbb{I}(y_{\text{train},c} = 0 \land v_c)$, $N_{\text{train}} = |\text{train}|$.  
     The weights $w_{\text{pos},c} = \frac{N_{\text{train}}}{2\,N_{\text{pos},c}}$ and $w_{\text{neg},c} = \frac{N_{\text{train}}}{2\,N_{\text{neg},c}}$ ensure that (a) positives and zeros contribute 50/50 within each channel and (b) every channel has the same expected total weight over `train` (addressing `P21cSC` channel starvation). Loss:  
     $$\mathcal{L}_{\text{bal}} = \frac{\sum_{i,c} v_{i,c}\,w_{i,c}\,(\hat{y}_{i,c} - y_{i,c})^2}{\sum_{i,c} v_{i,c}\,w_{i,c} + 10^{-8}}$$
  2. **Pairwise contrast MSE (`+ 0.25 × L_kontrast`):**  
     Over the four pairs $\mathcal{P} = \{(\text{P21cSC}, \text{P1HC}), (\text{P21cSC}, \text{P21uSC}), (\text{P1SC}, \text{P1HC}), (\text{P21cSC}, \text{BRAIN\_P0\_ATAC})\}$, computed on valid pairs ($v_{i,a} \land v_{i,b}$):  
     $$\mathcal{L}_{\text{kontrast}} = \frac{1}{|\mathcal{P}|}\sum_{(a,b)\in\mathcal{P}} \frac{\sum_i (v_{i,a}\land v_{i,b})\,\big[(\hat{y}_{i,a}-\hat{y}_{i,b}) - (y_{i,a}-y_{i,b})\big]^2}{\sum_i (v_{i,a}\land v_{i,b}) + 10^{-8}}$$
  - Total loss: $\mathcal{L} = \mathcal{L}_{\text{bal}} + 0.25\,\mathcal{L}_{\text{kontrast}}$ (the same `train` weights are used on `val` for leakage-free `val_loss`).
- **Optimization and performance (Rule 14):**
  - 3 independent seeds: **`20261122`**, **`20261123`**, **`20261124`**.
  - `15` epochs `AdamW(lr=1e-3, weight_decay=1e-2)` + `CosineAnnealingLR(T_max=15)`, batch size `256`, gradient clipping `1.0` on `cuda` (RTX 4070).
  - `train` and `val` are pre-encoded once in RAM with `otoswitch.encoding.one_hot_batch(..., seq_len=300)` (`uint8` → `float32` on GPU) to eliminate FASTA I/O during training; wall-clock time per epoch is measured and logged in `training_history.json`. Best epoch is saved based on `val_loss` (`chr9`, `chr13`).

---

## 5. Ensemble Prediction and Evaluation Protocol on `chr6`/`chr18`

- **3-seed ensemble:** For each sequence, the three models' outputs are computed in `log1p` space $\hat{y}^{(s)} \in \mathbb{R}^6$, averaged: $\bar{y} = \frac{1}{3}\sum_s \hat{y}^{(s)}$, and back-transformed: $\hat{p} = \text{expm1}(\text{clip}(\bar{y}, 0, \infty))$. In addition, all individual seeds are evaluated with $\hat{p}^{(s)} = \text{expm1}(\text{clip}(\hat{y}^{(s)}, 0, \infty))$.
- **Bootstrap:** `N_boot = 2000`, `seed = 20261122`. Paired bootstrap on correlations (`O1`, `O2`, `O4`) using the same resampling indices for the model and all control arms; stratified bootstrap (resampling separately within positive and negative classes) for AUROC (`O3`).
- **Mandatory control arms (Rule 2):**
  1. `modell` (main signal)
  2. `kontroll_naiv` (`norm(pred_a + pred_b)`)
  3. `kontroll_gc` (`(G + C)/(A + C + G + T)` in the 300 bp window)
  4. `kontroll_fel_kontrast` (`P21uSC/P1HC` for `O1`; `P21uSC/P21cSC` for `O2`; `P21uSC/P1SC` for `O4`)
  5. `kontroll_neonatal` (`log_ratio(pred_P1SC, pred_P1HC)`)
  6. `kontroll_permuterad` (random permutation of ground truth)

---

## 6. Pre-registered Stage-Gate Criteria (`O1–O4`) and Failure Scenarios (Rule 13)

### `O1_K_HC_REPRO` — Mature Cochlear SC vs Hair Cell (`log2(P21cSC / P1HC)`)
- **Requirement (ensemble):**
  1. On reproducible 300 bp test windows on `chr6`/`chr18` (`((P21cSC > 0) | (P1HC > 0)) & P21cSC_valid & P1HC_valid`): Spearman **`ρ ≥ 0.35`** AND paired bootstrap (`N = 2000`) positively excludes `0` (95% CI lower bound `> 0`) against **naive**, **GC**, **wrong contrast (`P21uSC/P1HC`)**, and **neonatal surrogate (`P1SC/P1HC`)**.
  2. On `Arm B_300` (`20,000` random non-overlapping 300 bp windows without `N` on `chr6`/`chr18`, normalized solely with the `train` consensus constants and filtered to reproducible windows with signal `((P21cSC > 0) | (P1HC > 0)) & P21cSC_valid & P1HC_valid`): paired bootstrap margin over **naive** and **neonatal** has 95% CI lower bound `> 0`.
  3. *(Diagnostic, unthresholded)*: Report raw `T0_300` (`log2(P1SC_raw / P1HC_raw)` where `(P1SC_raw > 0) | (P1HC_raw > 0)`) and `Arm B_300_raw`.
- **Biological rationale:** A self-silencing adult SC enhancer must distinguish `P21cSC` from `P1HC` directly within the 300 bp core better than general chromatin openness, GC content, utricular supporting cells, and the neonatal P1 program, both at known elements and random genomic positions.
- **Failure scenario:** *This criterion fails if* the model outside the training chromosomes stays below `ρ = 0.35`, or fails to significantly beat naive openness, GC, the utricular contrast, or neonatal `P1SC/P1HC` — which would show that 300 bp focusing and replicate masking were insufficient to give the `P21cSC` channel a strong and specific mature supporting-cell signal.

### `O2_K_UTR` — Cochlear Organ Specificity at P21 (`log2(P21cSC / P21uSC)`)
- **Requirement (ensemble):** On reproducible 300 bp test windows on `chr6`/`chr18` (`((P21cSC > 0) | (P21uSC > 0)) & P21cSC_valid & P21uSC_valid`): Spearman **`ρ ≥ 0.25`** AND paired bootstrap positively excludes `0` (95% CI lower bound `> 0`) against **naive**, **GC**, **wrong contrast (`P21uSC/P21cSC`)**, and **neonatal (`P1SC/P1HC`)**.
- **Biological rationale:** `P21cSC` (cochlea) and `P21uSC` (utricle) are the same cell type (*Lfng-GFP*+) at the same age (P21) in different organs. The criterion tests whether the 300 bp oracle has learned pure cochlear cis-grammar independent of age and general supporting-cell identity.
- **Failure scenario:** *This criterion fails if* the model does not reach `ρ ≥ 0.25` on `K_UTR` or falls back to naive, GC, or neonatal surrogate controls — which would show that the `P21cSC` channel lacks cochlea-unique grammar relative to utricle.

### `O3_SLUMP_OCH_PERSIST` — Distal `M_PERSIST_TEST` Discrimination Against Random, Shuffled DNA, Transient P1SC, and Brain
- **Selection of `M_PERSIST_TEST` on `chr6`/`chr18` (`edge_dist_to_tss > 2000` bp against `ncbiRefSeqCurated.txt.gz`, zero `N`):**
  - Primary selection: `P21cSC > 2.0`, `P21cSC_valid == True`, `P1HC_raw == 0.0`, `P21uSC_raw < 0.5`, `BRAIN_P0_ATAC_raw == 0.0`, `BRAIN_P0_H3K27ac_raw == 0.0`.
  - Pre-registered fallback if `n < 25`: among distal reproducible `P21cSC`-exclusive test windows (`P21cSC > 0 & P21cSC_valid & P1HC_raw == 0 & P21uSC_raw < 0.5 & BRAIN_P0_ATAC_raw == 0 & BRAIN_P0_H3K27ac_raw == 0`), select top-50 sorted descending by `P21cSC` (if `< 25` there too, relax `P21uSC_raw < 0.5` to `P21uSC_raw < P21cSC` and take top-50 by `P21cSC`; exact selection tier logged in JSON).
- **Four mandatory subcriteria (all must pass for the ensemble):**
  1. **Against GC-matched `K_slump_300`** (`5:1` GC-matched distal `> 2 kb` closed test windows on `chr6`/`chr18` within `±0.02` GC, falling back to `1:1` if the pool requires it) on `pred_P21cSC`: **`AUROC ≥ 0.85`** AND **`median(M_PERSIST_TEST) > 2.0 × median(K_slump_300)`**.
  2. **Against dinucleotide-shuffled copies `K_blandad_300`** (`5` exact Altschul-Erickson dinucleotide-shuffled copies per `M_PERSIST_TEST` sequence) on `pred_P21cSC`: **`AUROC ≥ 0.80`**.
  3. **Against GC-matched distal `M_TRANSIENT_TEST`** on `chr6`/`chr18` (`P1SC > 2.0`, `P1SC_valid == True`, `P1HC_raw == 0.0`, `P21cSC_raw < 0.2`, `1:1` GC-matched within `±0.02`; fallback if `< 25`: `P1SC > 1.0 & P21cSC_raw < 0.5` top-50 GC-matched) on `log2((pred_P21cSC + 0.01) / (pred_P1SC + 0.01))`: **`AUROC ≥ 0.65`** and **95% CI lower bound `> 0.55`**.
  4. **Against brain-open test windows** (`BRAIN_P0_ATAC > 2.0`, `BRAIN_P0_ATAC_valid == True` on `chr6`/`chr18`) on `log2((pred_P21cSC + 0.01) / (pred_BRAIN_P0_ATAC + 0.01))`: **`AUROC ≥ 0.70`**.
- **Biological rationale:** Directly addresses the critical deficiency from `docs/fas2_mogen_syntes.md` where the old `SmallCNN` scored `M_PERSIST_300bp` lower than random sequences. A usable generator objective must (1) score genuine mature cochlear enhancers clearly higher than random DNA of equal GC content, (2) require ordered TF motif grammar over dinucleotide composition, (3) distinguish persistent mature enhancers from transient neonatal `P1SC` enhancers at equal GC content, and (4) separate `P21cSC` from CNS-active elements (Rule 11: zero CNS leakage).
- **Failure scenario:** *This criterion fails if* `pred_P21cSC` still collapses against GC-matched random sequences (`AUROC < 0.85` or median ratio `≤ 2.0`) or against dinucleotide-shuffled copies (`AUROC < 0.80`), or if the oracle's contrasts cannot distinguish `M_PERSIST_TEST` from GC-matched `M_TRANSIENT_TEST` (`AUROC < 0.65` or lower CI `≤ 0.55`) or brain-open regions (`AUROC < 0.70`) respectively — which would mean the oracle is still driven by GC baselines or neonatal/CNS-shared openness and is unusable for AP3 design.

### `O4_EXT_MOGNAD` — Independent Maturation Contrast on `GSE224563` H3K4me1 `bigWig`
- **Requirement (ensemble):** On `chr6`/`chr18` across all reproducible SC consensus windows (`((P21cSC > 0) | (P1SC > 0)) & P21cSC_valid & P1SC_valid`) where raw genome-normalized `GSE224563` H3K4me1 `bigWig` coverage (`GSM7026030/31` `P21_SC` vs `GSM7026018/19` `P1_SC`) is measured over `± 500 bp` around the window center:
  - Spearman **`ρ ≥ 0.15`** between `log2((pred_P21cSC + 0.01) / (pred_P1SC + 0.01))` and `log2((bw_P21_SC + 0.05) / (bw_P1_SC + 0.05))`
  - **AND** paired bootstrap positively excludes `0` (95% CI lower bound `> 0`) against **naive (`norm(pred_P21cSC + pred_P1SC)`)**, **GC**, and **neonatal (`log_ratio(pred_P1SC, pred_P1HC)`)**.
- **Biological rationale:** In the old model, `M_EXT` gave only `+0.0155` over the neonatal surrogate on H3K4me1 bigWig, revealing that the correlation was driven by SC-vs-HC rather than maturation. Here the maturation axis itself (`P21SC / P1SC`) is tested directly against an independent lab's continuous CUT&Tag coverage without peak-caller artifacts.
- **Failure scenario:** *This criterion fails if* the model's predicted `P21cSC/P1SC` shift gives `ρ < 0.15` against `GSE224563` H3K4me1 `P21_SC/P1_SC`, or fails to significantly beat naive openness, GC, and the neonatal `P1SC/P1HC` control — which would show that the predicted maturation difference does not generalize outside `GSE150010`'s peak calls.

### Overall Go/No-Go Decision
- **`GO`:** Requires **all four criteria (`O1_K_HC_REPRO`, `O2_K_UTR`, `O3_SLUMP_OCH_PERSIST`, `O4_EXT_MOGNAD`) to pass** for the 3-seed ensemble **and** every individual seed (`20261122`, `20261123`, `20261124`) to exhibit the **same positive sign** (i.e., `ρ > 0` and positive point margin `modell − kontroll > 0` for the required controls in `O1`, `O2`, `O4`, and `AUROC > 0.50` and `mediankvot > 1.0` on all four subtests in `O3`).
- **`NO-GO`:** If any of `O1–O4` fails for the ensemble or if individual seeds flip sign.
