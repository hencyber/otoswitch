# Pre-registration: Evaluation of Mature Chromatin Oracle (`P21cSC`, Plan B)

> *English translation of the original Swedish pre-registration (original timestamped commit preserved in git history). No thresholds, numbers, or criteria were modified.*

**Written:** 2026-12-02, prior to implementation and execution. **Committed separately before scripts and tests are written (Rule 4).**
**Genome build:** `mm10` (GRCm38).
**Data-leakage gate:** `contains_alphagenome_output = false`. The test chromosomes `chr6` and `chr18` (carrying *Atoh1* and *Pou4f3*, respectively) were never seen during training or model selection of `results/planb/model_best.pt`.

---

## 1. Scientific Question (Stage-Gate Prior to Adult/Mature Enhancer Design)

The existing four-channel model `results/planb/model_best.pt` (`SmallCNN` in `scripts/train_planb.py`, output channels `POPS = ['P1SC', 'P1HC', 'P21cSC', 'P21uSC']`) was trained on ATAC-seq from `GSE150010` and has previously been evaluated only on the neonatal cell-type contrast `log2(P1SC / P1HC)` (`ρ = +0.4084` on peak-anchored windows, `+0.2991` in Plan B v2 on random windows with signal).

Ahead of any enhancer design targeted at mature cochlear supporting cells, a decisive stage-gate question arises:

> Can `results/planb/model_best.pt`, on completely held-out `chr6` and `chr18`, predict chromatin selectivity for **mature cochlear supporting cells (`P21cSC`)** against both hair cells (`P1HC`) and mature utricular supporting cells (`P21uSC`) — and does the `P21cSC` channel carry genuine mature information beyond the neonatal `P1SC/P1HC` axis?

A negative outcome (`NO-GO`) is a fully valid scientific finding that stops further design based on this model without post hoc adjustment of thresholds.

---

## 2. Model, Scale, Contrasts, and Metrics

- **Model:** `SmallCNN` loaded from `results/planb/model_best.pt` (trained with `RANDOM_SEED = 20261122`, `val_loss = 0.2377` on `chr9`/`chr13`).
- **Encoding and prediction scale:** 1,000 bp DNA sequence from `data/raw/genome/mm10.fa` is one-hot encoded with `otoswitch.encoding.one_hot_batch` (bit-identical to `train_planb.one_hot` / `eval_planb.one_hot`). Model outputs in `log1p` space are back-transformed identically to `eval_planb.predict` via:
  $$\hat{y} = \exp(\max(\text{out}, 0)) - 1 = \text{expm1}(\text{clip}(\text{out}, 0, \text{None}))$$
  Run on `cuda` (canonical GPU device) with batch size 256.
- **Contrast metric:** `otoswitch.metrics.log_ratio(a, b)`:
  $$\text{log\_ratio}(a, b) = \log_2\!\left(\frac{\text{norm}(a) + 10^{-3}}{\text{norm}(b) + 10^{-3}}\right), \quad \text{norm}(x) = \frac{x}{\bar{x}} \text{ if } \bar{x} > 0$$
- **Correlation metric:** Spearman `ρ` (`otoswitch.metrics.spearman`), predicted log-ratio vs. measured log-ratio (delta-vs-delta, Rule 3).
- **Paired bootstrap:** `N = 2000` bootstrap resamples with `RANDOM_SEED = 20261122`. For each window set, the same 2,000 index vectors are drawn for the primary model and all control arms, so that the difference $\Delta\rho = \rho(\text{model}) - \rho(\text{control})$ is computed paired per bootstrap replicate with a 95% confidence interval (2.5th and 97.5th percentiles).

### Two Predefined Contrasts on `chr6`/`chr18`

1. **`K_HC` = `log2(P21cSC / P1HC)`** — mature cochlear supporting cell vs. hair cell. Tests whether the model distinguishes mature supporting-cell chromatin from hair-cell chromatin.
2. **`K_UTR` = `log2(P21cSC / P21uSC)`** — mature cochlear supporting cell vs. mature utricular supporting cell (same age P21, same *Lfng-GFP* sorting, different organ). Tests cochlear specificity independent of age and general supporting-cell identity.

---

## 3. Evaluation Arms (Arm A and Arm B)

Under the binding rule in `docs/slumpregioner_resultat.md`, every `ρ` must be reported with both the peak-anchored arm (A) and the random arm (B) alongside it:

- **Arm A (peak-anchored test windows):** All windows in `data/processed/peak_matrix.parquet` with `split == "test"` and `chrom in {"chr6", "chr18"}` where at least one of the contrast's two populations has measured signal `> 0`.
- **Arm B (random windows with signal):** `20,000` random, mutually non-overlapping 1,000 bp windows on `chr6`/`chr18` (`RANDOM_SEED = 20261122`, at least 3 Mb from chromosome ends, at most 10% N bases i.e. `N ≤ 100`), computed against `GSE150010` narrowPeak and filtered to windows where at least one of the contrast's two populations has signal `> 0`.
  - **Critical normalization rule (see `scripts/slumpregioner.py` lines 10–15):** Each narrowPeak replicate is divided by its normalization constant (mean of window-maximum `signalValue`) computed over **all consensus windows in `peak_matrix.parquet`**, **never** over the random windows themselves. Replicates are then averaged per population.
- **Reproduction anchor `T0`:** Test windows in `peak_matrix.parquet` (`split == "test"`, `chr6`/`chr18`) with `(P1SC > 0) | (P1HC > 0)` for the contrast `log2(P1SC / P1HC)`.

---

## 4. Mandatory Control Arms (Rule 2)

Every arm and contrast is run and reported with at least these five comparison arms (paired bootstrap against the primary prediction):

| # | Control arm | Definition for `K_HC` | Definition for `K_UTR` | What it tests |
|---|---|---|---|---|
| 1 | **Naive openness baseline** | `norm(pred_P21cSC + pred_P1HC)` | `norm(pred_P21cSC + pred_P21uSC)` | Does the model beat pure "where is chromatin open"? |
| 2 | **Neonatal surrogate control** | `log_ratio(pred_P1SC, pred_P1HC)` | `log_ratio(pred_P1SC, pred_P1HC)` | Does `P21cSC` carry distinct mature signal beyond neonatal SC-vs-HC? |
| 3 | **Wrong contrast** | `log_ratio(pred_P21uSC, pred_P1HC)` | `log_ratio(pred_P21uSC, pred_P21cSC)` | For `K_HC`: organ-swapped mature SC vs. HC. For `K_UTR`: inverted polarity (expected `≈ −ρ(model)`). |
| 4 | **GC content** | `(G + C) / (A + C + G + T)` | `(G + C) / (A + C + G + T)` | Does the model beat trivial sequence composition? |
| 5 | **Permuted labels** | Random permutation of measured `K_HC` | Random permutation of measured `K_UTR` | Pipeline noise / null reference. |

---

## 5. External Raw-Data Validation (`M_EXT`) on `GSE224563`

To test whether the model's `log2(P21cSC / P1HC)` holds against an independent lab, a different epigenomic mark (H3K4me1 CUT&Tag), and **raw continuous coverage** without others' peak calls, Nguyen et al. (`data/raw/GSE224563/`) is evaluated:

- **Compared populations:**
  - `P21_SC` H3K4me1: `GSM7026030_P21_SC_H3K4me1_CutnTag_rep1.bw` + `GSM7026031_P21_SC_H3K4me1_CutnTag_rep2.bw`
  - `P1_HC` H3K4me1: `GSM7026016_P1_HC_H3K4me1_CutnTag_rep1.bw` + `GSM7026017_P1_HC_H3K4me1_CutnTag_rep2.bw`
- **Coverage and genome normalization:** Mean per 1,000 bp window via `pyBigWig` (`stats(..., type="mean")`), divided per replicate by its genome-wide mean `sumData / max(nBasesCovered, 1)` from the bigWig header (identical to `scripts/replikering_h3k4me1.py`), after which the two replicates are averaged per population.
- **Window set and background-median filter:** Starts from all consensus windows on `chr6`/`chr18` in `peak_matrix.parquet` (`split == "test"`). For each bigWig population, a genomic background median (`bg_med`) is computed over the `20,000` random 1,000 bp windows on `chr6`/`chr18` (the same random windows generated for Arm B before ATAC filtering). Consensus windows are retained where `bw_P21_SC > bg_med_P21_SC` **or** `bw_P1_HC > bg_med_P1_HC`.
- **Contrast and controls:** Measured `log_ratio(bw_P21_SC[keep], bw_P1_HC[keep])` is compared against the model's `log_ratio(pred_P21cSC, pred_P1HC)` and all five control arms (including paired bootstrap against `naiv` and `GC`).

---

## 6. Pre-registered Go/No-Go Criteria

Every criterion has an explicit biological rationale and a concrete failure scenario (Rule 13).

### `M0` — Reproduction Gate on `T0`
- **Requirement:** On `T0` in `peak_matrix.parquet` (`split == "test"`, `chr6`/`chr18`, `(P1SC > 0) | (P1HC > 0)`), the model's `log_ratio(pred_P1SC, pred_P1HC)` must give `ρ = +0.4084 ± 0.002`.
- **Biological/methodological rationale:** Confirms that the right model weights, sequence encoding, `expm1` scale, and contrast calculation are used before interpreting new mature contrasts.
- **Failure scenario:** *This criterion fails if* our evaluation pipeline deviates from the established `eval_planb.py` calculation (e.g., via faulty normalization, wrong channels, or broken encoding) such that the `T0` correlation deviates by more than `0.002` from `+0.4084`, in which case no subsequent conclusion is valid.

### `M1_HC` — Mature Cochlear SC vs. Hair Cell (`K_HC`) in Arm A and Arm B
- **Requirement:** On `K_HC`:
  1. In Arm A: `ρ ≥ 0.30` **and** paired bootstrap `ρ(model) - ρ(naiv) > 0` (lower 95% CI bound `> 0`).
  2. In Arm B: paired bootstrap `ρ(model) - ρ(naiv) > 0` (lower 95% CI bound `> 0`).
- **Biological rationale:** For synthetic enhancer design meant to be active in adult/mature supporting cells yet silent in hair cells, the oracle must separate `P21cSC` from `P1HC` both at known open elements (Arm A) and in random windows with signal outside consensus peaks (Arm B), better than a pure openness detector.
- **Failure scenario:** *This criterion fails if* outside the training chromosomes the model fails to reach at least moderate correlation (`ρ < 0.30`) on `K_HC` in Arm A or drops to the naive openness baseline level in Arm A or Arm B — showing that the model either lacks power in the `P21cSC` channel or merely detects general open chromatin when `P21cSC` is compared against `P1HC`.

### `M2_NEONATAL_SEP` — Distinct Mature Information Beyond Neonatal `P1SC/P1HC`
- **Requirement:** In Arm A for **at least one** of `K_HC` or `K_UTR`, paired bootstrap `ρ(mature prediction) - ρ(neonatal log2(P1SC / P1HC)) > 0` (lower 95% CI bound `> 0`).
- **Biological rationale:** Cochlear supporting cells at P1 and P21 share core cell-type identity yet undergo extensive epigenomic rewiring (e.g., closure of class 2 enhancers and activation of mature enhancers). If the `P21cSC` channel does not beat the already known neonatal `P1SC/P1HC` prediction, the model lacks unique mature information.
- **Failure scenario:** *This criterion fails if* the neonatal surrogate control `log2(P1SC / P1HC)` predicts both `K_HC` and `K_UTR` as well as or better than the model's mature contrasts in Arm A, which would prove that the `P21cSC` channel has not captured maturation-specific sequence grammar and merely reproduces general SC-vs-HC difference.

### `M3_UTR` — Cochlear Organ Specificity at P21 (`K_UTR`)
- **Requirement:** On `K_UTR` in Arm A:
  1. `ρ ≥ 0.20` **and**
  2. paired bootstrap `ρ(model) - ρ(naiv) > 0` (lower 95% CI bound `> 0`) **and**
  3. paired bootstrap `ρ(model) - ρ(neonatal log2(P1SC / P1HC)) > 0` (lower 95% CI bound `> 0`).
- **Biological rationale:** `P21cSC` (cochlea) and `P21uSC` (utricle) are the same cell type (*Lfng-GFP*+ supporting cells) at the exact same age (P21) in two different organs. This contrast measures pure cochlea-specific mature chromatin selectivity free of age differences or general supporting-cell identity.
- **Failure scenario:** *This criterion fails if* the model cannot separate mature cochlear supporting cells from utricular supporting cells (`ρ < 0.20`), or if its prediction fails to beat the openness baseline and neonatal SC/HC surrogate — showing that the model learned pan-organ supporting-cell chromatin rather than cochlea-specific mature elements.

### `M4_EXT` — Secondary Cross-Lab Criterion on Raw H3K4me1 bigWig (`M_EXT`)
- **Requirement:** On `M_EXT` (`chr6`/`chr18` consensus windows above background median against `GSE224563` H3K4me1 `log2(P21_SC / P1_HC)`):
  1. `ρ > 0.15` **and**
  2. paired bootstrap `ρ(model) - ρ(naiv) > 0` (lower 95% CI bound `> 0`) **and**
  3. paired bootstrap `ρ(model) - ρ(GC) > 0` (lower 95% CI bound `> 0`).
- **Biological rationale:** Tests whether the ATAC model's mature `P21cSC/P1HC` difference reproduces an independent enhancer-associated histone mark (H3K4me1 CUT&Tag) from another laboratory using continuous bigWig signal without external peak calls.
- **Failure scenario:** *This criterion fails if* the correlation against `GSE224563` H3K4me1 falls below `0.15` or does not significantly exceed both naive openness and GC content, indicating that the model's mature contrast is either limited to ATAC-specific/GSE150010-specific properties or lacks support in independent enhancer coverage.

### Overall Go/No-Go Decision
- **`GO`:** Requires all four primary criteria **`M0`**, **`M1_HC`**, **`M2_NEONATAL_SEP`**, and **`M3_UTR`** to pass.
- **`NO-GO`:** If any of `M0`, `M1_HC`, `M2_NEONATAL_SEP`, or `M3_UTR` fails.
- `M4_EXT` is a secondary cross-lab criterion reported explicitly alongside `GO`/`NO-GO` to assess external generalizability.

---

## 7. What May Not Be Changed After Pre-registration

- No thresholds, populations, contrast definitions, or window-filtering rules are adjusted after the script has been run on `chr6`/`chr18`.
- `docs/decisions.md` and `docs/sjalvgranskning.md` are not touched.
- Results are saved to `results/mogen_orakel_<stamp>.json` with `"genome_build": "mm10"`, `"contains_alphagenome_output": false`, git commit, timestamp, and all control arms.
