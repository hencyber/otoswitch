# Results: Replicate Concordance in GSE150010 (Self-Audit Item 2)

**Pre-registration:** [`docs/idr_prereg.md`](../docs/idr_prereg.md), commit `21fe3f7`.
**Run on:** [`scripts/replikat_idr.py`](../scripts/replikat_idr.py), commit `73d229c`, genome build `mm10`, `contains_alphagenome_output: false`, timestamp `2026-12-02T01:20:40+00:00`.
**Raw data / report:** [`results/replikat_idr_20261202-022408.json`](../results/replikat_idr_20261202-022408.json).
**Outcome:** **GO (ground truth is stable)** — `I0`, `I1`, `I3a`, and `I3b` pass. `V1` and `V2` fail as expected on synthetic validation/quantization; no IDR figure is computed or reported for GSE150010.

---

## 0. Bug Report from the First Run Attempt (`CHROMSIZES` and `--dry-run`)

In the original version of `scripts/replikat_idr.py` (`d798bf6`), step `I1` crashed with `FileNotFoundError` at line 46:

- **Cause:** `CHROMSIZES` pointed to `data/raw/ucsc_mm10/mm10.chrom.sizes`, which does not exist in the project; the actual file is at `data/raw/genome/mm10.chrom.sizes`.
- **Why `--dry-run` missed the bug:** `--dry-run` ran only `V1` and `V2` on synthetic data and exited before `I1–I4` without verifying that external input files existed on disk.
- **Fix (commit `73d229c`, before the real run):** `CHROMSIZES` was changed to `ROOT / "data" / "raw" / "genome" / "mm10.chrom.sizes"`, and `--dry-run` was extended with `kontrollera_indatafiler()` checking all 11 required files (`CHROMSIZES`, `MATRIX`, `MODEL`, and the 8 `narrowPeak.gz` files in `C.MEASURED`). Unit tests verifying both the file paths and that `--dry-run` returns a non-zero exit code on a missing file were added to `tests/test_replikat_intervall.py`.

---

## 1. Tool Validation and Fork (`V1`, `V2`, and Diagnostic Ladder)

Run with `idr` 2.0.3 (`nboley/idr`, `numpy.int` → `int` at lines 293–294 of `idr/idr.py`) on synthetic data (5,000 correlated + 5,000 independent regions, seed `20261122`, gate `IDR ≤ 0.05`).

### `V1` and `V2` (Pre-registered)

| step | resolution | gap | n called | recall | precision | requirement | outcome |
|---|---|---|---|---|---|---|---|
| **V1** | continuous | 1.0 | 2,793 | 0.5296 | 0.9481 | recall ≥ 0.90 & precision ≥ 0.90 | **FAIL** |
| **V2** | 58 quantiles | 1.0 | 2,972 | 0.5564 | 0.9361 | min(recall, precision) ≥ 0.70 | **FAIL (IDR inapplicable)** |

### Diagnostic Ladder (Unthresholded): Separation × `GSM4519350`'s 48.6% Tie Lattice

Because `V1` failed at `gap = 1.0`, the diagnostic ladder (`--stege`) was run to distinguish a broken `idr` build from overly difficult synthetic separation versus collapse caused by the tie lattice in `GSM4519350` (where 48.6% of peaks share the exact same `signalValue`).

| gap | arm | n called | recall | precision |
|---:|---|---:|---:|---:|
| 1.0 | continuous | 2,793 | 0.5296 | 0.9481 |
| 1.0 | `GSM4519350` lattice | 1,638 | 0.3204 | 0.9780 |
| 2.0 | continuous | 4,849 | 0.9224 | 0.9511 |
| 2.0 | `GSM4519350` lattice | 2,538 | 0.4932 | 0.9716 |
| 3.0 | continuous | 5,088 | 0.9898 | 0.9727 |
| 3.0 | `GSM4519350` lattice | 2,634 | 0.5120 | 0.9719 |

**Interpretation:** On continuous scores, `idr` 2.0.3 reaches recall `0.9224` at `gap = 2.0` and `0.9898` at `gap = 3.0` (precision `0.9511`–`0.9727`) — so the tool and EM convergence work. When the exact same data are placed on `GSM4519350`'s real lattice, recall stalls at `0.4932`–`0.5120`: nearly half of all genuinely reproducible peaks cannot be recovered at IDR ≤ 0.05. In accordance with the pre-registration, no IDR figures are reported for GSE150010, and overlap and replicate metrics (`I1–I4`) serve as the primary test.

---

## 2. Replicate Concordance per Population (`I1`)

Fraction of peaks in the smaller replicate (`chr1–19`, `chrX`) overlapping ≥ 1 bp in the larger replicate, against 10 within-chromosome random shuffles preserving length distribution. Requirement: ratio ≥ 2.0 **and** observed fraction > `noll_max` in all four populations.

| population | n peaks (r1 / r2) | n query peaks | observed overlap | null mean | null max | ratio | outcome |
|---|---|---|---|---|---|---|---|
| `P1SC` | 174,997 / 141,370 | 141,245 | 0.6544 | 0.0474 | 0.0481 | 13.80× | **PASS** |
| `P1HC` | 112,658 / 419,011 | 112,501 | 0.6800 | 0.0577 | 0.0591 | 11.78× | **PASS** |
| `P21cSC` | 78,738 / 83,001 | 78,618 | 0.4454 | 0.0166 | 0.0174 | 26.86× | **PASS** |
| `P21uSC` | 130,838 / 211,151 | 130,715 | 0.5464 | 0.0411 | 0.0418 | 13.31× | **PASS** |

All four populations pass at 11.8×–26.9× above chance. Even in `P1HC`, where replicate 2 has 419,011 peaks, random overlap stays at `0.0591` (vs. `0.6800` observed); the density warning in `I1` is therefore not triggered.

---

## 3. Single-Replicate-Supported Ground Truth Across the Full Consensus Matrix (`I2`)

All `505,637` consensus windows in `data/processed/peak_matrix.parquet` (descriptive, no threshold).

| population | both replicates | one replicate | neither | fraction of supported that are single-replicate | consistency with matrix |
|---|---|---|---|---|---|
| `P1SC` | 0.1730 | 0.2111 | 0.6159 | **54.95%** | 1.000000 |
| `P1HC` | 0.1395 | 0.4957 | 0.3648 | **78.04%** | 1.000000 |
| `P21cSC` | 0.0672 | 0.1305 | 0.8023 | **65.99%** | 1.000000 |
| `P21uSC` | 0.1451 | 0.2655 | 0.5894 | **64.67%** | 1.000000 |

Consistency between `(mat[pop] > 0)` and `(r1 | r2)` is exactly `1.000000` for all four populations. A majority of supported windows in every population (55%–78%) have peak calls in only one of the two replicates.

---

## 4. Primary Criterion: `I0`, `I3`, and `I4` (`log2(P1SC / P1HC)` on `chr6` and `chr18`)

Evaluation of the frozen Plan B model (`results/planb/model_best.pt`) on the test chromosomes without retraining.

| set | n | ρ model | ρ naive | ρ GC | paired difference (model − naive) | paired 95% CI | excludes zero |
|---|---:|---:|---:|---:|---:|---|---|
| **T0_publicerat** | 37,210 | **+0.4084** | +0.3345 | +0.0696 | +0.0739 | [+0.0648, +0.0824] | yes |
| **T1_reproducerbar** | 11,118 | **+0.5137** | −0.1348 | −0.2803 | +0.6485 | [+0.6284, +0.6685] | yes |
| **T2_strikt** | 7,086 | **+0.5449** | −0.1947 | −0.3161 | +0.7396 | [+0.7152, +0.7637] | yes |
| **I4_komplement** *(diagnostic)* | 30,124 | +0.3143 | +0.2788 | +0.0649 | +0.0355 | [+0.0263, +0.0447] | yes |

### Pre-registered Criteria

| criterion | requirement | outcome | status |
|---|---|---|---|
| **V1_verktyget_validerat** | recall ≥ 0.90 & precision ≥ 0.90 (gap 1.0) | 0.5296 / 0.9481 | **FAIL** |
| **V2_idr_tillampligt** | min(recall, precision) ≥ 0.70 (58 levels) | 0.5564 | **FAIL** |
| **I0_reproduktion_av_publicerat_rho** | \|ρ(T0) − 0.4084\| ≤ 0.002 | +0.4084 (Δ = 0.0000) | **PASS** |
| **I1_overlapp_over_slumpniva** | ratio ≥ 2.0 & obs > noll_max in all 4 pop | 11.78×–26.86×, all > max | **PASS** |
| **I3a_rho_haller_pa_rent_facit** | ρ(T1) ≥ ρ(T0) − 0.05 & ρ(T2) ≥ ρ(T0) − 0.05 | +0.5137 & +0.5449 (≥ +0.3584) | **PASS** |
| **I3b_slar_naiv_pa_rent_facit** | paired 95% CI(model − naive) > 0 on T1 & T2 | [+0.6284, +0.6685] & [+0.7152, +0.7637] | **PASS** |

**Scientific interpretation of `I3` / `I4`:**
1. Cleaning the ground truth to reproducible regions does **not** reduce the model's correlation — on the contrary, ρ rises from `+0.4084` (`T0`) to `+0.5137` (`T1`) and `+0.5449` (`T2`).
2. In `T0`, `ρ_naiv` is artificially propped up at `+0.3345` by the `30,124` single-replicate windows (`I4_komplement`, where naive `+0.2788` nearly reaches the model's `+0.3143`, paired difference `+0.0355`). When those windows are removed in `T1` and `T2`, the naive baseline collapses (`−0.1348` and `−0.1947`) along with the GC control (`−0.2803` and `−0.3161`), while the model retains strong positive predictive power and beats the naive arm by `+0.6485` and `+0.7396`, respectively.
3. Single-replicate calls in `T0` thus dilute the genuine cell-type signal rather than carrying it.

### 4.1 Correction 2026-12-02: The `I3b` Margin Is Not a Measure of Model Capability

`I3b` passed as pre-registered and stands as `PASS`. However, the margin `+0.6485` / `+0.7396` must **not** be cited as the model's lead over the naive arm, and item 2 in the interpretation above ("the naive baseline collapses ... and beats the naive arm by `+0.6485`") misdescribes the mechanism. The sign flip in the naive arm is a property of the **ground truth**, not of the model.

Measured directly on the measured ground truth, completely without the model:

| set | n | `P1SC` only | `P1HC` only | both | median `\|contrast\|` | **ρ(measured total, measured contrast)** |
|---|---:|---:|---:|---:|---:|---:|
| `T0` | 37,210 | 0.208 | **0.498** | 0.294 | 9.450 | **+0.4310** |
| `T1` | 11,118 | 0.236 | 0.065 | 0.699 | 1.750 | **−0.2329** |
| `T2` | 7,086 | 0.370 | 0.102 | 0.527 | 1.370 | **−0.2527** |

The mechanism is compositional. In `T0`, `49.8%` of windows are `P1HC`-only, carrying a strongly negative contrast at low total signal — hence total activity correlates `+0.431` with the contrast, making a naive total-activity arm look strong. The `P1HC`-only class consists predominantly of single-replicate calls (`GSM4519350` has `419,011` peaks vs. `GSM4519349`'s `112,658`), so it shrinks to `6.5%` / `10.2%` in `T1` / `T2`. At that point the correlation in the ground truth itself flips to `−0.23` / `−0.25`. The naive arm simply follows that flip. A paired difference against a control that points in the wrong direction by construction measures the selection rule, not the model.

**What does stand, and stands more strongly than reported:** `I3a`. ρ rises `+0.4084` → `+0.5137` → `+0.5449` even as the span of the contrast shrinks by a factor of `6.9` (median `\|contrast\|` `9.450` → `1.370`). Range restriction normally lowers a rank correlation; here it rises anyway. That is stronger evidence that single-replicate ground-truth windows dilute the signal than the paired margin ever was.

This is the twelfth time in the project that a pre-registered criterion has turned out to measure a different quantity than intended, and the third time the error is **a control arm whose meaning changes when the selection rule changes**. The criterion remains `PASS` — it was tested as written, and renaming it afterward would be exactly what Rule 4 exists to prevent. But the number is not used.

---

## 5. Unthresholded Diagnostic: `I5_diagnos_p21` (Mature Contrasts)

Same `T0/T1/T2/komplement` table (defined on each contrast's two populations, without affecting `verdict` or `prereg_criteria`) for `log2(P21cSC / P1HC)` and the tissue contrast `log2(P21cSC / P21uSC)` on `chr6` and `chr18`.

### Contrast `log2(P21cSC / P1HC)`

| set | n | ρ model | ρ naive | ρ GC | paired difference (model − naive) | paired 95% CI | excludes zero |
|---|---:|---:|---:|---:|---:|---|---|
| `T0_publicerat` | 33,211 | +0.2182 | −0.0023 | +0.0277 | +0.2205 | [+0.2070, +0.2344] | yes |
| `T1_reproducerbar` | 6,712 | +0.4521 | +0.2408 | +0.1603 | +0.2113 | [+0.1877, +0.2338] | yes |
| `T2_strikt` | 5,200 | +0.4885 | +0.3072 | +0.2164 | +0.1813 | [+0.1580, +0.2047] | yes |
| `komplement` | 28,011 | +0.1349 | −0.0013 | +0.0180 | +0.1361 | [+0.1205, +0.1516] | yes |

### Contrast `log2(P21cSC / P21uSC)` (Cochlea vs. Utricle at P21)

| set | n | ρ model | ρ naive | ρ GC | paired difference (model − naive) | paired 95% CI | excludes zero |
|---|---:|---:|---:|---:|---:|---|---|
| `T0_publicerat` | 21,558 | +0.2141 | +0.0145 | +0.0159 | +0.1995 | [+0.1821, +0.2164] | yes |
| `T1_reproducerbar` | 6,763 | +0.3982 | +0.3247 | +0.2445 | +0.0735 | [+0.0538, +0.0937] | yes |
| `T2_strikt` | 5,213 | +0.4509 | +0.3806 | +0.3043 | +0.0703 | [+0.0491, +0.0909] | yes |
| `komplement` | 16,345 | +0.1363 | +0.0056 | −0.0215 | +0.1307 | [+0.1101, +0.1522] | yes |

**Observation:** For both mature contrasts as well, `T0` conceals a much stronger signal in `T2_strikt` (`+0.4885` and `+0.4509` vs. `+0.2182` and `+0.2141` in `T0`), because 76–84% of windows lie in `komplement` with weaker signal (`+0.1349` and `+0.1363`). At the same time, both the naive baseline (`+0.3806`) and the GC control (`+0.3043`) rise sharply in `P21cSC / P21uSC` on `T2_strikt`, shrinking the paired margin over naive to `+0.0703` [`+0.0491`, `+0.0909`].

---

## Decision Log

- **2026-12-01 (commit `21fe3f7`):** Pre-registration of V1/V2, I0–I4, and Go/No-Go rules in `docs/idr_prereg.md`.
- **2026-12-02 (commit `73d229c`):** Fixed erroneous `CHROMSIZES` path (`ucsc_mm10` → `genome`) that caused `FileNotFoundError` in `I1`, extended `--dry-run` to check all 11 external input files, added unit tests in `tests/test_replikat_intervall.py`, and added the unthresholded diagnostic `i5_mogen_diagnos` (`I5_diagnos_p21`). All pre-registered thresholds and formulas in `V1`, `V2`, `I0–I4` were left untouched.
- **2026-12-02 (run `results/replikat_idr_20261202-022408.json`):** `I0`, `I1`, `I3a`, and `I3b` passed. Under Section 5 of the pre-registration, self-audit item 2 is closed with outcome **GO (ground truth is stable)**: current Plan B numbers do not need to be retrained due to replicate noise, but the limitations in `docs/idr_prereg.md` Section 6 (peak calls instead of raw data, plus the random-region arm's degradation on top) remain.
