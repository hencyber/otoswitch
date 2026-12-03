# Results: Evaluation of Mature Chromatin Oracle (`P21cSC`, Plan B)

**Pre-registration:** `docs/mogen_orakel_prereg.md`, commit `fc7884d` (committed before script and run).
**Script & tests:** `scripts/eval_mogen_orakel.py`, `tests/test_mogen_orakel.py`, commit `e7c6c36`.
**Run:** 2026-12-02 (`timestamp_utc`: `2026-12-02T01:27:11+00:00`) on `cuda`.
**Genome build:** `mm10` (`contains_alphagenome_output = false`).
**Overall outcome:** **`NO-GO`** (`M0`, `M2_NEONATAL_SEP`, `M3_UTR`, and secondary `M4_EXT` pass; primary criterion **`M1_HC` fails** because `K_HC` Arm A gives `ρ = +0.2182 < 0.30`).

---

## 1. Reproduction Gate (`M0`)

| Evaluation set | n | Measured/model `ρ` | Pre-registered target | Outcome |
|---|---:|---:|---:|---|
| `T0` (`log2(P1SC / P1HC)`, `chr6`/`chr18`) | 37,210 | **+0.4084** | `+0.4084 ± 0.002` | **PASS** |

Encoding (`encoding.one_hot_batch`), model weights (`results/planb/model_best.pt`, `val_loss = 0.2377`), `expm1` scale, and `log_ratio` reproduce the previously reported neonatal cell-type correlation exactly to the fourth decimal place.

---

## 2. Main Results: `K_HC` and `K_UTR` (Arm A and Arm B)

All correlations are Spearman `ρ` against measured `log_ratio` on held-out `chr6` and `chr18`. Confidence intervals and comparisons against control arms are computed with **paired bootstrap** (`N = 2000`, `RANDOM_SEED = 20261122`). Random windows in Arm B (`20,000` non-overlapping 1,000 bp windows without N blocks) were normalized using constants computed over all `505,637` consensus windows in `peak_matrix.parquet` (`P1SC: [3.0099, 1.5821]`, `P1HC: [1.0263, 2.1818]`, `P21cSC: [0.6504, 0.7578]`, `P21uSC: [1.9556, 1.6550]`) — never over the random windows themselves.

### 2.1 `K_HC` = `log2(P21cSC / P1HC)` (Mature Cochlear SC vs. Hair Cell)

| Arm | n (zero fraction) | `modell` `ρ` [95% CI] | `naiv` | `neonatal (P1SC/P1HC)` | `wrong contrast (P21uSC/P1HC)` | `GC` | `permuted` |
|---|---:|---:|---:|---:|---:|---:|---:|
| **A** peak-anchored | 33,211 | **+0.2182** [+0.2072, +0.2286] | −0.0023 [−0.0139, +0.0095] | +0.0383 [+0.0274, +0.0488] | +0.1403 [+0.1294, +0.1508] | +0.0276 [+0.0165, +0.0381] | −0.0059 |
| **B** random w/ signal | 3,690 (81.55%) | **+0.1576** [+0.1261, +0.1907] | +0.0223 [−0.0118, +0.0565] | +0.0262 [−0.0048, +0.0576] | +0.0910 [+0.0599, +0.1240] | +0.0326 [−0.0012, +0.0653] | −0.0035 |

| Paired difference (`modell − control`) on `K_HC` | Arm A Δρ [95% CI] | Excludes 0 (+) | Arm B Δρ [95% CI] | Excludes 0 (+) |
|---|---:|---|---:|---|
| vs. `naiv` (`norm(P21cSC + P1HC)`) | **+0.2205** [+0.2069, +0.2340] | **yes** | **+0.1353** [+0.0975, +0.1731] | **yes** |
| vs. `neonatal` (`log2(P1SC / P1HC)`) | **+0.1799** [+0.1681, +0.1915] | **yes** | **+0.1314** [+0.0972, +0.1657] | **yes** |
| vs. `wrong contrast` (`log2(P21uSC / P1HC)`) | **+0.0779** [+0.0705, +0.0851] | **yes** | **+0.0666** [+0.0453, +0.0893] | **yes** |
| vs. `GC` | **+0.1906** [+0.1774, +0.2041] | **yes** | **+0.1250** [+0.0851, +0.1668] | **yes** |

### 2.2 `K_UTR` = `log2(P21cSC / P21uSC)` (Mature Cochlear SC vs. Mature Utricular SC)

| Arm | n (zero fraction) | `modell` `ρ` [95% CI] | `naiv` | `neonatal (P1SC/P1HC)` | `wrong contrast (P21uSC/P21cSC)` | `GC` | `permuted` |
|---|---:|---:|---:|---:|---:|---:|---:|
| **A** peak-anchored | 21,558 | **+0.2141** [+0.2023, +0.2267] | +0.0145 [+0.0010, +0.0279] | −0.0984 [−0.1120, −0.0853] | −0.2141 [−0.2267, −0.2023] | +0.0159 [+0.0029, +0.0294] | −0.0091 |
| **B** random w/ signal | 2,460 (87.70%) | **+0.1478** [+0.1094, +0.1849] | +0.0259 [−0.0121, +0.0661] | −0.0716 [−0.1115, −0.0335] | −0.1478 [−0.1849, −0.1094] | +0.0595 [+0.0203, +0.0998] | +0.0038 |

| Paired difference (`modell − control`) on `K_UTR` | Arm A Δρ [95% CI] | Excludes 0 (+) | Arm B Δρ [95% CI] | Excludes 0 (+) |
|---|---:|---|---:|---|
| vs. `naiv` (`norm(P21cSC + P21uSC)`) | **+0.1995** [+0.1833, +0.2159] | **yes** | **+0.1218** [+0.0728, +0.1717] | **yes** |
| vs. `neonatal` (`log2(P1SC / P1HC)`) | **+0.3125** [+0.2931, +0.3326] | **yes** | **+0.2194** [+0.1612, +0.2805] | **yes** |
| vs. `wrong contrast` (`log2(P21uSC / P21cSC)`) | **+0.4281** [+0.4046, +0.4534] | **yes** | **+0.2955** [+0.2188, +0.3698] | **yes** |
| vs. `GC` | **+0.1982** [+0.1802, +0.2164] | **yes** | **+0.0882** [+0.0331, +0.1450] | **yes** |

---

## 3. External Raw-Data Validation (`M_EXT`: `GSE224563` H3K4me1 bigWig)

Evaluated over consensus windows on `chr6`/`chr18` where genome-normalized raw bigWig coverage exceeded the background median measured over the `20,000` random windows (`P21_SC` background median `= 0.0000`, `P1_HC` background median `= 0.07168`; `n = 39,054` of `46,382` windows).

| Arm on `M_EXT` | `ρ` [95% CI] | Paired difference (`modell − control`) [95% CI] | Excludes 0 (+) |
|---|---:|---:|---|
| `modell` (`log2(P21cSC / P1HC)`) | **+0.1766** [+0.1669, +0.1858] | — | — |
| `naiv` (`norm(P21cSC + P1HC)`) | −0.1368 [−0.1462, −0.1270] | +0.3134 [+0.3007, +0.3263] | **yes** |
| `GC` | −0.1442 [−0.1544, −0.1341] | +0.3209 [+0.3079, +0.3331] | **yes** |
| `neonatal` (`log2(P1SC / P1HC)`) | +0.1611 [+0.1508, +0.1712] | +0.0155 [+0.0046, +0.0266] | **yes** |
| `wrong contrast` (`log2(P21uSC / P1HC)`) | +0.1684 [+0.1580, +0.1778] | +0.0082 [+0.0016, +0.0148] | **yes** |
| `permuted` | −0.0056 | — | — |

---

## 4. Outcome Against Pre-registered Criteria (`fc7884d`)

| Criterion | Pre-registered requirement | Measured outcome | Status |
|---|---|---|---|
| **`M0`** | `T0`: `ρ = +0.4084 ± 0.002` | `ρ = +0.4084` | **PASS** |
| **`M1_HC`** | `K_HC` Arm A `ρ ≥ 0.30` AND paired `> naiv` in A and B | Arm A `ρ = +0.2182` (`< 0.30`); paired `> naiv` in A (`+0.2205`) and B (`+0.1353`) | **FAIL** |
| **`M2_NEONATAL_SEP`** | Arm A paired `> neonatal` on `K_HC` or `K_UTR` | `K_HC`: `+0.1799` `[+0.1681, +0.1915]`; `K_UTR`: `+0.3125` `[+0.2931, +0.3326]` | **PASS** |
| **`M3_UTR`** | `K_UTR` Arm A `ρ ≥ 0.20` AND paired `> naiv` & `> neonatal` | `ρ = +0.2141`; vs. naiv `+0.1995`; vs. neonatal `+0.3125` | **PASS** |
| **`M4_EXT`** *(secondary)* | `M_EXT` `ρ > 0.15` AND paired `> naiv` & `> GC` | `ρ = +0.1766`; vs. naiv `+0.3134`; vs. GC `+0.3209` | **PASS** |

**Overall stage-gate decision:** **`NO-GO`** (requires `M0`, `M1_HC`, `M2_NEONATAL_SEP`, and `M3_UTR`; `M1_HC` fails).

---

## 5. Scientific Interpretation and Limitations

1. **The `P21cSC` channel is not a mere mirror of `P1SC`, but it is too weak to carry enhancer design alone.**
   That `M2_NEONATAL_SEP` and `M3_UTR` pass with clear paired margins shows that `SmallCNN` has captured genuine sequence-encoded differences between `P21cSC` and both `P1SC/P1HC` (`+0.1799` on `K_HC`, `+0.3125` on `K_UTR`) and same-age utricle (`K_UTR` `+0.2141`, with zero on naive and negative on neonatal). At the same time, `K_HC` fails the primary `ρ ≥ 0.30` requirement (`+0.2182` in Arm A and `+0.1576` in Arm B) — roughly half the model's neonatal strength on `T0` (`+0.4084`).
2. **The comparison against `M_EXT` reveals what drives cross-lab generalizability.**
   Although `M4_EXT` passes its pre-registered thresholds (`ρ = +0.1766 > 0.15`, clearly above naive `−0.1368` and GC `−0.1442`), its margin over the **neonatal** surrogate control (`+0.0155`) and `P21uSC` wrong contrast (`+0.0082`) is practically negligible on H3K4me1 bigWig. The modest correlation against `GSE224563` H3K4me1 is thus driven mainly by general SC-vs-HC direction rather than mature `P21cSC`-specific rewiring.
3. **Data limitations to bear in mind:**
   - `P21cSC` in `GSE150010` has substantially lower mean peak signal (`consensus mean 0.65–0.76` vs. `1.58–3.01` for `P1SC`), giving lower signal-to-noise ratio and contributing to only `21,558` windows passing the inclusion filter in `K_UTR` Arm A.
   - In `M_EXT`, the random background median was `0.0000` for `P21_SC` H3K4me1 bigWig (due to sparse background coverage), so `bw_P21_SC > 0` or `bw_P1_HC > 0.0717` let through `39,054` of `46,382` consensus windows.
   - No threshold is adjusted post hoc: `NO-GO` stands and shows that the current `results/planb/model_best.pt` is insufficient as a sole oracle for mature/adult cochlear enhancer design without richer mature training data.

---

## Files

- Pre-registration: `docs/mogen_orakel_prereg.md` (`fc7884d`)
- Script: `scripts/eval_mogen_orakel.py` (`e7c6c36`)
- Unit tests: `tests/test_mogen_orakel.py` (`e7c6c36`)
- Report JSON: `results/mogen_orakel_20261202-022712.json`

## Decision Log

- **2026-12-02 (`fc7884d`):** Pre-registered `M0`, `M1_HC`, `M2_NEONATAL_SEP`, `M3_UTR`, and secondary `M4_EXT` with paired bootstrap (`N = 2000`, `RANDOM_SEED = 20261122`) and consensus normalization in `mm10` prior to all code and execution.
- **2026-12-02 (`e7c6c36`):** Implemented and verified `eval_mogen_orakel.py` (`--dry-run` + synthetic tests) and `tests/test_mogen_orakel.py` (154/154 tests passed).
- **2026-12-02 (`results/mogen_orakel_20261202-022712.json`):** Live run yielded `M0` PASS (`+0.4084`), `M2_NEONATAL_SEP` PASS (`+0.1799` / `+0.3125`), `M3_UTR` PASS (`+0.2141`), `M4_EXT` PASS (`+0.1766`), but **`M1_HC` FAIL** (`K_HC` Arm A `ρ = +0.2182 < 0.30`, Arm B `ρ = +0.1576`). Stage-gate decision: **`NO-GO`** for mature enhancer design based solely on `results/planb/model_best.pt`.
