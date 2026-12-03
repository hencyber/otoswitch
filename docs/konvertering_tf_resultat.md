# Results: Transcription Factors During Supporting-to-Hair-Cell Conversion in GSE310785 (scRNA-seq)

- **Pre-registration:** [docs/konvertering_tf_prereg.md](docs/konvertering_tf_prereg.md) (commit `0a24bec`)
- **Analysis code:** [scripts/konvertering_tf.py](scripts/konvertering_tf.py) (commit `4ff40b0`)
- **Raw results (JSON):** [results/konvertering_tf_20261203-172329.json](results/konvertering_tf_20261203-172329.json)
- **Run (UTC):** `2026-12-03T16:23:29+00:00`
- **Genome build:** `mm10` (verified against all four `.h5` files)
- **`contains_alphagenome_output`:** `false`

> **Caveats (fixed prior to computation):** The `GSE310785` dataset consists of **neonatal P0 cochlear explants**, not adult supporting cells. `tDC_CompE` comprises **`n = 139` cells** (`CompE_rep1`: `57`, `CompE_rep2`: `82`). The analysis measures solely **mRNA expression** (scRNA-seq), not chromatin accessibility or TF binding.

---

## 1. Summary and Outcomes for Pre-registered Criteria (`T1–T4`)

All `3,566` author-annotated cells in `gEAR_notch/annoterad_delmangd.h5ad` mapped with **100.0% barcode match** to the `Gene Expression` modality (`32,285` genes, `mm10`) in the four 10x Multiome files (`SC_DMSO = 881`, `SC_CompE = 1,632`, `tDC_CompE = 139`, `HC_CompE = 671`, `HC_DMSO = 238`, `tDC_DMSO = 5` not tested).

| Criterion | Outcome | Key metrics |
|---|---|---|
| **`T1_KANONISK_SANITY`** | **PASS** | `Pou4f3` (`+3.96`, `FDR 7.03e-59`) and `Atoh1` (`+2.72`, `FDR 1.49e-30`) in `TF_TILL_HC`; `Hes1` (`-3.36`, `FDR 1.50e-101`) & `Hey1` (`-2.36`, `FDR 2.06e-90`) down in `SC_CompE vs SC_DMSO`; permutation (`N = 500`): `0.064` falsely significant on average (p99 `1.0`, max `2`) vs. `18` observed (`p_perm_antal = 0.0020`). |
| **`T2_REPLIKAT`** | **PASS** | `CompE_rep1` vs `CompE_rep2`: project TFs (`n = 33`) Spearman `ρ = 0.7483` (`p = 5.53e-07`); genome-wide significant genes (`n = 1,547`) Spearman `ρ = 0.8817` (`p ≈ 0`), `97.22%` sign consistency. |
| **`T3_TRANSIENT_TF`** | **PASS** | `2` project TFs passed (`TF_UNIK` + `p_perm < 0.01`): **`Nfib`** (`+0.53` vs. SC, `+2.36` vs. HC, conversion-specific) and **`Nr2f2`** (`+0.44` vs. SC, `+0.77` vs. HC, but stronger general CompE effect `+0.72`). (`Esrrb` also `TF_UNIK` but `p_perm = 0.0259` and only `2.2%` of cells.) |
| **`T4_MOGNA_FAKTORER`** | **PASS** | `12` of `25` maturation candidates significant with `p_perm < 0.01`, of which `10` are conversion-specific (`Thra`, `Rora`, `Rorb`, `Nr4a1`, `Jun`, `Junb`, `Atf3`, `Bach2`, `Nfib`, `Sox9`). |

### Main Findings in Plain Terms

1. **Hair-cell program drivers rise monotonically (`TF_TILL_HC`), not transiently:** `Pou4f3` (`+3.96`), `Atoh1` (`+2.72`), `Gfi1` (`+2.14`), and the bZIP repressor `Bach2` (`+1.35`) turn on in `tDC_CompE` and sit equally high or higher in `HC_CompE`. `Gfi1` in particular shows a clear delay (`1.2%` in `SC_CompE` → `7.2%` in `tDC_CompE` → `41.3%` in `HC_CompE`, `tDC/HC = -2.20`), matching the OtoSwitch logic for late shut-off in mature HCs.
2. **Supporting-cell and maturation TFs actively shut off in `tDC_CompE` (`TF_STANG`):** Eleven of 33 project TFs drop significantly and replicate-consistently in `tDC_CompE` compared to `SC_CompE`: nuclear receptors (`Rora -2.30`, `Nr4a1 -1.75`, `Rorb -1.58`, `Thra -0.81`, `Thrb -0.21`), AP-1 components (`Atf3 -1.82`, `Junb -0.68`, `Jun -0.50`), as well as `Ikzf2 (-1.70)`, `Sox9 (-1.52)`, and `Sox2 (-0.48)`.
3. **Sharp AP-1/bZIP switch:** While `Jun`, `Junb`, and `Atf3` shut off in `tDC_CompE` (even though `Jun` goes *up* in `SC_CompE vs SC_DMSO`, `+0.44`), the bZIP repressor `Bach2` turns on strongly (`+1.35`, `54.0%` in `tDC_CompE`, `71.1%` in `HC_CompE`).
4. **The project panel lacks strong *de novo* transient TFs (`TF_UNIK`):** `T3` passes formally via `Nfib` (`+0.53`) and `Nr2f2` (`+0.44`, not conversion-specific), but both are already expressed in a large fraction of supporting cells (`85.0%` and `44.4%`, respectively). The unbiased genome-wide analysis, by contrast, finds `251` replicate-consistent transient genes (`FDR_genom < 0.05`), including `Eya2` (`+3.14` vs. SC, `+2.66` vs. HC), `Zfp503` (`+3.35` / `+1.44`), `Dll1` (`+3.11` / `+1.44`), `Dlk2` (`+4.94` / `+0.85`), and `E2f8` (`+3.13` / `+2.70`).
5. **The drug control separates CompE effect from conversion:** `Hes1` (`-3.36`) and `Hey1` (`-2.36`) are already repressed in `SC_CompE vs SC_DMSO` and therefore appear as `OFORANDRAD` in `tDC_CompE vs SC_CompE`. `Sox2` (`-0.61`), `Thrb` (`-0.35`), and `Nr2f2` (`+0.72`) also show larger or equal changes in the drug control than in the conversion contrast.

---

## 2. All 33 Project TF Genes (from the 35 JASPAR CORE Motif Entries)

Sorted by `log2FC(tDC_CompE / SC_CompE)`. `Conv.spec` indicates whether the change is not explained by an equally strong or stronger significant effect in the same direction in `SC_CompE vs SC_DMSO`.

| Gene | Class | Conv.spec | Mature | `tDC/SC log2FC` (r1 / r2) | `% tDC / % SC` | `FDR_panel` (tDC/SC) | `p_perm` | `tDC/HC log2FC` (`% HC`) | `FDR_panel` (tDC/HC) | `CompE/DMSO log2FC` (`FDR`) |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `Pou4f3` | `TF_TILL_HC` | Yes | No | `+3.96` (`+4.53` / `+3.53`) | `36.7 / 3.2` | `7.03e-59` | `0.0020` | `-0.57` (`65.9`) | `1.19e-05` | `+0.68` (`1.89e-01`) |
| `Atoh1` | `TF_TILL_HC` | Yes | No | `+2.72` (`+3.24` / `+2.12`) | `38.9 / 8.3` | `1.49e-30` | `0.0020` | `-0.27` (`60.1`) | `1.60e-02` | `+1.81` (`4.77e-07`) |
| `Gfi1` | `TF_TILL_HC` | Yes | No | `+2.14` (`+3.09` / `+1.63`) | `7.2 / 1.2` | `6.76e-07` | `0.0020` | `-2.20` (`41.3`) | `6.93e-12` | `+0.67` (`3.86e-01`) |
| `Esrrb` | `TF_UNIK` | Yes | Yes | `+1.43` (`+2.36` / `+0.96`) | `2.2 / 0.4` | `1.87e-02` | `0.0259` | `+2.60` (`0.0`) | `3.82e-04` | `+0.73` (`4.93e-01`) |
| `Bach2` | `TF_TILL_HC` | Yes | Yes | `+1.35` (`+1.67` / `+1.10`) | `54.0 / 27.0` | `1.71e-13` | `0.0020` | `-0.21` (`71.1`) | `5.89e-02` | `+0.57` (`6.10e-03`) |
| `Nfib` | `TF_UNIK` | Yes | Yes | `+0.53` (`+0.66` / `+0.43`) | `84.9 / 85.0` | `3.47e-05` | `0.0020` | `+2.36` (`50.7`) | `9.97e-37` | `+0.21` (`6.68e-04`) |
| `Nr2f2` | `TF_UNIK` | No | Yes | `+0.44` (`+0.55` / `+0.35`) | `56.8 / 44.4` | `2.03e-03` | `0.0020` | `+0.77` (`48.3`) | `2.18e-04` | `+0.72` (`1.59e-09`) |
| `Rxra` | `OFORANDRAD` | Yes | Yes | `+0.40` (`-0.85` / `+0.75`) | `5.8 / 4.7` | `7.25e-01` | `0.5988` | `-0.56` (`12.8`) | `4.75e-02` | `+0.13` (`6.05e-01`) |
| `Hes1` | `OFORANDRAD` | Yes | No | `+0.30` (`-0.03` / `+0.67`) | `4.3 / 5.1` | `7.92e-01` | `0.8064` | `+1.40` (`2.8`) | `4.62e-01` | `-3.36` (`1.50e-101`) |
| `Rara` | `OFORANDRAD` | Yes | Yes | `+0.27` (`-0.26` / `+0.54`) | `12.2 / 10.4` | `6.62e-01` | `0.5110` | `-0.70` (`26.1`) | `3.73e-03` | `+0.15` (`8.01e-01`) |
| `Nr2f1` | `OFORANDRAD` | Yes | Yes | `+0.22` (`+0.32` / `+0.14`) | `88.5 / 86.1` | `1.79e-01` | `0.1038` | `+0.39` (`94.3`) | `3.22e-02` | `-0.23` (`7.62e-07`) |
| `Prox1` | `OFORANDRAD` | Yes | Yes | `+0.03` (`+0.13` / `-0.03`) | `56.8 / 58.1` | `7.92e-01` | `0.7345` | `+3.60` (`15.8`) | `1.58e-33` | `-0.24` (`2.30e-02`) |
| `Rfx3` | `OFORANDRAD` | Yes | Yes | `-0.13` (`-0.23` / `-0.00`) | `72.7 / 73.4` | `7.38e-01` | `0.5988` | `-0.58` (`92.4`) | `2.67e-07` | `-0.07` (`1.37e-01`) |
| `Nfix` | `OFORANDRAD` | Yes | Yes | `-0.17` (`-0.85` / `+0.05`) | `12.9 / 15.2` | `6.63e-01` | `0.4990` | `+0.25` (`16.4`) | `6.13e-01` | `+0.27` (`8.81e-01`) |
| `Thrb` | `TF_STANG` | No | Yes | `-0.21` (`-0.40` / `-0.04`) | `93.5 / 93.0` | `3.02e-02` | `0.0100` | `+1.02` (`86.1`) | `5.23e-16` | `-0.35` (`2.93e-07`) |
| `Fos` | `OFORANDRAD` | Yes | Yes | `-0.22` (`-0.40` / `-0.17`) | `77.0 / 82.8` | `8.32e-02` | `0.0679` | `+0.43` (`74.5`) | `4.36e-03` | `+0.28` (`6.51e-07`) |
| `Fosl2` | `OFORANDRAD` | Yes | Yes | `-0.30` (`-0.13` / `-0.41`) | `5.8 / 6.3` | `8.29e-01` | `0.7824` | `+0.83` (`4.5`) | `6.13e-01` | `-0.07` (`2.79e-01`) |
| `Rfx1` | `OFORANDRAD` | Yes | Yes | `-0.30` (`+0.51` / `-1.17`) | `2.9 / 2.9` | `9.53e-01` | `0.8523` | `-0.77` (`6.1`) | `2.16e-01` | `-0.36` (`7.74e-02`) |
| `Esrra` | `OFORANDRAD` | Yes | Yes | `-0.47` (`-0.76` / `-0.33`) | `4.3 / 5.0` | `7.92e-01` | `0.6687` | `-0.86` (`10.3`) | `5.58e-02` | `+0.44` (`2.79e-01`) |
| `Sox2` | `TF_STANG` | No | No | `-0.48` (`-0.59` / `-0.28`) | `40.3 / 48.4` | `4.82e-02` | `0.0220` | `+1.46` (`22.2`) | `1.29e-07` | `-0.61` (`7.85e-23`) |
| `Jun` | `TF_STANG` | Yes | Yes | `-0.50` (`-0.82` / `-0.38`) | `59.7 / 76.4` | `1.20e-04` | `0.0020` | `+1.00` (`51.1`) | `7.20e-06` | `+0.44` (`1.12e-14`) |
| `Hey1` | `OFORANDRAD` | No | No | `-0.61` (`-0.13` / `-1.24`) | `5.0 / 9.4` | `1.46e-01` | `0.0998` | `+1.71` (`2.2`) | `9.38e-02` | `-2.36` (`2.06e-90`) |
| `Nr1d1` | `OFORANDRAD` | Yes | Yes | `-0.65` (`+0.01` / `-1.47`) | `0.7 / 0.9` | `8.85e-01` | `0.6447` | `-0.30` (`0.8`) | `9.73e-01` | `-0.12` (`5.67e-01`) |
| `Junb` | `TF_STANG` | Yes | Yes | `-0.68` (`-0.97` / `-0.51`) | `51.1 / 65.0` | `1.81e-04` | `0.0020` | `+0.17` (`61.2`) | `7.55e-01` | `+0.18` (`8.43e-02`) |
| `Tbx2` | `OFORANDRAD` | Yes | No | `-0.70` (`-1.52` / `-0.15`) | `16.6 / 24.0` | `7.28e-02` | `0.0419` | `+0.49` (`18.5`) | `9.70e-01` | `-0.17` (`1.37e-01`) |
| `Thra` | `TF_STANG` | Yes | Yes | `-0.81` (`-1.46` / `-0.51`) | `12.9 / 27.0` | `1.92e-03` | `0.0040` | `-0.71` (`33.4`) | `1.12e-04` | `+0.23` (`2.79e-01`) |
| `Rarb` | `OFORANDRAD` | Yes | Yes | `-0.82` (`-0.95` / `-0.83`) | `10.8 / 15.8` | `1.46e-01` | `0.1078` | `+0.09` (`11.2`) | `9.72e-01` | `-0.71` (`1.59e-09`) |
| `Sox9` | `TF_STANG` | Yes | Yes | `-1.52` (`-1.38` / `-1.62`) | `28.8 / 63.5` | `6.15e-14` | `0.0020` | `+0.46` (`29.4`) | `6.93e-01` | `-0.20` (`4.76e-04`) |
| `Rorb` | `TF_STANG` | Yes | Yes | `-1.58` (`-1.70` / `-1.48`) | `27.3 / 55.1` | `5.04e-10` | `0.0020` | `+2.37` (`8.8`) | `6.44e-10` | `+0.08` (`7.97e-01`) |
| `Ikzf2` | `TF_STANG` | Yes | No | `-1.70` (`-1.86` / `-1.52`) | `13.7 / 29.7` | `5.56e-05` | `0.0020` | `+0.43` (`12.7`) | `7.37e-01` | `-0.42` (`8.47e-07`) |
| `Nr4a1` | `TF_STANG` | Yes | Yes | `-1.75` (`-1.50` / `-1.92`) | `20.1 / 49.9` | `2.89e-11` | `0.0020` | `-0.02` (`26.4`) | `3.73e-01` | `-0.19` (`3.03e-04`) |
| `Atf3` | `TF_STANG` | Yes | Yes | `-1.82` (`-2.38` / `-1.73`) | `6.5 / 18.2` | `9.12e-04` | `0.0020` | `-0.06` (`8.1`) | `6.93e-01` | `-0.24` (`1.10e-01`) |
| `Rora` | `TF_STANG` | Yes | Yes | `-2.30` (`-2.74` / `-1.97`) | `33.1 / 82.2` | `2.44e-34` | `0.0020` | `-0.08` (`43.8`) | `2.35e-01` | `-0.32` (`1.46e-11`) |

### Linkage to the 35 Motif Entries (Dimers and Overlap)

- `FOS::JUN` (`data/motifs_mogen/`): `Fos` (`OFORANDRAD`, `-0.22`), `Jun` (`TF_STANG`, `-0.50`).
- `FOSL2::JUNB` (`data/motifs_mogen/`): `Fosl2` (`OFORANDRAD`, `-0.30`), `Junb` (`TF_STANG`, `-0.68`).
- `SOX2` and `GFI1` appear in both `data/motifs/` and `data/motifs_mogen/` (`35` motif entries → `33` unique mouse genes).
- Several maturation factors have very low basal detection in the P0 explants (`Nr1d1` `0.9%`, `Esrrb` `0.4%`, `Rfx1` `2.9%`, `Rxra` `4.7%`, `Esrra` `5.0%`, `Fosl2` `6.3%`). Negative outcomes for these at P0 must not be interpreted as absence of function in adult supporting cells.

---

## 3. Unbiased Genome-Wide Top Ranking (Excerpt from Top 30)

In total, `14,564` expressed genes (`≥ 1%` of cells) were tested in `tDC_CompE vs SC_CompE` and `15,436` genes in `tDC_CompE vs HC_CompE`. At `FDR_genom < 0.05` with replicate consistency, **`680` upregulated**, **`824` downregulated**, and **`251` transient (`TF_UNIK`-like)** genes were found. Full top-30 lists are in the JSON report.

### Top 10 Upregulated in `tDC_CompE vs SC_CompE`

| Gene | `tDC/SC log2FC` (r1 / r2) | `% tDC / % SC` | `FDR_genom` | `tDC/HC log2FC` |
|---|---:|---:|---:|---:|
| `Tmem255b` | `+5.63` (`+6.58` / `+5.05`) | `55.4 / 2.3` | `7.36e-133` | `-0.70` |
| `Fstl4` | `+5.57` (`+5.74` / `+5.47`) | `30.2 / 0.7` | `4.37e-83` | `-1.92` |
| `Srrm4` | `+5.39` (`+5.94` / `+5.05`) | `70.5 / 3.2` | `6.59e-165` | `-0.02` |
| `Fam78b` | `+5.14` (`+5.70` / `+4.62`) | `56.8 / 2.8` | `3.34e-127` | `-0.11` |
| `Dll3` | `+5.11` (`+5.40` / `+4.94`) | `21.6 / 0.6` | `1.30e-56` | `+0.21` |
| `Gas6` | `+5.07` (`+5.78` / `+4.72`) | `44.6 / 1.9` | `6.50e-103` | `-0.56` |
| `Gm30094` | `+5.05` (`+5.21` / `+4.94`) | `33.1 / 0.9` | `4.87e-86` | `-0.93` |
| `Dpp6` | `+5.04` (`+6.22` / `+4.66`) | `18.0 / 0.9` | `1.60e-37` | `-2.34` |
| `Dlk2` | `+4.94` (`+5.79` / `+4.38`) | `70.5 / 4.8` | `2.85e-140` | `+0.85` |
| `Ush2a` | `+4.92` (`+5.93` / `+4.47`) | `61.9 / 5.2` | `8.36e-108` | `-2.72` |

### Top 10 Transient (`TF_UNIK`-Like: Up in `tDC_CompE` vs. Both `SC_CompE` and `HC_CompE`)

| Gene | `tDC/SC log2FC` | `tDC/HC log2FC` | `% tDC / % SC / % HC` | `FDR_genom` (SC / HC) |
|---|---:|---:|---:|---:|
| `Dlk2` | `+4.94` | `+0.85` | `70.5 / 4.8 / 72.0` | `2.85e-140 / 2.49e-04` |
| `Heg1` | `+4.10` | `+0.94` | `45.3 / 7.1 / 40.2` | `1.45e-49 / 3.38e-02` |
| `Tph1` | `+3.87` | `+3.55` | `7.2 / 0.2 / 0.6` | `5.61e-17 / 6.88e-07` |
| `Thsd7b` | `+3.79` | `+0.25` | `99.3 / 20.3 / 100.0` | `1.87e-120 / 3.81e-03` |
| `Miat` | `+3.69` | `+0.73` | `89.2 / 16.6 / 92.2` | `1.11e-104 / 1.18e-07` |
| `Pdlim1` | `+3.55` | `+2.12` | `8.6 / 0.6 / 2.8` | `2.68e-15 / 5.47e-03` |
| `Nwd2` | `+3.50` | `+2.34` | `5.8 / 0.3 / 1.9` | `3.00e-11 / 3.65e-02` |
| `Vwa5b2` | `+3.35` | `+0.78` | `46.0 / 4.9 / 34.9` | `1.66e-63 / 1.28e-03` |
| `Zfp503` | `+3.35` | `+1.44` | `44.6 / 5.7 / 29.2` | `7.01e-54 / 8.75e-06` |
| `Flrt3` | `+3.23` | `+3.30` | `39.6 / 8.1 / 9.5` | `3.24e-31 / 4.08e-21` |

*(Also note `Eya2`: `+3.14` vs. SC, `+2.66` vs. HC, `pct = 55.4 / 10.1 / 19.1%`, `FDR 1.18e-52 / 2.85e-24`; `E2f8`: `+3.13` / `+2.70`; `Dll1`: `+3.11` / `+1.44` at ranks 11–13 of the transient top-30 list.)*

### Top 10 Downregulated in `tDC_CompE vs SC_CompE`

| Gene | `tDC/SC log2FC` (r1 / r2) | `% tDC / % SC` | `FDR_genom` |
|---|---:|---:|---:|
| `Inhba` | `-5.81` (`-6.32` / `-5.22`) | `0.0 / 16.6` | `6.55e-06` |
| `Ace` | `-5.05` (`-5.37` / `-4.74`) | `0.0 / 12.3` | `2.55e-04` |
| `Lgr6` | `-5.01` (`-5.43` / `-4.55`) | `0.0 / 11.0` | `7.59e-04` |
| `Adamts15` | `-4.94` (`-5.54` / `-4.16`) | `0.0 / 10.4` | `1.18e-03` |
| `Ramp3` | `-4.81` (`-4.78` / `-4.84`) | `0.0 / 11.2` | `6.59e-04` |
| `Nrip3` | `-4.80` (`-4.67` / `-4.91`) | `0.0 / 8.9` | `3.66e-03` |
| `Cep41` | `-4.80` (`-4.51` / `-5.07`) | `3.6 / 43.6` | `1.61e-17` |
| `Gm16178` | `-4.62` (`-4.34` / `-4.82`) | `0.0 / 8.5` | `5.12e-03` |
| `Lama2` | `-4.52` (`-4.71` / `-4.24`) | `5.8 / 34.9` | `3.86e-11` |
| `P2ry2` | `-4.44` (`-4.58` / `-4.32`) | `0.0 / 8.1` | `7.06e-03` |

---

## 4. Technical Verification

- **Rule 4 (pre-registration):** `docs/konvertering_tf_prereg.md` committed separately (`0a24bec`) before code (`4ff40b0`) and live run.
- **Rule 14 (vectorization & bit identity):** `wilcoxon_vektoriserad` verified against `scipy.stats.mannwhitneyu(..., method="asymptotic", use_continuity=False)` to machine precision (`atol=1e-12`).
- **Rule 15 (CI safety):** `tests/test_konvertering_tf.py` (`9/9` tests) verified both in the working directory and in a completely data-free copy built with `git ls-files | tar`.

---

## Decision Log

- **2026-12-03 — Pre-registration locked (`0a24bec`):** Locked `T1–T4`, CP10k+log1p normalization, 100% barcode requirement across `3,566` cells, dimer parsing of the `35` JASPAR CORE motif entries (`33` unique mouse genes), and replicate-stratified cell-label permutation (`N = 500`) prior to any computation on the expression matrix.
- **2026-12-03 — All criteria `T1–T4` PASS (`results/konvertering_tf_20261203-172329.json`):** The conversion transcriptome in `tDC_CompE` is strongly reproducible between replicates (`ρ = 0.8817` genome-wide, `97.22%` sign consistency) and free of permutation inflation (`0.064` falsely significant on average vs. `18` observed).
- **2026-12-03 — Biological consequence for motif selection (with P0 caveat):** The project's current maturation factors in `data/motifs_mogen/` predominantly turn off during conversion (`Rora`, `Nr4a1`, `Rorb`, `Thra`, `Jun`, `Junb`, `Atf3`, `Sox9`), whereas `Bach2` rises alongside `Atoh1`/`Pou4f3`/`Gfi1`. This supports an **SC-activator + HC-repressor (`Gfi1`/`Bach2`)** architecture rather than relying on a strong transient peak among the project's 35 existing motifs. If a genuine transient conversion factor is to be added to the motif panel, the unbiased analysis points toward `Eya2` / `Zfp503` (and the Notch ligand `Dll1`), not the existing 35 motifs — though any such extrapolation to adult supporting cells requires verification in adult tissue.
