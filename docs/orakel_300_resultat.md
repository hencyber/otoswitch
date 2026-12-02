# Resultat: Inhemskt 300 bp replikatrent ensemble-orakel (`orakel_300`, `O1–O4`)

**Förregistrering:** [`docs/orakel_300_prereg.md`](orakel_300_prereg.md), commit `b1a71a1` (committad före kod och körning).  
**Kod & tester:** [`scripts/build_matrix_300.py`](../scripts/build_matrix_300.py), [`scripts/train_orakel_300.py`](../scripts/train_orakel_300.py), [`scripts/eval_orakel_300.py`](../scripts/eval_orakel_300.py), [`tests/test_orakel_300.py`](../tests/test_orakel_300.py) (`882ef32`).  
**Tränade vikter (Commit 3):** `results/orakel_300/seed{20261122,20261123,20261124}/model_best.pt` (`5d64cbb`).  
**Utvärderingsrapport:** [`results/orakel_300_eval_20261202-150245.json`](../results/orakel_300_eval_20261202-150245.json) (`timestamp_utc`: `2026-12-02T14:02:45+00:00`).  
**Genombygge:** `mm10` (`contains_alphagenome_output = false`, enhet `cuda` — NVIDIA GeForce RTX 4070 Laptop GPU).  
**Samlat utfall:** **`NO-GO`** (`O2_K_UTR` och `O4_EXT_MOGNAD` **PASS**; **`O1_K_HC_REPRO`** och **`O3_SLUMP_OCH_PERSIST`** **FAIL** enligt förregistrerade trösklar; samma positiva tecken på samtliga 3 frön).

---

## 1. Matris och träning (`matrix_300_repro.parquet` + `SmallCNN300`)

- **Matris (`data/processed/matrix_300_repro.parquet`, sha256 `2d1f4ac2...`):** `249 537` fönster á `300 bp` (`209 537` reproducerbara konsensusfönster + `40 000` äkta stängda genomiska negativ med `0 bp` överlapp mot samtliga 34 peak/bed-filer).
  - `train`: `199 956` (`169 956` konsensus + `30 000` stängda negativ)
  - `val` (`chr9`, `chr13`): `25 363` (`20 363` konsensus + `5 000` stängda negativ)
  - `test` (`chr6`, `chr18`): `24 218` (`19 218` konsensus + `5 000` stängda negativ)
- **`train`-exklusiva normaliseringskonstanter:** `P1SC: [9,2659; 4,4889]`, `P1HC: [3,1491; 3,5009]`, `P21cSC: [1,7387; 2,2181]`, `P21uSC: [6,4123; 3,7136]`, `BRAIN_P0_ATAC: [4,3454; 4,7102]`, `BRAIN_P0_H3K27ac: [3,6371; 3,6604]`.
- **`train`-exklusiva klassvikter (50/50 pos vs noll per kanal):** `P1SC (1,100 / 1,424)`, `P1HC (1,389 / 1,075)`, `P21cSC (2,594 / 0,729)`, `P21uSC (1,317 / 1,019)`, `BRAIN_P0_ATAC (1,490 / 0,858)`, `BRAIN_P0_H3K27ac (1,765 / 0,715)`.
- **Träningshistorik (`874 182` parametrar, 15 epoker, `batch_size = 256`, RAM-prekodning + GPU-augmentering):**

| Frö | RAM-kodning (s) | Bästa epok | Bästa `val_loss` | Medeltid/epok (s) | Total träningstid (s) |
|---|---:|---:|---:|---:|---:|
| `20261122` | 7,062 | 11 | 0,27213 | 28,629 | 429,437 |
| `20261123` | 7,165 | 10 | 0,27174 | 29,093 | 436,396 |
| `20261124` | 5,146 | 8 | 0,27263 | 37,738 | 566,068 |

---

## 2. Diagnostik (`T0_300`) och huvudresultat `O1`, `O2`, `O4` (Ensemble & enskilda frön)

Alla tester körda på undanhållna `chr6` och `chr18` (`N_boot = 2000`, `seed = 20261122`).

### 2.1 Diagnos `T0_300` (`log2(P1SC / P1HC)`)

| Modell | `T0_300_raw` (`n = 16 229`) | `T0_300_repro` (`n = 9 384`) |
|---|---:|---:|
| **3-frö-ensemble** | **+0,5208** | **+0,6089** |
| `seed20261122` | +0,5011 | +0,5876 |
| `seed20261123` | +0,4968 | +0,5830 |
| `seed20261124` | +0,5035 | +0,5941 |

### 2.2 `O1_K_HC_REPRO` (`log2(P21cSC / P1HC)`) — **FAIL**

| Arm (Ensemble) | n | `modell` `ρ` [95 %-KI] | `naiv` | `GC` | `fel kontrast (P21uSC/P1HC)` | `neonatal (P1SC/P1HC)` | `permuterad` |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Arm A (repro)** | 6 513 | **+0,4500** [+0,4288; +0,4704] | +0,2585 | +0,2134 | +0,3202 | +0,1561 | −0,0097 |
| **Arm B_300 (repro)** | 263 | **+0,2849** [+0,1724; +0,3962] | +0,2039 | +0,1333 | +0,2054 | +0,1170 | +0,1021 |
| **Arm B_300_raw** *(diagnos)* | 1 738 | **+0,1374** [+0,0927; +0,1835] | −0,0029 | −0,0143 | +0,1209 | +0,0530 | −0,0175 |

| Parad skillnad (`modell − kontroll`) på `O1` (Ensemble) | Arm A Δρ [95 %-KI] | >0 | Arm B_300 Δρ [95 %-KI] | >0 | Arm B_300_raw Δρ [95 %-KI] | >0 |
|---|---:|---|---:|---|---:|---|
| mot `naiv` | **+0,1915** [+0,1647; +0,2193] | **ja** | +0,0810 **[−0,0798; +0,2470]** | **NEJ** | **+0,1403** [+0,0700; +0,2065] | **ja** |
| mot `GC` | **+0,2366** [+0,2088; +0,2649] | **ja** | +0,1516 [−0,0209; +0,3195] | nej | **+0,1516** [+0,0827; +0,2201] | **ja** |
| mot `fel kontrast` | **+0,1298** [+0,1121; +0,1468] | **ja** | **+0,0795** [+0,0004; +0,1553] | **ja** | +0,0164 [−0,0129; +0,0455] | nej |
| mot `neonatal` | **+0,2939** [+0,2691; +0,3197] | **ja** | **+0,1679** [+0,0448; +0,2932] | **ja** | **+0,0844** [+0,0357; +0,1325] | **ja** |

*Orsak till `O1`-FAIL:* Arm A överträffar med bred marginal `ρ ≥ 0,35` (`+0,4500`, mer än dubbelt mot gamla `SmallCNN`:s `+0,2182`) och slår samtliga fyra kontroller. I `Arm B_300` hamnade dock endast `263` av `20 000` slumpade 300 bp-fönster i reproducerbart öppet tillstånd i minst en av populationerna, vilket gav brett konfidensintervall mot `naiv` (`[−0,0798; +0,2470]`). På den större diagnostiska `Arm B_300_raw` (`n = 1 738`) utesluter marginalen mot både `naiv` (`+0,1403`) och `neonatal` (`+0,0844`) noll positivt.

### 2.3 `O2_K_UTR` (`log2(P21cSC / P21uSC)`, Arm A, `n = 6 555`) — **PASS**

| Arm (Ensemble) | `ρ` [95 %-KI] | Parad skillnad (`modell − kontroll`) [95 %-KI] | Utesluter 0 (+) |
|---|---:|---:|---|
| `modell` | **+0,4755** [+0,4564; +0,4946] | — | — |
| `kontroll_naiv` | +0,4245 [+0,4056; +0,4436] | **+0,0510** [+0,0349; +0,0681] | **ja** |
| `kontroll_gc` | +0,3605 [+0,3381; +0,3822] | **+0,1150** [+0,0943; +0,1364] | **ja** |
| `kontroll_fel_kontrast` | −0,4755 [−0,4946; −0,4564] | **+0,9511** [+0,9129; +0,9893] | **ja** |
| `kontroll_neonatal` | −0,2603 [−0,2841; −0,2356] | **+0,7358** [+0,6977; +0,7724] | **ja** |
| `kontroll_permuterad` | +0,0063 | — | — |

### 2.4 `O4_EXT_MOGNAD` (`GSE224563` H3K4me1 `bigWig` `±500 bp`, `n = 9 722`) — **PASS**

| Arm (Ensemble) | `ρ` [95 %-KI] | Parad skillnad (`modell − kontroll`) [95 %-KI] | Utesluter 0 (+) |
|---|---:|---:|---|
| `modell` (`P21cSC / P1SC`) | **+0,1733** [+0,1539; +0,1919] | — | — |
| `kontroll_naiv` | +0,1196 [+0,1001; +0,1383] | **+0,0537** [+0,0362; +0,0720] | **ja** |
| `kontroll_gc` | +0,0643 [+0,0452; +0,0850] | **+0,1090** [+0,0905; +0,1265] | **ja** |
| `kontroll_neonatal` (`P1SC/P1HC`) | −0,0783 [−0,0990; −0,0586] | **+0,2516** [+0,2168; +0,2883] | **ja** |
| `kontroll_fel_kontrast` (`P21uSC/P1SC`) | +0,1776 [+0,1587; +0,1978] | −0,0043 [−0,0136; +0,0050] | nej *(ej trösklad i O4)* |
| `kontroll_permuterad` | −0,0102 | — | — |

---

## 3. `O3_SLUMP_OCH_PERSIST` (`chr6`/`chr18`) — **FAIL**

Urvalsnivå: primära trösklar uppfyllda (`M_PERSIST_TEST`: `n = 46` vid `P21cSC > 2,0`; `K_slump_300`: `n = 230`, `5:1` GC-matchat; `K_blandad_300`: `n = 230`, `5:1` exakt Altschul-Erickson; `M_TRANSIENT_TEST`: `n = 44`, `1:1` GC-matchat; `BRAIN_open`: `n = 3 769`).

| Deltest (Ensemble) | Mätvärde | Utfall [95 %-KI] | Förregistrerat krav | Status |
|---|---|---|---|---|
| 1a. `vs_K_slump_300` (`pred_P21cSC`) | AUROC | **0,7474** [0,6822; 0,8107] | `≥ 0,85` | **FAIL** |
| 1b. `vs_K_slump_300` (`pred_P21cSC`) | Mediankvot | **3,1068×** (`0,4447` mot `0,1432`) | `> 2,0×` | **PASS** |
| 2. `vs_K_blandad_300` (`pred_P21cSC`) | AUROC | **0,8250** [0,7554; 0,8831] (`median_blandad = 0,1147`) | `≥ 0,80` | **PASS** |
| 3. `vs_M_TRANSIENT_TEST` (`P21cSC/P1SC`) | AUROC | **0,7347** [0,6294; 0,8384] | `≥ 0,65` & `CI_lo > 0,55` | **PASS** |
| 4. `vs_BRAIN_open` (`P21cSC/BRAIN_P0_ATAC`) | AUROC | **0,6343** [0,5442; 0,7232] | `≥ 0,70` | **FAIL** |

---

## 4. Jämförelse per enskilt frö mot 3-frö-ensemblen

| Mått | `seed20261122` | `seed20261123` | `seed20261124` | **3-frö-ensemble** |
|---|---:|---:|---:|---:|
| `O1` Arm A `ρ` (`P21cSC/P1HC`) | +0,4207 | +0,4362 | +0,4270 | **+0,4500** |
| `O1` Arm B_300 `ρ` (`n = 263`) | +0,2602 | +0,2990 | +0,2656 | **+0,2849** |
| `O1` Arm B_300 Δ`naiv` | +0,0703 (CI < 0) | +0,0911 (CI < 0) | +0,0698 (CI < 0) | +0,0810 (CI < 0) |
| `O2` Arm A `ρ` (`P21cSC/P21uSC`) | +0,4606 | +0,4612 | +0,4614 | **+0,4755** |
| `O3.1` AUROC `vs_K_slump_300` | 0,7612 | 0,7327 | 0,7115 | 0,7474 |
| `O3.1` Mediankvot `vs_K_slump_300` | 2,9569× | 2,6668× | 2,9235× | **3,1068×** |
| `O3.2` AUROC `vs_K_blandad_300` | 0,8012 | 0,8251 | 0,7857 | **0,8250** |
| `O3.3` AUROC `vs_M_TRANSIENT` | 0,7115 | 0,7530 | 0,7045 | 0,7347 |
| `O3.4` AUROC `vs_BRAIN_open` | 0,6379 | 0,6428 | 0,6070 | 0,6343 |
| `O4_EXT_MOGNAD` `ρ` (`n = 9 722`) | +0,1724 | +0,1637 | +0,1578 | **+0,1733** |
| `same_sign` | `True` | `True` | `True` | `True` |

---

## 5. Sammanfattning Stage-Gate `O1–O4` och vetenskaplig tolkning

| Kriterium | Förregistrerat krav (`b1a71a1`) | Uppmätt utfall (Ensemble) | Status |
|---|---|---|---|
| **`O1_K_HC_REPRO`** | Arm A `ρ ≥ 0,35` & >4 kontroller; Arm B_300 > naiv, neonatal | Arm A `ρ = +0,4500` (alla >0), men Arm B_300 `Δnaiv = +0,0810` `[−0,0798; +0,2470]` | **FAIL** |
| **`O2_K_UTR`** | Arm A `ρ ≥ 0,25` & >4 kontroller | `ρ = +0,4755`, alla 4 kontroller utesluter 0 (+) | **PASS** |
| **`O3_SLUMP_OCH_PERSIST`** | `slump ≥ 0,85` & `>2×`, `blandad ≥ 0,80`, `trans ≥ 0,65` (CI>0,55), `brain ≥ 0,70` | `slump 0,7474` (`3,11×`), `blandad 0,8250`, `trans 0,7347`, `brain 0,6343` | **FAIL** |
| **`O4_EXT_MOGNAD`** | `ρ ≥ 0,15` & > naiv, GC, neonatal | `ρ = +0,1733`, mot naiv `+0,0537`, GC `+0,1090`, neonatal `+0,2516` | **PASS** |

1. **Tydligt framsteg från att åtgärda de fyra rotorsakerna, men otillräckligt för `GO`:**
   - 300 bp-fokusering, replikatmaskning, stängda genomiska negativ och invers-prevalensviktning höjde `O1` Arm A från `+0,2182` till **`+0,4500`**, `O2` (`K_UTR`) från `+0,2141` till **`+0,4755`**, vände kollapsen mot slumpsekvenser till en **`3,11×`** medianfördel (`0,4447` mot `0,1432`), gav stark diskriminering mot dinukleotidblandat DNA (`AUROC = 0,8250`) och GC-matchad `M_TRANSIENT_TEST` (`AUROC = 0,7347`), samt lyfte försprånget framför neonatal `P1SC/P1HC` på `GSE224563` H3K4me1 från `+0,0155` till **`+0,2516`**.
2. **Kvarstående svagheter som fäller `NO-GO`:**
   - **`O3.1` & `O3.4`:** Modellen har fortsatt överlapp mellan distala `M_PERSIST_TEST` och en svans av stängda GC-matchade regioner (`AUROC = 0,7474 < 0,85`) samt svag separation mot hjärnöppna testregioner (`AUROC = 0,6343 < 0,70`).
   - **`O1` Arm B_300:** Endast `263` av `20 000` slumpade 300 bp-fönster fick reproducerbar signal i båda replikat, vilket gjorde att `Arm B_300` tappade statistisk styrka mot `naiv` (`95 %-KI [−0,0798; +0,2470]`), trots att den större råa `Arm B_300_raw` (`n = 1 738`) slog `naiv` (`+0,1403`).
   - I `O4` matchar `P21cSC/P1SC` (`+0,1733`) i praktiken utrikulus-mognaden `P21uSC/P1SC` (`+0,1776`), vilket bekräftar att `GSE224563` H3K4me1-axeln i hög grad bär gemensam P1→P21 stödjecellsmognad snarare än ren koklea-unik `H3K4me1`-skillnad.

---

## Beslutslogg

- **2026-12-02 (Commit 1, `b1a71a1`):** Förregistrerade `docs/orakel_300_prereg.md` före kod och träning.
- **2026-12-02 (Commit 2, `882ef32`):** Implementerade `build_matrix_300.py`, `train_orakel_300.py`, `eval_orakel_300.py` och `tests/test_orakel_300.py`; `--dry-run`, `ruff check` och `pytest` gröna.
- **2026-12-02 (Commit 3, `5d64cbb`):** Byggde `matrix_300_repro.parquet` (`249 537` fönster) och tränade 3 frön (`20261122`, `20261123`, `20261124`) på RTX 4070 utan att röra `test`.
- **2026-12-02 (Commit 4):** Utvärderade `chr6`/`chr18` (`orakel_300_eval_20261202-150245.json`). Beslut: **`NO-GO`** utan efterhandsjustering av trösklar. Ingen AP3-design startas på nuvarande modell.
