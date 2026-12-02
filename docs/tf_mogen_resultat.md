# Resultat: Triangulering av mogna kokleära stödjecells-transkriptionsfaktorer (`M_PERSIST` på `train`)

**Förregistrering:** [`docs/tf_mogen_prereg.md`](tf_mogen_prereg.md) (commit `9e2086b`, committad före skript/motivhämtning `38c6f6b` och före körning).
**Resultat-JSON:** `results/tf_mogen_20261202-143529.json` (`timestamp_utc`: `2026-12-02T13:35:29+00:00`, `genome_build`: `mm10`, `contains_alphagenome_output`: `false`).
**Dataläckagespärr (Skikt 1):** `split == "train"` i `data/processed/peak_matrix_v2.parquet` (`430 607` fönster, `385 794` distala `> 2 kb` från RefSeq-TSS, `0` fönster på `chr6`, `chr18`, `chr9`, `chr13`). Kohorter: `M_PERSIST` (`n = 591`), 1:1 GC-matchad `M_TRANSIENT_GC` (`n = 590`), `M_TRANSIENT_ALL` (`n = 10 703`), `RANDOM_GC` (`n = 591`).

---

## Sammanfattning av förregistrerade kriterier

| Kriterium | Krav | Uppmätt utfall | Status |
|---|---|---|---|
| **`T0_TSS_QC`** | Replikat Spearman `r >= 0,50` i alla 6 primära promotoranalyser + 4 ref-promotorer över genommedian | 5/6 analyser klarar (`r = 0,8335–0,9731`), men **`P21SC_CUTAC` har `r = 0,4167 < 0,50`** (`GSM7026038` = `2,45 MB`) | **FAIL** |
| **`T0_SCRNA_QC`** | `n_P7_SC >= 50` samt SC- och HC-markörkvoter `>= 3,0×` vid både P1 och P7 | P1: `n_SC=883`, `n_HC=875`, kvoter `12,6×` / `142,8×`; P7: `n_SC=81`, `n_HC=235`, kvoter **`8,9×` / `249,2×`** | **PASS** |
| **`MOGEN_TF_TRIANGULERING`** | Minst 1 NR/AP-1-faktor uppfyller alla 3 skikt (`VALIDERAD_MOGEN_AKTIVATOR`), `GFI1` inte validerad, samt båda QC `PASS` | **`0` faktorer** klassas som `VALIDERAD_MOGEN_AKTIVATOR` (4 faktorer klarar `TF1_PWM` + `TF3_UTTRYCK` men faller i `TF2_PROMOTOR`); `GFI1` = `EJ_STODD`; `T0_TSS_QC` = `FAIL` | **FAIL** |

> **Vetenskaplig huvudslutsats (utan efterhandsjustering av trösklar):** Enligt de strikt förregistrerade kraven faller `MOGEN_TF_TRIANGULERING` (0 faktorer klarar samtliga 3 skikt samtidigt). Trianguleringen ger dock en mycket tydlig diagnostik: **fyra faktorer — `RORB`, `NR2F2`, `ESRRA` (`AGGTCA`) och `ATF3` (`TGACTCA`) — klarar både `TF1_PWM` (vid `0,80` och `0,70 × max` i 300 bp) och `TF3_UTTRYCK` i rena P7-stödjeceller** (med `RORA` precis på `0,70`-FDR-gränsen `5,52e-02` i 300 bp och `1,04e-03` i 1 000 bp, samt `87,7 %` uttryck i P7-SC). Samtliga faller i `TF2_PROMOTOR` på grund av det strikta villkoret `P21SC_H3K4me1 >= P1HC_H3K4me1` — ett villkor som i `GSE224563` även fäller kanoniska stödjecellsmarkörer som `SOX2`, `PROX1` och `SOX9`.

---

## 1. Kvalitetskontroller (`T0_TSS_QC` och `T0_SCRNA_QC`)

### 1.1 `T0_TSS_QC` (`± 2 kb` runt kanoniska RefSeq-TSS i `mm10`, `26 193` gener, `31 613` unika TSS-fönster)

| Analys | Replikat Spearman `r` | Krav | Status |
|---|---:|---:|---|
| `P6SC_H3K4me3` (`GSE150010_histones`) | `0,9731` | `>= 0,50` | PASS |
| `P21cSC_H3K4me1` (`GSE150010_histones`) | `0,8924` | `>= 0,50` | PASS |
| `P1HC_H3K4me1` (`GSE224563`) | `0,8822` | `>= 0,50` | PASS |
| `P21SC_H3K4me1` (`GSE224563`) | `0,8590` | `>= 0,50` | PASS |
| `P1HC_CUTAC` (`GSE224563`) | `0,8335` | `>= 0,50` | PASS |
| **`P21SC_CUTAC` (`GSE224563`)** | **`0,4167`** | `>= 0,50` | **FAIL** |

- **Aktiva SC-promotorer (`P6SC_H3K4me3 > 0`, `n = 15 231`):** `median_active_P21SC_H3K4me1 = 2,357` (samtliga gener: `1,382`), `median_active_P21SC_CUTAC = 3,386` (samtliga gener: `1,968`).
- **Referenspromotorer (`ACTB`, `SOX2`, `LFNG`, `FGFR3`):** Samtliga 4 ligger över genommedianen i både `P21SC_H3K4me1` (`4,57–15,51`) och `P21SC_CUTAC` (`4,35–12,10`).

### 1.2 `T0_SCRNA_QC` (`GSE137299`, Kolla et al. 2020)

| Stadium | Celler totalt | `n_SC` | `n_HC` | SC-markörer (`SC / HC`) | HC-markörer (`HC / SC`) | Status |
|---|---:|---:|---:|---:|---:|---|
| **P1** | 14 043 | 883 | 875 | `1,356 / 0,107` (**`12,6×`**) | `1,724 / 0,012` (**`142,8×`**) | PASS |
| **P7** | 3 377 | **81** | 235 | `1,123 / 0,126` (**`8,9×`**) | `1,801 / 0,007` (**`249,2×`**) | PASS |

- **P7-SC genmedian:** `0,0841` över de `14 121` gener som detekteras i `>= 1 %` av P7-SC (`0,0226` över samtliga `21 500` rader i matrisen).
- **Renhetsbekräftelse:** Hårcellsrepressorn `Gfi1` har `0,0 %` detektion (`mean = 0,00`) i P7-SC mot `60,0 %` (`mean = 0,76`) i P7-HC (`SC/HC = 0,01`), medan `Prox1` (`19,1×`), `Sox2` (`13,9×`) och `Sox9` (`6,9×`) är starkt SC-anrikade.

---

## 2. Fullständig trianguleringstabell (samtliga 27 kandidat- och referens-TF:er)

För dimerer (`FOS::JUN`, `FOSL2::JUNB`) avser promotor- och uttrycksmåtten den begränsande delgenen (`min` av delgenerna).

| TF | Familj | JASPAR | `TF1_PWM` (300 bp `0,80`/`0,70`) | OR `0,80` (FDR) | OR `0,70` (FDR) | `TF2_PROM` | `P21SC_K4me1` (`P1HC`) | `P21SC_CUTAC` (`P1HC`) | `TF3_UTTRYCK` | P7-SC % (mean) | `log2FC` P1→P7 | Klassning |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **`RORB`** | Nukl. rec. | `MA1150.2` (10 bp) | **1** | `2,13` (`1,88e-02`) | `2,17` (`5,67e-04`) | 0 | `5,46` (`3,49`) | `6,27` (`6,48`) | **1** | `34,6 %` (`0,33`) | `+2,00` | `DELVIS` (2/3) |
| **`NR2F2`** | Nukl. rec. | `MA1111.2` (7 bp) | **1** | `3,32` (`2,69e-04`) | `2,60` (`1,55e-08`) | 0 | `2,99` (`4,97`) | `6,19` (`6,99`) | **1** | `17,3 %` (`0,13`) | `0,00` | `DELVIS` (2/3) |
| **`ESRRA`** | Nukl. rec. | `MA0592.4` (9 bp) | **1** | `4,30` (`5,09e-03`) | `2,46` (`3,20e-02`) | 0 | `2,27` (`10,03`) | `19,15` (`8,42`) | **1** | `6,2 %` (`0,08`) | `+0,29` | `DELVIS` (2/3) |
| **`ATF3`** | AP-1/bZIP | `MA1988.2` (7 bp) | **1** | `3,58` (`3,67e-06`) | `2,12` (`1,84e-04`) | 0 | `5,53` (`7,66`) | `11,79` (`4,36`) | **1** | `37,0 %` (`0,66`) | `+0,41` | `DELVIS` (2/3) |
| `RORA` | Nukl. rec. | `MA0072.2` (11 bp) | 0 | `3,41` (`3,32e-02`) | `2,19` (`5,52e-02`) | 0 | `1,59` (`2,94`) | `4,31` (`5,83`) | **1** | **`87,7 %`** (`1,46`) | `+0,87` | `DELVIS` (1/3) |
| `RARB` | Nukl. rec. | `MA1552.2` (13 bp) | 0 | `nan` (`1,00`) | `inf` (`7,48e-01`) | **1** | `6,60` (`4,58`) | `4,23` (`1,62`) | 0 | `1,2 %` (`0,02`) | `-1,21` | `DELVIS` (1/3) |
| `THRB` | Nukl. rec. | `MA1576.2` (18 bp) | 0 | `nan` (`1,00`) | `nan` (`1,00`) | 0 | `3,26` (`3,53`) | `8,22` (`8,59`) | **1** | `16,0 %` (`0,12`) | `-0,57` | `DELVIS` (1/3) |
| `THRA` | Nukl. rec. | `MA1969.2` (18 bp) | 0 | `nan` (`1,00`) | `nan` (`1,00`) | 0 | `2,41` (`9,56`) | `4,52` (`6,19`) | **1** | `19,8 %` (`0,22`) | `-1,01` | `DELVIS` (1/3) |
| `NR2F1` | Nukl. rec. | `MA1538.1` (15 bp) | 0 | `nan` (`1,00`) | `inf` (`1,00`) | 0 | `1,66` (`1,12`) | `1,81` (`3,06`) | **1** | `72,8 %` (`1,16`) | `-0,16` | `DELVIS` (1/3) |
| `RARA` | Nukl. rec. | `MA0730.1` (17 bp) | 0 | `inf` (`1,00`) | `inf` (`1,00`) | 0 | `15,79` (`27,21`) | `13,40` (`12,07`) | **1** | `13,6 %` (`0,15`) | `+0,32` | `DELVIS` (1/3) |
| `NR1D1` | Nukl. rec. | `MA1531.2` (14 bp) | 0 | `nan` (`1,00`) | `inf` (`1,00`) | 0 | `4,35` (`10,16`) | `14,46` (`5,12`) | **1** | `24,7 %` (`0,25`) | `+1,56` | `DELVIS` (1/3) |
| `NR4A1` | Nukl. rec. | `MA1112.3` (8 bp) | 0 | `1,33` (`1,00`) | `1,04` (`1,00`) | 0 | `4,40` (`15,14`) | `3,55` (`3,35`) | **1** | `51,9 %` (`0,77`) | `-0,05` | `DELVIS` (1/3) |
| `FOS::JUN` | AP-1/bZIP | `MA1126.2` (10 bp) | 0 | `0,50` (`7,76e-01`) | `0,78` (`1,00`) | 0 | `3,32` (`5,99`) | `5,58` (`7,55`) | **1** | `48,1 %` (`0,92`) | `+0,22` | `DELVIS` (1/3) |
| `FOSL2::JUNB` | AP-1/bZIP | `MA1139.2` (10 bp) | 0 | `0,40` (`7,76e-01`) | `0,55` (`8,06e-01`) | 0 | `1,77` (`3,40`) | `3,27` (`8,01`) | **1** | `6,2 %` (`0,06`) | `+0,44` | `DELVIS` (1/3) |
| `JUNB` | AP-1/bZIP | `MA1140.3` (11 bp) | 0 | `0,50` (`1,00`) | `0,33` (`9,18e-01`) | 0 | `6,25` (`11,09`) | `15,24` (`9,86`) | **1** | `81,5 %` (`1,54`) | `+0,74` | `DELVIS` (1/3) |
| `FOS` | AP-1/bZIP | `MA1951.2` (13 bp) | 0 | `inf` (`1,00`) | `inf` (`1,00`) | 0 | `3,32` (`5,99`) | `5,58` (`7,55`) | **1** | `48,1 %` (`0,92`) | `+1,04` | `DELVIS` (1/3) |
| `NFIB` | Mogen SC | `MA1643.2` (17 bp) | 0 | `nan` (`1,00`) | `nan` (`1,00`) | 0 | `2,08` (`3,29`) | `8,22` (`7,91`) | **1** | `22,2 %` (`0,20`) | `-1,07` | `DELVIS` (1/3) |
| `NFIX` | Mogen SC | `MA1528.2` (14 bp) | 0 | `inf` (`1,00`) | `1,25` (`1,00`) | 0 | `8,64` (`7,85`) | `3,18` (`2,13`) | **1** | `18,5 %` (`0,13`) | `+0,13` | `DELVIS` (1/3) |
| `SOX9` | Mogen SC | `MA0077.2` (8 bp) | 0 | `0,49` (`1,10e-03`) | `0,60` (`1,76e-03`) | 0 | `1,23` (`5,58`) | `2,71` (`8,52`) | **1** | `53,1 %` (`0,65`) | `-0,89` | `DELVIS` (1/3) |
| `PROX1` | Mogen SC | `MA0794.1` (12 bp) | 0 | `nan` (`1,00`) | `0,00` (`1,00`) | 0 | `2,77` (`6,64`) | `4,84` (`9,06`) | **1** | `34,6 %` (`0,38`) | `-1,00` | `DELVIS` (1/3) |
| `SOX2` | Referens | `MA0143.5` (7 bp) | 0 | `0,65` (`2,37e-02`) | `0,68` (`2,03e-02`) | 0 | `4,57` (`6,50`) | `12,10` (`6,17`) | **1** | `67,9 %` (`0,87`) | `-0,72` | `DELVIS` (1/3) |
| `ESRRB` | Nukl. rec. | `MA0141.4` (10 bp) | 0 | `5,03` (`7,34e-01`) | `4,34` (`3,02e-02`) | 0 | `0,45` (`2,88`) | `5,98` (`2,30`) | 0 | `0,0 %` (`0,00`) | `0,00` | `EJ_STODD` (0/3) |
| `RXRA` | Nukl. rec. | `MA0512.2` (14 bp) | 0 | `nan` (`1,00`) | `1,00` (`1,00`) | 0 | `7,80` (`22,71`) | `2,26` (`6,94`) | 0 | `2,5 %` (`0,02`) | `-0,67` | `EJ_STODD` (0/3) |
| `BACH2` | AP-1/bZIP | `MA1470.2` (19 bp) | 0 | `nan` (`1,00`) | `nan` (`1,00`) | 0 | `0,42` (`0,64`) | `0,00` (`1,17`) | 0 | `1,2 %` (`0,01`) | `+0,19` | `EJ_STODD` (0/3) |
| `RFX1` | Mogen SC | `MA0509.3` (16 bp) | 0 | `nan` (`1,00`) | `1,00` (`1,00`) | 0 | `3,39` (`4,96`) | `11,74` (`5,20`) | 0 | `0,0 %` (`0,00`) | `-1,56` | `EJ_STODD` (0/3) |
| `RFX3` | Mogen SC | `MA0798.3` (16 bp) | 0 | `1,00` (`1,00`) | `1,00` (`1,00`) | 0 | `0,33` (`2,42`) | `8,34` (`6,61`) | 0 | `1,2 %` (`0,01`) | `-1,28` | `EJ_STODD` (0/3) |
| `GFI1` | Neg. ref. | `MA0038.3` (11 bp) | 0 | `1,17` (`1,00`) | `1,28` (`1,00`) | 0 | `9,20` (`14,59`) | `0,68` (`6,98`) | 0 | `0,0 %` (`0,00`) | `-0,45` | `EJ_STODD` (0/3) |

*(Anmärkning: I `1 000 bp`-fönstren når `RORA` BH-FDR `1,80e-04` (`OR = 3,87`) vid `0,80` och `1,04e-03` (`OR = 2,39`) vid `0,70`, medan `RORB`, `NR2F2` och `ATF3` är signifikanta även i `1 000 bp`. `SOX2` och `SOX9` är signifikant **utarmade** i `M_PERSIST` vs `M_TRANSIENT_GC` vid båda trösklarna, i linje med att `SOX`-beroendet minskar i mogna enhancers.)*

---

## 3. Biologisk och metodologisk diagnostik per skikt

### 3.1 Skikt 1 (`TF1_PWM`): Varför korta halvsätes- och TRE-matriser fångar signalen medan dimerer missar
1. **Nukleära receptorer (`AGGTCA`):** De korta monomer-/halvsätesmatriserna `NR2F2` (`7 bp`, `AAGGTCA`), `ESRRA` (`9 bp`, `TCAAGGTCA`) och `RORB` (`10 bp`, `AATTAGGTCA`) (samt `RORA` `11 bp` i `1 000 bp` och vid `0,80` i `300 bp`) fångar `AGGTCA`-anrikningen i `M_PERSIST` med `OR = 2,13–4,30`. De långa 15–18 bp heterodimer-/homodimermatriserna (`THRB` 18 bp `TGACCTTACGTGACCTTA`, `THRA` 18 bp, `NR2F1` 15 bp `AAGGTCATTGACCTT`, `RARA` 17 bp) ger i stället `0–0,2 %` träffar i både `M_PERSIST` och kontroller vid `0,70–0,80 × max`, vilket visar att `M_PERSIST` bär **halvsätes-/monomera `AGGTCA`-säten** snarare än strikta 15–18 bp direktrepetitioner.
2. **AP-1 / bZIP (`GACTCA` vs `ATGACGTCAT`):** `ATF3` (`MA1988.2`, `7 bp`, consensus **`TGACTCA`**) är kraftigt anrikad i `M_PERSIST` (`11,7 %` vs `3,6 %`, `OR = 3,58`, `FDR = 3,67e-06`), medan `FOS::JUN` (`MA1126.2`, `10 bp`) och `FOSL2::JUNB` (`MA1139.2`, `10 bp`) har JASPAR-consensus **`ATGACGTCAT`** (palindromiskt CRE-motiv med central `CG`) och ger `OR = 0,40–0,50`. Den aktiva AP-1-signaturen i `M_PERSIST` är alltså det klassiska **TRE-sätet (`TGACTCA`)**, inte CRE-sätet (`ATGACGTCAT`).

### 3.2 Skikt 2 (`TF2_PROMOTOR`): Varför `P21SC >= P1HC` på `H3K4me1` och `P21SC_CUTAC` inte fungerade som spärr
1. **`P21SC_CUTAC` saknar replikatreproducerbarhet:** `T0_TSS_QC` avslöjar att `P21SC_CUTAC` har Spearman `r = 0,4167` mellan replikaten (`GSM7026038` är bara `2,45 MB`), vilket bekräftar den risk som identifierades före körning i `docs/tf_mogen_prereg.md`.
2. **`P21SC_H3K4me1 < P1HC_H3K4me1` över hela promotormängden:** Bland de 27 TF-generna har `23/27` lägre `P21SC_H3K4me1` (`median = 3,32`) än `P1HC_H3K4me1` (`median = 5,99`), inklusive etablerade stödjecellsmarkörer som **`SOX2`** (`4,57` vs `6,50`), **`PROX1`** (`2,77` vs `6,64`) och **`SOX9`** (`1,23` vs `5,58`). Ett krav på `P21SC_H3K4me1 >= P1HC_H3K4me1` vid `± 2 kb` runt TSS falsk-negativerar därmed genuina stödjecellsfaktorer.
3. **Kromatinstatus i sorterade SC utan HC-subtraktionen:** `RORB`, `NR2F2`, `ATF3`, `THRB`, `THRA`, `RARA`, `NR1D1`, `NR4A1`, `FOS` och `JUNB` har samtliga aktiv SC-promotor i `GSE150010` (`P6SC_H3K4me3 = 0,76–3,00` och `P21cSC_H3K4me1 = 0,19–1,21`) **och** ligger över medianen för aktiva SC-promotorer i `GSE224563` `P21SC_H3K4me1` (`> 2,357`) och `P21SC_CUTAC` (`> 3,386`). (Endast `ESRRA` ligger precis under `2,357` på `P21SC_H3K4me1 = 2,27`, och `RORA` ligger under på `1,59` trots starkt `P6SC_H3K4me3 = 1,63`.)

### 3.3 Skikt 3 (`TF3_UTTRYCK`): Klara vinnare och tydligt avfärdade i P7-SC
- **Tydligt avfärdade (ej uttryckta i P7-SC):** `ESRRB` (`0,0 %`, saknas i P7-matrisen), `RFX1` (`0,0 %`), `RFX3` (`1,2 %`), `RARB` (`1,2 %`), `BACH2` (`1,2 %`), `RXRA` (`2,5 %`), samt negativa kontrollen `GFI1` (`0,0 %` SC vs `60,0 %` HC). Dessa kan avfärdas som drivare av `M_PERSIST` vid P7.
- **Starkast stödda bland PWM-anrikade (`TF1_PWM = 1` + `TF3_UTTRYCK = 1`):**
  1. **`ATF3`** (`AP-1 / TRE`): `37,0 %` P7-SC (`mean = 0,66`, `log2FC = +0,41`, `SC/HC = 1,68`), aktiv SC-promotor (`P6SC_H3K4me3 = 0,88`, `P21cSC_H3K4me1 = 0,63`, `P21SC_H3K4me1 = 5,53`), starkast PWM-anrikning bland alla 27 faktorer (`OR = 3,58` vid `0,80`, `FDR = 3,67e-06`). (Tillsammans med högt uttryckta AP-1-komponenter som `JUNB` `81,5 %`, `JUN` `84,0 %` och `FOS` `48,1 %`, vilka binder samma `TGACTCA` TRE-motiv även om JASPAR:s dimer-ID kodar CRE!)
  2. **`RORB`** (`AGGTCA`): `34,6 %` P7-SC (`mean = 0,33`, starkaste P1→P7-uppgång **`log2FC = +2,00`**), stark SC-promotor (`P6SC_H3K4me3 = 1,95`, `P21cSC_H3K4me1 = 1,21`, `P21SC_H3K4me1 = 5,46`), konsekvent PWM-anrikning (`OR = 2,13`/`2,17`, `FDR = 1,88e-02`/`5,67e-04`).
  3. **`NR2F2`** (`AGGTCA`): `17,3 %` P7-SC (`mean = 0,13`), aktiv SC-promotor (`P6SC_H3K4me3 = 2,18`, `P21cSC_H3K4me1 = 0,23`, `P21SC_H3K4me1 = 2,99`), högsignifikant PWM (`OR = 3,32`/`2,60`, `FDR = 2,69e-04`/`1,55e-08`). (Paralogpartnern **`NR2F1`** har `72,8 %` i P7-SC, `mean = 1,16`.)
  4. **`ESRRA`** (`AGGTCA`): `6,2 %` P7-SC (`mean = 0,08`, men högre i HC `19,6 %`), stark PWM (`OR = 4,30`/`2,46`).
  5. **Gränsfall med starkt P7-uttryck (`RORA`, `NR4A1`, `THRB`, `THRA`, `NR1D1`):** **`RORA`** har `87,7 %` uttryck i P7-SC (`mean = 1,46`, `log2FC = +0,87`, `SC/HC = 1,28`) och stark `1 000 bp`-PWM (`OR = 3,87`, `FDR = 1,80e-04`), medan `NR4A1` har högst SC-selektivitet bland de nukleära receptorerna i P7 (`51,9 %`, `SC/HC = 3,95`).

---

## Beslutslogg

1. **Strikt git-ordning, noll läckage och inga flyttade målstolpar:** `docs/tf_mogen_prereg.md` committades separat (`9e2086b`), följt av kod, tester och `data/motifs_mogen/` (`38c6f6b`), före den skarpa körningen (`results/tf_mogen_20261202-143529.json`). Inga trösklar ändrades efter att resultaten observerades; både `T0_TSS_QC` och `MOGEN_TF_TRIANGULERING` rapporteras som **FAIL** enligt förregistreringen.
2. **Ny insikt om JASPAR-matrisval för nästa steg (mogen SC-design):**
   - `FOS::JUN` (`MA1126.2`) och `FOSL2::JUNB` (`MA1139.2`) representerar CRE-motivet (`ATGACGTCAT`) i JASPAR CORE snarare än det 7 bp TRE-motiv (`TGACTCA`) som `ATF3` (`MA1988.2`) fångar och som motsvarar `GACTCA`-anrikningen i `M_PERSIST`.
   - Korta halvsätesmatriser för `AGGTCA` (`RORB`, `NR2F2`, `RORA`, `ESRRA`) fångar den mogna enhancersignaturen, medan långa `15–18 bp` DR-dimermatriser (`THRB`, `NR2F1`, `RARA`) är för restriktiva vid `0,70–0,80 × max`.
3. **Rekommendation för AP3 / Plan B-uppföljning (Regel 1, 12):**
   - Använd **TRE-motivet (`ATF3_MA1988.2` / `TGACTCA`)** samt **`RORB_MA1150.2` / `NR2F2_MA1111.2` / `RORA_MA0072.2`** som empiriskt förankrade motiv i mogna `M_PERSIST`-enhancers, där `RORB` (`log2FC = +2,00` P1→P7), `RORA` (`87,7 %` P7-SC), `ATF3` (`37,0 %` P7-SC, `SC/HC = 1,68`) och `NR2F2`/`NR2F1` har starkt transkriptionellt stöd i rena P7 stödjeceller.
   - Använd **inte** `GSE224563` `P21SC_CUTAC` (`r = 0,4167`) eller `P21SC_H3K4me1 >= P1HC_H3K4me1` som hårt promotorfilter i framtida förregistreringar; basera i stället promotoraktivitet på `P6SC_H3K4me3` (`r = 0,9731`), `P21cSC_H3K4me1` (`r = 0,8924`) och `P21SC_H3K4me1` (`r = 0,8590`) mot aktiv promotornivå.
