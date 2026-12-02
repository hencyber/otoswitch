# Resultat: utvärdering av moget kromatinorakel (`P21cSC`, Plan B)

**Förregistrering:** `docs/mogen_orakel_prereg.md`, commit `fc7884d` (committad före skript och körning).
**Skript & tester:** `scripts/eval_mogen_orakel.py`, `tests/test_mogen_orakel.py`, commit `e7c6c36`.
**Körd:** 2026-12-02 (`timestamp_utc`: `2026-12-02T01:27:11+00:00`) på `cuda`.
**Genombygge:** `mm10` (`contains_alphagenome_output = false`).
**Samlat utfall:** **`NO-GO`** (`M0`, `M2_NEONATAL_SEP`, `M3_UTR` och sekundära `M4_EXT` passerar; primärkriteriet **`M1_HC` faller** eftersom `K_HC` Arm A ger `ρ = +0,2182 < 0,30`).

---

## 1. Reproduktionsspärr (`M0`)

| Mätmängd | n | Uppmätt/modell `ρ` | Förregistrerat mål | Utfall |
|---|---:|---:|---:|---|
| `T0` (`log2(P1SC / P1HC)`, `chr6`/`chr18`) | 37 210 | **+0,4084** | `+0,4084 ± 0,002` | **PASS** |

Kodning (`encoding.one_hot_batch`), modellvikter (`results/planb/model_best.pt`, `val_loss = 0,2377`), `expm1`-skala och `log_ratio` reproducerar den tidigare rapporterade neonatala celltypskorrelationen exakt till fjärde decimalen.

---

## 2. Huvudresultat: `K_HC` och `K_UTR` (Arm A och Arm B)

Alla korrelationer är Spearman `ρ` mot uppmätt `log_ratio` på undanhållna `chr6` och `chr18`. Konfidensintervall och jämförelser mot kontrollarmar är beräknade med **parad bootstrap** (`N = 2000`, `RANDOM_SEED = 20261122`). Slumpfönstren i Arm B (`20 000` icke-överlappande 1 000 bp-fönster utan N-block) har normaliserats med konstanter beräknade över samtliga `505 637` konsensusfönster i `peak_matrix.parquet` (`P1SC: [3,0099; 1,5821]`, `P1HC: [1,0263; 2,1818]`, `P21cSC: [0,6504; 0,7578]`, `P21uSC: [1,9556; 1,6550]`) — aldrig över slumpfönstren själva.

### 2.1 `K_HC` = `log2(P21cSC / P1HC)` (mogen kokleär SC mot hårcell)

| Arm | n (nollandel) | `modell` `ρ` [95 %-KI] | `naiv` | `neonatal (P1SC/P1HC)` | `fel kontrast (P21uSC/P1HC)` | `GC` | `permuterad` |
|---|---:|---:|---:|---:|---:|---:|---:|
| **A** toppankrad | 33 211 | **+0,2182** [+0,2072; +0,2286] | −0,0023 [−0,0139; +0,0095] | +0,0383 [+0,0274; +0,0488] | +0,1403 [+0,1294; +0,1508] | +0,0276 [+0,0165; +0,0381] | −0,0059 |
| **B** slumpad m. signal | 3 690 (81,55 %) | **+0,1576** [+0,1261; +0,1907] | +0,0223 [−0,0118; +0,0565] | +0,0262 [−0,0048; +0,0576] | +0,0910 [+0,0599; +0,1240] | +0,0326 [−0,0012; +0,0653] | −0,0035 |

| Parad skillnad (`modell − kontroll`) på `K_HC` | Arm A Δρ [95 %-KI] | Utesluter 0 (+) | Arm B Δρ [95 %-KI] | Utesluter 0 (+) |
|---|---:|---|---:|---|
| mot `naiv` (`norm(P21cSC + P1HC)`) | **+0,2205** [+0,2069; +0,2340] | **ja** | **+0,1353** [+0,0975; +0,1731] | **ja** |
| mot `neonatal` (`log2(P1SC / P1HC)`) | **+0,1799** [+0,1681; +0,1915] | **ja** | **+0,1314** [+0,0972; +0,1657] | **ja** |
| mot `fel kontrast` (`log2(P21uSC / P1HC)`) | **+0,0779** [+0,0705; +0,0851] | **ja** | **+0,0666** [+0,0453; +0,0893] | **ja** |
| mot `GC` | **+0,1906** [+0,1774; +0,2041] | **ja** | **+0,1250** [+0,0851; +0,1668] | **ja** |

### 2.2 `K_UTR` = `log2(P21cSC / P21uSC)` (mogen kokleär SC mot mogen utrikulär SC)

| Arm | n (nollandel) | `modell` `ρ` [95 %-KI] | `naiv` | `neonatal (P1SC/P1HC)` | `fel kontrast (P21uSC/P21cSC)` | `GC` | `permuterad` |
|---|---:|---:|---:|---:|---:|---:|---:|
| **A** toppankrad | 21 558 | **+0,2141** [+0,2023; +0,2267] | +0,0145 [+0,0010; +0,0279] | −0,0984 [−0,1120; −0,0853] | −0,2141 [−0,2267; −0,2023] | +0,0159 [+0,0029; +0,0294] | −0,0091 |
| **B** slumpad m. signal | 2 460 (87,70 %) | **+0,1478** [+0,1094; +0,1849] | +0,0259 [−0,0121; +0,0661] | −0,0716 [−0,1115; −0,0335] | −0,1478 [−0,1849; −0,1094] | +0,0595 [+0,0203; +0,0998] | +0,0038 |

| Parad skillnad (`modell − kontroll`) på `K_UTR` | Arm A Δρ [95 %-KI] | Utesluter 0 (+) | Arm B Δρ [95 %-KI] | Utesluter 0 (+) |
|---|---:|---|---:|---|
| mot `naiv` (`norm(P21cSC + P21uSC)`) | **+0,1995** [+0,1833; +0,2159] | **ja** | **+0,1218** [+0,0728; +0,1717] | **ja** |
| mot `neonatal` (`log2(P1SC / P1HC)`) | **+0,3125** [+0,2931; +0,3326] | **ja** | **+0,2194** [+0,1612; +0,2805] | **ja** |
| mot `fel kontrast` (`log2(P21uSC / P21cSC)`) | **+0,4281** [+0,4046; +0,4534] | **ja** | **+0,2955** [+0,2188; +0,3698] | **ja** |
| mot `GC` | **+0,1982** [+0,1802; +0,2164] | **ja** | **+0,0882** [+0,0331; +0,1450] | **ja** |

---

## 3. Extern rådatavalidering (`M_EXT`: `GSE224563` H3K4me1 bigWig)

Utvärderad över konsensusfönster på `chr6`/`chr18` där genomnormaliserad rå bigWig-täckning översteg bakgrundsmedianen uppmätt över de `20 000` slumpfönstren (`P21_SC` bakgrundsmedian `= 0,0000`, `P1_HC` bakgrundsmedian `= 0,07168`; `n = 39 054` av `46 382` fönster).

| Arm på `M_EXT` | `ρ` [95 %-KI] | Parad skillnad (`modell − kontroll`) [95 %-KI] | Utesluter 0 (+) |
|---|---:|---:|---|
| `modell` (`log2(P21cSC / P1HC)`) | **+0,1766** [+0,1669; +0,1858] | — | — |
| `naiv` (`norm(P21cSC + P1HC)`) | −0,1368 [−0,1462; −0,1270] | +0,3134 [+0,3007; +0,3263] | **ja** |
| `GC` | −0,1442 [−0,1544; −0,1341] | +0,3209 [+0,3079; +0,3331] | **ja** |
| `neonatal` (`log2(P1SC / P1HC)`) | +0,1611 [+0,1508; +0,1712] | +0,0155 [+0,0046; +0,0266] | **ja** |
| `fel kontrast` (`log2(P21uSC / P1HC)`) | +0,1684 [+0,1580; +0,1778] | +0,0082 [+0,0016; +0,0148] | **ja** |
| `permuterad` | −0,0056 | — | — |

---

## 4. Utfall mot förregistrerade kriterier (`fc7884d`)

| Kriterium | Förregistrerat krav | Uppmätt utfall | Status |
|---|---|---|---|
| **`M0`** | `T0`: `ρ = +0,4084 ± 0,002` | `ρ = +0,4084` | **PASS** |
| **`M1_HC`** | `K_HC` Arm A `ρ ≥ 0,30` OCH parad `> naiv` i A och B | Arm A `ρ = +0,2182` (`< 0,30`); parad `> naiv` i A (`+0,2205`) och B (`+0,1353`) | **FAIL** |
| **`M2_NEONATAL_SEP`** | Arm A parad `> neonatal` på `K_HC` eller `K_UTR` | `K_HC`: `+0,1799` `[+0,1681; +0,1915]`; `K_UTR`: `+0,3125` `[+0,2931; +0,3326]` | **PASS** |
| **`M3_UTR`** | `K_UTR` Arm A `ρ ≥ 0,20` OCH parad `> naiv` & `> neonatal` | `ρ = +0,2141`; mot naiv `+0,1995`; mot neonatal `+0,3125` | **PASS** |
| **`M4_EXT`** *(sekundärt)* | `M_EXT` `ρ > 0,15` OCH parad `> naiv` & `> GC` | `ρ = +0,1766`; mot naiv `+0,3134`; mot GC `+0,3209` | **PASS** |

**Samlat stage-gate-beslut:** **`NO-GO`** (kräver `M0`, `M1_HC`, `M2_NEONATAL_SEP` och `M3_UTR`; `M1_HC` faller).

---

## 5. Vetenskaplig tolkning och begränsningar

1. **`P21cSC`-kanalen är inte en ren spegling av `P1SC`, men den är för svag för att bära enhancerdesign ensam.**
   Att `M2_NEONATAL_SEP` och `M3_UTR` passerar med tydliga parvisa marginaler visar att `SmallCNN` har fångat verklig, sekvenskodad skillnad mellan `P21cSC` och både `P1SC/P1HC` (`+0,1799` på `K_HC`, `+0,3125` på `K_UTR`) och samma-ålders utrikulus (`K_UTR` `+0,2141`, med noll-nivå på naiv och negativ på neonatal). Samtidigt faller `K_HC` på huvudkravet `ρ ≥ 0,30` (`+0,2182` i Arm A och `+0,1576` i Arm B) — ungefär hälften av modellens neonatala styrka på `T0` (`+0,4084`).
2. **Skillnaden mot `M_EXT` avslöjar vad som driver tvärlabbsgeneraliserbarheten.**
   Även om `M4_EXT` passerar sina förregistrerade trösklar (`ρ = +0,1766 > 0,15`, klart över naiv `−0,1368` och GC `−0,1442`), är försprånget framför den **neonatala** surrogatkontrollen (`+0,0155`) och `P21uSC`-felkontrasten (`+0,0082`) i praktiken försumbart på H3K4me1 bigWig. Den blygsamma korrelationen mot `GSE224563` H3K4me1 drivs alltså huvudsakligen av generell SC-mot-HC-riktning snarare än mogen `P21cSC`-specifik omkoppling.
3. **Datamässiga begränsningar att beakta:**
   - `P21cSC` i `GSE150010` har väsentligt lägre genomsnittlig topp-signal (`konsensusmedel 0,65–0,76` mot `1,58–3,01` för `P1SC`), vilket ger lägre signal-till-brus-förhållande och bidrar till att endast `21 558` fönster passerar inklusionsfiltret i `K_UTR` Arm A.
   - I `M_EXT` var slumpbakgrundens median `0,0000` för `P21_SC` H3K4me1 bigWig (på grund av gles bakgrundstäckning), så `bw_P21_SC > 0` eller `bw_P1_HC > 0,0717` släppte igenom `39 054` av `46 382` konsensusfönster.
   - Ingen tröskel justeras i efterhand: `NO-GO` står fast och visar att nuvarande `results/planb/model_best.pt` inte räcker som ensamt orakel för mogen/vuxen kokleär enhancerdesign utan rikare mogna träningsdata.

---

## Filer

- Förregistrering: `docs/mogen_orakel_prereg.md` (`fc7884d`)
- Skript: `scripts/eval_mogen_orakel.py` (`e7c6c36`)
- Enhetstester: `tests/test_mogen_orakel.py` (`e7c6c36`)
- Rapport-JSON: `results/mogen_orakel_20261202-022712.json`

## Beslutslogg

- **2026-12-02 (`fc7884d`):** Förregistrerade `M0`, `M1_HC`, `M2_NEONATAL_SEP`, `M3_UTR` och sekundära `M4_EXT` med parad bootstrap (`N = 2000`, `RANDOM_SEED = 20261122`) och konsensusnormalisering i `mm10` före all kod och körning.
- **2026-12-02 (`e7c6c36`):** Implementerade och verifierade `eval_mogen_orakel.py` (`--dry-run` + syntetiska tester) samt `tests/test_mogen_orakel.py` (154/154 tester passerade).
- **2026-12-02 (`results/mogen_orakel_20261202-022712.json`):** Skarp körning gav `M0` PASS (`+0,4084`), `M2_NEONATAL_SEP` PASS (`+0,1799` / `+0,3125`), `M3_UTR` PASS (`+0,2141`), `M4_EXT` PASS (`+0,1766`), men **`M1_HC` FAIL** (`K_HC` Arm A `ρ = +0,2182 < 0,30`, Arm B `ρ = +0,1576`). Stage-gate-beslut: **`NO-GO`** för mogen enhancerdesign baserad enbart på `results/planb/model_best.pt`.
