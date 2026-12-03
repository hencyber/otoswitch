# Resultat: kartläggning av öppnande regioner i konverterande stödjeceller (`tDC_CompE`)

- **Förregistrering:** `docs/konvertering_oppnar_prereg.md` (commit `d8fc72b`)
- **Kod-commit vid körning:** `485e28f` (`scripts/konvertering_oppnar.py`)
- **JSON-rapport:** `results/konvertering_oppnar_20261203-172355.json`
- **Regiontabell:** `data/processed/konvertering_regioner.parquet` (`sha256: 3082556e2c00de29cf7fcf36937787df8cfb803ca5c948e2ed896210404ed568`)
- **Genombygge:** `mm10` · `contains_alphagenome_output: false` · `chr6_chr18_excluded: true` (`459 255` konsensusfönster efter uteslutning av `46 382` fönster på `chr6`/`chr18`)

---

## 1. Sammanfattning och utfall för `K1–K4`

Den förregistrerade kartläggningen ger ett **skarpt och entydigt negativt huvudbesked** på de tre primära kriterierna (`K1–K3`) och ett **positivt biologiskt valideringsbesked** på det sekundära transkriptionskriteriet (`K4`). Utfallet är **identiskt** i primärläget `max` och sekundärläget `alla`:

| Kriterium | Roll | Utfall (`max`) | Utfall (`alla`) | Avgörande mätvärde (`max`) |
|---|---|---|---|---|
| **`K1_OVER_SLUMP`** | Primärt | **FAIL** | **FAIL** | `4 705` öppnande mot perm `p95 = 3 914,55` (`1,20×`, kräver `≥ 2,0×`; `p_emp = 0,00498`, slår läkemedel) |
| **`K2_REPLIKAT`** | Primärt | **FAIL** | **FAIL** | `rho = +0,0942` (CI `[+0,0869, +0,1013] > perm p99 = +0,0167`), men `Fisher OR = 1,8245 < 2,0` (`p = 3,56e-90`) |
| **`K3_TRANSIENT_KLASS`** | Primärt | **FAIL** | **FAIL** | `tDC_UNIK = 3 534` mot perm `p95 = 3 301,8` (`1,07×`, `fdr_median = 87,0 %`, `fdr_p95 = 93,4 %`) |
| **`K4_RNA_KOPPLING`** | Sekundärt | **PASS** | **PASS** | `OPPNAR_ALLA` RNA `Δmedian` mot kontroll: `0,0000` vs `-0,1288`, ensidigt MWU `p = 9,48e-12` |

**Huvudslutsats:**
1. **Vid `log2 ≥ +1,0` domineras `tDC_UNIK` av samplingsbrus från `139` celler.** Utan celletikettpermutationen hade `3 534` `tDC_UNIK`-fönster sett ut som en stor transient klass. Permutationsnollan (`N = 200`, identiska cellantal `57 + 82`) producerar i median **`3 076,0`** (`p95 = 3 301,8`, `max = 3 422,0`) falska `tDC_UNIK`-fönster av ren regression-mot-medelvärdet. Cirka **87–93 %** av `tDC_UNIK` vid `log2 ≥ +1,0` är alltså brus, och endast ett litet överskott (~`300–450` fönster) är äkta.
2. **Den tydligaste äkta öppningssignalen i `tDC_CompE` är tidiga ATOH1-bundna hårcellsaktiverare (`tDC_TILL_HC`), inte självavstängande element.** `tDC_TILL_HC` har `1 171` fönster mot permutationsmedian `589,5` (`p95 = 648,2`, `fdr_median = 50,3 %`) och en kraftig **14,7-faldig anrikning av ATOH1 CUT&RUN-bindning** (`47,48 %` union mot `5,81 %` i matchad kontroll, `p = 1,22e-126`; `36,98 %` replikatsäker snitt-ATOH1, `OR = 19,62`, `p = 9,42e-108`). Även det lilla överskottet i `tDC_UNIK` är ATOH1-anrikat (`18,62 %` mot `6,85 %`, `OR = 3,11`, `p = 3,12e-51`).
3. **I den extrema svansen (`log2 ≥ +2,0`) ligger signalen tydligt över slump:** `313` fönster mot `perm_median = 102,5`, `perm_p95 = 132,05`, `perm_max = 149,0` (`2,37× p95` i `max`; `285` mot `perm_p95 = 86,0`, `3,31× p95` i `alla`).

---

## 2. Indata och pseudobulkdjup (`GSE310785`, `mm10`)

| Population | Celler | scATAC toppräkningar (totalt) | scRNA UMI (totalt) |
|---|---:|---:|---:|
| `SC_CompE` | `1 632` | `10 851 733` | `7 213 619` |
| `SC_DMSO` | `881` | `7 519 024` | `4 416 297` |
| `HC_CompE` | `671` | `4 062 162` | `4 243 191` |
| `HC_DMSO` | `238` | `1 492 972` | `1 748 746` |
| `tDC_CompE` | `139` | `889 796` | `567 091` |

Antal giltiga konsensusfönster (`tDC_CompE + SC_CompE ≥ 20` råa räkningar, ej `chr6`/`chr18`):
- **Primärt läge (`max`):** `82 523` av `459 255` fönster.
- **Sekundärt läge (`alla`):** `97 615` av `459 255` fönster.

---

## 3. Klassfördelning och celletikettpermutation (`N = 200`)

### Primärt läge (`max`)

| Regiongrupp | Observerat | Perm median | Perm p95 | Perm max | `p_emp` | `FDR_median` | `FDR_p95` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `OPPNAR_ALLA` (`d_SC ≥ +1,0`, repl.) | `4 705` | `3 670,0` | `3 914,55` | `4 006` | `0,00498` | `0,7800` | `0,8320` |
| `OPPNAR_LOG2_GE_2` (`d_SC ≥ +2,0`, repl.) | `313` | `102,5` | `132,05` | `149` | `0,00498` | `0,3275` | `0,4219` |
| **`tDC_UNIK`** | `3 534` | `3 076,0` | `3 301,80` | `3 422` | `0,00498` | `0,8704` | `0,9343` |
| **`tDC_TILL_HC`** | `1 171` | `589,5` | `648,20` | `683` | `0,00498` | `0,5034` | `0,5535` |
| **`tDC_STANG`** | `16 090` | `13 273,5` | `14 785,40` | `15 380` | `0,00498` | `0,8250` | `0,9189` |
| `OVRIG` (`tDC_OFORANDRAD`-pool) | `61 728` (`21 016`) | — | — | — | — | — | — |

### Sekundärt läge (`alla`, känslighetskontroll)

| Regiongrupp | Observerat | Perm median | Perm p95 | Perm max | `p_emp` | `FDR_median` | `FDR_p95` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `OPPNAR_ALLA` (`d_SC ≥ +1,0`, repl.) | `4 821` | `3 536,0` | `3 870,20` | `3 987` | `0,00498` | `0,7335` | `0,8028` |
| `OPPNAR_LOG2_GE_2` (`d_SC ≥ +2,0`, repl.) | `285` | `62,0` | `86,00` | `103` | `0,00498` | `0,2175` | `0,3018` |
| **`tDC_UNIK`** | `3 574` | `2 989,0` | `3 264,70` | `3 375` | `0,00498` | `0,8363` | `0,9135` |
| **`tDC_TILL_HC`** | `1 247` | `557,0` | `623,00` | `678` | `0,00498` | `0,4467` | `0,4996` |
| **`tDC_STANG`** | `17 290` | `14 110,0` | `15 861,35` | `16 644` | `0,00498` | `0,8161` | `0,9174` |

---

## 4. Replikatkontroll (`CompE_rep1` vs `CompE_rep2`) och läkemedelskontroll (`SC_CompE` vs `SC_DMSO`)

### 4.1 Replikatkontroll före klassfiltrering

| Läge | `rho_rep` (95 % CI) | Perm `p99` (`max`) | `rep1` öppnar | `rep2` öppnar | Överlapp (Jaccard) | Fisher OR (`p`) |
|---|---|---|---:|---:|---:|---|
| `max` | `+0,0942` (`[+0,0869, +0,1013]`) | `+0,0167` (`+0,0222`) | `10 153` | `9 501` | `1 810` (`0,1014`) | `1,8245` (`3,56e-90`) |
| `alla` | `+0,0992` (`[+0,0924, +0,1053]`) | `+0,0180` (`+0,0217`) | `10 937` | `10 152` | `1 901` (`0,0991`) | `1,9997` (`3,84e-124`) |

Replikatsignal finns tydligt över permutationsnollan (`p_emp = 0,00498`), men överlappskvoten vid `d_SC ≥ +1,0` når inte tröskeln `OR ≥ 2,0` (`1,8245` i `max`, `1,9997` i `alla`).

### 4.2 Läkemedelskontroll (`SC_CompE` vs `SC_DMSO`, läge `max`)

| Grupp | `n` | Median `d_SC` (`tDC/SC_CompE`) | Median `d_HC` (`tDC/HC_CompE`) | Median `d_drug` (`SC_CompE/SC_DMSO`) |
|---|---:|---:|---:|---:|
| `tDC_UNIK` | `3 534` | `+1,3058` | `+1,2686` | `+0,0649` |
| `tDC_TILL_HC` | `1 171` | `+1,2825` | `+0,0747` | `+0,0903` |
| `OPPNAR_ALLA` | `4 705` | `+1,2934` | `+1,0218` | `+0,0679` |
| `tDC_STANG` | `16 090` | `-1,8843` | `-1,6757` | `+0,1680` |
| `tDC_OFORANDRAD_pool` | `21 016` | `+0,0133` | `+0,0778` | `+0,0747` |

Läkemedelseffekten i icke-konverterande `SC_CompE` är nära noll (`+0,0649` till `+0,0903`), vilket bekräftar att förändringen i `tDC_CompE` inte är en generell CompE-läkemedelsartefakt.

---

## 5. Biologisk korskoppling mot GC- och baslinjematchad `tDC_OFORANDRAD` (läge `max`)

Matchningskvaliteten för `tDC_UNIK`, `tDC_TILL_HC` och `OPPNAR_ALLA` är tät (GC-medel skiljer `0,0000`, log2-baslinje skiljer `0,015–0,019`). För `tDC_STANG` (`n = 16 090` ur en pool på `21 016`) är matchningen svagare (`GC 0,4716` vs `0,4813`, `bas 2,5787` vs `2,7860`) pga. gruppens storlek.

| Korskoppling | `tDC_UNIK` vs ktr (`n = 3 534`) | `tDC_TILL_HC` vs ktr (`n = 1 171`) | `OPPNAR_ALLA` vs ktr (`n = 4 705`) | `tDC_STANG` vs ktr (`n = 16 090`) |
|---|---|---|---|---|
| **Klass 2-kärnor** | `2,57 %` vs `2,24 %` (`OR 1,16`, `p = 0,39`) | `0,85 %` vs `1,96 %` (`OR 0,43`, `p = 0,034`) | `2,15 %` vs `2,17 %` (`OR 0,99`, `p = 1,0`) | `3,57 %` vs `3,26 %` (`OR 1,10`, `p = 0,13`) |
| **ATOH1 CUT&RUN (union)** | `18,62 %` vs `6,85 %` (`OR 3,11`, `p = 3,1e-51`) | **`47,48 %` vs `5,81 %` (`OR 14,66`, `p = 1,2e-126`)** | `25,80 %` vs `6,76 %` (`OR 4,80`, `p = 2,0e-145`) | `3,73 %` vs `8,71 %` (`OR 0,41`, `p = 2,7e-78`) |
| **ATOH1 CUT&RUN (snitt)** | `12,11 %` vs `3,65 %` (`OR 3,64`, `p = 2,1e-41`) | **`36,98 %` vs `2,90 %` (`OR 19,62`, `p = 9,4e-108`)** | `18,30 %` vs `3,49 %` (`OR 6,20`, `p = 3,2e-127`) | `1,78 %` vs `4,50 %` (`OR 0,39`, `p = 1,7e-45`) |
| **`BRAIN_P0_ATAC > 0` (exakt / överlapp)** | `34,0 %` / `44,3 %` (ktr `33,8 %` / `43,4 %`) | `31,8 %` / `40,7 %` (ktr `31,0 %` / `40,5 %`) | `33,5 %` / `43,4 %` (ktr `32,7 %` / `42,6 %`) | `30,1 %` / `40,9 %` (ktr `39,2 %` / `49,6 %`) |
| **`P21cSC` v2 (`> 0`) / `radata` med** | `28,7 %` / `18,82` (ktr `29,8 %` / `19,48`) | `24,3 %` / `18,01` (ktr `26,8 %` / `18,65`) | `27,6 %` / `18,53` (ktr `29,1 %` / `19,33`) | `30,7 %` / `18,96` (ktr `37,6 %` / `21,02`) |
| **`P21uSC` v2 med / `radata` med** | `0,88` / `22,93` (ktr `0,99` / `23,93`) | `0,99` / `24,45` (ktr `0,88` / `22,66`) | `0,88` / `23,35` (ktr `0,99` / `23,75`) | `0,99` / `24,08` (ktr `1,13` / `26,61`) |
| **scRNA `d_SC` (närmaste gen ±50 kb)** | `-0,0081` vs `-0,1175` (`p = 1,41e-5`, `n = 2 315`) | `0,0000` vs `-0,1067` (`p = 4,60e-10`, `n = 770`) | **`0,0000` vs `-0,1288` (`p = 9,48e-12`, `n = 3 085`)** | `-0,1812` vs `-0,1189` (`p = 7,91e-7`, `n = 10 061`) |
| **Spearman `rho(ATAC, RNA)`** | `+0,0281` | `+0,0972` | `+0,0432` | `+0,0078` |

*Notera att kontrollens `rna_d_sc`-median ligger kring `-0,11` till `-0,13` pga. högre nolluttrycksandel (dropout) i `139` `tDC_CompE`-celler jämfört med `1 632` `SC_CompE`-celler; jämförelsen mot den GC- och baslinjematchade kontrollen neutraliserar denna djupasymmetri.*

### 5.1 Exempel på topprankade gener (läge `max`, kopplade inom `± 50 kb`)

- **`tDC_TILL_HC` (starkt ATOH1-bundna tidiga hårcellsaktiverare):** `Mreg` (`ATAC +3,56`, `RNA +3,03`), `Syt7` (`ATAC +3,04`, `RNA +2,13`), `Rtn4rl2` (`ATAC +2,80`, `RNA +3,70`), `Scn11a` (`ATAC +2,72`, `RNA +2,91`), `Casz1` (`ATAC +2,67`, `RNA +4,49`), `Dpysl4` (`ATAC +2,55`, `RNA +1,47`) — samtliga `15/15` toppgener i `tDC_TILL_HC` överlappar ATOH1 CUT&RUN!
- **`tDC_UNIK` (överskottet i svansen, där de flesta också är ATOH1-bundna):** `Barhl1` (`ATAC d_SC +2,91`, `d_HC +1,24`, `RNA d_SC +2,14`, `d_HC -3,43`, ATOH1+), `Btbd11` (`ATAC d_SC +2,81`, `d_HC +1,05`, `RNA d_SC +1,95`, `d_HC +0,64`, ATOH1+), `Wnt10a` (`ATAC d_SC +2,81`, `d_HC +1,98`, `RNA d_SC +1,28`, `d_HC +1,47`, ATOH1+). I läge `alla` syns även `Jag2` (`ATAC d_SC +2,89`, `RNA d_SC +3,15`, ATOH1+).
- **`tDC_STANG` (SC-identitet som stänger):** `Otoa` (`ATAC d_SC -4,64`, `RNA d_SC -1,54`, ATOH1-), `Stx6` (`ATAC -4,22`, `RNA -1,01`), `Akap13` (`ATAC -4,26`, `RNA -0,82`).

---

## 6. Förbehåll som kvarstår

1. **Neonatala P0-explantat, inte vuxen koklea.** De öppnande elementen i `tDC_CompE` är till övervägande del stängda i vuxna `P21cSC` (`24–29 %` över `0` i `peak_matrix_v2`, lägre än matchad bakgrund).
2. **Hög falsk-positiv-andel vid `log2 ≥ +1,0`.** Med `139` celler är `tDC_UNIK` vid `d_SC ≥ +1,0` dominerad av samplingsbrus (`FDR_median = 87 %`). Om regiontabellen `konvertering_regioner.parquet` används i framtida hypotesgenerering bör den filtreras till den låg-FDR-svans (`d_SC ≥ +2,0` och/eller ATOH1/RNA-stödda toppar), inte hela `tDC_UNIK`-listan.
3. **Konsensusfönster (`peak_matrix.parquet`, `1 000 bp`).** Helt nya toppar utanför projektets `505 637` konsensusfönster syns inte här.
4. **Hjärnbakgrund:** `~32–44 %` av öppnande fönster har mätbar `BRAIN_P0_ATAC`-signal; en eventuell framtida design måste filtrera bort CNS-aktiva element explicit.

---

## Beslutslogg

- **2026-12-03 — Förregistrering låst (`d8fc72b`):** `docs/konvertering_oppnar_prereg.md` committad före all körning med fyra kriterier (`K1–K4`), `chr6`/`chr18`-spärr (T6) och `N = 200` celletikettpermutationer.
- **2026-12-03 — Kod och hermetiska tester låsta (`485e28f`):** `scripts/konvertering_oppnar.py` och `tests/test_konvertering_oppnar.py` committade före skarp körning; `--dry-run`, `ruff` och hela `pytest`-sviten gröna.
- **2026-12-03 — Skarp körning och designkonsekvens:** `K1_OVER_SLUMP = FAIL`, `K2_REPLIKAT = FAIL`, `K3_TRANSIENT_KLASS = FAIL`, `K4_RNA_KOPPLING = PASS` i både `max` och `alla`. **Beslut:** Det finns *inte* en robust, låg-FDR-klass av naturligt självavstängande `tDC_UNIK`-enhancers vid `log2 ≥ +1,0` i `GSE310785`; den reproducerbara öppningen i `tDC_CompE` drivs huvudsakligen av tidiga ATOH1-bundna hårcellsaktiverare (`tDC_TILL_HC`, `OR = 14,7–19,6` för ATOH1). För en framtida självavstängande design innebär detta att självavstängning i hårceller sannolikt måste konstrueras aktivt (t.ex. via GFI1/hårcellsrepressormotiv) snarare än skördas som färdig `tDC_UNIK`-klass från P0-konvertering. `orakel_300` förblir `NO-GO`.
