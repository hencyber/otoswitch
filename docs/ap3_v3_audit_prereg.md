# Förregistrering: Audit av AP3 v3 (P21cSC och sub-threshold SOX2) samt biologisk kartläggning av persistenta mogna kokleära stödjecells-enhancers

**Skriven:** 2026-12-02, före all skarp kod och körning. **Committas separat före skript och resultat (Regel 4).**
**Genombygge:** `mm10` (`GRCm38`, `otoswitch.config.GENOME_BUILD`).
**Dataläckageregel (Regel 5):** Del 2 får ENBART röra `split == "train"` i `data/processed/peak_matrix_v2.parquet`. Kromosomerna `chr6` (*Atoh1*) och `chr18` (*Pou4f3*) samt valideringskromosomerna `chr9` och `chr13` exkluderas till 100 % i Del 2 (hård `assert` i koden).

---

## 1. Vetenskaplig bakgrund och syfte

AP3 v3 (`results/ap3/urval_vatlabb_20261130-194343.csv`, 30 våtlabbskandidater stratifierade över `n_sox ∈ {1, 2, 3}`; `results/ap3/godkanda_20261130-194323.csv`, 285 godkända) genererades och filtrerades med `SmallCNN`-oraklet (`results/planb/model_best.pt`, `POPS = ["P1SC", "P1HC", "P21cSC", "P21uSC"]`) på tre målaxlar:

- `A1 = log2((P1SC + 0.01) / (P1HC + 0.01))` (neonatal SC-vs-HC-selektivitet),
- `A3` (separat exklusivitetsmodell P1SC vs P1HC),
- `A5 = P21uSC` (tak mot *utriculus* P21 SC),
- `ΔSOX` och `n_sox ∈ {1, 2, 3}` beräknat vid motivtröskeln `0.80 × max` för `SOX2_MA0143.5`.

Två kritiska blinda fläckar kvarstår i AP3 v3:

1. **Mogen kokleär stödjecell (`P21cSC`) utvärderades aldrig.** `P21cSC` är en av oraklets fyra utgångar men ingick varken i målfunktionen eller filtren D1–D9. En sekvens som enbart optimerats för hög `P1SC/P1HC`-selektivitet och låg `P21uSC` kan ha kollapsat till ett *neonatalt, transient* program som stänger vid P21 — och därmed vara dödfödd för vuxen eller mogen kokleär genterapi (Regel 11).
2. **Sub-threshold SOX2-smuggling under `0.80 × max`.** Generatorn begränsade `n_sox` vid `0.80 × max` (`D9a: 1–3`). Om sökningen i stället packar in degenererade SOX2-bindningsställen i `[0.65, 0.80) × max` kringgår den `D9a` (kopietal) och lämnar en del av `A1` oablad efter `0.80`-ablation.

Utöver auditen av AP3 v3 kartlägger Del 2 den naturliga sekvens- och kromatingrammatiken för **persistenta mogna kokleära SC-enhancers** (`M_PERSIST`) jämfört med **neonatala transienta SC-enhancers** (`M_TRANSIENT`) på oberoende data (`train`-kromosomer enbart).

---

## 2. Del 1 — Kvantitativ audit av AP3 v3

### 2.1 Kanonisk fyrkanalig omräkning (`P1SC`, `P1HC`, `P21cSC`, `P21uSC`)

- **Modell & inbäddning:** `results/planb/model_best.pt` (`SmallCNN`, `POPS = ["P1SC", "P1HC", "P21cSC", "P21uSC"]`), utvärderad på `CANONICAL_DEVICE = "cuda"` och `CANONICAL_BATCH = 512` (`otoswitch.config`). Alla 300 bp-kärnor bäddas in centralt i den låsta `chr19`-flanken (`fast_neutral`, `FULL = 1000`, `CORE = 300`, `neutral_flank` med `RANDOM_SEED = 20261122`, verifierad mot `flank_sha256` i `reference_lock.json`).
- **Skala:** `expm1(clip(raw, 0, None))` per kanal (samma skala som `designref.py` och `generera.py`). Därutöver rapporteras `log2((P21cSC + 0.01) / (P21uSC + 0.01))` samt `log2((P21cSC + 0.01) / (P1HC + 0.01))`.
- **Kohorter som poängsätts identiskt (300 bp i fast neutral flank):**
  1. De **30 våtlabbskandidaterna** (`results/ap3/urval_vatlabb_20261130-194343.csv`, totalt samt per `stratum ∈ {1, 2, 3}`).
  2. Alla **285 godkända kandidater** (`results/ap3/godkanda_20261130-194323.csv`, totalt samt per `n_sox ∈ {1, 2, 3}`).
  3. De **4 378 naturliga klass 2-kärnorna** (`data/processed/klass2_lika_toppar.bed` / `designref_cores.parquet`).
  4. **Naturliga `P21cSC`-selektiva kärnor:** Centrala 300 bp från samtliga `M_PERSIST`-fönster definierade i Del 2 (`split == "train"`, `chr6`/`chr18` exkluderade). Dess median för `P21cSC` i `expm1`-skala utgör **naturlig mogen median**.
  5. **Sekvensbaslinjer (Regel 2):** GC-matchade slumpsekvenser (`K-slump`) och dinukleotidblandade kopior (`K-blandad`) av de 30 våtlabbskandidaterna (med `dinuc_shuffle`, `n = 300`, `10` per kandidat) för att separera verklig sekvenssignal från bakgrundsnivå.
- **Rapporterade nyckeltal:**
  - Median, p25, p75, medelvärde och SD för alla fyra kanaler per kohort.
  - Andel kandidater (av 30 och av 285) med `P21cSC < P21uSC`.
  - Andel kandidater (av 30 och av 285) med `P21cSC` under naturlig mogen median (`median(P21cSC | M_PERSIST)`), samt andel under `median(P21cSC | klass 2)`.
  - Mann-Whitney U och bootstrap 95 %-CI (`N_BOOTSTRAP = 1000`) för skillnaden i `P21cSC` mot `M_PERSIST` och mot klass 2.

### 2.2 Sub-threshold SOX2-smuggling (`SOX2_MA0143.5`)

- **Motiv & poängsättning:** `data/motifs/SOX2_MA0143.5.json` med `pwm_logodds` (`motivberoende.py`) och `motifscan.scan` (`device="cpu"`).
- **Tröskelsvep:** `frac ∈ {0.85, 0.80, 0.75, 0.70, 0.65, 0.60}` × `max_score`, där `max_score = float(lo_sox.max(axis=0).sum())`.
- **Stratum-matchad jämförelse (`h80 ∈ {1, 2, 3}`):**
  - För de 30 våtlabbskandidaterna, alla 285 godkända och de 4 378 naturliga klass 2-kärnorna beräknas antalet SOX2-träffar per sekvens vid varje tröskel, stratifierat efter kopietalet vid `0.80 × max` (`h80 = 1, 2, 3`).
  - **Extra sub-threshold-träffar i `[0.65, 0.80) × max`:** En sekvens klassas som bärare av sub-threshold-träff om `n_hits(0.65) > n_hits(0.80)` (ekvivalent med att minst en träffposition uppfyller `0.65 × max ≤ score < 0.80 × max`, efter avduplicering mellan strängar per koordinat).
  - **Statistiskt test:** Tvåsidigt Fishers exakta test (samt odds-kvot) per stratum `h80 ∈ {1, 2, 3}` och poolat/Cochran-Mantel-Haenszel mellan AP3-kandidater (285 resp. 30) och naturliga klass 2-kärnor med samma `h80`-kopietal. Som ytterligare sekvenskontroll jämförs också mot dinukleotidblandade kopior med samma `h80`-kopietal.
- **Kausal ablation av `[0.65, 0.80) × max`:**
  - För varje sekvens (30 våtlabbskandidater, 285 godkända, samt naturliga klass 2-kärnor med `h80 ∈ {1, 2, 3}`) beräknas:
    - `A1_wt`: ursprunglig `A1`.
    - `A1_abl80` (och `dSOX_80 = A1_wt - A1_abl80`): efter ablation av samtliga SOX2-träffar `≥ 0.80 × max` över `N_ABL = 5` deterministiska `dinuc_fill`-dragningar per sekvens (identiskt med `designref.py`).
    - `A1_abl65` (och `dSOX_65 = A1_wt - A1_abl65`): efter ablation av samtliga SOX2-träffar `≥ 0.65 × max` över `N_ABL = 5` deterministiska dragningar.
    - **Fall i rest-`A1`:** `d_rest_A1 = A1_abl80 - A1_abl65 = dSOX_65 - dSOX_80`, samt fraktionellt fall `(A1_abl80 - A1_abl65) / max(A1_abl80, 1e-6)` för sekvenser som har extra träffar i `[0.65, 0.80)`.
  - **Obligatorisk slumpablation som kontrollarm (Regel 2):** För varje sekvens med extra `[0.65, 0.80)`-träffar ableras lika många extra baser på slumpade positioner utanför samtliga SOX2 `0.65`-träffar (utöver `0.80`-ablationen, över `N_ABL = 5` dragningar), vilket ger `d_rest_slump`. Skillnaden `d_rest_A1 - d_rest_slump` testas med parad Wilcoxon signed-rank och parad bootstrap (95 %-CI) för att utesluta att fallet enbart speglar antalet ändrade baser.

---

## 3. Del 2 — Biologisk kartläggning av persistenta mogna kokleära SC-enhancers

### 3.1 Strikt train-isolering och distal filtrering

- **Källa:** `data/processed/peak_matrix_v2.parquet` (1 000 bp konsensusfönster i `mm10`).
- **Hård läckagespärr:** Filtrera direkt på `split == "train"`. Därefter körs en ovillkorlig `assert` att inga rader tillhör `chr6`, `chr18`, `chr9` eller `chr13` (och särskilt noll `chr6`/`chr18`-fönster).
- **Distal filtrering:** Ladda alla transkript-TSS (strängmedvetet: `txStart` på `+`, `txEnd` på `-`, kanoniska kromosomer utan `_`) ur `data/raw/ucsc_mm10/ncbiRefSeqCurated.txt.gz`. Behåll enbart fönster där avståndet från närmaste TSS till hela fönstret `[start, end)` är `> 2 000 bp` (dvs. inget TSS ligger i `[start - 2000, end + 2000]`).

### 3.2 Definitionsmängder på `train`

Reproducerbart öppen i båda replikaten betyder att 1 000 bp-fönstret `[start, end)` överlappar minst en kallad topp med `signalValue >= 2.0` (`MIN_SIGNAL` i `build_peak_matrix_v2.py`) i **både** replikat 1 och replikat 2:

- **`M_PERSIST`** (persistenta/mogna kokleära SC-selektiva distala enhancers):
  1. Reproducerbart öppen i båda `P21cSC`-replikaten (`GSM4519384_P21cSC_ATACseq_1.narrowPeak.gz` och `GSM4519385_P21cSC_ATACseq_2.narrowPeak.gz`).
  2. `P21cSC > 2.0` i `peak_matrix_v2.parquet`.
  3. `P1HC == 0.0`.
  4. `P21uSC < 0.5`.
  5. `log2((P21cSC + 1e-3) / (P21uSC + 1e-3)) > 1.0`.
  6. `BRAIN_P0_ATAC == 0.0` och `BRAIN_P0_H3K27ac == 0.0`.

- **`M_TRANSIENT`** (neonatala, övergående kokleära SC-enhancers):
  1. Reproducerbart öppen i båda `P1SC`-replikaten (`GSM4519366_P1SC_ATACseq_1.narrowPeak.gz` och `GSM4519367_P1SC_ATACseq_2.narrowPeak.gz`).
  2. `P1SC > 2.0` i `peak_matrix_v2.parquet`.
  3. `P1HC == 0.0`.
  4. Stängda vid P21: `P21cSC < 0.2`.

- **Kontrollarmar i Del 2 (Regel 2):**
  1. **GC-matchad `M_TRANSIENT`:** För varje `M_PERSIST`-fönster dras ett unikt `M_TRANSIENT`-fönster utan återläggning inom `|GC_persist - GC_transient| <= 0.02` (närmaste tillgängliga GC-granne vid flera träffar; fast seed `20261122`).
  2. **Icke-matchad `M_TRANSIENT`:** Hela `M_TRANSIENT`-mängden (rapporteras parallellt för att synliggöra GC-confounding).
  3. **GC-matchad distal slumpkontroll:** Distala 1 000 bp-fönster på samma `train`-kromosomer (exkl. `chr6`/`chr18`/`chr9`/`chr13`, > 2 kb från alla TSS, < 10 % N, ej överlappande `M_PERSIST` eller `M_TRANSIENT`), GC-matchade 1:1 inom `±0.02` mot `M_PERSIST`.

### 3.3 De fyra jämförelseaxlarna

1. **JASPAR-motiv (alla 9 filer i `data/motifs/`) & ovinklad 6-mer-anrikning:**
   - Samtliga 9 motiv-JSON-filer (`ATOH1_MA1467.2`, `ATOH1_MA1467.3`, `GFI1_MA0038.3`, `HES1_MA1099.3`, `HEY1_MA0823.1`, `IKZF2_MA2326.1`, `POU4F3_MA0791.2`, `SOX2_MA0143.5`, `TBX2_MA0688.2`) skannas med `motifscan.scan` över hela 1 000 bp-fönstret och centrala 300 bp vid `0.80 × max` och `0.65 × max`. Jämförelse `M_PERSIST` mot GC-matchad `M_TRANSIENT` (samt icke-matchad `M_TRANSIENT` och GC-matchad slumpkontroll) med Fishers exakta test (andel med ≥ 1 träff), Mann-Whitney U (antal träffar) och Benjamini-Hochberg FDR.
   - **Ovinklad 6-mer-anrikning:** Alla `2 080` kanoniska (omvända komplement-sammanslagna) 6-merer räknas som förekomst per sekvens (binär närvaro och totalt antal) i både 1 000 bp och centrala 300 bp. Anrikning i `M_PERSIST` vs GC-matchad `M_TRANSIENT` testas med tvåsidigt Fishers exakta test + BH-FDR (`q < 0.05`), plus permutations-p-värde (`1 000` etikettpermutationer) för de 10 starkaste 6-mererna.
2. **Histonmärken i `data/raw/GSE150010_histones/`:**
   - Genomnormaliserad signal med `otoswitch.maturity.region_score` (max `signalValue` per 100 bp-bin delat med replikatets genomtäckande medelvärde, replikatmedelvärde) för:
     - `P21cSC_H3K4me1` vs `P21uSC_H3K4me1` (samt `log2((P21cSC_H3K4me1 + 0.01)/(P21uSC_H3K4me1 + 0.01))`)
     - `P1SC_H3K27ac` vs `P1HC_H3K27ac`
     - `P1HC_H3K27me3` (samt `P1SC_H3K27me3`)
     - Plus `P1SC_H3K4me1` och `P6SC_H3K4me1` som mognadskontext.
   - Jämförelse mot GC-matchad `M_TRANSIENT`, icke-matchad `M_TRANSIENT` och slumpkontroll med Mann-Whitney U och bootstrap 95 %-CI för medianskillnad.
3. **Oberoende P1→P8→P21 H3K4me1 `bigWig`-retention och DMR-överlapp i Nguyen et al. (`GSE224563`):**
   - `bigWig`-medelvärden för `P1SC`, `P8SC`, `P21SC` (och `P1HC` som kontroll) skalade med varje fils genomtäckande `sumData / nBasesCovered` (identiskt med `Ext` i `scripts/replikering_h3k4me1.py`). Retention mäts som `log2((P21SC + 0.01) / (P1SC + 0.01))` (positivt = bevarad/ökande H3K4me1 vid P21) och `log2((P8SC + 0.01) / (P1SC + 0.01))`.
   - Överlapp mot alla fyra DMR-mängderna i `data/raw/GSE224563_dmr/` (`DMR_de_novo_SC-specific`, `DMR_de_novo_HC-specific`, `DMR_de_novo_common`, `DMR_pre-established`), testat mot GC-matchad `M_TRANSIENT` och GC-matchad slumpkontroll med Fishers exakta test.
4. **Närmaste gener:**
   - För varje fönster i `M_PERSIST` och `M_TRANSIENT` identifieras närmaste RefSeq-TSS (`name2` och avstånd i bp). Rapporterar avståndsdistribution (median, IQR) samt de 25 vanligaste närmaste generna för `M_PERSIST` resp. `M_TRANSIENT` och antal distinkta gener.

---

## 4. Förregistrerade kriterier (med misslyckandescenarier enligt Regel 13)

### `A1_P21_KOLLAPS` (Del 1 — P21cSC-kollaps i AP3 v3)
- **Krav (verifiering av kollapshypotesen):** Bland de 30 våtlabbskandidaterna har `> 50 %` lägre predikterad `P21cSC` än `P21uSC` (`P21cSC < P21uSC`, ensidigt exakt binomialtest `p < 0.05`) OCH `> 50 %` har lägre `P21cSC` än den naturliga mogna medianen (`median(P21cSC | M_PERSIST)`, ensidigt binomialtest `p < 0.05`), med samma riktning i de 285 godkända.
- *Detta kriterium misslyckas om* AP3 v3-kandidaterna i själva verket behåller hög `P21cSC`-aktivitet (≥ naturlig mogen median och ≥ `P21uSC`). Biologiskt skäl: i så fall är D5-taket på `P21uSC` och selektionen på neonatal `P1SC/P1HC` redan tillräckliga för att bevara mogen kokleär öppning, och problemet är begränsat till *P21uSC vs P21cSC*-avvikelsen i enstaka konstrukt snarare än en systematisk neonatal kollaps.

### `A2_SOX_SMUGGLING` (Del 1 — Sub-threshold SOX2-smuggling under 0.80 × max)
- **Krav:** AP3 v3-kandidaterna (285 godkända) har en signifikant högre andel sekvenser med extra SOX2-träffar i `[0.65, 0.80) × max` än naturliga klass 2-kärnor med samma `h80`-kopietal (Fishers exakta test `p < 0.01` och OR `> 2.0` i minst två av tre strata eller Cochran-Mantel-Haenszel `p < 0.01`), OCH ablation av `[0.65, 0.80)`-träffar sänker kvarvarande `A1` signifikant mer än längdmatchad slumpablation (`d_rest_A1 > d_rest_slump`, parad Wilcoxon `p < 0.01`).
- *Detta kriterium misslyckas om* antingen (a) andelen `[0.65, 0.80)`-träffar inte överstiger naturliga kärnor med samma `h80`-kopietal — då var D9a (`0.80`-tröskeln) inte en kringgången spärr utan bara naturlig bakgrundsfrekvens — eller (b) ablation av `[0.65, 0.80)`-träffarna inte sänker rest-`A1` mer än lika många slumpade baser — då läser modellen ändå inte dessa svaga säten kausalt utan de är funktionellt tysta biprodukter.

### `B1_MOTIV_SIGNATUR` (Del 2 — Sekvensgrammatik för M_PERSIST vs M_TRANSIENT)
- **Krav:** Minst ett av de 9 JASPAR-motiven eller minst en kanonisk 6-mer är signifikant anrikad eller utarmad i `M_PERSIST` jämfört med **GC-matchad `M_TRANSIENT`** vid BH-FDR `q < 0.05` (och visar samma riktningskonsistens mot den GC-matchade slumpkontrollen).
- *Detta kriterium misslyckas om* alla motiv- och 6-mer-skillnader försvinner när `M_TRANSIENT` GC-matchas mot `M_PERSIST`. Biologiskt skäl: ATAC-toppar med olika åldersprofil kan skilja sig kraftigt i GC-halt (t.ex. CpG-rika vs AT-rika distala enhancers); utan GC-matchning skulle varje GC-driven sekvensskillnad misstas för transkriptionsfaktorsgrammatik, och om ingen skillnad återstår efter GC-matchning har `M_PERSIST` ingen påvisbar lokal sekvenssignatur i 300–1 000 bp-skalan.

### `B2_NGUYEN_RETENTION` (Del 2 — Oberoende extern epigenetisk retention)
- **Krav:** På `train`-kromosomer (noll `chr6`/`chr18`) uppvisar `M_PERSIST` högre H3K4me1-retention i Nguyen et al. (`GSE224563`, `log2((P21SC + 0.01)/(P1SC + 0.01))`) än GC-matchad `M_TRANSIENT` (ensidigt Mann-Whitney U `p < 0.01`) OCH högre överlapp med minst en av de externa SC-relevanta DMR-mängderna (`DMR_de_novo_SC-specific` eller `DMR_pre-established`, Fishers exakta test `p < 0.01`).
- *Detta kriterium misslyckas om* de fönster som är `P21cSC`-öppna i GSE150010-ATAC inte behåller högre H3K4me1 eller DMR-överlapp i Nguyen et al. (`GSE224563`) än neonatala transienta `M_TRANSIENT`-toppar. Biologiskt skäl: eftersom `M_PERSIST` definieras enbart från GSE150010-ATAC kan en skev selektion mot en batch-specifik artefakt i GSE150010 ge falskt "persistenta" toppar; om de inte replikerar som H3K4me1-retinerade eller DMR-anrikade i en helt oberoende studie finns ingen tvärdataset-stabil mogen enhancer-population att lära ny designgrammatik ifrån.
