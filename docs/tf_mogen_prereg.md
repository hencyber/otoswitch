# Förregistrering: Triangulering av mogna kokleära stödjecells-transkriptionsfaktorer (`M_PERSIST` på `train`)

**Skriven:** 2026-12-02, före motivhämtning, skriptkod och körning. **Committas separat före kod och resultat (Regel 4).**
**Genombygge:** `mm10` (`GRCm38`, `otoswitch.config.GENOME_BUILD`).
**Dataläckageregel (Regel 5):** Skikt 1 använder ENBART `split == "train"` i `data/processed/peak_matrix_v2.parquet`. Kromosomerna `chr6` (*Atoh1*), `chr18` (*Pou4f3*), `chr9` och `chr13` är 100 % förbjudna i urval och bakgrundskontroller (hård `assert` i koden).

---

## 1. Vetenskaplig bakgrund och syfte

I `docs/ap3_v3_audit_resultat.md` visades att distala mogna kokleära stödjecells-enhancers (`M_PERSIST`, `n = 591` på `train`) har signifikant **lägre** SOX2-täthet än GC-matchade neonatala transienta stödjecells-enhancers (`M_TRANSIENT_GC`, OR = `0,63`, BH-FDR = `1,11e-03`) och i stället är kraftigt anrikade på kanoniska 6-merer motsvarande:

1. **Nukleära receptorer** (`AGGTCA`, `27,2 %` vs `13,6 %`, OR = `2,39`, BH-FDR = `1,23e-05`),
2. **AP-1 / bZIP** (`GACTCA`, `23,0 %` vs `12,5 %`, OR = `2,08`, BH-FDR = `3,15e-03`; `AGTCAC`, `24,5 %` vs `14,9 %`, OR = `1,85`, BH-FDR = `1,37e-02`).

Eftersom `data/motifs/` bara innehåller de 9 ursprungliga AP1/AP3-faktorerna saknas nukleära receptorer, AP-1-faktorer och flera mogna stödjecellskandidater. En ren 6-mer eller PWM-träff kan dessutom inte ensam skilja ut **vilka specifika paraler/isoformer** (t.ex. `THRB` vs `RORA` vs `NR2F1` vs `ESRRB` för `AGGTCA`) som faktiskt är kromatinaktiva och transkriptionellt uttryckta i mogna kokleära stödjeceller.

Syftet med denna analys är att förutsättningslöst **triangulera** varje förspecificerad kandidat-TF över tre oberoende dataskikt:
1. **Skikt 1 (`TF1_PWM`):** Motiv-anrikning i `M_PERSIST` 300 bp-kärnor mot GC-matchad `M_TRANSIENT_GC` och `RANDOM_GC`.
2. **Skikt 2 (`TF2_PROMOTOR`):** Kromatinaktivitet vid TF-genens egna RefSeq-promotorer (`± 2 kb` runt TSS) i sorterade stödjeceller (`P6SC_H3K4me3`, `P21cSC_H3K4me1` i `GSE150010_histones` samt `P21_SC` `H3K4me1` och `CUTAC/H3K4me2` mot `P1_HC` i `GSE224563`).
3. **Skikt 3 (`TF3_UTTRYCK`):** Faktiskt mRNA-uttryck i mikrodissekerat kokleärt sensoriskt epitel vid P1 och P7 (`GSE137299`, Kolla et al. 2020).

---

## 2. Antaganden och kandidatlista (JASPAR CORE vertebrates)

### 2.1 Centrala antaganden
1. **Genombygge:** Samtliga genomkoordinater (`peak_matrix_v2.parquet`, `mm10.fa`, `ncbiRefSeqCurated.txt.gz`, `GSE150010_histones`, `GSE224563`) ligger i `mm10` (`GRCm38`).
2. **Dimerhantering:** Heterodimerer från JASPAR (t.ex. `FOS::JUN`, `FOSL2::JUNB`) består av två delgener (`A` och `B`, separerade med `::`). I Skikt 2 (promotor) och Skikt 3 (mRNA-uttryck) krävs att **båda** delgenerna uppfyller respektive tröskel; en dimer kan inte vara funktionellt aktiv om en av dess nödvändiga subenheter saknas.
3. **Ortologimappning:** JASPAR `vertebrates` använder versala mänskliga/standardiserade symboler (t.ex. `THRB`), medan `mm10` RefSeq och `GSE137299` använder mussymboler (t.ex. `Thrb`). Symbolmatchning görs skiftlägesokänsligt (`symbol.upper()`).
4. **Avsaknad i normaliserad scRNA-matris:** Om en gen saknas helt i `GSE137299` P7-räknematrisen (filtrerad bort vid låg/noll detektion av originalförfattarna) behandlas dess P7-uttryck som `0,0` (`0 %` positiva celler), inte som saknat värde som ger pass.
5. **P7 som närmaste tillgängliga mognadspunkt i `GSE137299`:** Kolla et al. (2020) `GSE137299` täcker P1 och P7 (ej P21). P7-uttryck kombineras därför med P21 kromatinaktivitet vid TF-promotorn (Skikt 2) för att täcka både transkription vid begynnande mognad och bibehållen kromatinstatus vid P21.

### 2.2 Förspecificerade kandidat- och referens-TF:er (27 st)

Hämtas från JASPAR REST API (`https://jaspar.elixir.no/api/v1/matrix/`, `tax_group="vertebrates"`, `collection="CORE"`, `page_size=100`, exakt namnmatchning `name.upper() == tf.upper()`, senaste `matrix_id`-versionen per TF):

| Familj / Roll | Kandidat-TF:er | Antal |
|---|---|---:|
| **Nukleära receptorer (`AGGTCA`)** | `THRB`, `THRA`, `RORA`, `RORB`, `ESRRB`, `ESRRA`, `NR2F1`, `NR2F2`, `RXRA`, `RARA`, `RARB`, `NR1D1`, `NR4A1` | 13 |
| **AP-1 / bZIP (`GACTCA`/`AGTCAC`)** | `FOS::JUN`, `FOSL2::JUNB`, `JUNB`, `FOS`, `ATF3`, `BACH2` | 6 |
| **Övriga mogna SC-kandidater & referens** | `RFX1`, `RFX3`, `NFIB`, `NFIX`, `SOX9`, `PROX1`, `SOX2`, `GFI1` | 8 |
| **Totalt** | | **27** |

*(Referenser: `SOX2` förväntas vara utarmat i `M_PERSIST` vs `M_TRANSIENT_GC` men uttryckt i SC; `GFI1` är hårcellsspecifik repressor och negativ kontroll för SC-aktivatorer.)*

---

## 3. Datamängder och kohortdefinition (ENBART `train`)

### 3.1 Skikt 1 — Distala enhancer-kohorter på `train`
Identisk definition med Del 2 i `docs/ap3_v3_audit_prereg.md`:
- Källa: `data/processed/peak_matrix_v2.parquet` filtrerat på `split == "train"`.
- Ovillkorlig `assert` att `0` rader kommer från `chr6`, `chr18`, `chr9`, `chr13`.
- Distalt filter: `tss_edge_dist > 2 000 bp` mot samtliga kanoniska RefSeq-TSS i `data/raw/ucsc_mm10/ncbiRefSeqCurated.txt.gz` (`_` i kromosomnamn exkluderat).
- **`M_PERSIST`:** Överlappar kallad topp (`signalValue >= 2.0`) i båda `P21cSC`-replikaten (`GSM4519384_P21cSC_ATACseq_1.narrowPeak.gz`, `GSM4519385_P21cSC_ATACseq_2.narrowPeak.gz`), samt `P21cSC > 2.0`, `P1HC == 0.0`, `P21uSC < 0.5`, `log2((P21cSC + 1e-3) / (P21uSC + 1e-3)) > 1.0`, `BRAIN_P0_ATAC == 0.0` och `BRAIN_P0_H3K27ac == 0.0`.
- **`M_TRANSIENT`:** Överlappar kallad topp (`signalValue >= 2.0`) i båda `P1SC`-replikaten (`GSM4519366`, `GSM4519367`), samt `P1SC > 2.0`, `P1HC == 0.0`, `P21cSC < 0.2`.
- **Kontrollarmar (Regel 2):**
  1. **`M_TRANSIENT_GC`:** 1:1 GC-matchning utan återläggning från `M_TRANSIENT` inom `|GC_full(persist) - GC_full(transient)| <= 0.02` (`RANDOM_SEED = 20261122`).
  2. **`RANDOM_GC`:** 1:1 GC-matchning inom `± 0.02` från distala 1 000 bp slumpfönster på samma `train`-kromosomer (`> 2 kb` från TSS, `< 10 %` N, ej överlappande `M_PERSIST` eller `M_TRANSIENT`).
- Primär skanningsskala: centrala **300 bp-kärnan** (`core`). Sekundär kontext: hela **1 000 bp-fönstret** (`full`).

### 3.2 Skikt 2 — RefSeq-promotorer (`± 2 kb` runt TSS i `mm10`)
- För varje gen (`name2` i `ncbiRefSeqCurated.txt.gz` på kanoniska kromosomer) skapas ett promotorfönster `[max(0, TSS - 2000), min(chrom_len, TSS + 2000))` per unikt transkript-TSS.
- Genens promotsignal definieras som **`max` över genens samtliga RefSeq-TSS** (så att alternativa isoformer, t.ex. *Thrb* TRβ1/TRβ2, inte späds ut av inaktiva transkriptstarter).
- Signaler beräknas genomnormaliserat med befintliga projektmått:
  - `GSE150010_histones`: `FastHistoneScorer` / `otoswitch.maturity.region_score` (100 bp-bins, max `signalValue` per bin delat med replikatets genomtäckande medelvärde, replikatmedelvärde) för `P21cSC_H3K4me1` (`GSM4519386/387`), `P6SC_H3K4me3` (`GSM4519382/383`), samt kontext (`P1SC_H3K4me1`, `P21uSC_H3K4me1`).
  - `GSE224563`: `bigWig`-medelvärde normaliserat med `sumData / nBasesCovered` per replikat, replikatmedelvärde för `P21_SC H3K4me1` (`GSM7026030/031`), `P21_SC CUTAC/H3K4me2` (`GSM7026038/039`), `P1_HC H3K4me1` (`GSM7026016/017`), `P1_HC CUTAC/H3K4me2` (`GSM7026032/033`), samt `P1_SC` och `P8_SC` som tidsserie-kontext.

### 3.3 Skikt 3 — `GSE137299` (Kolla et al. 2020, P1 och P7)
- Råfiler (`data/raw/GSE137299/`): `GSE137299_P1_Normalized_Counts.txt.gz` och `GSE137299_P7_Normalized_Counts.txt.gz` med `MANIFEST.json` (`genome_build: "mm10"`).
- Celltypsklassificering per cell i P1 respektive P7 baseras på `log1p`-transformerade normaliserade counts:
  - `SC_score = mean(log1p(Sox2, Fgfr3, Prox1, Lfng))`, `n_SC_pos = antal av {Sox2, Fgfr3, Prox1, Lfng} > 0`.
  - `HC_score = mean(log1p(Myo7a, Pou4f3, Otof))`, `n_HC_pos = antal av {Myo7a, Pou4f3, Otof} > 0`.
  - **Stödjecell (`SC`):** `n_SC_pos >= 2`, `SC_score >= 0.5` och `SC_score >= 2.0 * HC_score`.
  - **Hårcell (`HC`):** `n_HC_pos >= 2`, `HC_score >= 0.5` och `HC_score >= 2.0 * SC_score`.

---

## 4. Förregistrerade kriterier (med misslyckandescenarier enligt Regel 13)

### 4.1 Kvalitetskontroll — `T0_TSS_QC` (Replikatkonkordans över alla RefSeq-promotorer)
- **Krav:** Över samtliga kanoniska RefSeq-gener uppvisar replikat 1 och replikat 2 Spearman-korrelation `r >= 0,50` för samtliga primära promotoranalyser (`P21_SC H3K4me1`, `P21_SC CUTAC`, `P1_HC H3K4me1`, `P1_HC CUTAC`, `P21cSC_H3K4me1`, `P6SC_H3K4me3`), och hushålls-/SC-referenspromotorer (`Actb`, `Sox2`, `Lfng`, `Fgfr3`) ligger över den genomtäckande promotormedianen.
- *Detta kriterium misslyckas om* ett eller båda replikaten i `GSE224563` eller `GSE150010_histones` har låg täckning eller tekniskt bortfall vid promotorer så att replikatkorrelationen faller under `0,50`. Biologiskt/tekniskt skäl: `GSM7026038` (`P21_SC CUTAC rep1`) är en liten `bigWig`-fil (`2,45 MB`), och om promotorsignalen är dominerad av brus kan promotorjämförelser mellan `P21_SC` och `P1_HC` spegla täckningsartefakter i stället för verklig transkriptionsaktivitet.

### 4.2 Kvalitetskontroll — `T0_SCRNA_QC` (Markörseparation SC vs HC i `GSE137299`)
- **Krav:** Vid både P1 och P7 är medeluttrycket av SC-markörerna (`Sox2`, `Fgfr3`, `Prox1`, `Lfng`) minst `3,0×` högre i identifierade SC än i identifierade HC, OCH medeluttrycket av HC-markörerna (`Myo7a`, `Pou4f3`, `Otof`) minst `3,0×` högre i HC än i SC (och minst `50` SC-celler identifieras vid P7).
- *Detta kriterium misslyckas om* stödjeceller och hårceller i `GSE137299` blandas samman på grund av ambient RNA, dubbletter eller för svag tröskel så att markörkvoten faller under `3,0×`. Biologiskt skäl: utan ren SC-population vid P7 skulle uttrycksmätningar för kandidat-TF:er kontamineras av hårcells- eller mesenkymala transkript (t.ex. ge falskt stöd för hårcellsfaktorer som `Gfi1`).

### 4.3 Skikt 1 — `TF1_PWM` (Motiv-anrikning i `M_PERSIST` 300 bp)
- **Krav (per TF-motiv i `data/motifs_mogen/`):** Skannat med `pwm_logodds` + `motifscan.scan(..., device="cpu")` på `M_PERSIST` (`core`, 300 bp) mot `M_TRANSIENT_GC` vid **både** `0,80 × max` och `0,70 × max`:
  1. Tvåsidigt Fishers exakta test med BH-FDR `< 0,05` (korrigerat över samtliga hämtade motiv i `data/motifs_mogen/`) vid båda trösklarna,
  2. `OR > 1,30` mot `M_TRANSIENT_GC` vid båda trösklarna,
  3. Riktningskonsistens mot `RANDOM_GC`: `persist_frac_ge1 > random_gc_frac_ge1` vid båda trösklarna.
- *Detta kriterium misslyckas om* antingen (a) ett motiv bara dyker upp vid en ensam lös tröskel (`0,70`) som falsk positiv träff utan stöd vid `0,80 × max`, eller (b) `M_PERSIST` inte slår `RANDOM_GC` (vilket visar att anrikningen mot `M_TRANSIENT_GC` egentligen beror på att `M_TRANSIENT_GC` är utarmad snarare än att `M_PERSIST` är anrikad), eller (c) en hög 6-mer-signal (`AGGTCA`/`GACTCA`) visar sig bero på en annan motivfamilj som inte ingår bland de 27 kandidatmatriserna.

### 4.4 Skikt 2 — `TF2_PROMOTOR` (Kromatinaktivitet vid TF-promotorn i sorterade mogna SC)
- **Krav (per TF; för dimer `A::B` måste båda delgenerna `A` och `B` uppfylla samtliga villkor):**
  1. Aktiv i sorterade SC i `GSE150010_histones`: `P6SC_H3K4me3 > 0` och `P21cSC_H3K4me1 > 0`.
  2. Över medianen för aktiva SC-promotorer i `GSE224563` `P21_SC`: `P21_SC_H3K4me1 > median_aktiva(P21_SC_H3K4me1)` **och** `P21_SC_CUTAC > median_aktiva(P21_SC_CUTAC)`, där `median_aktiva` beräknas över samtliga RefSeq-gener med `P6SC_H3K4me3 > 0`.
  3. Inte lägre i `P21_SC` än i `P1_HC`: `P21_SC_H3K4me1 >= P1_HC_H3K4me1` **och** `P21_SC_CUTAC >= P1_HC_CUTAC`.
- *Detta kriterium misslyckas om* en TF-gen har starkt motiv i `M_PERSIST` men dess egen promotor är kromatintyst (`≤ median_aktiva`) i `P21_SC` eller markant mer aktiv i `P1_HC` än i `P21_SC` (som förväntat för hårcellsfaktorer som `Gfi1`). Biologiskt skäl: många paraler delar nästan identiska kärnmotiv (t.ex. `AGGTCA`-bindande nukleära receptorer); om en faktor inte har aktiv kromatinsignatur vid sin egen promotor i mogna kokleära stödjeceller kan dess motivträff i `M_PERSIST` inte hänföras till just den paralogen.

### 4.5 Skikt 3 — `TF3_UTTRYCK` (mRNA-uttryck i P7 stödjeceller, `GSE137299`)
- **Krav (per TF; för dimer `A::B` måste båda delgenerna uppfylla kravet):** I identifierade P7 stödjeceller (`P7-SC`) uppfyller genen minst ett av följande:
  - Detekterad i `≥ 5,0 %` av P7-SC (`count > 0`), **eller**
  - Medeluttryck (`mean_expr`) över `SC-genmedianen` (medianen av `mean_expr` över alla gener detekterade i `≥ 1 %` av P7-SC).
  Dessutom redovisas P1→P7-trend (`log2((P7_SC_mean + 0,01) / (P1_SC_mean + 0,01))`) och P7 `SC/HC`-kvot för varje TF.
- *Detta kriterium misslyckas om* en kandidat-TF har aktiv promotorpoäng i `mm10` (t.ex. på grund av bivalent/poised H3K4me1 eller överlappande granngenspromotor inom `± 2 kb`) men saknar detekterbart mRNA-uttryck i rena P7 stödjeceller. Biologiskt skäl: kromatinmärken vid TSS kan kvarstå utan produktiv transkription eller kontamineras av närliggande gener i `± 2 kb`-fönster; mRNA-detektion i P7-SC krävs som oberoende transkriptionellt bevis.

### 4.6 Samlad klassning och övergripande programkriterium (`MOGEN_TF_TRIANGULERING`)
- **Klassning per TF:**
  - **`VALIDERAD_MOGEN_AKTIVATOR`**: Uppfyller `TF1_PWM` **och** `TF2_PROMOTOR` **och** `TF3_UTTRYCK` (3/3 skikt).
  - **`DELVIS`**: Uppfyller `1` eller `2` av 3 skikt.
  - **`EJ_STODD`**: Uppfyller `0` av 3 skikt.
- **Övergripande programkriterium (`MOGEN_TF_TRIANGULERING`):**
  - Minst **en** nukleär receptor eller AP-1/bZIP-kandidat (av de 19 förstnämnda) klassas som `VALIDERAD_MOGEN_AKTIVATOR`, **och** den negativa kontrollen `GFI1` klassas **inte** som `VALIDERAD_MOGEN_AKTIVATOR`, **och** båda QC-kontrollerna (`T0_TSS_QC`, `T0_SCRNA_QC`) passerar.
- *Detta kriterium misslyckas om* inga nukleära receptorer eller AP-1-faktorer passerar alla tre skikten samtidigt — t.ex. om `AGGTCA`-anrikningen drivs av faktorer som saknar promotoraktivitet/mRNA i mogna SC, eller om samtliga AP-1-faktorer har lägre promotorsignal i `P21_SC` än i `P1_HC` — då går det inte att peka ut en validerad mogen SC-aktivator bland dessa 27 kandidater utifrån tillgängliga dataset.
