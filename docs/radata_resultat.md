# Resultat: facitet räknat om ur rådata

Förregistrering `f94120b`, tillägg `623c041` (hämtrutt) och `558b813` (verktygsversion).
Skript `279f696` (pipeline) och `9813490` (analys), båda committade före körningen.
Resultat: `results/radata_jamfor_20261203-074024.json`,
diagnos `results/radata_diagnos_20261203-074328.json`.
Genombygge **mm10**, läst ur primärdata. `chr6`/`chr18` berörs av inget kriterium.

**Samlat utfall:** `R0` **FAIL** — `R1`, `R2` och `R3` **PASS**. Men `R0` är grinden som
skulle skydda de tre, så ordningen nedan är inte godtycklig: grinden först.

---

## 1. Vad som faktiskt gjordes

| steg | utfall |
|---|---|
| hämtat | 8 ATAC-körningar, `9,25 GB` `.sra`, `231 259 538` läspar |
| integritet | `vdb-validate` `md5 ok` per kolumn + `is consistent` för alla åtta; läs- och bastal identiska i SRA:s och ENA:s metadata; sha256 i manifest |
| index | `bowtie2-build` ur projektets **egen** `mm10.fa`, 288 block, 59 min |
| inriktning | `fasterq-dump` → `fastp` → `bowtie2 --very-sensitive -X 2000` → `sambamba markdup -r`, 6 h 54 min |
| täckning | `samtools bedcov` över de `505 637` befintliga konsensusfönstren |
| toppanrop | `macs2 -f BAMPE -p 0.01` per replikat, som författarna anger |

Överlappningsgrad per prov: `82,19 %`–`98,04 %`. Inget prov avvek.

| prov | kartlagda läsningar | basdjup i fönster |
|---|---:|---:|
| `P1SC_1` | 32 931 276 | 1 077 328 523 |
| `P1SC_2` | 41 001 394 | 506 729 940 |
| `P1HC_1` | 22 003 602 | 280 529 216 |
| `P1HC_2` | 18 914 472 | 266 570 123 |
| `P21cSC_1` | 21 310 542 | 216 581 399 |
| `P21cSC_2` | 41 582 114 | 409 551 461 |
| `P21uSC_1` | 59 806 880 | 751 274 035 |
| `P21uSC_2` | 50 448 520 | 561 549 444 |

Självgranskningens punkt 1 — *"vi har aldrig sett rådata"* — är därmed inte längre sann i
sin bokstavliga form. Täckningsmatrisen ligger i `data/processed/radata_matrix.parquet`.

## 2. `R0` föll — och det var mitt grindval, inte pipelinen

Kravet var `≥ 7` av `8` rätt tecken på markörpromotorer. Utfallet blev `6`:

| roll | gen | vår `log2(P1SC/P1HC)` | deras | tecken |
|---|---|---:|---:|---|
| SC | `Sox2` | +1,5966 | +0,9332 | ok |
| SC | `Fabp7` | +2,1648 | +11,4221 | ok |
| SC | `Lfng` | +4,0014 | +3,8990 | ok |
| SC | `Hes5` | +1,9955 | +1,3710 | ok |
| HC | `Myo7a` | **+0,5066** | −0,9439 | **fel** |
| HC | `Gfi1` | **+0,0957** | −1,4562 | **fel** |
| HC | `Otof` | −0,0303 | −1,3341 | ok |
| HC | `Ocm` | −0,8544 | −2,1943 | ok |

Medel SC `+2,4396`, medel HC `−0,0706`, båda med rätt tecken; det var de två enskilda
tecknen som fällde kriteriet. `R0b` (klass 2-mängden, deklarerat cirkulär) passerade med
median `+0,0500`.

### Varför det föll, mätt i efterhand (`scripts/radata_diagnos.py`)

**Markörerna är promotorer, och promotorer är öppna i nästan alla celltyper.** Det står
ordagrant i projektets **regel 2**. Jag tillämpade regeln på huvudsignalen och missade den i
min egen valideringsgrind.

`D1` visar det kvantitativt i vår egen täckning:

| regionklass | n | median `P1SC` | median `P1HC` | mot genomsnittet |
|---|---:|---:|---:|---:|
| promotornära (≤ 2 kb från TSS) | 37 703 | 65,42 | **42,86** | 3,09× |
| distala (> 10 kb) | 301 165 | 19,36 | 16,05 | 0,92× |

Promotorer bär drygt tre gånger genomsnittets signal **i båda celltyperna**. Ett råt
täckningsmått trycker därför kvoten mot noll just där, medan författarnas `signalValue` —
fold enrichment mot ett lokalt `lambda` med nollgolv — förstärker den fokala toppen och
behåller ett stort tal. Det är deklarerad avvikelse 3 i förregistreringen, men jag drog inte
slutsatsen att den slår hårdast på promotorer.

### Var det pipelinefel? Nej — varje namngiven orsak är utesluten

Felscenariot jag skrev namngav fyra orsaker: förväxlade prover, felmatchade läspar, fel
genombygge, misslyckad inriktning. Alla fyra är direkt motbevisade:

- **`D2` TSS-anrikning `3,38×`.** Standard-QC för ATAC. En trasig inriktning ger ingen
  TSS-anrikning.
- **Överlappningsgrad `82–98 %`** i alla åtta proven.
- **`D3`, det avgörande testet:** återkommer kontrasten där deras data säger att den finns?

| deras klassning | plats | n | **vår** median `log2` | deras | tecken |
|---|---|---:|---:|---:|---|
| HC-specifika (`≤ −1`) | promotornära | 12 050 | **−0,8811** | −8,9502 | ok |
| HC-specifika (`≤ −1`) | distala | 137 386 | **−0,9591** | −9,3645 | ok |
| SC-specifika (`≥ +1`) | promotornära | 6 025 | **+0,5614** | +2,6259 | ok |
| SC-specifika (`≥ +1`) | distala | 66 029 | **+0,9056** | +9,7635 | ok |

Rätt tecken i alla fyra skikten, över upp till `137 386` fönster. Magnitudskillnaden
(`−0,96` mot `−9,36`) är `signalValue`-mot-täckning, inte oenighet om riktning.

- **`D4`:** samma åtta markörgener, men mätta på **distala** element i stället för vid
  promotorn, ger `7/8` rätt tecken. `Myo7a` vänder till `−0,7068` och `Gfi1` till `−0,4538`.
  Mot deras egna värden stämmer vårt tecken i `7/8` fall, där den enda verkliga oenigheten
  (`Hes5`, deras `−0,2012`) ligger nära noll.

### Vad som därför står, och vad som inte gör det

`R0a` står som **FAIL**. Kriteriet döps inte om och körs inte om.

Men den **förregistrerade följden** — *"då är varje tal i `R1`–`R5` meningslöst, och körningen
rapporteras som ett pipelinefel"* — **följer inte**, eftersom varje orsak den vilade på är
utesluten med mätning. Det är samma sak som hände `P2` dagen före: kriteriet mätte något annat
än vad dess felscenario beskrev.

**Konsekvensen ska stå utskriven och den är obekväm:** `R1`–`R3`:s tal är rapporterbara, men
skyddet för dem vilar nu på efterhandsdiagnostik (`D2`–`D4`), inte på den förregistrerade
grinden. Det är svagare än om `R0a` hade passerat, och den som läser `R1`–`R3` ska veta det.

## 3. `R1` — signalen håller, 73–91 % av det uppnåeliga

| population | ρ | 95 %-CI | tak | gräns | andel av tak | utfall |
|---|---:|---|---:|---:|---:|---|
| `P1SC` | **+0,7961** | [+0,7949; +0,7973] | 0,8750 | 0,4375 | **91,0 %** | PASS |
| `P1HC` | +0,7064 | [+0,7044; +0,7082] | 0,9654 | 0,4827 | 73,2 % | PASS |
| `P21cSC` | +0,5850 | [+0,5829; +0,5870] | 0,6971 | 0,3486 | 83,9 % | PASS |
| `P21uSC` | +0,7467 | [+0,7451; +0,7483] | 0,8928 | 0,4464 | 83,6 % | PASS |

Taket är skälet talen går att läsa. `P21cSC`:s `0,5850` ser lägst ut men är `83,9 %` av vad
som alls är uppnåeligt, eftersom `80,1 %` av dess fönster ligger på noll i deras matris. Hade
en absolut tröskel på `0,80` låsts hade `P21cSC` fallit av ren struktur och fallet hade sagt
noll om mätningen.

## 4. `R2` — kontrasten håller *(primärt)*

`ρ(vår log2(P1SC/P1HC), deras) = +0,6750` [+0,6732; +0,6767], tak `0,9897`, gräns `0,5938`.
**PASS**, `68,2 %` av taket.

Det är den kvantitet modellen tränades på. Att två oberoende härledningar ur samma läsningar
delar `68 %` av rangordningen betyder att träningsmålet i huvudsak är en egenskap hos
kromatinet och inte hos MACS2:s bakgrundsmodell — men också att ungefär en tredjedel av
rangvariansen **är** pipelineberoende. Den tredjedelen var tidigare okänd och ska stå i varje
framtida tolkning.

## 5. `R3` — modellen blir **bättre** mot ett oberoende facit *(primärt)*

`results/planb/model_best.pt` på `chr13`/`chr9`, `38 234` fönster, samma fönstermängd mot
båda facit:

| facit | ρ | 95 %-CI |
|---|---:|---|
| deras (`narrowPeak`) | +0,3973 | [+0,3877; +0,4062] |
| **vårt (ur läsningarna)** | **+0,4442** | [+0,4350; +0,4527] |

Parat fall `deras − vårt` = **`−0,0470`** [−0,0541; −0,0400]. Kravet var ett fall under
`0,1057`; utfallet är ett **negativt** fall, alltså en vinst. **PASS.**

Det här är körningens starkaste besked. Invändningen var att modellen kunde ha lärt sig
`narrowPeak`-pipelinens signatur snarare än kromatinets sekvensberoende. Om så vore skulle
den prestera sämre mot ett facit som härletts oberoende. Den presterar **bättre**, och
marginalen är smal men entydig — CI:t utesluter noll med god marginal.

Den rimligaste läsningen: deras kvantisering (`58` nivåer, `48,6 %` av topparna på ett värde)
kostade modellen prestanda, och ett kontinuerligt facit återger sekvens-till-kromatin-kopplingen
bättre. Det är ett argument för att träna om mot det nya facitet — men det är en ny körning med
egen förregistrering, inte något som smygs in här.

## 6. `R4` — replikatöverensstämmelse ur läsningarna *(diagnostik)*

Spearman mellan våra två replikat, `train`-fönster:

| population | replikat-ρ | båda > 0 |
|---|---:|---:|
| `P1SC` | +0,5837 | 98,2 % |
| `P1HC` | +0,5115 | 97,3 % |
| `P21cSC` | **+0,3832** | 98,4 % |
| `P21uSC` | +0,6060 | 99,9 % |

Detta är nytt och nyktert. `docs/idr_resultat.md` mätte replikatöverlapp på **toppanrop** till
`11,78×`–`26,86×` över slumpnivå och gav `GO`. Kontinuerligt, ur läsningarna, är
överensstämmelsen `0,38`–`0,61`. Toppanropen döljer alltså spridning: nästan alla fönster har
signal i båda replikaten (`97–99,9 %`), men *rangordningen* mellan dem är bara måttligt
reproducerbar.

Jämförelsepunkten är värd att ha: `P21_SC_CUTAC` i `GSE224563` gav `0,2667` och bedömdes
oanvändbar som träningsmål (`docs/qc_mognadsmal_resultat.md`). Vårt svagaste, `P21cSC` vid
`0,3832`, är bättre men inte med mycket. Det är en verklig begränsning i facitet som projektet
inte kände till förut, och den gäller alla fyra populationerna.

## 7. `R5` — eget toppanrop *(beskrivande, ingen tröskel)*

| prov | våra toppar | deras | Jaccard |
|---|---:|---:|---:|
| `P1SC_1` | 98 540 | 174 997 | 0,5868 |
| `P1SC_2` | 70 851 | 141 370 | 0,5000 |
| `P1HC_1` | 42 466 | 112 658 | 0,4231 |
| `P1HC_2` | 55 138 | **419 011** | **0,2616** |
| `P21cSC_1` | 20 950 | 78 738 | 0,3331 |
| `P21cSC_2` | 36 180 | 83 001 | 0,3479 |
| `P21uSC_1` | 84 181 | 130 838 | 0,4538 |
| `P21uSC_2` | 55 443 | 211 151 | 0,3302 |

Ingen tröskel sattes, eftersom deras exakta MACS2-anrop är ospecificerat. Men ett tal
förtjänar att pekas ut: **`P1HC_2` har `419 011` toppar i deras fil, från `12,1` miljoner
läspar** — det minsta biblioteket i serien med flest toppar av alla åtta. Vårt anrop på samma
läsningar ger `55 138`, och Jaccard är serien lägsta `0,2616`. Det är samma prov som
`docs/idr_resultat.md` redan noterade (`112 658 / 419 011` mellan P1HC-replikaten). Att vår
sämsta överensstämmelse ligger exakt på deras mest avvikande prov är konsistent med att
avvikelsen är deras, inte vår — men det är en observation, inte ett kriterium.

Att vi överallt anropar `2`–`7,6×` färre toppar är förväntat: `p < 0,01` utan
multiplicitetskorrigering ger ett antal som beror starkt på djup, duplikatfiltrering och
exakt MACS2-läge, och deras kommando är inte publicerat.

## 8. Eh1–Eh7 *(beskrivande, inget kriterium, chr6)*

Förregistrerat i förväg som beskrivande, eftersom samtliga ligger på `chr6`:

| element | vår `log2(P1SC/P1HC)` | deras |
|---|---:|---:|
| `Eh1` | +0,4870 | +0,5482 |
| `Eh2` | +1,4067 | +0,6751 |
| `Eh3` | −0,1420 | −0,6672 |
| `Eh4(pt1)` | +4,7728 | +13,2858 |
| `Eh4(pt2)` | +5,9327 | +13,9057 |
| `Eh5` | **+4,1139** | +4,4257 |
| `Eh6` | +3,8635 | +12,7030 |
| `Eh7` | **+4,6525** | +5,0765 |

Alla åtta har samma tecken i båda härledningarna. `Eh5` och `Eh7` — de kanoniska klass
2-enhancerna — ligger på `+4,11` och `+4,65` i vår egen täckning mot deras `+4,43` och
`+5,08`. Det är första gången projektets centrala element är mätta ur läsningar vi själva
riktat in, och de håller.

Inget beslut i den här körningen beror på dessa tal, och testmängdens budget är oförändrad
(`chr6`/`chr18` står kvar på två användningar).

## 9. Vad som inte påstås

- **Att två pipelines håller med varandra visar inte att någon har rätt.** Båda kan dela ett
  fel som sitter i läsningarna eller i FACS-sorteringen.
- **`var` vi mäter ärver fortfarande deras metod.** Konsensusfönstren är byggda ur deras
  toppanrop; självgranskningens punkt 6 (`ρ`-fall `0,1057` utanför toppankring) gäller
  oförändrat ovanpå allt här.
- **`R1`–`R3` skyddas inte av sin grind.** Se avsnitt 2.
- Ingenting om vuxna celler, ingenting om kandidaterna, och `orakel_300` står kvar som
  `NO-GO`.
