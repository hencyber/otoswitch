# Självgranskning: var skulle en granskare sänka oss?

Skrivet 2026-11-22 efter att Plan B uppfyllt sina förregistrerade kriterier. Syftet är inte
att försvara resultatet utan att hitta allt som skulle fällas vid oberoende granskning,
innan någon annan hittar det.

Ordnat efter hur allvarligt, inte efter hur lätt det är att åtgärda.

---

## 1. Vi har aldrig sett rådata — ÅTGÄRDAD 2026-12-03

**Problemet.** Allt facit kommer från `narrowPeak`-filer som artikelförfattarna producerat.
Vi har inte sett en enda sekvenseringsläsning. Peak-calls gjordes med okända parametrar, och
`signalValue` är ett fold-enrichment-mått från deras peak-caller — inte kvantitativ täckning.

Median signalValue är 5,05 men maxvärdet är 5 505. Vi binnar med `max` över 1000 bp, vilket
gör enstaka extremvärden tungt vägande.

**Vad det betyder.** Varje siffra i projektet ärver deras metodval. Om deras peak-calling är
partisk mot en celltyp är vår "celltypsignal" delvis deras artefakt.

**Åtgärd.** Hämta bigWig- eller rå-FASTQ-data och räkna om täckning själva. Tungt men det är
skillnaden mellan att analysera data och att analysera någon annans sammanfattning av data.

**ÅTGÄRDAD 2026-12-03** (`docs/radata_resultat.md`, förregistrering `f94120b`,
resultat `results/radata_jamfor_20261203-074024.json`).

bigWig och BAM finns inte — GEO FTP-listningen av `GSM4519366/suppl/` har endast
`narrowPeak.gz`. Rå-FASTQ hämtades därför: `231 259 538` läspar, `vdb-validate` godkänd,
egen `bowtie2`-inriktning ur projektets egen `mm10.fa`, täckning över de befintliga
`505 637` konsensusfönstren.

- **`R1` PASS:** `73,2`–`91,0 %` av det uträknade taket per population.
- **`R2` PASS:** kontrasten `ρ = +0,6750`, `68,2 %` av taket. En tredjedel av rangvariansen
  är pipelineberoende — tidigare okänt.
- **`R3` PASS, med vinst:** modellen ger `+0,4442` mot vårt facit mot `+0,3973` mot deras
  (parat `−0,0470`). Modellen hade alltså **inte** lärt sig `narrowPeak`-signaturen.
- **`R0` FAIL:** pipelinegrinden föll på mitt eget val av promotorer som markörer (regel 2:
  promotorer är öppna i alla celltyper). Pipelinefel uteslutet med TSS-anrikning `3,38×`,
  överlappningsgrad `82–98 %` och kontrastens återkomst distalt (`−0,9591`, `n = 137 386`).
  `R1`–`R3` skyddas därför av efterhandsdiagnostik, inte av sin grind.
- **`R4`, ny begränsning:** replikat-Spearman ur läsningarna är bara `0,38`–`0,61`.
  Toppanropen döljer spridning.

**Kvar av punkt 1:** att två pipelines håller med varandra visar inte att någon har rätt, och
`var` vi mäter ärver fortfarande deras toppanrop (punkt 6).

## 2. Replikatöverensstämmelsen är aldrig mätt — MÄTT 2026-12-02

**Problemet.** P1SC har 174 997 toppar i replikat 1 och 141 370 i replikat 2 — 19 % skillnad.
Vi normaliserade och tog medelvärdet utan att någonsin mäta om replikaten är överens om
*vilka* regioner som är öppna.

**Vad det betyder.** Modellen kan delvis ha lärt sig replikatspecifikt brus. Och vårt
"facit" kan vara mindre stabilt än korrelationssiffrorna antyder.

**Åtgärd.** IDR (Irreproducible Discovery Rate) mellan replikat, och begränsa facit till
reproducerbara toppar. Standard i fältet. Vi hoppade över det.

**MÄTT 2026-12-02** (`docs/idr_resultat.md`, förregistrering `21fe3f7`, `results/replikat_idr_20261202-022408.json`).
`V1` (`recall = 0,5296`, `precision = 0,9481`) och `V2` (`58` kvantiler, `min = 0,5564 < 0,70`) **föll**
enligt plan, eftersom `idr` 2.0.3 inte är tillämpligt på det kvantiserade tie-gittret i
`GSM4519350` (där `48,6 %` av topparna delar exakt `signalValue`). Primär prövning gick därför
via överlapps- och konsensusmått (`I0`–`I4`):

- **`I1` PASS:** replikatöverlapp `11,78×–26,86×` över inom-kromosomal slumpnivå i alla fyra
  populationer (`P1SC 13,80×`, `P1HC 11,78×`, `P21cSC 26,86×`, `P21uSC 13,31×`; samtliga `>` `noll_max`).
- **`I0` PASS:** `T0_publicerat` (`n = 37 210`) reproducerar `ρ = +0,4084` (`Δ = 0,0000`).
- **`I3a` & `I3b` PASS:** rensning till reproducerbara toppar **höjer** korrelationen.
  Den naiva armen byter samtidigt tecken, men det är en egenskap hos facitet, inte hos
  modellen (se rättelsen nedan): den parade marginalen får därför inte citeras.

| mängd | n | ρ modell | ρ naiv | parad skillnad `[95 %-CI]` |
|---|---:|---:|---:|---|
| `T0_publicerat` | 37 210 | +0,4084 | +0,3345 | +0,0739 `[+0,0648; +0,0824]` |
| **`T1_reproducerbar`** | 11 118 | **+0,5137** | −0,1348 | **+0,6485** `[+0,6284; +0,6685]` |
| **`T2_strikt`** | 7 086 | **+0,5449** | −0,1947 | **+0,7396** `[+0,7152; +0,7637]` |
| `I4_komplement` | 30 124 | +0,3143 | +0,2788 | +0,0355 `[+0,0263; +0,0447]` |

**Rättelse 2026-12-02** (`docs/idr_resultat.md` avsnitt 4.1): marginalen `+0,6485` / `+0,7396`
mäter urvalsregeln, inte modellen. `P1HC`-only-fönstren utgör `49,8 %` av `T0` men bara
`6,5 %` / `10,2 %` av `T1` / `T2`, och korrelationen mellan uppmätt **total** signal och
uppmätt kontrast vänder därför i facitet självt: `+0,4310` → `−0,2329` → `−0,2527`, räknat
utan modellen. Det som står är `I3a`: ρ stiger `+0,4084` → `+0,5449` trots att kontrastens
spännvidd krymper `6,9×` (median `|kontrast|` `9,450` → `1,370`) — områdesinskränkning som
drar åt andra hållet.

**Utfall: `GO` (facitet är stabilt).** Enreplikatsfönstren (`I4_komplement`, `55 %–78 %` av
stödda fönster i `I2`) späder snarare ut celltypssignalen än bär den. Kvarstående begränsning:
punkt 1 (peak-calls i stället för bigWig/rådata) och punkt 6 (slumpregionsarmens degradering)
kvarstår oförändrade.

## 3. En enda träningskörning, ett enda frö — ÅTGÄRDAD 2026-11-22

**Problemet.** ρ = 0,426 och skillnaden +0,198 mot AG2 kommer från **en** modell, tränad med
**ett** slumpfrö. Vi vet ingenting om variationen mellan körningar.

**Vad det betyder.** Om körningsvariationen är ±0,05 är resultatet fortfarande tydligt. Är
den ±0,15 är det inte det. Vi kan inte svara.

**Åtgärd — genomförd.** Tre oberoende träningskörningar, `scripts/seed_variance.py`:

| frö | ρ hela testet | naiv arm | ρ jämförelseregioner |
|---|---|---|---|
| 20261122 | +0,4084 | +0,3345 | +0,4255 |
| 20261123 | +0,4253 | +0,3096 | +0,4485 |
| 20261124 | +0,4143 | +0,3301 | +0,4323 |

| mått | medel ± sd | spann |
|---|---|---|
| ρ, hela testmängden | **+0,416 ± 0,009** | [0,408, 0,425] |
| skillnad mot AG2 | **+0,208 ± 0,012** | [0,198, 0,221] |

Körningsvariationen är **±0,01** — en storleksordning mindre än effekten på +0,21. Alla tre
frön klarar både ρ ≥ 0,35 och skillnad > 0.

Värt att notera: fröet vi ursprungligen rapporterade (20261122) var det **sämsta** av de tre.
Vi råkade alltså redovisa den pessimistiska körningen, inte den gynnsammaste.

## 4. Ingen oberoende datamängd — ÅTGÄRDAD 2026-11-22

**Problemet.** Träning och test kommer från samma studie, samma labb, samma protokoll. Vi
delade på kromosom, vilket hindrar sekvensläckage — men inte batch- eller protokolleffekter.

**Vad det betyder.** Vi har visat generalisering över *genomet*, inte över *experiment*. Det
är den svagare av de två, och den starkare är den som avgör om modellen är användbar.

**Åtgärd — genomförd.** GSE157398 (Waldhaus/Wang, Mass General Brigham) mot träningsdatan
från Segil, USC. Annat labb, annan metod, samma genombygge. Se `extern_validering_resultat.md`.

ρ = **0,459 ± 0,010** över tre frön — **högre** än internt (0,416), och alla kontrollarmar
kollapsar till noll (naiv −0,004, fel kontrast −0,008, permutation −0,006). Modellen
generaliserar över experiment, inte bara över genomet.

Kvarstående förbehåll: HC-riktningen i celltypningens valideringssteg har bara 8 procents
marginal. Det är analysens svagaste punkt och står utskrivet i resultatrapporten.

## 5. AG2-jämförelsen kan missgynna AG2 — ÅTGÄRDAD 2026-11-22

**Problemet.** AG2 förutsäger i 1 bp-upplösning. Vi medelvärdesbildade över 1000 bp-fönster
för att matcha vår modells utdataformat. `mean` är ett val — `max` eller summa över toppens
kärna hade kunnat ge AG2 ett bättre värde.

**Vad det betyder.** Vårt huvudresultat är "vår modell slår deras". Vi har inte visat att
jämförelsen är robust mot hur deras prediktioner sammanfattas. Det är precis vad en granskare
från DeepMind skulle gå på först.

**Åtgärd — genomförd.** `scripts/sensitivity_aggregation.py`, 1 809 gemensamma fönster:

| AG2-aggregering | ρ(AG2) | skillnad | 95 % CI | slutsats |
|---|---|---|---|---|
| mean | +0,228 | +0,198 | [+0,142, +0,256] | håller |
| **max** | **+0,241** | +0,185 | [+0,131, +0,236] | håller |
| sum | +0,228 | +0,198 | [+0,145, +0,253] | håller |
| centre (200 bp) | +0,238 | +0,188 | [+0,132, +0,241] | håller |

Plan B ligger kvar på 0,426. AG2:s bästa variant är `max` (0,241) — fortfarande långt under.
**Slutsatsen är robust mot aggregeringsvalet.** Invändningen är besvarad, inte bortförklarad.

## 6. Utvärderingsregionerna är valda med hjälp av facit — MÄTT 2026-11-30

**Problemet.** Konsensusfönstren byggdes från toppar i *alla* prover, inklusive
testkromosomerna, och vi utvärderar bara där det finns uppmätt signal.

**Vad det betyder.** Modellen såg aldrig testsekvenser eller testetiketter under träning —
det är rent. Men *var* vi mäter bestäms av facit. Det är gängse praxis i fältet, och det ska
ändå stå utskrivet, inte underförstås.

**Åtgärd.** Deklarera i varje rapport. Komplettera med en arm över slumpade regioner utan
hänsyn till toppar.

**MÄTT 2026-11-30** (`docs/slumpregioner_resultat.md`, förregistrering `aacc427`). Invändningen
höll, och mer än jag trodde:

| arm | modell | naiv | parad skillnad |
|---|---|---|---|
| toppankrad, n = 37 204 | +0,4048 | +0,3164 | +0,0884 [+0,0803; +0,0963] |
| **slumpad med signal, n = 4 185** | **+0,2991** | +0,2530 | **+0,0461 [+0,0219; +0,0706]** |
| slumpad, allt, n = 20 000 | +0,0641 | +0,0441 | +0,0200 [+0,0092; +0,0310] |

**En fjärdedel av korrelationen (+0,1057) försvinner utanför toppankrade fönster, och
marginalen mot naiv halveras.** Det förregistrerade kriteriet R1 — icke-överlappande
marginal-CI — **föll**. Den parade bootstrappen utesluter ändå noll i alla tre armarna, så
modellen är inte bara en öppenhetsdetektor; men R1 står som misslyckat, eftersom det var det
test som förregistrerades.

Följden är bindande: varje ρ i projektet ska rapporteras med slumpregionsarmen vid sin sida.

## 7. Marginalen mot den naiva armen är liten

**Problemet.** 0,408 mot 0,335 på hela testmängden. Skillnaden är 0,073.

**Vad det betyder.** Med n = 37 210 är den statistiskt entydig, men en stor del av modellens
förmåga är "var är kromatinet öppet", inte "i vilken celltyp". Att rapportera 0,408 utan att
sätta 0,335 bredvid vore vilseledande.

**Åtgärd.** Ingen — detta är ett faktum om resultatet, inte ett fel. Det ska stå i varje
sammanfattning.

## 8. Koordinater verifierades inte mot genidentitet — ÅTGÄRDAD 2026-11-22

Tre av tio genkoordinater var fel, varav Gfi1 låg på **fel kromosom** (det var paralogen
Gfi1b). Orsaken: `fetch_regions.py` litade på UCSC:s luddiga sökning. Min egen
rimlighetskontroll såg bara på genlängd och kunde därför inte upptäcka fel gen av rätt
storlek.

Åtgärdat: varje träff bekräftas nu mot `ncbiRefSeqCurated` med exakt matchning på gennamn,
och strand/TSS lagras. Räckvidd dokumenterad i `decisions.md` — slutsatserna står, men
regionmängd B innehöll tre inneröregener plus ett blodcellslokus, inte fyra.

## 9. Optional stopping i kriterium 3

Dokumenterat i `planb_resultat.md`. Upprepas här för att det inte ska glömmas: n utökades
efter ett icke-signifikant utfall.

---

## Vad vi däremot gjort rätt

Inte för att berömma oss, utan för att veta vad som inte behöver göras om:

- Trösklar och kontrollarmar förregistrerade i git före varje körning
- Fyra till fem kontrollarmar på varje påstående, inklusive den som avslöjade att ρ = 0,737
  inte var celltypsspecifikt
- Kromosomhållen uppdelning med hård spärr i koden mot testläckage
- Härkomst på varje siffra: sha256 på data, git-commit och genombygge i varje resultatfil
- Primärkällor lästa i stället för sammanfattningar, vilket rättade fyra fel i underlaget
- Egna fel dokumenterade i samma fil som resultaten, inte tysta rättelser

## Prioritering

| nr | åtgärd | kostnad | trovärdighetslyft |
|---|---|---|---|
| ~~3~~ | ~~tre träningsfrön~~ | **klar** | sd ±0,01, slutsatsen står |
| ~~5~~ | ~~känslighetsanalys av AG2-aggregering~~ | **klar** | robust, slutsatsen står |
| ~~4~~ | ~~GSE157398 som extern testmängd~~ | **klar** | ρ=0,459, generaliserar över labb |
| ~~2~~ | ~~IDR mellan replikat~~ | **klar** | **GO**: I1 11,78×–26,86×; T1 ρ=+0,5137, T2 ρ=+0,5449 (IDR otillämpligt) |
| 1 | räkna om täckning från rådata | veckor | högt men tungt |
| ~~6~~ | ~~slumpregionsarm~~ | **klar** | R1 FÖLL: ρ sjunker 0,1057 utanför toppar |

Punkt 3 och 5 bör göras innan något av detta kallas ett resultat utanför repot.


---

## 10. Modellen hade aldrig mott en negativ klass — ÅTGÄRDAD 2026-11-25

Plan B tränades på `peak_matrix.parquet`, alltså enbart toppar. Den hade aldrig sett en stängd
region, och vi hade aldrig utvärderat den på någon. Påståendet ρ = 0,4255 handlade därmed om
relativ signal **bland** toppar — betingat på att man redan vet var de är.

Det var inte en teoretisk invändning. Projektets mål kräver ett orakel som kan bedöma en
**konstruerad** sekvens, och en rangordnare av kända toppar duger inte till det.

**Prövat** (`docs/bakgrundstest_resultat.md`, förregistrering `330b4d6`): 6 391 öppna mot 6 391
stängda 1 kb-fönster på chr6/chr18, där stängt betyder ingen överlapp med någon topp i någon av
trettio mätningsfiler.

| arm | AUROC |
|---|---|
| modellen | **0,9594** [0,9562; 0,9627] |
| GC-halt | 0,7910 [0,7837; 0,7984] |
| permuterad | 0,4957 |

Modellen generaliserar till en regionklass den aldrig tränats på. Luckan är stängd.

**Men inte övertolkad:** slumpmässigt genom är ett lätt negativ, och den svåra uppgiften — att
skilja en sekvens som ser ut som en enhancer från en som fungerar — är fortfarande oprövad och
kräver MPRA-data.

---

## 11. AP3 v3 kollapsar i `P21cSC`, smugglar sub-threshold SOX2 och saknar moget orakel — MÄTT 2026-12-02

**Problemet.** AP3 v3 optimerades på `A1 = log2(P1SC / P1HC)` och straffades enbart mot
`P21uSC` via kopietalstaket D9a (`SOX2` vid `≥ 0,80 × max`), utan att pröva om kandidaterna
behöll aktivitet i mogna kokleära stödjeceller (`P21cSC`) eller om optimeraren kringgick D9a
strax under `0,80 × max`. Samtidigt var det okänt om det frysta `SmallCNN`-oraklet
(`results/planb/model_best.pt`) överhuvudtaget bar en tillräcklig `P21cSC`-signal.

**Vad som mättes (`docs/ap3_v3_audit_resultat.md` & `docs/mogen_orakel_resultat.md`).**

1. **AP3 v3:s `P21cSC`-kollaps (`A1_P21_KOLLAPS` FAIL):** I `urval_30` ligger `30/30`
   (**100,0 %**, `p = 9,31e-10`) lägre i `P21cSC` (`median 0,111`) än i `P21uSC` (`median 0,265`;
   `log2(P21cSC/P21uSC) = −1,125`), en 26-faldig nedgång från `P1SC` (`2,896`). Av `urval_30`
   ligger `17/30` (`56,7 %`, `p = 0,292`) under `M_PERSIST_300bp`-medianen, och i
   `godkanda_285` ligger `188/285` (**66,0 %**, `p = 3,82e-08`) under `0,1203` (`P21cSC`
   median `0,083`). Kritiskt nog når även naturliga `M_PERSIST` 300 bp-kärnor bara
   **`P21cSC = 0,120`** (`0,1203`, lägre än GC-matchade slumpsekvenser `K_slump_300` på `0,378`).
2. **Sub-threshold SOX2-smuggling (`A2_SOX_SMUGGLING` PASS):** Optimeraren kringgår D9a:s
   `0,80 × max`-tak genom att placera degenererade SOX2-säten i bandet `[0,65; 0,80) × max`
   (`godkanda_285` vs `klass2`: CMH **`OR = 2,43`**, `χ² = 9,16`, `p = 2,47e-03`; `urval_30`
   CMH `OR = 3,60`, `p = 3,07e-03`). Kausal ablation av `[0,65; 0,80) × max` ovanpå
   `≥ 0,80`-ablation fäller **`78,3 %`** av kvarvarande `A1` i `godkanda_285` (`n = 110`,
   median `+1,1175` mot längdmatchad slumpablation `+0,2588`, Wilcoxon `p = 1,54e-16`).
3. **`NO-GO` på moget orakel (`results/mogen_orakel_20261202-022712.json`):** Utvärdering av
   `results/planb/model_best.pt` på `chr6`/`chr18` visar verklig separation bortom neonatala
   `P1SC` och utrikulus (`M2_NEONATAL_SEP` PASS `+0,1799` / `+0,3125`, `M3_UTR` PASS
   `ρ = +0,2141`, sekundära `M4_EXT` PASS `ρ = +0,1766`), **men primärkriteriet `M1_HC`
   faller** (`K_HC = log2(P21cSC / P1HC)`: Arm A **`ρ = +0,2182 < 0,30`**, Arm B
   `ρ = +0,1576`).

**Följd.** AP3 v3:s kandidater kan inte antas vara aktiva i mogna kokleära stödjeceller, och
en ny `ap3-mogen`-generator får enligt Regel 1 inte startas ovanpå nuvarande `SmallCNN` innan
ett dedikerat moget orakel / förbättrad 300 bp-representation finns och det saknade experimentet
(`docs/experiment_som_saknas.md`) adresserats.

---

## 12. Fas 3 (`tf-mogen` och `orakel-300`): kraftigt lyft men dubbel förregistrerad stage-gate-stopp — MÄTT 2026-12-02

**Problemet.** Efter Fas 2 behövdes dels en ortogonal biologisk triangulering av vilka
specifika transkriptionsfaktorer (bland `AGGTCA`-, AP-1- och mogna SC-kandidater) som driver
`M_PERSIST`, dels ett dedikerat `300 bp` replikatrent ensemble-orakel som åtgärdade flankutspädning,
slumpkollaps, enreplikatsbrus och `P21cSC`-kanalsvält innan en `ap3-v4`-generator fick startas.

**Vad som mättes (`docs/tf_mogen_resultat.md` & `docs/orakel_300_resultat.md`).**

1. **TF-triangulering (`MOGEN_TF_TRIANGULERING = FAIL`, `results/tf_mogen_20261202-143529.json`):**
   - **Styrkor:** `T0_SCRNA_QC` (`GSE137299`, Kolla et al. 2020) passerar med stark celltypsrenhet
     (P1: `n_SC = 883`, `n_HC = 875`, SC/HC `12,6×`, HC/SC `142,8×`; P7: `n_SC = 81`, `n_HC = 235`,
     SC/HC `8,9×`, HC/SC `249,2×`; `Gfi1 = 0,0 %` i P7-SC mot `60,0 %` i P7-HC). Fyra faktorer
     — **`ATF3`** (`MA1988.2` TRE `TGACTCA`, `OR = 3,58`/`2,12`, `FDR = 3,67e-06`/`1,84e-04`,
     `37,0 %` P7-SC), **`RORB`** (`MA1150.2`, `OR = 2,13`/`2,17`, `34,6 %` P7-SC,
     `log2FC = +2,00` P1→P7), **`NR2F2`** (`MA1111.2`, `OR = 3,32`/`2,60`, `17,3 %` P7-SC) och
     **`ESRRA`** (`MA0592.4`, `OR = 4,30`/`2,46`, `6,2 %` P7-SC) — klarar både `TF1_PWM` (vid
     `0,80` och `0,70 × max` i 300 bp) och `TF3_UTTRYCK` (`DELVIS` 2/3; med `RORA` på
     `0,70`-FDR-gränsen `5,52e-02` i 300 bp, `1,04e-03` i 1 000 bp, `87,7 %` P7-SC).
   - **Varför stage-gaten föll:** **`T0_TSS_QC` FAIL** eftersom `P21SC_CUTAC` (`GSE224563`,
     `GSM7026038 = 2,45 MB`) bara når replikat Spearman **`r = 0,4167 < 0,50`** (övriga fem
     analyser når `0,8335–0,9731`), och **0/27** faktorer klassas som `VALIDERAD_MOGEN_AKTIVATOR`.
     Skikt 2 (`TF2_PROMOTOR`) krävde `P21SC_H3K4me1 >= P1HC_H3K4me1`, ett villkor som fäller
     `23/27` TF-promotorer i `GSE224563` inklusive etablerade SC-markörer som `SOX2` (`4,57` vs
     `6,50`), `PROX1` (`2,77` vs `6,64`) och `SOX9` (`1,23` vs `5,58`).
2. **300 bp replikatrent ensemble-orakel (`NO-GO`, `results/orakel_300_eval_20261202-150245.json`):**
   - **Styrkor:** På `chr6`/`chr18` stiger 3-frö-ensemblen (`SmallCNN300`, `249 537` fönster i
     `matrix_300_repro.parquet`) kraftigt över gamla `SmallCNN`: `T0_300_repro` når **`+0,6089`**,
     `O1` Arm A (`K_HC`) **`ρ = +0,4500`** (slår alla 4 kontroller), **`O2_K_UTR` PASS** med
     **`ρ = +0,4755`** (slår alla 4 kontroller), **`O4_EXT_MOGNAD` PASS** med **`ρ = +0,1733`**
     (`+0,2516` över neonatal `P1SC/P1HC`), `M_PERSIST_TEST` vänder tidigare slumpkollaps till
     **`3,1068×`** (`3,11×`) mediankvot över `K_slump_300` (`0,4447` vs `0,1432`), och skiljs
     väl från dinukleotidblandat DNA (`vs_K_blandad_300` `AUROC = 0,8250 ≥ 0,80`) och
     GC-matchad `M_TRANSIENT_TEST` (`AUROC = 0,7347 ≥ 0,65`). Alla tre frön har `same_sign = True`.
   - **Varför stage-gaten föll (`NO-GO`):**
     - **`O1_K_HC_REPRO` FAIL** på slumpade 300 bp-fönster (`Arm B_300`): endast **`n = 263`** av
       `20 000` slumpade 300 bp-fönster fick reproducerbar signal i båda replikaten, så `Δnaiv` blev
       `+0,0810` med konfidensintervall **`[−0,0798; +0,2470]`** (omfattar 0, även om större
       diagnostiska `Arm B_300_raw` `n = 1 738` når `+0,1403` `[+0,0700; +0,2065]`).
     - **`O3_SLUMP_OCH_PERSIST` FAIL** på två delkriterier: `vs_K_slump_300` **`AUROC = 0,7474
       < 0,85`** (fortsatt svansöverlapp mellan `M_PERSIST_TEST` och stängt GC-matchat DNA) samt
       `vs_BRAIN_open` **`AUROC = 0,6343 < 0,70`** (otillräcklig separation mot hjärnöppna regioner
       via regressionskvoten ensam).

**Följd.** Båda förregistreringarna rapporteras objektivt som `FAIL` / `NO-GO` utan ändring av
trösklar (Regel 4). Enligt Regel 1 (strikt stage-gate) har **ingen** `ap3-v4`-generator startats
på det fällda oraklet. Nästa vetenskapliga steg är våtlabbsexperimentet i
`docs/experiment_som_saknas.md`, kompletterat beräkningsmässigt med en dedikerad 300 bp
hjärnexklusivitetsklassificerare och hårdare negativkontrastträning om `O3` ska nå `≥ 0,85 / 0,70`.
