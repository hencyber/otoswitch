# Självgranskning: var skulle en granskare sänka oss?

Skrivet 2026-11-22 efter att Plan B uppfyllt sina förregistrerade kriterier. Syftet är inte
att försvara resultatet utan att hitta allt som skulle fällas vid oberoende granskning,
innan någon annan hittar det.

Ordnat efter hur allvarligt, inte efter hur lätt det är att åtgärda.

---

## 1. Vi har aldrig sett rådata

**Problemet.** Allt facit kommer från `narrowPeak`-filer som artikelförfattarna producerat.
Vi har inte sett en enda sekvenseringsläsning. Peak-calls gjordes med okända parametrar, och
`signalValue` är ett fold-enrichment-mått från deras peak-caller — inte kvantitativ täckning.

Median signalValue är 5,05 men maxvärdet är 5 505. Vi binnar med `max` över 1000 bp, vilket
gör enstaka extremvärden tungt vägande.

**Vad det betyder.** Varje siffra i projektet ärver deras metodval. Om deras peak-calling är
partisk mot en celltyp är vår "celltypsignal" delvis deras artefakt.

**Åtgärd.** Hämta bigWig- eller rå-FASTQ-data och räkna om täckning själva. Tungt men det är
skillnaden mellan att analysera data och att analysera någon annans sammanfattning av data.

## 2. Replikatöverensstämmelsen är aldrig mätt

**Problemet.** P1SC har 174 997 toppar i replikat 1 och 141 370 i replikat 2 — 19 % skillnad.
Vi normaliserade och tog medelvärdet utan att någonsin mäta om replikaten är överens om
*vilka* regioner som är öppna.

**Vad det betyder.** Modellen kan delvis ha lärt sig replikatspecifikt brus. Och vårt
"facit" kan vara mindre stabilt än korrelationssiffrorna antyder.

**Åtgärd.** IDR (Irreproducible Discovery Rate) mellan replikat, och begränsa facit till
reproducerbara toppar. Standard i fältet. Vi hoppade över det.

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
| 2 | IDR mellan replikat | dagar | högt |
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
