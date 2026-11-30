# Förregistrering: AP3:s designspecifikation

**Skriven:** 2026-11-30, före varje genererad kandidat. **Committas före första körningen.**

Detta är specifikationen för hur en 200–350 bp kandidatsekvens poängsätts, filtreras och
rangordnas — och vad som räknas som Go respektive No-Go för topplistan på 20–50 hypoteser
(regel 11). Inga trösklar sätts efter att en kandidat har setts.

---

## 1. Vad som är löst, och vad som inte är det

### Löst, var och en förregistrerad

| förutsättning | mått | commit |
|---|---|---|
| Oraklet slår bästa publika modellen på rätt celltyper | parad skillnad **+0,198** [+0,142; +0,251] mot AlphaGenome 2; ρ = **+0,459** i annat labb | `planb_resultat.md`, `extern_validering_resultat.md` |
| Oraklet bedömer sekvenser utanför kända toppar | AUROC **0,9594** öppet mot stängt | `bakgrundstest_resultat.md` |
| Oraklets selektivitet följer en förklarlig regel | ΔSOX **+0,2572**, 3,8× över bakgrund | `motivberoende_resultat.md` |
| CNS-exklusivitet går att förutsäga ur sekvens | AUROC **0,8614**; **0,7723** GC-matchat | `exklusivitet_resultat.md`, `gc_kontroll_resultat.md` |
| Exklusiviteten är förklarlig, inte en svart låda | distal 29 kb mot 1,7 kb; CpG 0,21 mot 0,35 | `exklusivitet_motiv_resultat.md` |
| En 300 bp-kärna går att poängsätta | fast neutral flank, ρ = **0,8219** | `inbaddning_resultat.md` |

### Inte löst — och därför inte screenat

Detta avsnitt är specifikationens viktigaste. Allt nedan är utanför vad kandidatlistan kan
uttala sig om, och ska stå i varje rapport som listan ingår i.

1. **Skadad vuxen stödjecell finns inte som kanal.** Modellens SC-kanal är **P1SC** — neonatal,
   oskadad. `P21cSC` finns, men som moget *oskadat* kokleärt tillstånd. Det betyder att
   aktivitetsarmen extrapolerar över **både ålder och skadetillstånd**. Det är projektets
   största enskilda datagap (`experiment_som_saknas.md`), och det går inte att kringgå med
   analys.
2. ***Stria vascularis* screenas inte alls.** Regel 11 kräver nolltolerans där. Vi har ingen
   mätning. Kandidaterna är därmed otestade mot ett av de två kraven i designlogiken.
3. **Själva avstängningsmekanismen är inte belagd.** Mognadsaxelns premiss — att klass
   2-enhancers stängs ned mätbart vid mognad — föll i **fem** tester, tre märken och två
   dataset (`mognadsaxel_syntes.md`). GFI1-sätet (`MA0038.3`) byggs in som en
   litteraturbaserad hypotes och poängsätts **enbart som motivförekomst**, aldrig som en
   verifierad nedstängning. Namnet "självavstängande" beskriver avsikten, inte ett mätt
   resultat.
4. **Ingen funktionell aktivitet mäts.** Oraklet predikterar tillgänglighet och
   celltypsselektivitet, inte transkriptionell output. Ingen MPRA finns.
5. **Ingen konstruktkontext.** Modellen har aldrig sett minimal promotor, ITR eller WPRE.
6. **mm10 enbart.** Human översättning är AP2 och är inte gjord (regel 1).

**Kandidaterna är in-silico-hypoteser för våtlabb. De är inte validerade konstrukt.**

---

## 2. Poängsättningen — låst, inte vald i efterhand

Från `inbaddning_resultat.md` (commit `53ab98d`), ordagrant bindande:

1. **Fast neutral flank.** Samma chr19-flank för varje kandidat, stängd i samtliga tolv
   GSE150010-mätningar. Kärnan centreras i 1 000 bp.
2. **Kandidater rangordnas mot varandra**, aldrig mot genomiska fullängdsvärden.
3. **Trösklar sätts på kandidatfördelningen**, inte på tal lånade från genomiska mätningar.

**Preciserande tillägg, som punkt 2 kräver:** jämförelsemängden är **naturliga klass 2-lika
kärnor poängsatta på exakt samma sätt** — centrala 300 bp, samma flank, samma checkpoint.
Det är samma skala, och därmed en tillåten referens. Deras fullängdsvärden är det inte.

Magnituden komprimeras: Eh5 ger +1,855 vid 300 bp mot +3,448 i fullängd. En kandidat med +1,9
är inte "sämre än Eh5".

### Referensmängden beräknas före generering

`scripts/designref.py` beräknar, i **en** körning utan någon kandidat inblandad, fördelningen
för samtliga arm-mått över de naturliga klass 2-lika kärnorna i
`data/processed/klass2_lika_toppar.bed` (4 378 toppar, sha256 `d2c845d1c06112f5…`, verifierad
2026-11-30 — se avsnitt 2.1), på **chr6/chr18**: **463 toppar**, modellens undanhållna
kromosomer. Fördelningen skrivs till `data/processed/designref.json` (som filtret läser;
`data/` committas aldrig, regel 10) **och** till en tidsstämplad kopia i `results/`, som
committas. Det är den kopian som utgör beviset för att trösklarna låg fast innan någon
kandidat fanns.

**Varför de undanhållna kromosomerna, trots att de ger n = 463.** Referensen är det golv
kandidaterna ska slå. Hade golvet beräknats på träningskromosomer vore det modellens egna
memorerade värden, och varje kandidat hade jämförts mot en uppblåst referens. Priset är ett
tunnare n.

**Och därför en känslighetskontroll, förregistrerad här:** samtliga trösklar beräknas *även*
genomtäckande (n = 4 378) och båda redovisas. **Om ett kriteriums utfall skiljer sig mellan de
två referenserna flaggas det per kandidat och kandidaten räknas inte som godkänd.** Skälet är
konkret: en kromosomrestriktion som inte var förregistrerad gjorde representationsmåttet
instabilt (arm A varierade +0,091 till −0,098 över fyra konfigurationer, `representationstest`),
och det testet drogs tillbaka. Samma restriktion är motiverad här men lika tunn, och ska därför
kontrolleras i stället för förutsättas.

Trösklarna nedan anges som **percentiler av den mängden** och är därmed låsta nu, innan de
numeriska värdena finns. Det är avsiktligt: en percentil kan inte justeras i efterhand utan
att diffen visar det.

### 2.1 Rättelse: peakmängdens sha256

Tre tidigare dokument (`replikering_h3k4me1_resultat.md`, `dmr_anrikning_prereg.md`,
`experiment_som_saknas.md`) anger sha256 `d2d0036444b77568…`. Det är hashen för en **äldre
version** av filen, från replikeringskörningen 2026-11-24 00:26. Filen genererades om samma
dag 10:43 och har sedan dess `d2c845d1c06112f5…`, vilket samtliga senare resultat-JSON:er
bekräftar. Kontrollerad direkt mot filen 2026-11-30. De tidigare dokumenten beskriver körningar
som faktiskt använde den version de citerar och rättas inte i efterhand; denna specifikation
använder den verifierade nuvarande hashen.

---

## 3. Armarna

Alla mått beräknas på kandidatens centrala kärna i fast neutral flank, med
**`results/planb/model_best.pt`** — `POPS = [P1SC, P1HC, P21cSC, P21uSC]` — och
exklusivitetsklassificeraren i `results/exklusivitet/model_best.pt`.

> **Rättelse 2026-11-30, före första referenskörningen.** Första versionen av detta avsnitt
> kallade `results/planb/model_best.pt` för "sexkanalsmodellen" och listade sex populationer.
> Det är fel: sexkanalsmodellen ligger i `results/planb_v2/model_best.pt`, och den sökväg som
> stod här är **fyrakanalsmodellen**.
>
> **Fyrakanalsmodellen är och förblir den som används**, och felet var i beskrivningen, inte i
> valet. Skälen, nu uttalade:
> 1. Hela inbäddningsvalideringen (ρ = 0,8219, polariteten vid de fyra elementen) mättes på
>    **den** checkpointen. Att poängsätta med en annan vore att använda en omätt mätare.
> 2. Den innehåller samtliga kanaler någon arm behöver: A1 kräver P1SC och P1HC, A5 kräver
>    P21uSC.
> 3. Ingen arm använder hjärnkanalerna. CNS-armen går genom exklusivitetsklassificeraren,
>    eftersom C3 föll — vilket avsnitt 6 redan slog fast.
>
> Att felet hittades genom att kontrollera `POPS` i källkoden före körning, och inte genom att
> en siffra såg märklig ut efteråt, är skälet att regel 6 finns.

| arm | mått | vad den prövar |
|---|---|---|
| **A1 aktivitet/selektivitet** | `log2(P1SC/P1HC)` | öppen i stödjecell, inte i hårcell |
| **A2 SOX-beroende** | ΔSOX = poäng − poäng efter ablation av SOX2-säten | hänger prediktionen på SC-grammatik? |
| **A3 CNS-exklusivitet** | exklusivitetsklassificerarens poäng | CNS-tystnad, GC-kontrollerat |
| **A4 GC-korridor** | GC-halt | stänger genvägen i A3 |
| **A5 utrikulär off-target** | predikterad `P21uSC` | annat sensoriskt organ, samma celltyp |
| **A6 GFI1-säte** | antal träffar `MA0038.3` över tröskel | hypotesen om avstängning, rapporterad |

### A5 är en arm vi inte visste att vi hade

`P21uSC` är **utriculus**, inte ett andra moget kokleärt stadium. Verifierat mot GEO:s
`Sample_source_name` 2026-11-30 efter åtta dagar med fel etikett (commit `95a660b`).

Det gör kanalen till det **närmaste negativ projektet har**: samma celltyp, samma markör
(Lfng-GFP), samma ålder, annat organ. Hel framhjärna är ett avlägset negativ i jämförelse. En
kandidat som är aktiv i utrikulär stödjecell är en vestibulär biverkningsrisk — och den risken
hade inte funnits i specifikationen om förkortningen inte kontrollerats.

### Negativa kontrollarmar (regel 2, obligatoriska)

| kontroll | konstruktion |
|---|---|
| **K-blandad** | varje kandidat dinukleotidblandad, körd genom hela filtret |
| **K-slump** | 300 bp slumpsekvens vid kandidaternas median-GC, lika många som kandidaterna |
| **K-naturlig** | naturliga klass 2-lika kärnor, samma filter — golvet att slå |

Ingen siffra i topplistan rapporteras utan alla tre.

---

## 4. Kriterier

Varje kriterium bär ett konkret misslyckandescenario (regel 13) och ett biologiskt skäl.

### D0 — poängsättningen är intakt vid körningen

Eh5 och Eh7 ska ge **positiv**, Eh1 och Eh3 **negativ** `log2(P1SC/P1HC)` på sina centrala
300 bp i den flank som används.

*Detta kriterium misslyckas om* checkpointen, flanken eller `one_hot` har ändrats mellan
`53ab98d` och genereringskörningen så att polariteten kastas om — och hela topplistan då är
rangordnad av en annan mätare än den som validerades. **Regressionskontroll, körs först, avbryter
vid fel.** Biologiskt skäl: dessa fyra element har oberoende uppmätt polaritet (H3K27ac
+3,55/+4,14 mot −4,09/−8,84; ATOH1 CUT&RUN bundet mot noll).

### D1 — SC-selektivitet över naturligt golv

Kandidatens `log2(P1SC/P1HC)` ska överstiga **medianen** för K-naturlig.

*Detta kriterium misslyckas om* kandidaterna hamnar under naturliga enhancers vi redan kan
hitta i genomet. Då har designen inget att tillföra: då är rätt rekommendation till våtlabb att
klona Eh5, inte en syntetisk sekvens. Biologiskt skäl: SC-selektivitet är hela
transdifferentieringslogiken — en enhancer som också är aktiv i hårcell ger ingen riktning.

### D2 — SOX-beroende, inte oförklarad höjd poäng

Kandidatens ΔSOX ska ligga över **25:e percentilen** av K-naturligs ΔSOX.

*Detta kriterium misslyckas om* kandidater når hög A1-poäng utan att prediktionen hänger på
SOX-säten. Då kommer poängen från något modellen läser men vi inte kan namnge — sannolikt
komposition — och kandidaten är omöjlig att felsöka eller försvara i ett labb. En hög poäng av
okänt skäl är inte ett fynd. Biologiskt skäl: SOX2 är stödjecellens masterfaktor och uttrycks i
vuxen SC; ΔSOX är 3,8× större i klass 2-lika toppar än i matchad bakgrund.

### D3 — CNS-exklusivitet vid matchad GC

Kandidatens exklusivitetspoäng ska överstiga **medianen** bland de K-naturliga kärnor vars
GC-halt ligger inom **±0,02** av kandidatens.

**Förregistrerad regel när grannmängden blir tunn:** får en kandidat färre än **50**
GC-grannar i chr6/chr18-referensen, utvärderas dess D3 mot den **genomtäckande**
GC-matchade mängden i stället, och valet loggas per kandidat. Regeln är deterministisk och
fastlagd i förväg just för att den annars hade blivit ett reglage att vrida på efter utfallet.

*Detta kriterium misslyckas om* kandidaterna vinner exklusivitetspoäng genom att sänka
GC-halten. Det är en **mätt**, inte misstänkt, genväg: GC förklarar 0,089 av exklusivitetens
AUROC (0,8614 omatchat mot 0,7723 GC-matchat), och GC-halt ensam ger informationsinnehåll
0,2832. En optimerare som får poäng för exklusivitet kan nå dit utan att sekvensen blir
CNS-tyst i en cell. Biologiskt skäl: promiskuösa starka regioner är promotornära (1,7 kb) och
CpG-rika; exklusiva är distala (29 kb) och CpG-fattiga. Kravet tvingar fram det senare utan att
tillåta ren bassammansättning som genväg.

### D4 — GC inom naturlig korridor

Kandidatens GC-halt ska ligga inom **interkvartilavståndet** för K-naturlig.

*Detta kriterium misslyckas om* en optimerare driver mot extrem AT-rikedom för att maximera D3
och hamnar utanför den komposition någon uppmätt enhancer har. D3 ensamt stänger genvägen
*relativt*; D4 stänger den *absolut*. Biologiskt skäl: extremt AT-rika 300 bp fragment är inte
funktionella enhancers i något uppmätt dataset, och AAV-packning och syntes blir dessutom
opålitliga.

### D5 — inte sämre än naturligt i utriculus

Kandidatens predikterade `P21uSC` ska **inte** överstiga **75:e percentilen** för K-naturlig.

*Detta kriterium misslyckas om* kandidaterna får hög kokleär SC-poäng genom att bli generiskt
"stödjecellsöppna" — alltså öppna i utrikulär SC också. Då är vinsten i A1 inte kokleär
specificitet utan celltypsgenerisk öppenhet, och konstruktet skulle slå på i vestibularapparaten.
Biologiskt skäl: utrikulär stödjecell delar celltyp och markör med målcellen men sitter i ett
organ där transdifferentiering ger balansstörning, inte hörsel. Tröskeln är "inte sämre än de
naturliga enhancers litteraturen pekar på" — ett strängare krav vore en gissning, eftersom vi
inte har mätt vad klass 2-enhancers gör i utriculus.

### D6 — filtret är selektivt (kontrollkriterium)

K-blandads och K-slumps andel som passerar D1–D5 ska vara **< 1/10** av kandidaternas andel.

*Detta kriterium misslyckas om* slumpsekvenser passerar i samma takt som designade. Då mäter
filtret inte innehåll utan något trivialt, och topplistan är brus med rangordning. Detta är det
kriterium som avgör om listan är värd att skicka vidare — och det kan bara falla, aldrig
bekräfta: att det passerar visar att filtret diskriminerar, inte att kandidaterna fungerar.

### D7 — GFI1-sätet rapporteras, grindar inte

Antal GFI1-träffar rapporteras per kandidat. **Ingen tröskel.**

*Detta kriterium kan inte misslyckas, och det är skälet att det inte är en grind:* vi har ingen
mätning som kopplar GFI1-sätesantal till nedstängning i hårcell. Mognadsaxelns premiss föll i
fem tester. Att grinda på ett obelagt motivkrav vore att bygga in projektets svagaste hypotes
som ett hårt filter — och sedan rapportera kandidater som "självavstängande" på egen auktoritet.
Det rapporteras, så att våtlabbet kan välja att testa med och utan.

---

## 5. Go / No-Go

**Go:** D0 passerar, **≥ 20** kandidater passerar D1–D5, och D6 passerar. Då finns en topplista
på 20–50 hypoteser (regel 11) att rapportera, med alla armar och alla kontroller per kandidat.

**Delvis:** D0 och D6 passerar men färre än 20 kandidater kvalificerar. Då rapporteras de som
finns, med antalet explicit, och **utan** att sökrymden utökas eller trösklar sänks i samma
körning. Att ändra generering efter ett utfall är ett nytt test och kräver en ny förregistrering.

**No-Go:** D6 faller → filtret är inte selektivt och **ingen lista rapporteras**. Eller D0
faller → poängsättaren är inte den validerade, och inget värde i körningen är tolkbart.

Inga trösklar justeras efter körning. Percentilerna i avsnitt 4 är de slutliga.

---

## 6. Vad jag redan vet

De tabellerade måtten i avsnitt 1, från sex förregistrerade körningar. Jag har **inte** beräknat
referensfördelningen i avsnitt 2, och jag har **inte** genererat eller poängsatt en enda
kandidatsekvens. Inget av trösklarnas numeriska värden är känt när detta committas.

Jag vet att C3 föll (`hjarnkanal_resultat.md`): regressionsmodellen placerade Eh5 och Eh7 på
65,8:e och 75,9:e percentilen i predikterad hjärntillgänglighet trots uppmätt **exakt noll**.
Därför går CNS-armen i denna specifikation genom exklusivitetsklassificeraren (A3), **inte**
genom hjärnkanalens regressionsvärden. Det är samma fråga ställd på ett sätt som visat sig
fungera, inte ett kringgående av ett negativt utfall — och D3:s krav på matchad GC finns just
för att det sättet har en mätt svaghet.

## 7. Vad specifikationen inte avgör

Avsnitt 1.2 i sin helhet. Kort: en kandidat som passerar D1–D6 är en sekvens som en modell,
validerad på neonatala sorterade kokleaceller, bedömer som SC-selektiv, SOX-beroende, distal i
karaktär och CNS-exklusiv — utan att skadad vuxen stödjecell, *stria vascularis*, avstängning i
hårcell, transkriptionell aktivitet eller vektorkontext någonsin har mätts.

Det är en hypotes värd att testa i våtlabb. Det är inte ett läkemedel, och listan ska inte
beskrivas som en lösning.

---

## 8. Tillägg 2026-11-30: D2 blir D2′

**Skrivet efter referenskörningen, före varje genererad kandidat.** Ingen kandidatsekvens
existerar, och ingen har poängsatts. `scripts/designref.py` rör enbart naturliga enhancers.

### Vad referenskörningen visade

D2 krävde ΔSOX över **25:e percentilen** av de naturliga kärnornas ΔSOX. Den percentilen är
**0,000** — och så är medianen och 75:e percentilen också.

Skälet är nollinflation, inte frånvaro av signal: **24,0 %** av 300 bp-kärnorna har en
SOX2-träff vid 80 % av maxpoäng. För de övriga 76,0 % är ablation per definition en
nolloperation, och ΔSOX blir exakt noll. En percentil av en fördelning som till tre fjärdedelar
består av nollor bär ingen information om magnitud.

Kontrollerat mot rådatan innan slutsatsen fick stå (regel 12): träffandelen är 47,6 % vid 65 %
av maxpoäng och 27,2 % vid 80 % (500 slumpade kärnor), mot 75,8 % respektive 47,6 % över hela
1 000 bp-fönstret.
Nollorna är alltså verkliga — en kort kärna hinner inte innehålla ett säte lika ofta — och inte
en för strängt satt tröskel.

**Det här är åttonde gången i projektet ett förregistrerat kriterium visar sig mäta fel sak, och
andra gången felet är nollinflation.** M1 i `exklusivitet_motiv_resultat.md` föll på exakt
detta: ett mediantest på en räknevariabel där båda medianerna var noll.

### D2′ — SOX-beroende, mätt på de kärnor där det går att mäta

En kandidat ska

1. ha **minst en** SOX2-träff (`MA0143.5`, 80 % av maxpoäng) i sin kärna, och
2. ha ΔSOX över **medianen bland de naturliga kärnor som har minst en träff** — **+0,868**
   (undanhållen referens, n = 102; genomtäckande +0,892, n = 1 051).

ΔSOX medelvärdesbildas över **fem oberoende ablationsutfyllnader** per kärna. Med en enda
dragning flyttade sig den betingade medianen mellan +0,797 och +0,876 bara för att
rng-tillståndet bytte — 9 % Monte-Carlo-brus på ett tal som ska vara en tröskel. Spridningen
mellan dragningar är 0,0724 per kärna, så fem dragningar ger ≈ 0,032 på medelvärdet.
Upptäckt och åtgärdat före generering.

*Detta kriterium misslyckas om* kandidater når hög A1-poäng utan att prediktionen hänger på
SOX-säten — oförändrat från D2. Biologiskt skäl oförändrat.

Villkor 1 är inget nytt krav, utan det som gör villkor 2 definierat: utan en träff finns inget
ΔSOX att jämföra. Att skriva det som två led i stället för ett döljer inte att det är strängare
än "över p25 av allt" — det är det, och det är avsiktligt.

### Varför detta inte är att flytta målstolpen

Det avgörande är tidsordningen, och den är kontrollerbar i git: referenskörningen poängsätter
**enbart naturliga enhancers**, och dess utdata (`data/processed/designref.json`) innehåller
inte en enda kandidat. Att upptäcka att en percentil är degenererad innan de kandidater
percentilen ska döma har skapats är precis vad regel 13 kräver — kriteriet var ritat på fel
ställe, inte flyttat efteråt.

Hade detta upptäckts efter generering vore läget ett annat, och då hade D2 stått kvar som
misslyckat, så som M1 gör.

### D7 kvarstår utan tröskel — nu med en mätning bakom

GFI1-säten (`MA0038.3`) finns i **0,7 %** av de naturliga klass 2-kärnorna vid 80 % av
maxpoäng, och i **2,4 %** vid den tillåtande tröskeln 65 %. Kontrollerat över fem trösklar;
det är ingen artefakt.

Motivet som hela självavstängningstanken bygger på förekommer alltså praktiskt taget inte i de
naturliga enhancers vi försöker efterlikna. En kandidat med ett inlagt GFI1-säte har därmed
**ingen naturlig jämförelsefördelning alls** — vilket är det slutgiltiga skälet att D7 inte får
grinda. Det rapporteras som antal, utan referens, och utan påstående om funktion.

---

## 9. Tillägg 2026-11-30: D8 — kandidaten ska ligga inom den naturliga fördelningen

**Skrivet efter generatorns torrkörning, före den riktiga körningen.** Torrkörningen var en
buggjakt på åtta startpunkter och tjugo steg (regel 10). Ingen kandidat ur den rapporteras, och
inget tal ur den används.

### Vad torrkörningen visade

Den giriga klättringen drev A1 till **+10,6** på tjugo steg. Jämför de naturliga klass 2-kärnorna:

| | undanhållen | genomtäckande |
|---|---|---|
| median | +1,691 | +1,807 |
| p75 | +3,025 | +3,089 |
| **p95** | **+5,062** | +5,197 |
| p99 | +6,823 | +7,934 |
| **max** | **+9,560** | +10,408 |

**+10,6 överstiger den högsta poängen någon naturlig klass 2-kärna har.** D1 var formulerat som
ett golv utan tak, och en girig sökning mot ett obegränsat mål hamnar med nödvändighet i
modellens extrapolationsområde — där ingen av dess valideringar gjordes. AUROC 0,9594,
ρ = +0,459 externt och ΔSOX +0,2572 mättes alla *inom* den naturliga fördelningen.

Ett obegränsat mål gör dessutom D1 meningslöst: varje kandidat passerar ett golv på +1,691 med
sexfaldig marginal, och topplistan rangordnas då efter hur långt ut ur distributionen varje
sekvens kom.

### D8 — tak vid naturlig p95

Kandidatens A1 ska vara **≤ +5,062** (undanhållen referens; genomtäckande +5,197).

*Detta kriterium misslyckas om* en kandidat vinner genom att lämna det område där oraklet är
mätt — en sekvens vid A1 +10,6 mot en naturlig maxpoäng på +9,56 är inte en starkare enhancer,
den är en artefakt som utnyttjar en modell utanför dess giltighet. Taket är satt vid p95 och inte
vid maximum, eftersom 5 % av verkliga klass 2-kärnor ligger över det: tröskeln är nåbar av
biologi, inte av extrapolation.

Biologiskt skäl: `log2(P1SC/P1HC)` är en kvot mellan två uppmätta tillgänglighetsnivåer. Värden
långt över vad någon uppmätt enhancer når motsvarar ingen observerad kromatinstruktur — de
motsvarar att modellens aktiveringar drivits dit ingen träningsdata finns.

### Följd för generatorns målfunktion

Målfunktionen får en straffterm över p95 med samma vikt som utriculus-armen (se
`generator_prereg.md` avsnitt 3.1). Sökningen ska klättra **till toppen av det naturliga
intervallet**, inte förbi det.

**Detta är en skärpning, inte en lättnad.** Antalet kandidater som kan passera minskar.

---

## 10. Tillägg 2026-11-30: D9 och D10 — kandidaten ska se ut som en enhancer

**Skrivet efter den första riktiga generatorkörningen** (`docs/ap3_generering_resultat.md`,
commit `66cb1fe`), **före den andra.** Den första körningen är rapporterad i sin helhet med sitt
förregistrerade utfall (GO, 173 godkända) och sin diskvalificerande diagnos. Ingen tröskel i
D1–D8 ändras här; D9 och D10 **läggs till**, vilket gör kravet strängare.

### Vad den första körningen visade

| | kandidater | naturliga klass 2-kärnor |
|---|---|---|
| SOX2-säten, median | **5** | 0 |
| SOX2-säten, max | **13** | **3** |
| motivtäckning (8 faktorer) | ≥ 0,12 | median 0,020, p99 **0,081** |
| längsta inre upprepning | — | median 8 bp, p99 **28 bp** |

D8 satte ett tak på **poängen**. Kandidaterna höll sig under det — och nådde dit genom att
stapla fem till tretton kopior av SOX2-konsensus, vilket ingen uppmätt klass 2-enhancer gör.
**Ett tak på utfallet hindrar inte en modell från att nås via en väg ingen biologi tar.**

Delta-slump-kontrollen (`scripts/dsox_kontroll.py`) visade samtidigt att beroendet *per säte* är
naturlikt: kvoten ΔSOX/Δ-slump är 4,1× för kandidater och 4,2× för naturliga. Problemet är
alltså inte att mätningen är falsk, utan att kandidaterna ligger utanför den naturliga
fördelningen i **sekvensens form**. D1–D8 mäter bara modellens utfall.

### D9 — inom naturlig sekvensform

Tre delkrav, alla mätta på kandidatens 300 bp-kärna.

**D9a — motivkopietal.** Antal SOX2-säten (`MA0143.5`, 80 % av maxpoäng) ska vara **1–3**.
Övre gränsen är det **största antal som observerats i någon av 4 378 naturliga klass 2-kärnor**.

*Detta kriterium misslyckas om* en kandidat behöver fler kopior än någon naturlig enhancer har
för att nå D1 och D2′. Då är designen beroende av en konstruktion biologin inte uppvisar, och
modellen extrapolerar i grammatik även när dess poäng ligger inom intervallet. Biologiskt skäl:
enhancerstyrka är inte linjär i antal bindningsställen — den beror på avstånd, fasning och
samverkan mellan olika faktorer. En stapel identiska säten är den konstruktion som är mest
sannolik att en modell överskattar och minst sannolik att bete sig som förutsagt i en cell.

**D9b — motivtäckning.** Andelen baser täckta av någon konsensusträff bland projektets åtta
faktorer (ATOH1, GFI1, HES1, HEY1, IKZF2, POU4F3, SOX2, TBX2) ska vara **≤ 0,0813**
(undanhållen p99; genomtäckande 0,0833).

*Detta kriterium misslyckas om* sökningen kringgår D9a genom att stapla ett **annat** motiv i
stället. D9a stänger en dörr; D9b stänger rummet. Biologiskt skäl: naturliga klass 2-kärnor har
2,0 % täckning i median och 43 % av dem har ingen konsensusträff alls — en enhancer är mestadels
icke-konsensus.

**D9c — inre upprepning.** Längsta delsträng som förekommer minst två gånger i kärnan ska vara
**≤ 28 bp** (undanhållen p99; genomtäckande 30 bp).

*Detta kriterium misslyckas om* sökningen staplar en upprepning som inte är något känt motiv —
alltså utnyttjar modellen med ett mönster våra åtta matriser inte ser. Biologiskt skäl: långa
exakta interna upprepningar är ovanliga i uppmätta enhancers (median 8 bp) och är dessutom
praktiskt problematiska: de rekombinerar i AAV-produktion.

**Varför p99 och inte p95 för D9b och D9c.** Vid p95 skiljer sig de två referenserna märkbart
(täckning 0,053 mot 0,060; upprepning 14 mot 15 bp), och kriteriet blir en knivsegg där
flaggregeln utlöses på nästan varje kandidat — så som D8 gjorde, med 181 flaggade av 400. Vid p99
ligger referenserna inom 2 % av varandra. Dessutom skulle p95-täckning (0,053) vara
*inkonsistent* med D9a: tre tillåtna SOX-säten är 21 av 300 baser, alltså 0,070.

### D10 — taket som hård gräns, inte som straff

A1-taket (D8), GC-korridoren (D4) och D9a–c gäller som **hårda villkor under sökningen**: en
variant som bryter mot något av dem förkastas, i stället för att straffas.

*Detta kriterium misslyckas om* en straffterm visar sig räcka — alltså om nästan alla varianter
ändå hamnar innanför. Första körningen avgjorde den frågan: **186 av 400 låg över A1-taket** när
det var ett straff med vikt 2. Det höll sökningen *nära* gränsen, inte innanför.

Följden för målfunktionen beskrivs i `generator_prereg.md` avsnitt 3.2. Kort: när A1 är hårt
begränsat är ytterligare A1 värdelöst, och sökningen ska i stället maximera
exklusivitetsmarginalen. I första körningen var A1 mättat vid taket med sd 0,0004 över alla 400
kandidater — måttet bar ingen information, och rangordningen vilade på en marginal som spände
0,05 enheter.

### Go / No-Go, oförändrat i form

Go kräver fortfarande D0, ≥ 20 godkända kandidater och D6. **Kraven är nu strängare, så ett
sämre utfall är det förväntade.** Faller antalet under 20 rapporteras det, och sökrymden utökas
inte i samma körning.

**Det troliga utfallet ska sägas i förväg:** D2′ kräver ΔSOX > +0,868 med **högst tre** säten,
medan de naturliga kärnor som har 1–3 säten har just +0,868 som betingad median. Ungefär hälften
av verkliga klass 2-enhancers skulle alltså falla på D2′ under D9a:s tak. Att kandidaterna klarar
det är inte självklart, och ett No-Go här är ett giltigt resultat om den syntetiska designen inte
kan göra bättre än biologin inom biologins egen formbegränsning.

---

## 11. Tillägg 2026-11-30: kanonisk poängsättning, D11 marginalkrav, ΔSOX per sekvens

**Skrivet efter att U3 fällde urvalet** (`docs/urval_resultat.md`, commit `d28521b`),
**före någon ny körning.** Ingen tröskel i D1–D10 ändras. D11 läggs till, och två
mätdefinitioner skärps. Allt tre gör kraven strängare.

### Vad U3 visade

Modellen är deterministisk per enhet och batchindelning, men **inte oberoende av batchen** —
cuDNN väljer algoritm efter tensorns form. A1:s spridning över cuda/cpu × batch 8/64/256/512:
median 3,0 · 10⁻³, p95 6,6 · 10⁻³, max **1,1 · 10⁻²**.

D8:s tak är +5,062 261 och kandidaternas marginal till det är median 4,97 · 10⁻³.

| | andel av de 290 godkända |
|---|---|
| marginal mindre än kandidatens **egen** spridning | **39,3 %** (114) |
| marginal mindre än den **värsta uppmätta** spridningen | **80,0 %** (232) |

För dem avgörs D8 av vilken enhet och batchstorlek som råkade poängsätta dem.

### 11.1 Kanonisk poängsättning

Enhet och batchstorlek låses, skrivs in i `reference_lock.json` och verifieras vid varje
körning. En körning med annan enhet eller batchstorlek **avbryts**.

*Detta kriterium misslyckas om* ett resultat beror på var det kördes. Då är ingen siffra i
projektet jämförbar mellan två körningar, och reproducerbarhetskontrollen jag gjort tidigare
samma dag var ett sammanträffande snarare än ett bevis — den använde råkade samma konfiguration.

### 11.2 D11 — marginalkrav

Ett tröskelutfall räknas **bara** när värdet ligger minst **δ** från tröskeln. Kandidater inom
±δ rapporteras som **obestämda** — varken godkända eller underkända.

δ mäts av `scripts/matprecision.py` som den **största** spridningen per arm över cuda/cpu ×
batch 8/64/256/512, och mäts på de **naturliga referenskärnorna**, aldrig på kandidater. Skälet
är att δ annars kunde väljas efter hur kandidaterna råkade falla ut. δ committas i låset.

*Detta kriterium misslyckas om* δ visar sig vara så stort att nästan alla kandidater blir
obestämda. Då är modellens mätprecision otillräcklig för de trösklar vi satt, och slutsatsen är
att **modellen inte kan avgöra frågan** — inte att trösklarna ska flyttas. Det vore ett giltigt
No-Go.

Biologiskt skäl: en enhancer vars klassning växlar med beräkningsmiljön är inte en biologisk
observation. Ett tak på aktiviteten finns för att hindra extrapolation; ett tak som bara träffas
inom mätbruset hindrar ingenting.

### 11.3 ΔSOX blir en egenskap hos sekvensen

Ablationsutfyllnaderna sås från **sekvensens egen sha256** i stället för ur en delad slumpström.
ΔSOX blir då oberoende av listans ordning och storlek.

*Detta kriterium misslyckas om* ΔSOX efter ändringen fortfarande skiljer sig mellan en körning
på 400 och en på 30 kandidater. Då sitter ordningsberoendet någon annanstans än i slumpströmmen,
och D2′ kan inte användas.

**Detta ändrar ΔSOX-värdena, och därmed A2′:s betingade median — alltså D2′:s tröskel.** Låset
ska därför uppdateras medvetet med `--update-lock`, och den nya tröskeln rapporteras. Det är en
*omdefinition av måttet*, inte en justering av en tröskel efter ett utfall: den gamla
definitionen gav olika tal för samma sekvens beroende på vilken lista den stod i, och var därför
inte en definition.

### 11.4 Följd för generatorn

Målfunktionen ska sikta **innanför** A1-taket med minst δ marginal, inte mot taket. Se
`generator_prereg.md` avsnitt 3.3.

**Det väntade utfallet ska sägas i förväg:** 80 % av de nuvarande kandidaterna ligger inom δ från
taket. Ett marginalkrav kommer därför att göra de flesta av dem obestämda, och den nya sökningen
måste nöja sig med lägre A1. Antalet godkända kommer att falla, troligen kraftigt. Det är priset
för att varje kvarvarande rad betyder något.

---

## 12. Tillägg 2026-11-30: D11′ — marginalen blir 2δ, och δ mäts på hela mängden

**Skrivet efter att δ självt validerats, före nästa körning.** Ingen tröskel i D1–D10 ändras.
D11 skärps.

### Varför D11 inte räckte

Kandidaterna i körning 3 låg **på** det hårda villkoret: marginalen till A1-taket var som
minst exakt δ, och 86,2 % låg inom 2δ. Jag noterade invändningen i
`ap3_generering_v2_resultat.md` och föreslog 2δ. **Innan jag genomförde det prövade jag om δ
självt var välskattat — och det var det inte.**

δ var ett **maxvärde över 400** naturliga kärnor. Ett max växer per konstruktion med
urvalsstorleken. Mätt över samtliga **4 378** kärnor × sex konfigurationer:

| arm | δ (n = 400) | **δ (n = 4 378)** | underskattning | typiskt 400-max |
|---|---|---|---|---|
| A1 | 1,469 · 10⁻² | **2,190 · 10⁻²** | **1,49×** | 1,169 · 10⁻² |
| A3 | 4,559 · 10⁻⁴ | **5,533 · 10⁻⁴** | 1,21× | 4,816 · 10⁻⁴ |
| A5 | 1,520 · 10⁻² | **1,630 · 10⁻²** | 1,07× | 7,689 · 10⁻³ |
| **ΔSOX** | 3,782 · 10⁻³ | **1,155 · 10⁻²** | **3,05×** | 5,245 · 10⁻³ |

Delmängdsanalysen (500 dragningar om 400 ur den fulla spridningsfördelningen) visar att ett
*typiskt* 400-urval ger ungefär **halva** det fulla maxet för A1 och ΔSOX, medan p95 av
400-urvalens max träffar det fulla maxet.

**Och den gissning jag var på väg att göra hade varit otillräcklig:**

| arm | 2 × δ(400) | δ(4 378) | räcker? |
|---|---|---|---|
| A1 | 2,938 · 10⁻² | 2,190 · 10⁻² | ja |
| A3 | 9,118 · 10⁻⁴ | 5,533 · 10⁻⁴ | ja |
| A5 | 3,040 · 10⁻² | 1,630 · 10⁻² | ja |
| **ΔSOX** | **7,564 · 10⁻³** | **1,155 · 10⁻²** | **NEJ** |

Att ta 2δ på det gamla δ hade alltså gett en marginal **mindre än den faktiska spridningen** för
ΔSOX. Det är skälet att detta mättes i stället för valdes.

### D11′

1. **δ definieras som maxet över hela den naturliga kärnmängden** (4 378) × sex konfigurationer
   (cuda/cpu × batch 8/64/256/512). Fortfarande aldrig mätt på kandidater.
2. **Marginalkravet är 2δ**, inte δ.

*Detta kriterium misslyckas om* 2δ gör nästan alla kandidater obestämda. Då är modellens
mätprecision otillräcklig för de trösklar vi satt, och slutsatsen är att **modellen inte kan
avgöra frågan** — inte att trösklarna ska flyttas. Det vore ett giltigt No-Go.

Motivet för faktorn 2 är **uppmätt, inte vald**: maxstatistikens egen urvalsspridning är ungefär
en faktor 2 (typiskt 400-urval ger halva det fulla maxet), och min första skattning var fel med
1,07–3,05×. Faktor 2 på det **fulla** maxet täcker ett steg av samma storlek igen. Kandidaternas
fördelning är dessutom inte den naturliga, och den skillnaden är inte mätbar förrän kandidaterna
finns — marginalen ska därför bära mer än en exakt punktskattning.

### Väntad följd

A1-taket i de hårda villkoren blir **+5,0623 − 2 × 2,190 · 10⁻² = +5,0185**, alltså 0,044 lägre än
i körning 3. D2′:s golv blir +0,868 + 2 × 1,155 · 10⁻² = **+0,891**; kandidaternas ΔSOX låg på
median 3,1, så det väntas inte bita. A3 och A5 har marginaler tusenfalt över sina δ.

Antalet godkända kan falla, och **U3′:s tolerans blir samtidigt generösare** eftersom den är
δ — vilket ska sägas rakt ut: körning 3:s uppmätta ΔSOX-avvikelse 3,71 · 10⁻³ låg på 0,98 × δ(400)
men bara 0,32 × δ(4 378). U3′ blir alltså lättare att passera av samma mätning som gör D11
strängare. Det är inte en motsägelse — det är samma tal använt i två riktningar — men det är ett
skäl att inte läsa U3′ som ett starkt bevis.
