# Experimentet som saknas

> **ERSATT 2026-12-02 av [`docs/projektlage_20261202.md`](projektlage_20261202.md).**
> Dokumentet bevaras oförändrat som tidsstämplad förregistrering av kriterierna `K0`–`K4`, som
> står ordagrant. Men dess lägesbeskrivning är åtta dagar gammal och delvis fel: toppmängden
> anges till `4 567` med sha256 `d2d00364…`, medan den faktiska mängden är `4 378` med sha256
> `d2c845d1…` (rättat i `docs/granskning_20261124.md`). Allt som hänt sedan dess — `planb`,
> `orakel_300`:s `NO-GO`, finjusteringens kontrastspecificitet, mognadsmålets replikat-QC och
> `P1`/`P2` — står i ersättaren. Läs den för läget; läs den här för kriterierna.

**Skrivet:** 2026-11-24, efter att alla tre publicerade vägar till en tillgänglighetsmätning vid
mogna stödjeceller visat sig stängda (`docs/mognadsaxel_syntes.md` avsnitt 4).

**Vad detta dokument är:** en specifikation av vilken mätning som skulle avgöra OtoSwitch:s
premiss, varför ingen publicerad mätning gör det, och vilka kriterier som skulle gälla.

**Vad det inte är:** ett labbprotokoll. Jag är bioinformatiker, inte experimentalist. Allt nedan
om celler, antikroppar och sortering bygger på vad publicerade studier **har gjort** och som går
att verifiera i deras metoder — inte på egen labberfarenhet. Varje sådan punkt bär sin källa.
Protokolldetaljer, antikroppsval, djuretik och kostnad måste bedömas av någon som gör detta.

---

## 1. Frågan, så smalt den går att ställa

> Förlorar *Atoh1* klass 2-enhancers sin **aktiva** enhancer-markering (H3K27ac) eller sin
> **tillgänglighet** (ATAC) mellan P1 och P6 i sorterade kokleära stödjeceller — mer än matchade
> kontrollregioner gör?

Allt i projektet hänger på svaret. Är det ja finns ett fönster att återöppna, och klass 2-logiken
är rätt mål för en syntetisk enhancer. Är det nej är premissen fel, och designen ska inte byggas.

---

## 2. Varför ingen publicerad mätning svarar

| vad som finns | varför det inte räcker |
|---|---|
| GSE150010: ATAC vid P1, P21. H3K27ac vid **P1 enbart** | **P6 ATAC deponerades aldrig** — samtliga 81 prover och tre delserier genomgångna. Artikelns egen 82,5 %-mätning kan därför inte reproduceras av någon utifrån det publika materialet |
| GSE224563: sorterade SC vid P1, P8, P21 med H3K4me1, H3K4me3, H3K27me3, WGBS, CUTAC | **Ingen H3K27ac.** Och CUTAC bär ingen reproducerbar signal: replikatkonkordans 0,13–0,17 med **negativ** korrelation i de starkaste binsen |
| GSE224563: scMultiome vid P1, P8, P70 wt + dövad | **Hel koklea, ej sorterad.** 51,9 % Mpz+ (Schwann) vid P8; vid P70 bara 396/754 celler och **0,0 % Atoh1+ eller Pou4f3+** |
| H3K27ac i koklea, hela GEO | **Finns enbart vid P1 eller embryonalt** i sorterade celler. Enda vuxna är hel koklea i ett replikat (GSE303887) |

Sökningen var systematisk: GEO E-utilities över `cochlea`/`organ of Corti`/`inner ear` korsat med
`ATAC` och `H3K27ac`, samtliga mus-serier genomgångna på provnivå. Se
`docs/externa_data_mognadsaxeln.md`.

---

## 3. Det goda beskedet: preparationen är redan demonstrerad

Detta är dokumentets viktigaste punkt, och den gör experimentet mycket smalare än "nytt
labbarbete" låter.

**Nguyen et al. (GSE224563) sorterade stödjeceller vid P1, P8 och P21** och körde CUT&Tag för
H3K4me1, H3K4me3 och H3K27me3, plus CUTAC och WGBS — två replikat per ålder. Sorteringen av
mogna stödjeceller är alltså inte hindret. Den är gjord och publicerad.

**Det som saknas är en antikropp.** Samma preparation, samma åldrar, samma antal replikat — med
**H3K27ac** i stället för eller utöver de märken de körde.

Och Tao et al. (GSE150010) körde H3K27ac CUT&RUN på sorterade P1-stödjeceller, alltså exakt det
märket på exakt den celltypen — bara inte vid P6 eller senare.

Experimentet är därmed: **ta Nguyen-preparationen och kör Tao-märket.** Båda halvorna är
publicerade. Ingen har satt dem ihop.

### Vad jag inte kan bedöma

Om H3K27ac CUT&RUN eller CUT&Tag fungerar på det cellantal som sortering vid P6–P21 ger, vilken
antikropp som är lämplig, och vad det kostar. Det är frågor för någon som gör detta. Jag noterar
bara att båda sakerna var för sig är gjorda på dessa celler.

---

## 4. Specifikationen

### Celler

Sorterade kokleära stödjeceller vid **P1, P6 och P21**. P6 är det kritiska ledet — litteraturen
placerar klass 2-stängningen mellan P1 och P6 (PNAS 2024, huvudtexten, verifierad i vår kopia:
82,5 % av klass 2-lika toppar med log2FC < −0,5 från P1 till P6).

GSE224563 använde P8. Om P6 inte är praktiskt är P8 ett acceptabelt andrahandsval, men då ligger
mätpunkten efter fönstret och det måste stå i tolkningen.

Hårceller vid P1 behövs som celltypskontroll (se kriterium K0).

### Märken

1. **H3K27ac** — primärt. Aktiv enhancer-markering, det led i Tao et al:s tvåstegsmodell som
   ingen mätt efter P1.
2. **ATAC** — om möjligt. Det är artikelns eget mått och det som skulle göra 82,5 %-siffran
   reproducerbar.

H3K4me1 behövs inte: det är mätt i två dataset och ger oförenliga svar (se avsnitt 6).

### Replikat

**Minst tre, hellre fyra.** Varje dataset projektet använt har n = 2 utan IDR, och det står som
en öppen svaghet i `sjalvgranskning.md`. Med tre replikat går IDR att köra; med två går det inte.

Men — och detta är en ärlig korrigering av mitt eget första antagande — **fler replikat är inte
huvudproblemet.** Jag mätte hur mycket effektskattningen skiftar mellan replikat i vårt eget
material: enkelreplikatskattningarna låg på +0,366 och +0,349, alltså 0,017 ifrån varandra.
Mellan **dataset** skiftade samma mått från −0,262 till −0,041. Spridningen mellan labb är
tjugo gånger spridningen mellan replikat.

Slutsatsen: replikat skyddar mot slump, men det som sänkte oss var **metod- och
preparationsberoende**. Därför är nästa punkt viktigare än replikatantalet.

### Kvantifiering — detta är kravet som gör skillnad

**Spara och deponera kontinuerlig täckning (bigWig) och inriktade läsningar, inte bara
toppanrop.**

Det var toppanropen som sänkte oss två gånger:

- DiffBind gick inte att emulera ur `.narrowPeak`: en topp utan anrop i jämförelseprovet får
  värdet 0 i stället för sin faktiska täckning, vilket gav 22 000–28 000 "differentiella" toppar
  nästan oberoende av tröskel, mot artikelns 6 208.
- En binär närvaroregel uteslöt Eh5 och Eh7 — de kanoniska klass 2-enhancerna — därför att ett
  jämförelsereplikat hade ett svagt anrop (signalValue 2,87 mot 37,4).

Ett experiment som deponerar bigWig och BAM gör sin egen mätning reproducerbar av andra. Det är
den enskilt billigaste åtgärden i hela specifikationen, och den kostar diskutrymme, inte
labbarbete.

---

## 5. Regioner — redan fastställda, inget behöver väljas i efterhand

Detta är vad projektet faktiskt har producerat, och det gör experimentet förregistreringsbart
innan en enda cell sorteras.

| mängd | n | fil |
|---|---|---|
| Klass 2-enhancers vid *Atoh1*, mm10 | 2 (Eh5, Eh7) | `data/enhancers.json` |
| Klass 1-enhancers, ATOH1-bundna | 3 (Eh1–Eh3) | samma; Eh4 binder **inte** ATOH1 och hör inte hit |
| Klass 2-lika toppar, genomtäckande | **4 567** | `data/processed/klass2_lika_toppar.bed`, sha256 `d2d0036444b77568…` |
| Avlägsna SC-selektiva kontroller (> 500 kb från S4D-gen) | 21 085 | återskapas deterministiskt |
| SC-identitetsregioner | 5 gener | `data/regions.json`, verifierade mot `ncbiRefSeqCurated` |

Klass 2-lika-mängden är validerad på tre oberoende sätt: Eh5/Eh7 ingår, Eh1/Eh3 utesluts, och
SOX2-motivet är anrikat 35,3 % mot bakgrundens 26,3 % (p = 0,001; artikelns Sox2-konsensus
42,98 %). Dessutom är den SC-anrikad i H3K4me1 i ett oberoende dataset (+0,669).

**Viktigt förbehåll:** mängdens **celltypsselektivitet** är belagd. Dess förmåga att förutsäga
**mognadsbeteende** är det inte — replikeringen föll på just det. Mängden får användas som
regionurval, inte som en prediktor man förväntar sig ett utfall av.

---

## 6. Förregistrerade kriterier

Dessa kan committas innan experimentet körs. Varje kriterium bär sitt misslyckandescenario
(regel 13).

### K0 — celltypskontroll

Klass 2-lika toppar ska ha högre H3K27ac i P1 SC än i P1 HC.

*Misslyckas om* sorteringen inte ger jämförbara celler med tidigare studier. Då är ingenting
annat tolkbart.

**Förväntat utfall är känt och egenmätt** ur GSE150010 (genomnormaliserad H3K27ac, båda
replikaten, våra mm10-koordinater):

| element | klass | P1SC | P1HC | log2(SC/HC) |
|---|---|---|---|---|
| Eh5 | 2 | 1,541 | 0,122 | **+3,55** |
| Eh7 | 2 | 1,331 | 0,066 | **+4,14** |
| Eh1 | 1 | 0,308 | 5,383 | **−4,09** |
| Eh3 | 1 | 0,000 | 4,565 | **−8,84** |

Det gör K0 till en ovanligt stark kontroll: klass 2 ska vara kraftigt SC-specifik och klass 1
kraftigt HC-specifik, med ett spann på över 12 log2-enheter mellan Eh3 och Eh7.

*Not om härkomst:* systerprojektet Flotoswitch anger +5,69 och +6,02 för Eh5/Eh7 och −2,46 /
−6,41 för Eh1/Eh3. **Mönstret och tecknen stämmer exakt, men magnituderna skiljer ~2 log2-enheter
genomgående** — sannolikt en annan normalisering. Siffrorna i tabellen är våra egna, mätta ur
primärdata, och det är de som gäller här. Att de två mätningarna är konsistenta i riktning men
inte i nivå är i sig ett argument för att ange normalisering explicit (avsnitt 7, punkt 1).

### K1 — klass 2 tappar H3K27ac

Median log2(P1SC / P6SC) H3K27ac över de 4 567 klass 2-lika topparna ska vara **> 0**, med
permutationstest p < 0,01.

*Misslyckas om* H3K27ac ligger kvar. Då finns ingen avaktivering att återöppna vid dessa
element, och premissen är fel i sin enklaste form.

### K2 — nedgången är specifik

Medianen ska överstiga kalibermatchad bakgrund (±25 % på P1-nivå, **inte** decilmatchning — se
avsnitt 7) med **≥ 0,5 log2-enheter**, p < 0,01.

*Misslyckas om* matchad bakgrund tappar lika mycket. Då mäter man en generell postnatal
nedstängning av stödjecellens kromatin, inte en riktad avstängning av ett regenerationsprogram.
**Det här är det kriterium som föll två gånger i H3K4me1**, och det är frågans kärna. Gränsen
0,5 är artikelns egen gräns för att kalla en topp "lost".

### K3 — P6-ledet bär effekten

Minst halva nedgången P1 → P21 ska vara klar vid P6.

*Misslyckas om* nedgången sker sent. Då beskriver man en annan process än litteraturen, och
P6-ledet — hela skälet till experimentet — tillför inget.

### K4 — Eh5 och Eh7 enskilt

Båda ska peka samma väg som gruppen.

*Misslyckas om* de kanoniska elementen avviker från de 4 567 "lika" topparna. Då generaliserar
mängden inte dem, och klass 2-logiken gäller inte de element den är uppkallad efter.

### Go / No-Go

- **Go:** K0 och K1 och K2 passerar. Premissen är prövad och håller; AP3-designen har ett mål.
- **Delvis:** K1 passerar men K2 faller → nedgången finns men är inte klass 2-specifik. Samma
  utfall som i H3K4me1, nu i rätt märke, och då är det ett verkligt besked.
- **No-Go:** K1 faller → H3K27ac ligger kvar vid klass 2 under mognaden. Premissen är fel.

---

## 7. Metodkrav som följer av våra egna fel

Dessa är inte allmänna råd. Varje punkt är ett fel vi gjorde och rättade, och de är billiga att
undvika i förväg.

1. **Genomtäckande normalisering, inte per fönster.** Per-fönster-normalisering vände tecknet vid
   Eh5 (−1,00 mot +1,93), eftersom hela *Atoh1*-lokuset tystas 6,8× och normaliseringen dividerar
   bort just det.
2. **Kalibermatchning, inte decilmatchning.** Decilmatchning i fördelningens svans gav en
   bakgrund med median 0,40 mot målens 2,53 — fem gånger svagare regioner.
3. **Verifiera negativa utfall mot rådata** (regel 12). Ett falskt negativt ser ut som ett
   resultat. En `403` från NCBI såg ut som en saknad fil; en dtype-filtrering såg ut som att
   modellen saknade kokleaceller.
4. **Mät replikatkonkordans före förregistrering.** CUTAC-armen var hela skälet att hämta
   GSE224563 och föll på reproducerbarhet. Hade trösklarna låsts först hade en förregistrerad
   analys dött på data som aldrig kunde bära den.
5. **Markörer väljs mot datan, inte ur minnet.** `Myo6`/`Myo7a` gav 1,14× vid P2 och orsakade en
   felaktig tillbakadragning; `Ocm` ger 47,3×. Och `Hes5` är frånvarande i mogna stödjeceller av
   biologiska skäl — det får inte tolkas som att cellerna är fel.
6. **Ange genombygget explicit och verifiera det mot kromosomlängd**, inte mot en etikett.
   mm10 chr1 = 195 471 971; mm39 = 195 154 279.

---

## 8. Vad som inte löses av detta experiment

1. **Human relevans.** Allt ovan är mus. Humant adult kokleärt epigenomiskt facit finns inte, och
   AlphaGenome 2 har noll inneröre-celltyper bland sina 2 799 humana villkor.
2. **Klass 2-mängdens mognadsprediktivitet.** Experimentet prövar regionerna, inte mängden som
   prediktor. Den frågan kräver att K1–K2 först ger ett besked att pröva mot.
3. **Om en syntetisk enhancer fungerar.** Även ett fullt Go säger bara att fönstret finns — inte
   att det går att återöppna med 200–350 bp. Det kräver MPRA eller reporter in vivo, och ligger i
   AP3 bakom en stage-gate som inte är öppnad.

---

## 9. Sammanfattat

Det som saknas är **H3K27ac (och om möjligt ATAC) på sorterade kokleära stödjeceller vid P1, P6
och P21, med ≥ 3 replikat, deponerat som bigWig och BAM.**

Båda halvorna är publicerade var för sig: Nguyen et al. har sorteringen vid P1/P8/P21, Tao et al.
har H3K27ac på sorterade P1-stödjeceller. Ingen har satt dem ihop, och det är därför premissen
efter två dagars analys fortfarande är oprövad.

Regionerna är fastställda och versionshanterade. Kriterierna går att committa i förväg. Den
beräkningsmässiga delen är byggd och testad — den väntar bara på ett mått som finns.

---

## 10. Kriterierna som körbar kod (2026-11-24)

Kriterierna är nu implementerade, testade och delvis körda. Poängen: analysen är byggd
**innan** datan finns, så ingen tröskel kan påverkas av att man sett siffrorna.

| del | fil |
|---|---|
| K0–K4 som rena funktioner | `src/otoswitch/criteria.py` |
| 32 tester mot för hand räknade svar | `tests/test_criteria.py` |
| Körning och utvärderingsbarhet | `scripts/run_experiment_criteria.py` |

Varje kriterium bär sitt misslyckandescenario **i koden**, så en rapport aldrig kan visa
ett utfall utan att samtidigt visa vad kriteriet skulle ha fångat. Ett test kontrollerar
att inget kriterium saknar sitt scenario.

### K0 är körd på verklig data

K0 behöver bara H3K27ac vid P1 SC och P1 HC, som finns. Det är en genomgående validering
av hela kedjan — toppmängd, normalisering, kvoter, kriterielogik:

```
4567 toppar, median log2(P1SC/P1HC) = +0,4878
  Eh5  klass 2   +3,455
  Eh7  klass 2   +3,945
  Eh1  klass 1   −4,009
  Eh3  klass 1   −8,838
PASS  K0_celltypskontroll
Utfall: EJ UTVARDERAT (saknar K1, K2)
```

~~Talen ligger inom 0,2 log2-enheter från den oberoende mätningen. Skillnaden är en
binningsdetalj — två implementationer som möts inom den toleransen är en rimlig
konsistenskontroll.~~

**Rättat 2026-11-24.** Det var inte en binningsdetalj utan en bugg: runnern
återimplementerade `maturity._profile` med annan kantbehandling, och profilfunktionen
mätte dessutom inte hela regionen. Efter rättningen ger runnern **Eh5 +3,551 och
Eh7 +4,140** — identiskt med den fristående mätningen. Att kalla en avvikelse mellan två
implementationer av samma sak för en "konsistenskontroll" var fel; det var två svar på
samma fråga. Se `docs/granskning_20261124.md` fynd 5.

K1–K4 kan inte köras. När H3K27ac vid P6 och P21 finns körs de utan en rad ny kod.

### Två verkliga buggar som testerna hittade

**1. Permutationstestet degenererar på bimodal data.** `permutation_p` på två skarpt
separerade fördelningar gav **p = 0,47 trots en skillnad på 5,0**: slås de ihop hamnar
medianen av varje slumpad halva vid gränsen mellan modera och hoppar mellan dem.

K1 och K2 använder därför **bootstrap-CI** i stället, vilket skattar osäkerheten i den
observerade skillnaden. Varningen står i funktionens docstring och ett test låser fast
degenerationen, så att den inte tystas bort.

*Påverkar detta tidigare resultat?* Nej — kontrollerat. Klass 2-analysens
log2(P1SC/P6SC)-fördelning har **89,5 % unika värden**, vanligaste värdet förekommer i
5,8 % av fallen och kvantilerna är jämna. Den är kontinuerlig, inte bimodal, så
permutationstestet var inte degenererat där. De rapporterade p-värdena står.

**2. Utfallet sa "NO-GO" för ett experiment som aldrig gjorts.** `verdict()` behandlade
ett **saknat** kriterium som ett **fallet**, så en körning med bara K0 rapporterade
"NO-GO (K1 faller)". Det hade kunnat läsas som ett vetenskapligt resultat.

Fixat med uttrycklig precedens: faller K0 → `EJ TOLKBART`; faller K1 → `NO-GO`; saknas
något obligatoriskt → `EJ UTVARDERAT (saknar …)`. De två första gäller även om senare
kriterier inte kördes, eftersom de beskeden är avgörande i sig. Regressionstest tillagt.

Det är den allvarligaste buggen i dagens arbete, och den fanns bara i rapporteringen —
inte i mätningen. **Ett kriterium som inte kunnat köras är inte ett negativt resultat.**
