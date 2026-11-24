# Resultat: replikering av H3K4me1-resultatet i GSE224563

**Förregistrering:** `docs/replikering_h3k4me1_prereg.md`, commit `a982bb0`.
**Körd:** 2026-11-24. **Utfall: DELVIS REPLIKERAT.**

> **Reviderad 2026-11-24 efter kodgranskning.** Den första körningen gav *EJ REPLIKERAT* med
> R1 på p = 0,011 — strax över gränsen 0,01. Granskningen fann två buggar (trunkerad
> regionmätning och asymmetrisk reproducerbarhet, se `docs/granskning_20261124.md`), och med
> rättad kod ligger R1 på **p = 0,0030 → PASS**. Trösklarna i `a982bb0` är oförändrade.
>
> **Riktningen replikerar. Storleken gör det inte:** skillnaden är −0,048 mot originalets
> −0,262, alltså 2,7× under R2-fönstret. R2 och R3 faller fortfarande. Siffrorna nedan är
> från den första körningen; de rättade står i granskningsdokumentets avsnitt 1.

---

## Kort

Den positiva kontrollen passerar — de två dataseternas celltypning stämmer överens. Analysen är
alltså tolkbar, och svaret är nej.

Vid P8, det förregistrerade primärmåttet, är skillnaden **−0,041** mot originalets **−0,262**.
Tecknet stämmer men storleken är en sjättedel, och p = 0,011 når inte den förregistrerade gränsen
0,01. Alla tre replikeringskriterier faller.

Vårt ursprungsresultat är därmed **inte etablerat som en allmän egenskap hos klass 2-lika
toppar.** Det kan vara specifikt för GSE150010.

---

## Utfall mot förregistrering

| kriterium | krav | uppmätt | utfall |
|---|---|---|---|
| **P1** celltypningen överensstämmer | median log2(P1SC/P1HC) > 0 | **+0,669** | **PASS** |
| **R1** riktningen replikerar | skillnad < 0 och p < 0,01 | −0,041, **p = 0,011** | **FAIL** |
| **R2** storleksordningen | \|skillnad\| i [0,131; 0,524] | **0,041** | **FAIL** |
| **R3** genassociationen | skillnad > 0 och p < 0,01 | +0,020, p = 0,088 | **FAIL** |

**Utfall:** R1 faller → **EJ REPLIKERAT**.

---

## Mätvärden

Toppmängden är bevisligen densamma: de låsta villkoren ur `ef05308` gav åter **4 567** toppar,
exporterade till `data/processed/klass2_lika_toppar.bed`, sha256 `d2d0036444b77568…`.

Matchningen höll: klass 2-lika har P1SC-median 10,134, bakgrunden 9,820 — 3 % ifrån, på
GSE224563:s egna nivåer.

| mått | klass 2-lika | matchad bakgrund | skillnad | p |
|---|---|---|---|---|
| log2(P1SC/P8SC) — **primärt** | −0,013 | +0,028 | **−0,041** | 0,011 |
| log2(P1SC/P21SC) — sekundärt | | | **−0,291** | 0,0010 |
| mot avlägsna SC-selektiva (P8) | −0,013 | −0,033 | +0,020 | 0,088 |

---

## Det som är frestande att göra, och som jag inte gör

Vid **P21** är skillnaden **−0,291** med p = 0,0010 — nästan exakt originalets −0,262.

Det vore enkelt att lyfta fram den raden som "replikerat vid en annan ålder". Det vore fel, av
tre skäl:

1. **P8 var förregistrerat som primärmått**, uttryckligen för att det ligger närmast GSE150010:s
   P6 och litteraturens P1→P6-fönster. Att byta primärmått efter att ha sett siffrorna är precis
   det förregistreringen finns för att förhindra.
2. **Åldersmönstret är omvänt mellan dataseten.** I GSE150010 var effekten stark vid P6 (−0,262)
   och borta vid P21c (−0,060). I GSE224563 är den borta vid P8 (−0,041) och stark vid P21
   (−0,291). Det är inte samma fenomen förskjutet i tid — det är motsatta tidsförlopp.
3. **Fyra jämförelser, två tal nära −0,27.** Med fyra åldersjämförelser över två dataset är en
   slumpmässig likhet i storlek inget fynd.

Om det vore en replikering skulle effekten ligga vid samma ålder. Den gör det inte.

---

## Vad detta betyder

**Den positiva kontrollen är viktig och den passerar.** Klass 2-lika toppar — definierade ur
GSE150010:s ATAC — är H3K4me1-anrikade i P1SC mot P1HC i GSE224563 med median +0,669. De två
labben sorterar alltså jämförbara celler, och SC-selektivitet överförs från ATAC till H3K4me1.
Utan det hade ingenting i analysen varit tolkbart.

Det gör utfallet skarpare, inte mildare: det är **inte** ett tekniskt misslyckande. Mängden
beter sig som väntat i det nya datasetet på celltypsaxeln. Det är mognadsaxeln som inte
replikerar.

Två slutsatser:

1. **Vårt ursprungliga fynd står kvar som en observation i GSE150010, inte som en egenskap hos
   klass 2-lika toppar.** ~~Den troligaste förklaringen är nu alternativ 2 i förregistreringen:
   en artefakt av toppanrop, djup eller sortering i just den studien.~~

   **Mätt 2026-11-24** (`docs/representationstest_resultat.md`): toppanropen förklarar bara
   **16 %** av magnitudfallet. Att mäta på narrowPeak i stället för kontinuerlig täckning
   förstorar effekten 1,65×, men för att nå −0,248 hade det krävts 5,2×. Resten — cirka 84 % —
   ligger i labb, protokoll eller åldersskillnaden P6 mot P8, och det går inte att skilja dem
   åt med publicerad data. **Gissningen om toppanrop var alltså mestadels fel**, och förklaringen
   är öppen. Det är samma svaghet som
   `sjalvgranskning.md` redan listar — facit är andras toppanrop utan IDR.
2. **Mognadsaxeln i H3K4me1 är därmed uttömd.** Två dataset, två olika labb, och de ger olika
   svar om när och om klass 2-lika toppar tappar priming. Det finns inget stabilt fynd att
   bygga på.

---

## Konsekvens, enligt förregistreringen

Förregistreringen skrev: *"Faller R1 är klass 2-mängden suspekt och måste omprövas innan den
används igen — scATAC-spåret inkluderat, eftersom det skulle använda samma mängd."*

Det gäller. **scATAC-spåret ska inte köras med denna toppmängd** utan att mängdens giltighet
först prövas på något annat än H3K4me1.

Nyansen: det som faktiskt är prövat och håller är mängdens **celltypsselektivitet** (P1 passerar
i båda dataseten, och SOX2-anrikningen 35,3 % mot 26,3 % i det ursprungliga testet). Det som
inte håller är dess förmåga att förutsäga **mognadsbeteende**. Mängden är alltså användbar som
en SC-selektiv, SOX-anrikad regionmängd — men den har ingen visad koppling till
dekommissionering.

Det är en meningsfull skillnad, och den avgör vad mängden får användas till.

---

## Begränsningar

1. **P8, inte P6.** Den närmaste tillgängliga åldern, men efter det fönster litteraturen pekar
   på. Om klass 2-stängningen sker mellan P1 och P6 och P8 ligger efter, kan P8 missa den — men
   då borde effekten synas som *större*, inte mindre, eftersom nedgången hunnit längre.
2. **Reproducerbarhetstaket.** 0,633–0,684 i GSE224563, jämförbart med vårt (0,629–0,563). Taket
   är inte förklaringen till den uteblivna effekten.
3. **Olika protokoll.** CUT&Tag mot CUT&RUN. Det är replikeringens styrka och samtidigt dess
   svaghet — en protokollskillnad kan dölja en verklig effekt. Men den kan inte förklara att
   åldersmönstret är omvänt.
4. **CUTAC uteslöts** i QC (konkordans 0,13–0,17, negativ i de starkaste binsen), så
   tillgänglighetsaxeln är fortfarande omätt.

## Filer

- `results/replikering_h3k4me1_20261124-002627.json`
- `data/processed/klass2_lika_toppar.bed` (4 567 toppar, sha256 i JSON-rapporten)
- `scripts/replikering_h3k4me1.py`
