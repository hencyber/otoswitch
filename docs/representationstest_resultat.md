# Resultat: representationstestet

**Förregistrering:** `docs/representationstest_prereg.md`, commit `5ef6bdf`.
**Körd:** 2026-11-24. **Utfall: DELFÖRKLARING.**

---

## Kort

Signalrepresentationen förstorar effekten, men förklarar bara **16 %** av gapet.

| arm | klass 2 | bakgrund | skillnad |
|---|---|---|---|
| **A kontinuerlig** (bigWig-medelvärde) | −0,0198 | +0,0282 | **−0,0481** |
| **B topplik** (tröskladd, max per bin) | +0,0513 | +0,1309 | **−0,0796** |
| GSE150010 (narrowPeak) som referens | | | **−0,248** |

Trösklingen förstorar magnituden **1,65×**. För att nå −0,248 hade den behövt förstora 5,2×.

**Det korrigerar projektets egen gissning.** `docs/replikering_h3k4me1_resultat.md` och
`decisions.md` har sagt att magnitudfallet "troligast" var en artefakt av GSE150010:s toppanrop.
Mätt: representationen står för ungefär en sjättedel. **Resten — cirka 84 % — ligger i labb,
protokoll eller åldersskillnaden P6 mot P8.**

---

## Utfall mot förregistrering

| kriterium | krav | uppmätt | utfall |
|---|---|---|---|
| **P1** tröskeln träffar målet | inom ±20 % av 4,79 / 4,06 % | **exakt** i alla fyra filer | **PASS** |
| **R1** representationen förstorar | \|B\| > \|A\| | 0,0796 mot 0,0481 | **PASS** |
| **R2** förstoringen räcker | \|B\| i [0,131; 0,524] | **0,0796** | **FAIL** |

Enligt förregistreringen: P1 och R1 passerar, R2 faller → **delförklaring**, och den andel av
gapet som representationen täcker ska rapporteras. Den är 16 %.

### Trösklarna

| stadium | fil | tröskel | uppnådd andel | mål |
|---|---|---|---|---|
| P1SC | rep1 / rep2 | 35,39 / 28,75 | 4,79 % | 4,79 % |
| P8SC | rep1 / rep2 | 35,31 / 37,24 | 4,06 % | 4,06 % |

Målfraktionerna är GSE150010:s egen H3K4me1-toppteckning, mätta och låsta i förregistreringen.

---

## Den inbyggda kontrollen som gör resultatet trovärdigt

**Arm A ger −0,0481. Replikeringen gav −0,0481.** Samma data, samma regioner, samma
kalibermatchning — och samma svar till fyra decimaler.

Det är inte en slump utan testets referenspunkt: arm A *är* replikeringens mätning, körd om
genom en annan kodväg. Att den stämmer visar att pipelinen är korrekt och att arm B:s avvikelse
kommer av representationen och inget annat.

**Utan den kontrollen hade resultatet varit värdelöst**, och det är inte en efterklok
formulering. Se nedan.

---

## Fyra körningar, fyra svar — och hur jag visste vilket som gällde

Under arbetet gav olika konfigurationer helt olika tal:

| konfiguration | n toppar | arm A | arm B | utfall |
|---|---|---|---|---|
| chr6+chr18, var fjärde topp | 116 | −0,098 | −0,271 | R2 PASS, 115 % av gapet |
| chr6+chr18, alla | 463 | −0,002 | −0,050 | R2 FAIL, 20 % |
| genomtäckande, var tionde | 438 | **+0,091** | +0,011 | R1 FAIL, −51 % |
| **genomtäckande, alla** | **4 378** | **−0,048** | **−0,080** | **R2 FAIL, 16 %** |

Punktskattningarna spänner från +0,09 till −0,27, och arm A byter tecken. Vid n i hundratal är
en medianskillnad på 0,05 helt enkelt inte skattbar — CI:erna överlappade varandra genomgående
(arm A vid n=463: −0,002 med undre gräns −0,148).

**Det enda sättet att avgöra vilken rad som gällde var att arm A måste reproducera
replikeringens −0,0481.** Bara den sista raden gör det. Utan en förspecificerad referenspunkt
hade jag kunnat välja vilken som helst av de fyra och motivera den i efterhand — vilket är
precis vad förregistreringsdisciplinen finns för att hindra.

### En avvikelse jag gjorde och tog tillbaka

De två första raderna begränsar analysen till chr6+chr18. Det gjorde jag under felsökning, för
att matcha att jag kalibrerat trösklarna på de kromosomerna. **Begränsningen stod inte i
förregistreringen**, och den kapade n från 4 378 till 463.

Rättningen var att kalibrera trösklarna genomtäckande i stället — målfraktionerna (4,79 % och
4,06 %) är de låsta, och det är bara domänen som nu matchar den förregistrerade regionmängden.

---

## Vad det betyder

**Vårt −0,248 var inte huvudsakligen ett mätartefakt.** Det är den viktiga slutsatsen, och den
går mot vad projektets dokument har antagit.

Att mäta på toppanrop — där signalen är noll på ~95 % av genomet — förstorar effekten med
1,65×. Verkligt, men litet. De återstående 84 % av skillnaden mellan −0,248 och −0,048 måste
komma från något annat:

1. **Labb och protokoll.** CUT&RUN (Tao) mot CUT&Tag (Nguyen), olika sortering, olika djup.
2. **Åldern.** P6 mot P8. Litteraturen placerar klass 2-stängningen mellan P1 och P6, så P8
   ligger efter fönstret — men då borde effekten vara *större*, inte mindre.

Testet kan inte skilja dem åt. Det kräver samma märke vid samma ålder i två labb, vilket inte
finns.

**Konsekvens för hur replikeringen ska läsas:** utfallet står (*delvis replikerat* — riktningen
håller, storleken inte), men förklaringen till magnitudfallet är inte längre "toppanrop". Den är
öppen, och de två dataseten är genuint oense om storleken.

---

## Begränsningar

1. **Ingen separation av labb och ålder.** Se ovan.
2. **Trösklingen är en approximation av peak calling**, inte peak calling. MACS2 använder lokal
   bakgrund och statistisk signifikans, inte en global percentil. Att matcha genomteckningen är
   det närmaste man kommer utan att köra om anropningen.
3. **Vilken representation som är "rätt" prövas inte.** Kontinuerlig täckning ligger närmare
   rådata och är att föredra, men testet mäter bara hur mycket valet betyder — inte om −0,248
   eller −0,048 är det sanna biologiska svaret. Det kräver läsningar, som för P6 inte finns.
4. **Inget förregistrerat utfall ändras.** M1, M2, R1–R3 står. Detta är en metodanalys.

## Filer

- `results/representationstest_20261124-111909.json` (den gällande körningen)
- `scripts/representationstest.py`
- `docs/representationstest_prereg.md`
