# Resultat: AP3, generering och filtrering av 300 bp kandidater

**Förregistreringar:** `docs/designspec_prereg.md` (`29c09c8`, kriterier D0–D8),
`docs/generator_prereg.md` (`b892f27`, sökningen). D8 tillagt i `6698758` efter torrkörningen,
före den riktiga körningen.

**Körd:** 2026-11-30, en gång, med den låsta budgeten 400 startpunkter × 250 steg × 8 varianter.

**Förregistrerat utfall: GO.** 173 kandidater godkända, D6 passerar.

**Min bedömning: topplistan ska inte skickas till våtlabb.** Kriterierna passerade. Kriterierna
var ofullständiga. Nionde gången i projektet.

---

## 1. Det förregistrerade utfallet

| arm | n | D1 | D2′ | D3 | D4 | D5 | D8 | passerar | flaggade | **godkända** |
|---|---|---|---|---|---|---|---|---|---|---|
| **kandidat** | 400 | 400 | 396 | 388 | 399 | 400 | 214 | 205 | 181 | **173** |
| K-blandad | 400 | 18 | 13 | 124 | 273 | 394 | 400 | 0 | 0 | **0** |
| K-slump | 400 | 0 | 1 | 0 | 327 | 227 | 400 | 0 | 0 | **0** |

**D6 passerar med marginal:** kontrollarmarnas godkännandeandel är **0,0000** mot kravet
< 0,0043. Dinukleotidblandning av en godkänd kandidat förstör den — 18 av 400 klarar ens D1.
Slumpsekvenser vid samma GC-halt klarar noll. Filtret mäter något som sitter i
sekvensordningen, inte i kompositionen.

**Flaggade: 181 av 400.** Specifikationens regel att ett kriterium vars utfall skiljer sig
mellan undanhållen och genomtäckande referens underkänner kandidaten gjorde verkligt arbete —
den tog bort 32 kandidater som annars passerat. Att andelen är så hög beror på att sökningen
pressar flera armar mot sina gränsvärden, där de två referensernas små skillnader avgör.

**Topplistan är 50 oberoende sekvenser.** Parvis identitet: median **0,2500**, max 0,3600 — exakt
vad oberoende 300 bp-sekvenser ger. Inget par över 0,80. 50 av 50 unika. Den giriga sökningen
konvergerade alltså inte till en lösning i 50 exemplar.

---

## 2. Varför listan ändå inte duger

### Kandidaterna bär fem SOX-säten. Ingen naturlig klass 2-kärna bär fler än tre.

| | kandidater (topp 50) | naturliga klass 2-kärnor |
|---|---|---|
| SOX2-säten per kärna, median | **5,0** | 0,0 |
| maximum | **13** | **3** |
| medel | 5,30 | 0,27 |
| p95 bland de som har ≥ 1 | — | 2,0 |

Tretton säten är 91 av 300 baser ren konsensussekvens. **Det är en motivstapel, inte en
enhancer.** D2′ krävde SOX-beroende över de naturligas betingade median; den sade ingenting om
hur många kopior som fick användas, och en girig sökning mot hög selektivitet hittar förstås att
fler kopior ger mer.

### Kontrollen som ändrade min första slutsats

Min första misstanke var att ΔSOX var ett artefaktmått: att ablera fem säten ändrar 35 bp, att
ablera ett ändrar 7, och mer ändrad sekvens ger större skillnad oavsett vad som ändras. Om det
vore förklaringen skulle D2′ vara passerat av fel skäl.

`motivberoende.py` hade redan rätt kontroll — en delta-slump-arm som ändrar **lika många baser
på positioner utanför sätena**. Jag utelämnade den i generatorn. Körd i efterhand
(`scripts/dsox_kontroll.py`):

| | ΔSOX | Δ-slump | skillnad | **ΔSOX / Δ-slump** |
|---|---|---|---|---|
| kandidater (5 säten, 35 bp) | +4,674 | +1,147 | +3,587 | **4,1×** |
| naturliga (1 säte, 7 bp) | +0,896 | +0,216 | +0,669 | **4,2×** |

**Per säte beter kandidaterna sig som naturliga enhancers.** Kvoten mot delta-slump är 4,1
respektive 4,2 — praktiskt taget identisk. Base-antalet förklarar alltså *en del* av ΔSOX
(1,147 av 4,674) men inte överskottet. Min misstanke höll inte.

Det gör kritiken skarpare, inte svagare: problemet är inte att mätningen är falsk, utan att
kandidaterna ligger **utanför den naturliga fördelningen i kopietal**. Och det är ett krav som
aldrig förregistrerades.

### A1 är mättad och bär ingen information

| arm | median över topp 50 | sd | spann |
|---|---|---|---|
| **A1** | **+5,0620** | **0,0004** | 0,0015 |
| A3 | +0,8161 | 0,0121 | 0,0508 |
| A4 (GC) | +0,4867 | 0,0203 | 0,0667 |
| A5 | +0,2487 | 0,1688 | 0,5906 |
| ΔSOX | +4,6407 | 1,1355 | 5,0309 |

D8:s tak är +5,062. Alla 400 kandidater ligger på det, med fyra decimalers precision. Sökningen
nådde gränsen inom 25 av 250 steg och satt kvar.

Det var avsikten med D8 — men följden är att **A1 inte längre skiljer kandidater åt**.
Rangordningen vilar därför helt på exklusivitetsmarginalen (A3 minus GC-grannarnas median), som
spänner 0,05 enheter. En topplista rangordnad över ett så smalt intervall är en svag ordning,
även om varje kandidat i den uppfyller kriterierna.

### D8 höll inte som styrning, bara som filter

Endast **214 av 400** kandidater hamnade under taket. Straffvikten `w_hi = 2` var för svag för
att hålla sökningen innanför; den höll den bara *nära*. Som filter fungerade D8 (de 186 över
taket är uteslutna), men som styrning borde taket ha varit en hård projektion, inte ett straff.

---

## 3. GFI1-armen visar ingenting, och det är väntat

| | A1 median |
|---|---|
| topp 50 utan säte | +5,062 |
| samma 50 med GFI1-säte insatt | +5,061 |

Kostnaden är **0,001**. Men insättningspositionen valdes som den av 29 prövade som ligger
närmast ursprunglig A1 — alltså den mest neutrala. Att resultatet blev neutralt är därmed en
konsekvens av urvalsregeln, inte ett fynd.

**Den vetenskapliga frågan — predikterar modellen hårcellsspecifik avstängning från ett
GFI1-säte? — är fortfarande obesvarad**, och kan inte besvaras med denna modell: dess
hårcellskanal är P1HC-*tillgänglighet*, inte repression. Säten finns dessutom i 0,66 % av
naturliga klass 2-kärnor, så det finns ingen jämförelsefördelning.

Armen visar att ett säte kan sättas in utan att störa A1. Inget mer. Paret "med och utan" finns
för att våtlabbet ska kunna testa mekanismen, inte för att vi påstår att den fungerar.

---

## 4. Vad som saknas i kriterieuppsättningen

D1–D8 kontrollerar poäng, komposition och vävnadskontraster. De kontrollerar **inte** att
kandidaten ser ut som en enhancer. Två krav behövs, och ingetdera kan läggas till i den här
körningen — budgeten är låst till en körning, och nya trösklar kräver ny förregistrering:

| | krav | motiv |
|---|---|---|
| **D9** motivkopietal | antal SOX2-säten inom naturligt intervall (≤ 3, p95 = 2 bland de som har ≥ 1) | fem till tretton kopior är en motivstapel; ingen uppmätt klass 2-enhancer ser ut så |
| **D10** hård gräns i stället för straff | A1-taket som projektion, inte straffterm | 186 av 400 passerade taket under sökning; A1 blev mättat och förlorade sin särskiljande förmåga |

*D9 misslyckas om* en kandidat behöver fler kopior än någon naturlig enhancer har för att nå
tröskeln — då är designen beroende av en konstruktion biologin inte uppvisar, och
modellprediktionen extrapolerar i grammatik även när poängen ligger inom intervallet.

**Lärdomen är densamma som åtta gånger tidigare, men på en ny nivå:** D8 stoppade
extrapolation i *poäng*. Den stoppade inte extrapolation i *sekvens*. Ett tak på utfallet hindrar
inte en modell från att nås via en väg ingen biologi tar.

---

## 5. Vad som faktiskt står fast efter körningen

1. **Filtret diskriminerar.** D6 passerar så tydligt som den kan: 0 av 800 kontrollsekvenser
   godkända mot 173 av 400 kandidater.
2. **Pipelinen fungerar mekaniskt.** Trösklar läses ur referensen, flanken verifieras mot
   referensens sha256 före poängsättning, båda referenserna utvärderas, flaggregeln biter.
3. **Sökningen hittar inte en lösning utan många.** 50 oberoende sekvenser vid 0,25 parvis
   identitet.
4. **Per säte är kandidaternas SOX-beroende naturlikt** (4,1× mot delta-slump, naturliga 4,2×).

Det är en fungerande designpipeline med en ofullständig kravspecifikation. Det är inte 50
hypoteser för våtlabb.

## 6. Begränsningar som gäller oavsett

Avsnitt 1.2 i `designspec_prereg.md` i sin helhet: ingen kanal för skadad vuxen stödjecell,
ingen mätning av *stria vascularis*, ingen avstängning i hårcell, ingen funktionell aktivitet,
ingen vektorkontext, mm10 enbart. Kandidaterna är poängsatta av en modell tränad på **neonatala**
sorterade kokleaceller.

## Filer

- `results/ap3_generering_20261130-131410.json`
- `results/ap3/topplista_20261130-131410.csv`, `topplista_gfi1_20261130-131410.csv`,
  `alla_20261130-131410.parquet`
- `results/dsox_kontroll_20261130-131703.json`
- `scripts/generera.py`, `scripts/topplista_diversitet.py`, `scripts/dsox_kontroll.py`
