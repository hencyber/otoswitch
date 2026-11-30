# Resultat: AP3, andra körningen — med D9 och D10

**Förregistreringar:** `docs/designspec_prereg.md` avsnitt 10 (D9, D10) och
`docs/generator_prereg.md` avsnitt 3.2, båda i commit `0ea5a87`, skrivna före körningen.

**Körd:** 2026-11-30, en gång, samma budget som den första: 400 startpunkter × 250 steg ×
8 varianter.

**Utfall: GO.** 290 kandidater godkända, D6 passerar. **Motivstapeln är borta** — och varje
bindande villkor är mättat.

---

## 1. Utfallet, och jämförelsen med första körningen

| | körning 1 | **körning 2** |
|---|---|---|
| godkända | 173 | **290** |
| SOX2-säten, median | **5** (max 13) | **3** (max 3) |
| motivtäckning | ≥ 0,12 | **0,0700** (tak 0,0813) |
| längsta upprepning | — | **8 bp** (tak 28; naturlig median 8) |
| A1 | +5,0620, sd **0,0004** | +5,0573, sd **0,0074** |
| A3-marginal | 0,05 spann | **median +0,0553** |
| flaggade | 181 | **84** |
| kontrollarmar godkända | 0 / 800 | **1 / 800** |

| arm | n | D1 | D2′ | D3 | D4 | D5 | D8 | D9a | D9b | D9c | pass | flagg | **godk** |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| **kandidat** | 400 | 400 | 397 | 393 | 389 | 400 | 381 | 400 | 400 | 400 | 360 | 84 | **290** |
| K-blandad | 400 | 12 | 9 | 224 | 281 | 392 | 400 | 63 | 398 | 400 | 1 | 0 | **1** |
| K-slump | 400 | 0 | 1 | 0 | 330 | 225 | 400 | 53 | 400 | 400 | 0 | 0 | **0** |

**D6 passerar:** kontrollarmarnas andel 0,0025 mot kravet < 0,0725. En av 400 blandade
sekvenser kvalificerade sig — värt att notera, men två storleksordningar under kandidaternas
72,5 %.

**Hårda villkor fungerade som styrning.** Vid start var 22 av 400 startpunkter tillåtna; efter
25 steg 317, och sökningen höll sig sedan kring 370–378. Jämför första körningen, där ett straff
med vikt 2 lämnade 186 av 400 över A1-taket.

---

## 2. Motivstapeln är borta — och kontrollen bekräftar det

| | SOX-säten | ablerade baser | ΔSOX | Δ-slump | **kvot** |
|---|---|---|---|---|---|
| körning 1 | 5 (max 13) | 35 bp | +4,674 | +1,147 | 4,1× |
| **körning 2** | **3 (max 3)** | **21 bp** | **+3,415** | +0,936 | **3,65×** |
| naturliga | 1 (max 3) | 7 bp | +0,896 | +0,216 | **4,16×** |

Kandidaternas SOX-specificitet per base är nu **något lägre** än naturliga kärnors (3,65× mot
4,16×). Det är precis vad man vill se: beroendet är naturlikt, inte uppblåst, och ligger inom
den naturliga formbegränsningen.

Topplistan är fortfarande 50 oberoende sekvenser: parvis identitet median **0,2533**, max 0,3433,
inget par över 0,80, 50 av 50 unika.

---

## 3. Den invändning som står kvar: allt är mättat

| villkor | tak | kandidaternas median | mättat? |
|---|---|---|---|
| A1 (D8) | +5,0620 | +5,0573, sd 0,0074 | **ja** |
| SOX-kopietal (D9a) | 3 | **3** (229 av 290 godkända) | **ja** |
| motivtäckning (D9b) | 0,0813 | 0,0700 | nästan, som följd av D9a |
| upprepning (D9c) | 28 bp | 8 bp | **nej** (naturlig median är också 8) |
| GC-korridor (D4) | 0,443–0,517 | 0,4817 | nej |

**Sökningen går alltid till gränsen.** Kandidaterna är så extrema som reglerna tillåter: A1 på
taket, kopietal på taket. Naturliga kärnor har 0 säten i median och bara 1 % har två eller fler —
kandidaterna ligger alltså vid 99,9:e percentilen av naturligt kopietal. Formellt innanför
höljet, i dess yttersta hörn.

Det är en inneboende egenskap hos att optimera mot en modell med hårda gränser, och den ska stå
i varje rapport listan ingår i. D9c och D4 är inte mättade, vilket visar att mättnaden inte är
universell utan uppstår där målfunktionen har något att vinna.

### Taket på tre säten är inte nödvändigt

| SOX-säten | kandidater | D2′ passerar | ΔSOX median |
|---|---|---|---|
| **1** | 7 | **7 (100 %)** | **+1,778** |
| 2 | 76 | 75 (98,7 %) | +2,635 |
| 3 | 317 | 315 (99,4 %) | +3,842 |

**Kandidater med ett enda säte klarar D2′ undantagslöst**, med ΔSOX dubbelt över tröskeln
+0,868. Mättnaden vid tre är alltså inte ett krav från biologin eller från kriterierna — den är
en konsekvens av att målfunktionen inte har något skäl att stanna tidigare.

Bland de 290 godkända finns **6 med ett säte och 55 med två**. Ett stratifierat urval över
kopietal skulle ge våtlabbet en dos-responsserie i stället för 50 varianter av samma
konstruktionsgrad. **Det urvalet görs inte här**, eftersom rangordningen var förregistrerad på
exklusivitetsmarginalen: att byta urvalsregel efter att ha sett utfallet är precis vad regel 4
finns för att hindra. Det kräver en egen förregistrering.

### A1 bär fortfarande nästan ingen information

sd 0,0074 mot 0,0004 i första körningen — bättre, men A1 skiljer i praktiken inte kandidater åt.
Rangordningen vilar på exklusivitetsmarginalen, median **+0,0553** med sd 0,0157. Det är en
reell spridning, till skillnad från första körningens 0,05 spann, men det är fortfarande ett
smalt intervall att rangordna 290 kandidater i.

---

## 4. GFI1-armen: oförändrat ingenting

A1 median +5,057 utan säte, +5,058 med. Insättningspositionen väljs som den mest neutrala av 29
prövade, så utfallet följer av urvalsregeln och är inte ett fynd. Frågan om hårcellsspecifik
avstängning är fortfarande obesvarad och kan inte besvaras med denna modell: dess
hårcellskanal är P1HC-*tillgänglighet*, inte repression.

---

## 5. Vad som nu faktiskt finns

En rankad lista på 50 kandidater, ur 290 godkända, som:

- är SC-selektiva över naturlig median (D1) utan att överskrida naturlig p95 (D8),
- har 1–3 SOX2-säten, alltså inom vad som observerats i 4 378 naturliga kärnor (D9a),
- har motivtäckning och inre upprepning inom naturlig p99 (D9b, D9c),
- har SOX-beroende över naturlig betingad median, mätt med Δ-slump-kontroll (D2′),
- är CNS-exklusiva över GC-matchade naturliga grannar (D3),
- inte är mer utrikulärt öppna än naturliga enhancers (D5),
- ligger i naturlig GC-korridor (D4),
- och klarar allt detta mot kontrollarmar som ger 1 av 800 (D6).

**Det är vad AP3 skulle producera: 20–50 verifierbara hypoteser för våtlabb.**

## 6. Vad listan inte är

Avsnitt 1.2 i `designspec_prereg.md` gäller oförändrat: ingen kanal för **skadad vuxen
stödjecell** (oraklet är tränat på neonatala sorterade kokleaceller), ingen mätning av ***stria
vascularis***, ingen avstängning i hårcell, ingen funktionell transkription, ingen vektorkontext,
mm10 enbart.

Plus mättnaden i avsnitt 3: varje kandidat ligger vid gränsen av det tillåtna i A1 och kopietal.

En kandidat som passerar allt är en sekvens som **denna modell** bedömer som SC-selektiv,
SOX-beroende, CNS-exklusiv och naturlik i form. Ingen av dem har mätts i en cell.

## Filer

- `results/ap3_generering_20261130-144823.json`
- `results/ap3/topplista_20261130-144823.csv`, `topplista_gfi1_20261130-144823.csv`,
  `alla_20261130-144823.parquet`
- `results/dsox_kontroll_20261130-144848.json`
