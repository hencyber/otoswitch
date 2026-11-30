# Förregistrering: generatorn

**Skriven:** 2026-11-30, före första körningen. **Committas före generering.**

Kriterierna D0–D7 och deras trösklar ligger redan fast (`docs/designspec_prereg.md`,
`docs/designref_resultat.md`). Detta dokument låser **sökningen**: var kandidaterna kommer
ifrån, hur de ändras, vad som optimeras, hur mycket beräkning som får användas, och vad som
rapporteras om utfallet blir dåligt.

Skälet att detta behöver förregistreras separat: trösklarna kan inte flyttas, men en
generator kan köras om i all oändlighet med fler iterationer, fler startpunkter eller en annan
målfunktion till dess att något passerar. **Det vore att flytta målstolpen i tidsdomänen.**

---

## 1. Startpunkter

Två familjer, båda 300 bp, lika många av varje. Ingen kandidat utgår från naturlig
enhancersekvens.

| familj | konstruktion | varför |
|---|---|---|
| **R** slumpad | i.i.d. baser vid naturlig median-GC (0,487) | ingen naturlig information alls |
| **B** blandad | dinukleotidblandning av en naturlig klass 2-kärna | naturlig komposition, förstörd grammatik |

Familj B:s kärnor dras ur de **genomtäckande** klass 2-lika topparna, inte ur chr6/chr18, så att
startpunkterna inte kommer från samma kromosomer som referensen mäts på.

**Varför inte starta från naturliga enhancers direkt:** då vore kandidaterna lätt redigerade
naturliga sekvenser, och höga poäng skulle mäta hur mycket naturlig sekvens som bevarats, inte
design. Dinukleotidblandning bevarar komposition men förstör ordning — och vi *vet* att modellen
läser ordning (blandning sänker 7,6× mer än SOX-ablation, `motivberoende_resultat.md`).

## 2. Operatorer

Per steg genereras `K = 8` varianter av den nuvarande sekvensen. Varje variant får ett slumpat
drag:

| drag | sannolikhet | beskrivning |
|---|---|---|
| punktmutation | 0,80 | 1–3 baser byts på slumpade positioner |
| SOX-insättning | 0,15 | SOX2-konsensus (`MA0143.5`, 7 bp) skrivs in på slumpad position |
| segmentblandning | 0,05 | ett 20–40 bp segment dinukleotidblandas |

Längden hålls **exakt 300 bp** i varje steg. Inga indels.

**SOX-insättning är ett designdrag, inte en genväg runt D2′.** Att sätta in ett säte garanterar
villkor 1 (minst en träff) men inte villkor 2: ΔSOX måste överstiga +0,868, och det kräver att
oraklet faktiskt hänger på sätet *i den sekvenskontext som omger det*. Ett insatt säte i fel
kontext ger ΔSOX ≈ 0 och faller.

## 3. Målfunktion

Girig klättring på

```
J = A1  −  w_gc · utanför_korridor(GC)  −  w_u · överskott(A5)  −  w_e · underskott(A3)
```

där straffen är noll inom det tillåtna och växer linjärt utanför:

| term | vikt | noll när |
|---|---|---|
| GC-korridor | `w_gc = 20` | GC ∈ [0,443; 0,517] |
| utriculus | `w_u = 2` | A5 ≤ +0,606 |
| exklusivitet | `w_e = 4` | A3 ≥ GC-grannarnas median |

Vikterna är satta så att **ett brott mot en korridor alltid kostar mer än vad A1 rimligen kan
vinna** (A1:s hela interkvartilavstånd är 2,4 enheter; ett GC-brott på 0,05 kostar 1,0 och
växer). Det är ett medvetet val av *lexikografisk* karaktär: sökningen ska inte få köpa
selektivitet med en gränsöverträdelse. Vikterna rörs inte efter körning.

ΔSOX ingår **inte** i målfunktionen. Den utvärderas först efteråt, som kriterium. Skälet: ΔSOX
kostar fem extra modellanrop per sekvens, och att optimera direkt mot den skulle göra D2′ till
en tautologi i stället för ett test av om designen råkade bli SOX-beroende.

## 4. Budget — låst

| | |
|---|---|
| startpunkter | **400** (200 familj R, 200 familj B) |
| steg per startpunkt | **250** |
| varianter per steg | **8** |
| modellanrop, totalt | ≈ 800 000 oraklet + 800 000 exklusivitet |
| frö | `RANDOM_SEED = 20261122` |

**En körning. Blir utfallet dåligt rapporteras det som dåligt.** Fler startpunkter, fler steg
eller en annan målfunktion är ett nytt test och kräver en ny förregistrering — så som
designspecifikationens "Delvis"-utfall redan säger.

## 5. Kontrollarmar (D6)

Konstrueras i samma körning, aldrig i en separat:

| arm | konstruktion | n |
|---|---|---|
| **K-blandad** | varje slutkandidat dinukleotidblandad | = antal kandidater |
| **K-slump** | 300 bp i.i.d. vid kandidaternas median-GC, aldrig optimerade | = antal kandidater |
| **K-naturlig** | de naturliga kärnorna ur referensen | 4 378 / 463 |

K-blandad och K-slump går genom **exakt samma** filter, inklusive ΔSOX-ablation.

D6 kräver att deras passandel är under **1/10** av kandidaternas.

*Detta kriterium misslyckas om* slumpsekvenser passerar i samma takt som optimerade. Då mäter
filtret något trivialt och topplistan är brus med rangordning.

## 6. GFI1-armen

Hälften av de slutliga kandidaterna får ett GFI1-säte (`MA0038.3`) insatt **efter** optimeringen,
på den position som sänker A1 minst. Båda varianterna poängsätts och rapporteras.

**Insättningen sker efteråt och inte under optimeringen**, eftersom målfunktionen då skulle lära
sig att neutralisera sätet — och ett neutraliserat repressorsäte är precis vad vi inte vill ha.

Ingen tröskel (D7). GFI1-säten finns i 0,66 % av naturliga klass 2-kärnor, så det finns ingen
naturlig jämförelsefördelning. Paret "med och utan" finns för att våtlabbet ska kunna testa
mekanismen, inte för att vi påstår att den fungerar.

## 7. Vad som rapporteras oavsett utfall

1. Antal kandidater som passerar D1–D5, och per kriterium hur många som föll på det.
2. Samma tal för K-blandad och K-slump.
3. Flaggade kandidater: de vars utfall skiljer sig mellan undanhållen och genomtäckande
   referens räknas **inte** som godkända, enligt specifikationen.
4. Topplistan, 20–50 kandidater, med alla sex armar per kandidat och med GFI1-paret.
5. Om färre än 20 passerar: antalet, utan att sökningen utökas.

## 8. Vad generatorn inte är

Den optimerar mot en modell. Modellens kända svagheter är kandidaternas kända svagheter:
oraklet är tränat på **neonatala** sorterade kokleaceller, exklusivitetsarmen känner **en**
negativ vävnad (hel framhjärna), ingen arm ser *stria vascularis*, skadad vuxen stödjecell eller
funktionell transkription, och ingen sekvens har mätts i en cell.

En hög poäng betyder att sekvensen ser riktig ut **för den här modellen**. Det är en hypotes att
testa, inte ett konstrukt som fungerar.

---

## 3.1 Tillägg 2026-11-30: tak i målfunktionen

**Skrivet efter torrkörningen, före den riktiga körningen.** Torrkörningen (8 startpunkter,
20 steg) drev A1 till +10,6 — över den högsta poäng någon naturlig klass 2-kärna har (+9,56).
Se `designspec_prereg.md` avsnitt 9, som inför kriteriet D8.

Målfunktionen blir

```
J = A1 − w_gc·utanför_korridor(GC) − w_u·överskott(A5) − w_e·underskott(A3) − w_hi·överskott(A1 över p95)
```

med `w_hi = 2` — samma vikt som utriculus-armen. Övriga vikter oförändrade.

En girig sökning mot ett obegränsat mål hamnar med nödvändighet i modellens
extrapolationsområde. Att upptäcka det i en torrkörning är vad torrkörningar finns för (regel
10); att köra den riktiga budgeten med ett obegränsat mål och sedan förklara bort topplistan
hade varit motsatsen.

Budgeten i avsnitt 4 är oförändrad: 400 startpunkter, 250 steg, 8 varianter, en körning.

---

## 3.2 Tillägg 2026-11-30: hårda villkor och ny målfunktion

**Skrivet efter den första riktiga körningen, före den andra.** Se
`designspec_prereg.md` avsnitt 10 (D9, D10).

### Hårda villkor

En variant förkastas direkt om den bryter mot något av:

| villkor | gräns |
|---|---|
| A1-tak (D8) | ≤ +5,062 |
| GC-korridor (D4) | 0,443 – 0,517 |
| SOX2-kopietal (D9a) | 1 – 3 |
| motivtäckning (D9b) | ≤ 0,0813 |
| inre upprepning (D9c) | ≤ 28 bp |

En startpunkt som inte uppfyller villkoren behåller sin otillåtna status till dess ett
tillåtet drag hittas; sökningen rör sig då mot det tillåtna området via straff, och inom det
via målfunktionen nedan. Startpunkter som aldrig blir tillåtna rapporteras som sådana.

### Målfunktion

```
J = min(A1, A1_tak) + w_m·(A3 − GC-grannarnas median) − w_u·överskott(A5) − w_s·avstånd_till_tillåtet
```

med `w_m = 4`, `w_u = 2`, `w_s = 20`.

`min(A1, tak)` mättas vid taket, varpå den enda återstående vinsten ligger i
exklusivitetsmarginalen. Det är avsiktligt: i första körningen var A1 mättat med sd 0,0004 över
400 kandidater, så måttet bar ingen information att rangordna på. ΔSOX ingår fortfarande **inte**
i målfunktionen — den utvärderas efteråt, som kriterium, så att D2′ förblir ett test.

### Budget — oförändrad

400 startpunkter, 250 steg, 8 varianter, **en körning**. Samma budget som den första, så att de
två körningarna är jämförbara. Blir utfallet sämre rapporteras det som sämre.

---

## 3.3 Tillägg 2026-11-30: sikta innanför taket

**Skrivet efter U3:s utfall, före nästa körning.** Se `designspec_prereg.md` avsnitt 11.

A1-taket blir `T["D8"] - 2 * delta_a1` (avsnitt 12) i de hårda villkoren, och målfunktionens mättnadspunkt
flyttas dit. Sökningen ska alltså stanna en uppmätt mätprecision **innanför** gränsen, inte på
den.

Övriga hårda villkor (GC-korridor, D9a–c) rör sekvensegenskaper som räknas exakt och behöver
ingen marginal — U3 visade avvikelse noll för samtliga fyra.

D5:s tak och D1:s och D2′:s golv får samma marginalkrav via D11, men de har marginaler tusenfalt
över δ och förväntas inte bita.

Budgeten är oförändrad: 400 startpunkter, 250 steg, 8 varianter, en körning.
