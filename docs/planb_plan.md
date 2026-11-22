# Plan B — lokal sekvensmodell, plan och förregistrerad utvärdering

**Låses av commiten som inför denna fil, före all träning.**

## Varför Plan B

AG2-spåret gav NO-GO på Test 1 (två körningar, samma kriterier). Test 4 stängde dessutom
hypotesen att modellen skulle vara användbar just vid regulatoriska element.

Plan B var inbyggd från början: en liten sekvensmodell tränad **enbart på uppmätt ATAC-seq**
från innerörat — aldrig på AG2-output. Det är dels ett licenskrav (NOTICE.md), dels det enda
vetenskapligt meningsfulla: att träna på den modell man ska jämföra mot är cirkulärt.

## Frågan

> Kan en liten modell tränad direkt på innerörats egen ATAC-seq lära sig den
> celltypsspecifika sekvenskoden — det vill säga skilja stödjecell från hårcell — bättre än
> AlphaGenome 2:s zero-shot-prediktioner?

AG2:s ρ = 0,239 (Test 1, korrigerat fönster) är referensnivån att slå.

## Data

Enbart `data/raw/GSE150010/` — fyra sorterade populationer, två replikat var, mm10:
P1SC, P1HC, P21cSC, P21uSC. Plus mm10-genomet för sekvens.

Ingen AG2-output rör träningen i något steg.

## Uppdelning — bestämd i förväg

Kromosomhållen uppdelning, inte slumpmässig över toppar. Slumpad uppdelning läcker, eftersom
närliggande toppar delar sekvenskontext.

| del | kromosomer |
|---|---|
| träning | alla utom nedan |
| validering | chr9, chr13 |
| **test** | **chr6, chr18** |

**chr6 bär Atoh1 och chr18 bär Pou4f3.** Testmängden innehåller alltså projektets viktigaste
loci, och modellen får aldrig se dem under träning. Det är avsiktligt: en modell som bara
fungerar på gener den redan sett är värdelös för AP3.

## Utvärdering — samma fyra kontrollarmar som AG2

Detta är Test 4:s dyrköpta lärdom: inom öppna regioner kan både naiv aktivitet och fel
celltyp nå ρ = 0,3–0,4. Vår egen modell ska mötas av exakt samma granskning som AG2, på
samma bins, med samma mått.

| arm | vad den utesluter |
|---|---|
| Huvudsignal: predikterad log2(SC/HC) | — |
| Naiv medelaktivitet | att signalen bara är "öppet kromatin" |
| Fel celltyp | att den inte är celltypsspecifik |
| Sekvens-GC | trivial nukleotidstatistik |
| Permuterade etiketter | pipelinebrus |

## Kriterier — fastlagda före träning

**Lyckad modell** kräver samtliga:

1. ρ (delta mot delta, P1SC/P1HC) på **testkromosomerna** ≥ **0,35**.
2. Slår alla fyra kontrollarmar med icke-överlappande 95 %-CI.
3. Slår AG2:s 0,239 på samma regioner, med icke-överlappande CI.
4. Riktningen korrekt vid de nio PNAS-kartlagda Atoh1-enhancerna (chr6 ligger i testmängden).

Tröskeln 0,35 är satt över AG2:s 0,239 men under Test 1:s ursprungliga 0,30-krav på en
otränad modell — en modell som faktiskt tränats på innerörats egen data ska prestera bättre
än en zero-shot-modell, annars är den inte värd att bygga vidare på.

**Misslyckad modell** → projektets beräkningsspår har nått sin gräns med öppna data. Då är
nästa steg att skaffa mer data (fler inneröredataset, tvärartsdata), inte att justera modellen
tills siffran ser bra ut.

## Vad som INTE får göras

- Ingen träning på AG2-output, i något led.
- Inga trösklar justerade efter utfall.
- Ingen modellselektion på testmängden. Validering sker på chr9/chr13; testmängden rörs
  **en gång**, när modellen är färdig.
- Inga hyperparametersökningar som utvärderas på test.

## Steg

1. Konsensustoppar över de fyra populationerna; signalmatris per topp och population.
2. Sekvensextraktion kring toppcentrum, mm10.
3. Träna CREsted-modell (eller motsvarande liten CNN) på träningskromosomerna.
4. Välj modell på valideringskromosomerna.
5. **En** utvärdering på chr6/chr18 med alla kontrollarmar.
