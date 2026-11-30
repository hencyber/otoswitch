# Resultat: referensfördelningen för AP3:s designfilter

**Förregistrering:** `docs/designspec_prereg.md`, commit `29c09c8`.
**Körd:** 2026-11-30. **Utfall: TRÖSKLARNA ÄR TAL.** Ett kriterium måste skrivas om, ett
blockerande fynd visade sig vara en felläsning, och en nolla visade sig vara verklig.

**Ingen kandidatsekvens existerar. Ingenting i denna körning har poängsatt en kandidat.**

---

## Kort

| arm | undanhållen (n = 463) | genomtäckande (n = 4 378) |
|---|---|---|
| | p25 / median / p75 | p25 / median / p75 |
| **A1** selektivitet `log2(P1SC/P1HC)` | +0,586 / **+1,691** / +3,025 | +0,622 / +1,807 / +3,089 |
| A2 ΔSOX, alla kärnor | 0,000 / **0,000** / 0,000 | 0,000 / 0,000 / 0,000 |
| **A2′** ΔSOX, kärnor med SOX-säte | +0,492 / **+0,868** / +1,438 | +0,431 / +0,892 / +1,585 |
| **A3** exklusivitet | +0,730 / **+0,773** / +0,800 | +0,720 / +0,769 / +0,800 |
| **A4** GC | 0,443 / **0,480** / 0,517 | 0,450 / 0,487 / 0,523 |
| **A5** predikterad `P21uSC` | +0,190 / **+0,310** / +0,606 | +0,202 / +0,348 / +0,703 |
| A6 GFI1-träffar | 0 / **0** / 0 | 0 / 0 / 0 |

Trösklarna i designspecifikationen är därmed:

| kriterium | tröskel | tal (undanhållen referens) |
|---|---|---|
| **D1** | A1 > median | **> +1,691** |
| **D2′** | ≥ 1 SOX-säte **och** ΔSOX > betingad median | **> +0,868** |
| **D3** | A3 > median bland GC-grannar | per kandidat, median ≈ +0,773 |
| **D4** | GC inom IQR | **0,443 – 0,517** |
| **D5** | A5 ≤ p75 | **≤ +0,606** |
| D6 | kontrollarmarnas andel < 1/10 av kandidaternas | vid körning |
| D7 | rapporteras, grindar inte | — |

---

## Känslighetskontrollen höll

Den förregistrerade oron var att n = 463 på undanhållna kromosomer skulle göra percentilerna
instabila — samma fälla som fällde representationstestet. Den höll inte:

| arm | undanhållen median | genomtäckande median | avvikelse |
|---|---|---|---|
| A1 | +1,691 | +1,807 | 6,4 % |
| A3 | +0,773 | +0,769 | 0,5 % |
| A4 | 0,480 | 0,487 | 1,4 % |
| A2′ | +0,868 | +0,892 | 2,8 % |
| **A5** | **+0,310** | **+0,348** | **11,0 %** |

A5 är den mest avvikande, och dess p75 skiljer sig mest av allt: **+0,606 mot +0,703** — en skillnad på
0,097, alltså 14 % av det genomtäckande värdet. Den undanhållna referensen är den strängare. Specifikationen kräver att ett kriterium
vars utfall skiljer sig mellan referenserna flaggas och att kandidaten inte räknas som godkänd —
den regeln kommer att göra arbete just på D5.

**GC-grannarna räcker:** median 98 grannar inom ±0,02 i den undanhållna mängden. 18,0 % av
kärnorna har under 50 och utvärderas genomtäckande, enligt den förregistrerade regeln.

---

## Det blockerande fyndet som inte var ett

Torrkörningen gav `ρ(300 bp-kärna, fullängd) = 0,3608` för exklusivitetspoängen. Oraklets
motsvarande krav (I2) var ρ ≥ 0,70. Läst rakt av betyder det att **D3 är oanvändbar och att AP3
inte kan screenas för CNS-tystnad** — alltså precis den fråga som en gång blockerade projektet.

Jag mätte i stället saken direkt (`scripts/a3_vid_300bp.py`), på klassificerarens egen
undanhållna testmängd:

| arm | AUROC | 95 %-CI |
|---|---|---|
| fullängd 1 000 bp | **0,8614** | [0,8477; 0,8744] |
| **kärna 300 bp** | **0,7827** | [0,7665; 0,7997] |
| kontroll: GC på kärnan | 0,2922 | [0,2722; 0,3121] |
| kontroll: permuterade etiketter | 0,5010 | — |

**Klassificeraren diskriminerar vid 300 bp.** Förlusten mot fullängd är 0,0787, och undre
CI-gränsen 0,7665 ligger långt över både 0,60 och GC-kontrollens informationsinnehåll. Att
fullängdsarmen reproducerar den publicerade siffran **0,8614 exakt** är dessutom en
reproducerbarhetskontroll jag inte hade planerat men tar emot.

ρ mot fullängd blev 0,7519 på denna mängd, mot 0,5520 på klass 2-lika toppar. Skillnaden är
områdesrestriktion: klass 2-mängden är redan selekterad på styrka, och en korrelation inom en
avsmalnad fördelning sjunker även när signalen är oförändrad. **Det är samma fel jag rättade
mig själv på en gång tidigare i projektet**, och jag var nära att göra det igen — med ett
negativt utfall som hade stoppat AP3.

Lärdomen är regel 12 med omvänt tecken: ett *negativt* mått på en **proxy** får inte döma ut ett
verktyg när den direkta mätningen finns och är billig.

---

## Nollorna: en verklig, en begriplig

Två armar rapporterade median noll. Båda kontrollerades mot rådatan över fem motivtrösklar
innan de fick betyda något. Svepet är gjort på 500 slumpade kärnor; andelen över hela mängden
är 24,0 % för SOX2 och 0,66 % för GFI1 vid 80 % av maxpoäng.

| motiv | bredd | andel kärnor med ≥ 1 träff (300 bp) | samma över 1 000 bp |
|---|---|---|---|
| SOX2 `MA0143.5` | 7 bp | 27,2 % vid 80 % av max; **52,6 %** vid 65 % | 47,6 % / 75,8 % |
| GFI1 `MA0038.3` | 11 bp | **0,8 %** vid 80 %; **2,0 %** vid 65 % | 2,0 % / 7,4 % |

**SOX2-nollan är nollinflation.** Signalen finns, men i en fjärdedel av kärnorna. Det gör D2:s
percentil degenererad och tvingade fram tillägget D2′ (`designspec_prereg.md` avsnitt 8) —
åttonde gången i projektet ett förregistrerat kriterium mätt fel sak, och andra gången felet var
just nollinflation.

**GFI1-nollan är verklig.** Säten förekommer i under 1 % av kärnorna, och under 3 % även vid den
tillåtande tröskeln. Motivet som hela självavstängningstanken vilar på finns praktiskt taget
inte i de naturliga enhancers vi försöker efterlikna.

Det är ett negativt fynd om projektets centrala mekanism, och det hör rapporteras som det. Det
betyder inte att ett inlagt GFI1-säte inte kan fungera — det betyder att **det inte finns någon
naturlig jämförelsefördelning att väga det mot**, och därmed ingen grund för en tröskel. D7
rapporterar antal, utan referens och utan påstående om funktion. Den slutsatsen blev starkare,
inte svagare, av att mätas.

---

## En tröskel som rörde sig av ingenting

Första versionen av A2′ använde **en** ablationsutfyllnad per kärna. När jag flyttade
flankhämtningen till en egen slumpgenerator — en ändring som inte rör ablationen — flyttade sig
den betingade medianen från **+0,876 till +0,797**. Inget i mätningen hade ändrats utom vilket
tillstånd slumpgeneratorn råkade ha.

Det är 9 % rörelse i ett tal som ska vara en tröskel, orsakad av vilken slumpsekvens som
ersatte SOX-sätet.

ΔSOX beräknas nu som medelvärdet av **fem** oberoende utfyllnader. Spridningen mellan dragningar
är **0,0724** per kärna, så medelvärdet har ≈ 0,032 — och medianen över n = 102 är avsevärt
stabilare än det. Slutvärdet är **+0,868**, alltså nära det ursprungliga, men nu av ett skäl
och inte av en tillfällighet.

`motivberoende.py` använde 200 kontrolldragningar för samma sorts mätning. Att jag startade med
en enda här var ett rent förbiseende, och det syntes bara därför att en orelaterad ändring
flyttade talet.

**Lärdom:** ett tal som ändras när man rör något som inte borde påverka det är inte ett tal man
kan lägga en tröskel på. Det gäller även när den första siffran råkar vara nästan rätt.

## Begränsningar

1. **Referensen är naturliga enhancerkärnor, inte designade sekvenser.** Att en kandidat slår
   medianen betyder att den slår naturliga 300 bp-kärnor poängsatta likadant — inget mer.
2. **A5:s båda referenser skiljer sig 16 % i p75.** D5 är den tröskel som vilar på tunnaste
   grund, och flaggregeln kommer att träffa den.
3. **A3 är mätt vid 300 bp men i neutral flank**, inte i konstruktkontext. Det är samma
   begränsning som hela poängsättningen bär.
4. **A2′ är mätt på 24,0 % av kärnorna.** Den betingade medianen +0,868 är robust i sig
   (n = 102 undanhållna), men den beskriver en delmängd, inte alla klass 2-enhancers.
5. **Avsnitt 1.2 i specifikationen gäller oförändrat:** skadad vuxen stödjecell, *stria
   vascularis*, avstängning i hårcell, funktionell aktivitet och vektorkontext är fortfarande
   omätta.

## Filer

- `data/processed/designref.json` (fördelningen som filtret läser)
- `results/designref_20261130-130253.json`
- `results/a3_vid_300bp_20261130-123958.json`
- `scripts/designref.py`, `scripts/a3_vid_300bp.py`
