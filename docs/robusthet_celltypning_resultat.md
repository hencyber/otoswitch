# Robusthetsanalys av celltypningen — resultat

**Förregistrering:** commit `ca535b5`.
**Utfall: EJ ROBUST** mot kriterierna som de skrevs.

## Resultat

### A. Slumpdelning (negativ kontroll, 20 upprepningar)

| mått | ρ |
|---|---|
| medel | **+0,021** |
| spann | [−0,058, **+0,152**] |

Kriteriet krävde |ρ| < 0,10 i **alla** upprepningar. Den högsta nådde 0,152. **Kriteriet
faller.**

### B–D. Känslighet mot celltypningens inställningar

| variant | ρ |
|---|---|
| original (Atoh1, Pou4f3 / Sox2, Fgfr3; 1/3; ±5 kb) | +0,471 |
| B1 endast Atoh1 / Sox2 | +0,404 |
| B2 endast Pou4f3 / Fgfr3 | +0,469 |
| B3 utökad panel (ej validerbar) | +0,488 |
| C1 andel 20 % | +0,473 |
| C2 andel 50 % | +0,466 |
| D1 TSS ±2 kb | +0,468 |
| D2 TSS ±10 kb | +0,457 |

Spannet är 0,404–0,488 över åtta helt olika sätt att dela cellerna. Resultatet beror alltså
**inte** på de specifika markörerna, andelen eller fönsterbredden. Kriterium 2 och 3 passerar.

## Konsekvens, enligt förregistreringen

Förregistreringen säger: *"Ej robust → den externa valideringen ska omklassas från 'godkänd'
till 'ej avgjord'."*

**Det gäller. Den externa valideringen är härmed omklassad till EJ AVGJORD.**

Jag flyttar inte tröskeln i efterhand, och jag omtolkar inte kriteriet till något det inte sa.

## Men kriteriet var illa konstruerat, och det ska också stå

Kriterium 1 satte ett **absolut tak** på nollfördelningen (|ρ| < 0,10) i stället för att
jämföra det observerade värdet **mot** nollfördelningen. Det är fel sorts test, och felet är
mitt.

Den korrekta jämförelsen:

| | ρ |
|---|---|
| observerat (verklig celltypning) | **+0,471** |
| slumpdelning, medel | +0,021 |
| slumpdelning, högsta av 20 | +0,152 |

Det observerade värdet överstiger **samtliga** 20 slumpdelningar. Som permutationstest ger
det p < 0,05, och separationen är stor — 3,1 gånger den värsta slumpdelningen och 22 gånger
medelvärdet.

Att slumpmässiga halvor av en heterogen cellpopulation ibland når 0,15 är dessutom väntat:
en slumpdelning av 1 367 celler ger av en slump viss obalans mellan celltyper. Taket på
0,10 var satt utan kunskap om nollfördelningens spridning.

## Vad jag gör med detta

**Inte** förklara bort utfallet. Den externa valideringen står som *ej avgjord* tills ett
korrekt specificerat test har körts.

Nästa steg är en **ny förregistrering** med rätt test: observerat ρ ska överstiga samtliga
N slumpdelningar (permutationstest med uttalat p-värde), i stället för ett godtyckligt
absolut tak. Det är inte samma kriterium mildare — det är ett annat och riktigare test, och
det ska skrivas och låsas innan det körs.

## Vad som däremot är avgjort

Känslighetsanalysen är entydig: ρ ligger mellan 0,404 och 0,488 över åtta olika
celltypningar, inklusive varianter som inte delar en enda markör med originalet (B2 mot B1).
**Den tunna HC-marginalen i valideringssteget styr alltså inte resultatet.** Det var den
farhåga som föranledde hela analysen, och den är besvarad.
