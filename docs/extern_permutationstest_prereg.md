# Korrekt permutationstest av den externa valideringen — förregistrering

**Låses av commiten som inför denna fil.**

## Bakgrund och vad jag redan vet

Den tidigare robusthetsanalysen (`ca535b5`) föll på ett illa konstruerat kriterium: ett
absolut tak på nollfördelningen i stället för en jämförelse mot den. Den externa valideringen
är därför omklassad till *ej avgjord*.

Diagnostiken som följde avvisade tre alternativa förklaringar:

| alternativ förklaring | ρ | observerat |
|---|---|---|
| slumpdelning av celler (20 st) | medel +0,021, högst +0,152 | +0,471 |
| enbart läsdjup (djupa mot ytliga celler) | +0,069 | +0,471 |
| oavgjorda celler driver signalen | 0,462 utan dem | 0,471 med |

**Ärlighet om blindhet:** jag känner redan utfallet för slumpdelning med N = 20. Det testet
är därmed inte blint, och dess värde här är främst att ge ett riktigt p-värde i stället för
ett godtyckligt tak.

**Det genuint oprövade testet är null B nedan.** Det har inte körts, och jag vet inte vad det
ger. Det är detta test som avgör.

## Nollhypoteser

**Null A — slumpdelning (svag noll).** Dela de 1 367 cellerna slumpmässigt i två lika stora
grupper. N = 200 upprepningar, fasta frön.

**Null B — slumpmässiga markörtoppar (skarp noll).** Upprepa *hela celltypningsproceduren*,
men med slumpmässigt valda toppar i stället för markörtopparna: 5 toppar i stället för
HC-markörernas 5, och 6 i stället för SC-markörernas 6, matchade på total läsmängd inom
±30 %. N = 200.

Null B är det avgörande testet. Den frågar: **hur ofta ger ett godtyckligt par av
toppmängder en lika stark korrelation som de verkliga markörerna?** Om det händer ofta mäter
vi en egenskap hos proceduren, inte hos biologin.

## Mått och p-värde

ρ beräknas som i huvudanalysen. För varje noll:

    p = (1 + antal noll-ρ >= observerat ρ) / (1 + N)

Samma peakmängd och samma modellprediktioner används för alla upprepningar, så skillnaderna
kommer enbart från celldelningen.

## Kriterier — fastlagda före beräkning

**Den externa valideringen återfår status GODKÄND** om samtliga uppfylls:

1. **p < 0,01 mot null A** (slumpdelning).
2. **p < 0,01 mot null B** (slumpmässiga markörtoppar).
3. Observerat ρ ≥ 0,25.
4. Läsdjupskontrollen (+0,069) understiger hälften av observerat ρ.

**Ej uppfyllt** → extern validering förblir *ej avgjord*, och Plan B:s huvudresultat ska
rapporteras som enbart internt validerat. Ingen ytterligare omgång, ingen ny nollhypotes
efteråt.

## Vad som inte får göras

- Ingen justering av N, trösklar eller nollhypoteser efter att resultatet setts.
- Null B får inte bytas ut mot en mildare noll om den faller.
- Testet körs en gång.
