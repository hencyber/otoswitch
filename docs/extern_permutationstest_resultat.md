# Permutationstest av den externa valideringen — resultat

**Förregistrering:** commit `fdebca7`.
**Utfall: GODKÄND** mot kriterierna — men med ett förbehåll som väger tungt.

> **OMTOLKNINGEN DRAGEN TILLBAKA 2026-11-22:** med författarnas egna hårcellsmarkörer
> (Otof, Slc26a5, Myo15, Ocm) är HC-gruppen anrikad 2–3,5×, och cellerna var FACS-sorterade
> för just hårceller och stödjeceller. Detta mäter stödjecell mot hårcell som avsett. Se
> `extern_validering_revidering.md`.

## Resultat

Observerat ρ = **+0,4709**, 105 318 toppar, 1 367 celler.

| nollhypotes | medel | högsta av 200 | 95:e percentil | p |
|---|---|---|---|---|
| A: slumpdelning av celler | +0,006 | +0,223 | — | **0,005** |
| B: slumpmässiga markörtoppar | +0,033 | **+0,460** | +0,378 | **0,005** |

| kriterium | utfall |
|---|---|
| 1. p < 0,01 mot null A | PASS |
| 2. p < 0,01 mot null B | PASS |
| 3. ρ ≥ 0,25 | PASS |
| 4. Djupkontroll (+0,069) under hälften | PASS |

**Den externa valideringen återfår status GODKÄND.**

## Förbehållet, som ska läsas tillsammans med siffran

**Null B:s högsta värde är +0,4599. Observerat är +0,4709. Marginalen är 0,011.**

Noll av tvåhundra slumpmässiga toppmängder översteg det observerade värdet — men en kom
inom en hundradel. Och 95:e percentilen ligger på 0,378, vilket är högt.

Dessutom: **p = 0,005 är golvet för N = 200.** Med formeln (1 + antal ≥ observerat) / (1 + N)
kan p inte bli lägre. Kriteriet "p < 0,01" kunde alltså bara uppfyllas genom att noll
nolldragningar nådde upp — vilket skedde, men nätt och jämnt.

### Varför null B har en tung svans

Nollhypotesen är konservativ av konstruktion. En slumpmässigt vald topp kan råka vara
celltypsspecifik, och då producerar "slumpdelningen" en **äkta celltypsdelning**. Nollan
innehåller alltså verkliga signaler, inte bara brus. Den tunga svansen är väntad.

Det gör testet hårt — vilket var avsikten — men det betyder också att marginalen på 0,011
inte ska läsas som "knappt signifikant". Den ska läsas som: *det finns toppmängder i detta
dataset som delar celler ungefär lika bra som våra valda markörer gör.* Vilket är rimligt,
eftersom koklean vid P2 har fler celltypsskiljande regioner än de fyra gener vi valde.

## Den samlade bilden

Fem oberoende sätt att angripa resultatet, alla genomförda:

| test | utfall |
|---|---|
| slumpdelning av celler (N=200) | medel +0,006, p = 0,005 |
| slumpmässiga markörtoppar (N=200) | medel +0,033, p = 0,005 |
| enbart läsdjup | +0,069 |
| oavgjorda celler borttagna | +0,462 (mot +0,471) |
| åtta olika celltypningar | +0,404 till +0,488 |

Ingen av dem förklarar bort resultatet. Men den tunna marginalen mot null B:s extremvärde är
en påminnelse om att markörbaserad celltypning ur glest scATAC är ett skört verktyg.

## Vad som skulle göra detta entydigt

1. **Fler permutationer.** N = 2000 skulle ge ett p-värde med verklig upplösning i stället
   för golvvärdet 0,005. Det ska förregistreras separat — att köra om med högre N nu, efter
   att ha sett utfallet, vore optional stopping.
2. **Riktig celltypsannotering.** Mössen bär `Fgfr3-iCre; Ai14; Atoh1-GFP`. Finns den
   annoteringen hos författarna ersätter den hela den härledda delningen, och både null B och
   förbehållet blir överflödiga.

## Status

Extern validering: **GODKÄND**, med förbehållet ovan inskrivet i varje sammanfattning.
Självgranskningens punkt 4 är därmed åtgärdad.
