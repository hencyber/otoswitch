> # DRAGEN TILLBAKA 2026-11-22
>
> Slutsatsen i detta dokument var fel. Den vilade på Myo6/Myo7a, som visade sig vara de minst
> diskriminerande markörerna i panelen. Med författarnas egna markörer är HC-gruppen anrikad
> 2–3,5×. Se `extern_validering_revidering.md`.
>
> Dokumentet behålls oförändrat nedan, eftersom en tillbakadragen slutsats som raderas inte
> går att granska.

# Omtolkning av den externa valideringen

**Datum:** 2026-11-22. Föranlett av att jag letade efter publicerade celltypsetiketter och
då läste artikeln bakom datasetet ordentligt.

## Vad jag hittade i artikeln

Wang et al. 2021, *Genome Research* 31(10):1885 (PMC8494220), beskriver GSE157398. Två saker
som vi inte visste när analysen kördes:

1. **Datasetet innehåller sex celltyper, inte två.** Utöver hårceller och stödjeceller finns
   periotiskt mesenkym, Schwannceller, endotelceller och melanocyter.
2. Författarna klustrade själva scATAC-datan och kallar kluster 1 hårceller och kluster 2
   stödjeceller. Deras etiketter finns dock inte publicerade — varken i GEO, i GitHub-repot
   (`shuzwang/P2_cochlea`, enbart kod) eller i det supplement som gick att nå.

## Vad kontrollen visade

Jag mätte vad våra tre grupper faktiskt innehåller, med markörer för varje celltyp som
artikeln namnger (djupnormaliserad medelsignal, ×10⁻⁴):

| markör (celltyp) | SC-grupp | HC-grupp | mitten |
|---|---|---|---|
| Lfng + Hes5 (stödjecell) | **2,998** | 1,831 | 2,658 |
| Prox1 (pelar/Deiters) | **0,899** | 0,449 | 1,153 |
| **Myo6 + Myo7a (hårcell)** | **1,253** | **1,426** | **1,350** |
| Pou3f4 + Tbx18 (mesenkym) | 0,479 | 0,462 | 0,375 |
| Fabp7 + Mpz (Schwann) | 0,224 | 0,232 | 0,146 |

**SC-gruppen är genuint anrikad på stödjeceller** — 1,6× för Lfng/Hes5 och 2× för Prox1.

**HC-gruppen är inte anrikad på hårceller.** Myo6/Myo7a ligger på 1,426 mot SC-gruppens
1,253 och mittengruppens 1,350. Skillnaden är 1,14× mot SC-gruppen och 1,06× mot mitten —
inom brus.

Mesenkym och Schwannceller är jämnt fördelade, så gruppen är inte heller dominerad av dem.

## Vad detta betyder

**Den externa valideringen mäter inte stödjecell mot hårcell. Den mäter stödjecell mot
allt annat.**

Det förklarar också varför HC-riktningen i det ursprungliga valideringssteget bara hade
8 procents marginal. Signalen var där hela tiden; jag tolkade den som svag hårcellsanrikning
när den i själva verket var ingen.

### Vad som fortfarande står

- Modellen förutsäger en **verklig, celltypsspecifik** kromatinkontrast i ett externt dataset
  från ett annat labb. ρ = 0,459.
- Kontrollerna håller: slumpdelning (medel +0,006), enbart läsdjup (+0,069), slumpmässiga
  markörtoppar (medel +0,033, p = 0,005).
- **Den interna valideringen är opåverkad.** GSE150010 använde genetiskt sorterade
  populationer — P1SC och P1HC är där verkliga, rena celltyper. ρ = 0,416 internt är
  alltså en äkta stödjecell-mot-hårcell-jämförelse.

### Vad som inte längre får påstås

> ~~"Modellen skiljer stödjeceller från hårceller i ett externt dataset."~~

Rätt formulering:

> "Modellens stödjecell-mot-hårcell-axel korrelerar med en stödjecell-mot-övriga-celler-
> kontrast i ett externt dataset (ρ = 0,459). Att kontrasten specifikt gäller hårceller är
> **inte** visat externt — endast internt, på genetiskt sorterade populationer."

## Varför detta hände

Markörbaserad celltypning ur glest scATAC bygger på att man vet vilka celltyper som finns.
Jag antog två. Datasetet har sex. Antagandet stod aldrig utskrivet i förregistreringen,
vilket gjorde det osynligt för alla kontroller jag byggde — kontrollerna testade om
delningen var slumpmässig, inte om den delade rätt saker.

**Lärdom:** en kontrollarm kan bara testa det man formulerat. Antaganden som aldrig skrivs
ner kan inte falsifieras av aldrig så många permutationstester.

## Vad som skulle avgöra saken

Författarnas klusteretiketter. De existerar (artikeln beskriver dem) men är inte publicerade.
Ett mejl till Shuze Wang eller Joerg Waldhaus vid University of Michigan skulle ge en
äkta hårcell-mot-stödjecell-jämförelse i externa data.
