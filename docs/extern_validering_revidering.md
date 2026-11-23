# Revidering av omtolkningen — jag korrigerade åt fel håll

**Datum:** 2026-11-22, efter att ha läst supplementet och författarnas kod.
**Slutsats: min omtolkning var delvis fel. Den dras tillbaka.**

## Vad jag påstod tidigare idag

Att den externa valideringen mätte *stödjecell mot övriga celler*, inte mot hårceller.
Grunden var att HC-gruppen inte var anrikad på **Myo6 och Myo7a** (1,14× mot SC-gruppen).

## Vad som framkom i de nya filerna

**1. Cellerna var FACS-sorterade för exakt de två celltyperna.** Ur supplementets metoddel:

> *"The FACS gating strategy was designed to isolate and pool together cells expressing
> tdTomato+, tdTomato+/GFP+, and GFP+"*

tdTomato märker stödjeceller (Fgfr3-iCre), GFP märker hårceller (Atoh1-GFP). Datasetet är
alltså **konstruerat** för att innehålla hårceller och stödjeceller, inte en godtycklig
vävnadsblandning. De övriga klustren är sorteringsförorening.

**2. Författarna hade en egen markörpanel i koden** (`Seurat_pipeline.R`): Otof och Slc26a5
för inre respektive yttre hårceller, Insm1 och Ikzf2 för subtyp. Den fanns tillgänglig hela
tiden; jag valde egna markörer utan att kontrollera deras lämplighet.

## Omtest med rätt markörer

Djupnormaliserad medelsignal ×10⁻⁴, kvot HC-grupp / SC-grupp:

| hårcellsmarkör | SC-grupp | HC-grupp | kvot |
|---|---|---|---|
| **Ocm** | 0,029 | 0,100 | **3,45×** |
| **Slc26a5** (yttre HC) | 0,149 | 0,306 | **2,06×** |
| **Otof** (inre HC) | 0,211 | 0,426 | **2,02×** |
| **Myo15** | 0,073 | 0,146 | **2,01×** |
| Insm1 | 0,471 | 0,623 | 1,32× |
| *Myo6 + Myo7a (mitt tidigare test)* | 1,253 | 1,426 | *1,14×* |
| Ikzf2 | 0,444 | 0,325 | **0,73× — emot** |

| stödjecellsmarkör | kvot |
|---|---|
| Prox1 | 0,50× |
| Lfng + Hes5 | 0,61× |
| Sox10 | 0,63× |

**Fyra oberoende hårcellsmarkörer visar 2–3,5× anrikning i HC-gruppen.** Tre
stödjecellsmarkörer pekar konsekvent åt motsatt håll. En markör (Ikzf2) går emot.

Myo6/Myo7a — de markörer hela min omtolkning vilade på — visar sig vara de **minst**
diskriminerande i panelen.

## Vad som nu gäller

Den externa valideringen mäter **stödjecell mot hårcell**, som ursprungligen avsett.
Omtolkningen dras tillbaka. ρ = 0,459 står som en äkta celltypsjämförelse.

Kvarstående förbehåll, oförändrade:
- Grupperna är anrikade, inte rena. Sorteringsförorening finns.
- Den skarpa nollhypotesens högsta av 200 låg 0,011 under det observerade.
- Ikzf2 pekar åt fel håll och är inte bortförklarad.

## Vad jag gjorde fel, två gånger

**Första gången:** jag valde valideringsmarkörer (Myo6, Myo7a) utan att kontrollera om de
diskriminerar hårceller i ATAC-data vid P2. De gör det knappt.

**Andra gången:** när det testet gav ett svagt utslag drog jag en stark slutsats — att hela
kontrasten var något annat — i stället för att först ifrågasätta markörerna. Jag tillämpade
skepsis på resultatet men inte på mitt eget mätinstrument.

Att korrigera sig är rätt. Att korrigera sig på lika tunt underlag som det man korrigerar är
inte bättre, bara snabbare. Båda riktningarna kräver samma bevisbörda.

**Lärdom:** ett mätinstrument ska valideras innan det används för att ifrågasätta ett
resultat. Och när upphovsmännen till ett dataset har publicerat sin egen markörpanel är det
den man ska använda — inte en man själv kommit på.


## Efterkontroll 2026-11-23: hårcellsidentiteten oberoende bekräftad

Egen klustring av scATAC-datan (se `klustring_resultat_v2.md`) ger ett hårcellskluster där
**Ocm skiljer 47 gånger** mot stödjecellsklustret (0,175 mot 0,004) och Slc26a5 3,67 gånger.

Det bekräftar oberoende att datasetet innehåller en ren hårcellspopulation, och att
revideringen ovan var rätt: HC-gruppen är hårceller.

Samma analys visade också varför stödjecellssidan är svårmätt: **tillgänglighet vid
stödjecellsgener skiljer inte celltyperna vid P2.** Hårceller har öppet kromatin vid Hes5
(1,114 mot stödjecellernas 1,667) och Prox1 (0,648 mot 0,858). Den diskriminerande axeln i
denna vävnad är hårcell mot icke-hårcell.
