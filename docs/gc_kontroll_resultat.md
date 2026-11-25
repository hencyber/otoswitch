# Resultat: exklusivitetssignalen är mer än GC-halt

**Förregistrering:** `docs/gc_kontroll_prereg.md`, commit `47199c7`.
**Körd:** 2026-11-25. **Utfall: SIGNALEN ÄR MER ÄN GC.** Alla tre kriterier passerar.

---

## Kort

| mängd | sekvens-AUROC | GC-AUROC |
|---|---|---|
| omatchad (2 637 toppar) | 0,8614 [0,8474; 0,8745] | 0,2168 [0,1996; 0,2336] |
| **GC-matchad (680 par)** | **0,7723** [0,7462; 0,7972] | **0,4993** [0,4680; 0,5272] |

När GC-halten hålls konstant faller sekvensens AUROC från 0,8614 till **0,7723** — en förlust
på 0,089. Det som återstår ligger långt över slump, med undre CI-gräns 0,7462.

**Min tyngsta invändning mot det förra resultatet höll alltså inte.** GC bidrar, men
exklusivitetssignalen är inte bassammansättning i förklädnad.

---

## Utfall mot förregistrering

| kriterium | krav | uppmätt | utfall |
|---|---|---|---|
| **G1** matchningen fungerar | GC-AUROC i [0,45; 0,55] | **0,4993** | **PASS** |
| **G2** signalen överlever | ≥ 0,65, undre CI > 0,55 | **0,7723**, undre 0,7462 | **PASS** |
| **G3** kanoniska håller | över medianen bland GC-lika | Eh5 **85,0:e**, Eh7 **96,7:e** | **PASS** |

### Matchningen, kontrollerad och inte antagen

680 par av 769 möjliga. Median-GC **0,4495 i båda klasserna**, största parskillnad **0,004**.
GC:s egen AUROC blev 0,4993 — i praktiken slantsingling. G1 fanns just för att detta skulle
kontrolleras i stället för förutsättas.

### De kanoniska elementen hittas inte på sin bassammansättning

| element | GC | poäng | median bland GC-lika | n GC-lika | percentil |
|---|---|---|---|---|---|
| Eh5 | 0,4290 | 0,8426 | 0,7056 | 499 | **85,0** |
| Eh7 | 0,4330 | 0,8926 | 0,6947 | 516 | **96,7** |

Jämfört med 500-tals toppar med nära identisk GC-halt ligger de fortfarande högt. Klassificeraren
hittar dem alltså inte för att de har ovanlig komposition.

---

## Vad detta betyder

Slutsatsen i `exklusivitet_resultat.md` — att AP3:s säkerhetsarm är byggbar — **står, och står
nu starkare** eftersom dess uttalade svaghet har prövats i stället för noterats.

Men kvalificeringen kvarstår i praktisk form: **GC förklarar 0,089 av AUROC.** En
designoptimerare som får poäng för exklusivitet kan fortfarande vinna något på att sänka
GC-halten. Det är inte längre ett hot mot slutsatsen, men det är ett krav på pipelinen:

> Designkandidater ska jämföras mot naturliga klass 2-enhancers **vid matchad GC-halt**, och
> exklusivitetspoängen ska stiga inom den begränsningen. Den regeln är nu motiverad av en
> mätning, inte av en misstanke.

---

## Begränsningar

1. **Modellen är tränad på omatchad data.** Den fick alltså lära sig GC som genväg och behöll
   ändå 0,7723 utan den. En modell tränad direkt på GC-matchad data kunde vara bättre — det är
   uppföljningen, inte detta test.
2. **680 par av 769.** 89 exklusiva toppar saknade GC-match inom ±0,005 och uteslöts. De är
   systematiskt de med mest extrem GC-halt, vilket gör den matchade mängden något smalare än
   hela fördelningen.
3. **En negativ vävnad.** Hel framhjärna, som förut. Exklusivitet mot hjärna är inte
   exklusivitet mot allt.
4. **Ingen mekanism.** Vi vet nu att något utöver GC finns. Vad det är — motiv, repetitiv
   struktur, dinukleotidmönster — är oprövat. En motivanalys av vad som skiljer exklusiva från
   promiskuösa starka enhancers är det naturliga nästa steget.
5. **Ingen MPRA.** Modellen kan screena, inte validera.

## Filer

- `results/gc_kontroll_20261125-023640.json`
- `scripts/gc_kontroll.py`
- Modellen är oförändrad: `results/exklusivitet/model_best.pt` (epok 2)
