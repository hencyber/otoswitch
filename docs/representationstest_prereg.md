# Förregistrering: förklarar signalrepresentationen replikeringens magnitudfall?

**Skriven:** 2026-11-24, före mätning. **Committas före första körningen.**

---

## 1. Den öppna frågan

Replikeringen (`a982bb0`) gav: **riktningen replikerar, storleken inte.**

| | skillnad klass 2 mot matchad bakgrund |
|---|---|
| GSE150010, log2(P1SC/P6SC) | **−0,248** |
| GSE224563, log2(P1SC/P8SC) | **−0,048** |

R2 krävde att magnituden skulle ligga inom [0,131; 0,524]. Den landade 2,7× under.

Projektets dokument säger att detta "troligast" är en artefakt av GSE150010:s toppanrop. **Det
är en gissning.** Den här analysen gör den till en mätning.

---

## 2. Hypotesen, och varför den är rimlig

De två måtten skiljer sig på tre sätt: labb/protokoll, ålder (P6 mot P8), och **hur signalen
representeras**.

Det tredje är inte en detalj:

- GSE150010:s H3K4me1 finns bara som `.narrowPeak`. Vår `_profile` ger **noll** i varje bin utan
  anropad topp. Toppar täcker **4,79 %** av chr6+chr18 vid P1SC och **4,06 %** vid P6SC —
  alltså är signalen noll på **~95 % av genomet**.
- GSE224563:s H3K4me1 finns som bigWig, med kontinuerlig täckning överallt.

En log2-kvot mellan två nästan överallt nollade profiler beter sig helt annorlunda än mellan två
kontinuerliga. Där en region tappar sin toppanropning helt går kvoten mot pseudocount-taket;
där täckningen bara sjunker något ger kontinuerlig signal en måttlig kvot.

**Hypotes:** representationen, inte biologin, bär merparten av skillnaden mellan −0,248 och
−0,048.

---

## 3. Designen: håll allt annat konstant

Hela testet körs **inom GSE224563**, så labb, protokoll, sortering och åldrar är identiska
mellan de två armarna. Det enda som varierar är representationen.

| arm | signal |
|---|---|
| **A kontinuerlig** | bigWig-medelvärde över regionen (detta är redan kört: −0,048) |
| **B topplik** | bigWig tröskladd så att allt under tröskeln sätts till noll, därefter max per 100 bp-bin — samma operation `_profile` gör på narrowPeak |

**Tröskeln väljs för att matcha GSE150010:s toppteckning**, per stadium, inte för att få ett
utfall: den sätts som den percentil i filens egen fördelning där andelen genom över tröskeln är
**4,79 % för P1SC** och **4,06 % för P8SC** (mätt ur GSE150010:s P1SC- respektive
P6SC-toppar, `docs/representationstest_prereg.md` avsnitt 2). Det är en datadriven matchning med
ett förspecificerat mål.

Regioner, bakgrund, kalibermatchning och pseudocount är oförändrade från `a982bb0`.
Klass 2-mängden är den i `data/processed/klass2_lika_toppar.bed`.

---

## 4. Kriterier

### P1 — tröskeln träffar sitt mål

Andelen av chr6+chr18 över tröskeln ska ligga inom **±20 %** av målfraktionen i båda stadierna
(alltså 3,83–5,75 % för P1SC och 3,25–4,87 % för P8SC).

*Detta kriterium misslyckas om* fördelningen inte tillåter en matchande tröskel — till exempel
om bigWig-värdena är så koncentrerade att andelen hoppar över intervallet. Då jämförs inte de
två representationerna på lika villkor, och R1/R2 är inte tolkbara.

### R1 — representationen förstorar effekten

Magnituden i arm B ska vara **större** än i arm A: |diff_B| > |diff_A|.

*Detta kriterium misslyckas om* trösklingen inte ändrar magnituden. Då är representationen inte
förklaringen, och skillnaden mellan −0,248 och −0,048 måste bero på labb, protokoll eller
åldersskillnaden P6 mot P8. Det vore ett lika användbart svar — det skulle betyda att vårt
ursprungsfynd var en verklig men labbspecifik observation snarare än ett mätartefakt.

### R2 — förstoringen räcker för att förklara fallet

Arm B:s magnitud ska nå **in i** det ursprungliga R2-fönstret [0,131; 0,524].

*Detta kriterium misslyckas om* trösklingen förstorar effekten men inte tillräckligt — säg till
−0,09. Då är representationen en **delförklaring**, och resten ligger i labb, protokoll eller
ålder. Det är det mest sannolika utfallet av de tre, och det ska rapporteras som en
delförklaring och inte som ett svar.

### Utfall

- **Representationen förklarar fallet:** P1, R1 och R2 passerar. Vårt −0,248 var då i allt
  väsentligt en konsekvens av att mäta på toppanrop, och `sjalvgranskning.md`-punkten om
  "toppanrop i stället för läsningar" är därmed inte en teoretisk invändning utan en kvantifierad
  felkälla.
- **Delförklaring:** P1 och R1 passerar, R2 faller. Rapporteras med den andel av gapet som
  representationen täcker.
- **Representationen förklarar inte fallet:** R1 faller. Då står vårt ursprungsfynd som en
  verklig labbspecifik observation, och förklaringen ska sökas i protokoll eller ålder.
- **Ej tolkbart:** P1 faller.

Inga trösklar justeras efter körning. Percentilmålen 4,79 % och 4,06 % är mätta före denna
förregistrering och låsta här.

---

## 5. Vad testet inte kan avgöra

1. **Det separerar inte labb från ålder.** Faller R2 vet vi att representationen bara är en
   delförklaring, men inte om resten är protokoll eller P6-mot-P8.
2. **Det validerar inte vilken representation som är "rätt".** Kontinuerlig täckning är
   närmare rådata och därmed att föredra, men testet mäter bara hur mycket valet betyder — inte
   vilket av −0,248 och −0,048 som är det sanna biologiska svaret. Den frågan kräver läsningar,
   som för P6 inte finns.
3. **Det ändrar inte något förregistrerat utfall.** M1, M2, R1–R3 står som de står. Detta är en
   metodanalys av varför de ser ut som de gör.

## 6. Rapportering

JSON till `results/`: båda armarnas medianer och skillnader, den valda tröskeln och den uppnådda
genomandelen per stadium, alla tre kriterier, regionantal, sha256 för toppmängden, genombygge,
git-commit, tidsstämpel. Plus `docs/representationstest_resultat.md`.
