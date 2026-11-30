# Resultat: vad skiljer exklusiva från promiskuösa enhancers

**Förregistrering:** `docs/exklusivitet_motiv_prereg.md`, commit `9b15e63`.
**Körd:** 2026-11-30. **Utfall: SIGNALEN ÄR FÖRKLARLIG** — 2 av 3 kriterier passerar.

---

## Kort

Exklusivitet är **distal och CpG-fattig**. Promiskuitet är **promotornära och CpG-rik**.

| mått | exklusiva | promiskuösa | medianskillnad | p | utfall |
|---|---|---|---|---|---|
| SOX2-träffar | 0,0000 | 0,0000 | +0,0000 | 1,0000 | **FAIL** |
| **CpG obs/förv** | **0,2111** | **0,3472** | **−0,1352** | **0,0010** | **PASS** |
| **log10 TSS-avstånd** | **4,4681** | **3,2279** | **+0,6807** | **0,0010** | **PASS** |

679 GC-matchade par, största parskillnad i GC 0,004. GC kan alltså inte driva något av utfallen.

**Översatt:** promiskuösa starka enhancers ligger i median **1,7 kb** från en TSS. Exklusiva
ligger **29 kb** bort. Och de promiskuösa är mätbart CpG-rikare vid samma GC-halt — alltså
CpG-öliknande.

Hypotesen i förregistreringen bekräftas: det som gör en stark kokleär region öppen också i
hjärnan är att den är en promotor, inte en vävnadsspecifik enhancer.

---

## M1 föll, men inte av det skäl siffran antyder

Medianen av SOX2-träffar är **0 i båda klasserna**, eftersom ungefär hälften av regionerna
saknar träff helt. Ett mediantest på en nollinflaterad räknevariabel kan inte upptäcka en
förskjutning.

Regel 12-kontroll med statistik som passar datan:

| mått | exklusiva | promiskuösa |
|---|---|---|
| medel SOX2-träffar | **0,649** | 0,489 |
| andel med ≥ 1 träff | **48,6 %** | 37,8 % |
| parat teckentest, 390 oavgjorda par | exklusiv hade mer i **237 (60,8 %)** | p **< 0,0001** |

**SOX2 ÄR anrikat i exklusiva enhancers.** Riktningen är den förregistrerade, och effekten är
tydlig med ett test som tål nollorna.

### Men M1 är och förblir ett misslyckat kriterium

Förregistreringen angav ett mediantest. Det föll. **Att i efterhand byta till teckentest och
kalla kriteriet godkänt vore precis det regel 4 finns för att hindra**, och jag gör det inte.
Utfallet står på 2 av 3.

Diagnosen rapporteras därför som en diagnos, tydligt skild från utfallet — men den måste
rapporteras, för att skriva *"SOX2 skiljer inte klasserna"* vore sakligt fel.

---

## Vad det betyder för designen

Före detta test var exklusivitetspoängen en svart låda. Nu finns en regel att optimera mot, och
den är tvådelad:

| egenskap | regel | belagd |
|---|---|---|
| **SC-selektivitet** | SOX-grammatik | ΔSOX +0,2572, 3,8× över bakgrund |
| **CNS-exklusivitet** | distal, CpG-fattig | 29 kb mot 1,7 kb; CpG 0,21 mot 0,35 |

Och en viktig nyans: **egenskaperna är inte oberoende.** M1:s misslyckandescenario förutsåg att
ett utfall utan SOX-skillnad skulle betyda att selektivitet och exklusivitet måste optimeras som
två separata mål. Diagnosen visar motsatsen — SOX2 är anrikat i båda. De pekar delvis åt samma
håll, vilket gör designproblemet lättare än det sämsta fallet.

**Konkret designregel som följer:** en kandidat ska bära SOX-grammatik och samtidigt se distal
och CpG-fattig ut. Att bara maximera SOX utan att hålla CpG nere riskerar en promotorliknande
sekvens — alltså precis den promiskuösa klassen.

---

## Begränsningar

1. **Tre förutsägelser, inte en genomsökning.** Hypotesdrivet. Att CpG och TSS-avstånd förklarar
   signalen betyder inte att de förklarar *allt* av de 0,7723 i AUROC.
2. **M1 mättes med fel statistik.** Sjunde gången i projektet ett förregistrerat kriterium mätt
   fel sak — och första gången felet var valet av *teststatistik* snarare än av jämförelse,
   region eller enhet.
3. **Ett motiv för SOX.** `MA0143.5`. Artikelns topprankade är Sox3, som vi inte har lokalt.
4. **Korrelation, inte kausalitet.** Att exklusiva är distala betyder inte att distans orsakar
   exklusivitet — båda kan följa av något tredje.
5. **En negativ vävnad.** Hel framhjärna, genomgående i projektet.
6. **679 par mot förra körningens 680.** En skillnad i rng-ordning vid rekonstruktionen. Inte
   materiell, men noterad.

## Filer

- `results/exklusivitet_motiv_20261130-120235.json`
- `scripts/exklusivitet_motiv.py`
