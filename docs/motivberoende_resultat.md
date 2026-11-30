# Resultat: modellens SC-selektivitet är SOX-driven

**Förregistrering:** `docs/motivberoende_prereg.md` (`fa292ec`) med tillägg (`f293f60`).
**Körd:** 2026-11-25. **Utfall: DESIGNREGELN HÅLLER.** Alla tre kriterier passerar.

---

## Kort

| mängd | n | `d_sox` | `d_rand` | **skillnad** | 95 %-CI |
|---|---|---|---|---|---|
| **A klass 2-lika** | 2 018 | 0,2587 | 0,0073 | **+0,2572** | [+0,2247; +0,2892] |
| **B matchad bakgrund** | 1 322 | 0,0636 | 0,0036 | **+0,0679** | — |

Att förstöra SOX2-ställen sänker modellens `log2(P1SC/P1HC)` med 0,26 enheter. Att förstöra
**lika många baser någon annanstans i samma sekvens** sänker med 0,007 — praktiskt taget noll.

Och effekten är **3,8× större i klass 2-lika toppar än i matchade icke-klass-2-toppar.**

---

## Utfall mot förregistrering

| kriterium | krav | uppmätt | utfall |
|---|---|---|---|
| **S1′** SOX-beroende | median > 0, CI utesluter noll | **+0,2572** [+0,2247; +0,2892] | **PASS** |
| **S2′** polaritet | större i A än i B | 0,2572 mot 0,0679 | **PASS** |
| **S3′** golvet | blandning ≥ ΔSOX | **1,9688** mot 0,2587 | **PASS** |

Dinukleotidblandning sänker 7,6× mer än SOX-ablation. Golvet fungerar: modellen läser
sekvensordning, inte bara bassammansättning.

---

## Vad det betyder för målet

Tre förutsättningar för att designa en syntetisk enhancer är nu prövade, var för sig
förregistrerad:

| förutsättning | status | mått |
|---|---|---|
| Oraklet slår bästa publika modellen på rätt celltyper | **håller** | +0,198 mot AlphaGenome 2, validerad i annat labb |
| Oraklet kan bedöma sekvenser utanför kända toppar | **håller** | AUROC 0,9594 öppet mot stängt |
| **Oraklets selektivitet följer en förklarlig regel** | **håller** | SOX-beroende +0,2572, 3,8× över bakgrund |

Den tredje var den som saknades, och den är avgörande. Utan den vore varje designkandidat bra
*av okänt skäl* — och en kandidat man inte kan förklara kan man inte heller förbättra, felsöka
eller försvara.

**Nu finns en regel modellen bevisligen följer, och den är densamma som litteraturen pekar på:**
SOX dominerar klass 2-toppar (PNAS 2024: Sox3 p = 1e-631, SOX-motiv i över 60 %), vi har
verifierat anrikningen själva (37,6 % mot 28,9 %, p = 0,001), och nu vet vi att modellens
prediktion faktiskt hänger på dem.

Design kan utgå från SOX-grammatik och bli förklarlig.

---

## Originaldesignen var inte utvärderingsbar — och varför det står här

Första körningen gav `NO-GO FOR MOTIVBASERAD DESIGN`. **Det utfallet var ogiltigt.**

SOX2-träffar per element: Eh5 **1**, Eh7 **0**, Eh1 **0**, Eh3 **1**. Man kan inte ablatera ett
motiv som inte finns — vid Eh7 är ΔSOX identiskt med WT per konstruktion, och percentilen 0 %
är ett artefakt av det.

Orsaken är statistisk: klass 2-toppar har **0,64 SOX2-träffar i snitt** och 46,2 % har minst en.
Att välja fyra element och förvänta sig ablaterbara motiv i alla var ett designfel. Den tidigare
SOX2-anrikningen kunde mätas just för att den aggregerade över 4 378 toppar.

Tillägget bytte **analysenheten** från fyra element till ~2 000 toppar, med parad design där
varje topp är sin egen kontroll. **Ingen tröskel ändrades.** Både originalet och tillägget ligger
i git, i ordning, så bytet går att granska.

Det är sjätte gången i projektet ett förregistrerat kriterium visat sig mäta fel sak — och
första gången felet var *för lite data per enhet* snarare än fel jämförelse.

---

## De fyra kanoniska elementen — illustration, inte test

| element | klass | SOX2 | WT | ΔSOX | sänkning |
|---|---|---|---|---|---|
| Eh5 | 2 | 1 | +3,448 | +3,154 | +0,295 |
| Eh7 | 2 | **0** | +2,586 | +2,586 | 0,000 |
| Eh1 | 1 | **0** | −0,522 | −0,522 | 0,000 |
| Eh3 | 1 | 1 | −0,541 | −0,718 | +0,177 |

Noterbart: modellen ger Eh5 och Eh7 starkt positiv SC-selektivitet (+3,4 och +2,6) och Eh1/Eh3
negativ (−0,5) — **samma polaritet som vår H3K27ac-mätning** (+3,55/+4,14 mot −4,09/−8,84), och
samma som ATOH1 CUT&RUN. Tre oberoende mått på samma uppdelning.

Men Eh7 har noll SOX2-träffar och behåller ändå +2,586. Dess selektivitet kommer alltså från
något annat än SOX2 `MA0143.5` — vilket är helt förenligt med att artikelns topprankade motiv är
**Sox3**, inte Sox2, och att SOX-familjen delar kärnmotivet `CCWTTGT`.

---

## Begränsningar

1. **Effekten är modest i absoluta tal.** 0,26 log2-enheter, inte en kollaps. Verkliga enhancers
   har redundant grammatik — flera ställen, flera faktorer. Jämför att Flotoswitch rapporterar
   3,48 → 0,39 på sin *konstruerade* sekvens: en designad sekvens kan vara helt beroende av ett
   motiv på ett sätt en naturlig enhancer inte är. Det är inte en invändning mot vårt tal utan en
   påminnelse om vad det mäter.
2. **Ett motiv, en matris.** SOX2 `MA0143.5`. Artikelns topprankade är Sox3, som vi inte har
   lokalt. En familjeomfattande ablation vore starkare, och Eh7:s noll träffar visar varför.
3. **Modellen, inte cellen.** Ett SOX-beroende i modellen betyder att modellen lärt sig läsa SOX.
   Att SOX är nödvändigt i cellen är visat i zebrafisk för `eh7` (PNAS 2024, mutation av alla
   SOX-ställen slog ut GFP-uttryck) — men inte av oss.
4. **En modell, ett frö.** `model_best.pt`. Spridningen mellan frön är omätt.
5. **Det prövar inte om en designad sekvens fungerar.** Det kräver MPRA eller reporter.

## Filer

- `results/motivberoende_v2_20261125-013009.json` (gällande)
- `results/motivberoende_20261125-012649.json` (originaldesignen, ej utvärderingsbar)
- `scripts/motivberoende.py`, `scripts/motivberoende_v2.py`
