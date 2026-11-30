# Förregistrering: urvalet till våtlabb

**Skriven:** 2026-11-30, före varje urval. **Committas före körning.**

Körning 2 gav 290 godkända kandidater (`docs/ap3_generering_v2_resultat.md`). Den
förregistrerade topplistan rangordnar dem på exklusivitetsmarginalen och är och förblir
körningens primära utfall. Detta dokument låser en **kompletterande** lista: den som faktiskt
skulle skickas till ett våtlabb.

---

## 1. Varför en annan lista än topplistan

Topplistans 50 kandidater har SOX2-kopietal 1 / 12 / 37 i strata 1 / 2 / 3. Bland samtliga 290
godkända är fördelningen 6 / 55 / 229. Rangordning på enbart marginal ger alltså **37 av 50
kandidater med maximalt kopietal** — en lista med nästan en enda konstruktionsgrad.

Det är ett problem för ett våtlabb av två skäl:

1. **Ingen dos-responsinformation.** Om alla konstrukt har tre säten går det inte att se om
   aktiviteten beror på kopietal eller på resten av sekvensen. En serie över 1, 2 och 3 säten
   besvarar den frågan med samma antal konstrukt.
2. **Kopietalet är den mest misstänkta parametern.** Kandidaterna ligger vid 99,9:e percentilen
   av naturligt kopietal (`ap3_generering_v2_resultat.md` avsnitt 3), och mättnaden visade sig
   vara en egenskap hos målfunktionen, inte ett krav från kriterierna: kandidater med **ett**
   säte klarar D2′ i 100 % av fallen. Att testa bara den mättade änden vore att lägga labbtid på
   det enda vi redan vet är extremt.

## 2. Urvalsregeln

**Mål: 30 kandidater.** Inom regel 11:s intervall 20–50, och tre jämna strata om 10.

| steg | regel |
|---|---|
| 1 | Strata efter SOX2-kopietal: **1**, **2**, **3**. Endast godkända kandidater (`qualified`). |
| 2 | Ur varje stratum: **min(10, tillgängliga)**, rangordnade på **exklusivitetsmarginal** (A3 − GC-grannarnas median), fallande. |
| 3 | Underskott fylls från det **största** stratumet, i samma rangordning, till totalt 30. |
| 4 | Lika marginal bryts på: högre ΔSOX, sedan lägre A5, sedan sekvensens sha256 (determinism). |

Marginalen är samma mått som den förregistrerade topplistan rangordnar på. **Inget nytt
rangordningsmått införs**, och ingen tröskel ändras: alla 30 är kandidater som redan passerat
D1–D9 med det committade `reference_lock.json`.

## 3. Vad som rapporteras

Per kandidat: sekvens, stratum, rang inom stratum, samtliga armar (A1, A3, A3-marginal, A4, A5,
ΔSOX, kopietal, motivtäckning, upprepning), vilken GC-grannmängd D3 utvärderades mot, och
GFI1-varianten. Plus strata-storlekarna före urvalet.

## 4. Kriterier

### U1 — alla tre strata är representerade

Varje stratum ska bidra med **minst 3** kandidater.

*Detta kriterium misslyckas om* stratum 1 är för litet — det har bara 6 godkända, och om färre
än 3 av dem överlever rangordningen finns ingen dos-responsserie att leverera. Då ska listan
rapporteras som tvåstratummig, **utan** att fyllas ut med fler 3-sätes-kandidater för att nå 30.
Biologiskt skäl: en serie utan den nedre änden besvarar inte kopietalsfrågan, och att dölja det
med fler konstrukt i den övre änden vore att sälja en dos-responsserie som inte är en.

### U2 — urvalet sänker inte kvaliteten mätbart

Medianmarginalen i de 30 ska vara **minst 80 %** av medianmarginalen i den förregistrerade
topp-30.

*Detta kriterium misslyckas om* stratifieringen tvingar in kandidater som är påtagligt sämre på
det mått vi faktiskt rangordnar på. Då är priset för dos-responsen för högt, och valet mellan de
två listorna är ett som ska läggas fram öppet i stället för avgöras här. Tröskeln 80 % är satt
så att en måttlig kvalitetsförlust accepteras — stratifieringens vinst är information, inte
poäng — men ett ras inte passerar obemärkt.

### U3 — varje rad är oberoende validerad

Varje kandidat i listan ska klara en **omräkning från sekvensen** mot de låsta trösklarna: alla
armar räknas om från grunden och jämförs med de sparade värdena.

*Detta kriterium misslyckas om* en sparad siffra inte går att återskapa ur sekvensen. Då är
något fel i artefaktkedjan — fel rad, fel kolumn, trunkerad sekvens — och listan är inte
leveransbar oavsett hur bra talen ser ut. Detta är den enda kontrollen som fångar ett fel mellan
körningen och filen, och den behövs: körningarna sparade först bara topplistans 50 sekvenser, så
240 av 290 godkända kandidaters sekvenser fanns inte kvar.

## 5. Vad listan inte blir

Avsnitt 1.2 i `designspec_prereg.md` och avsnitt 6 i `ap3_generering_v2_resultat.md` gäller
oförändrat: ingen kanal för skadad vuxen stödjecell, ingen *stria vascularis*, ingen avstängning
i hårcell, ingen funktionell transkription, ingen vektorkontext, och varje kandidat ligger vid
A1-takets gräns.

Stratifieringen gör listan **mer informativ**, inte mer validerad. Trettio in-silico-hypoteser
är fortfarande trettio in-silico-hypoteser.
