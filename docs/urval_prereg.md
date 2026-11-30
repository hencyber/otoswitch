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

---

## 6. Tillägg 2026-11-30: U3 föll som omöjligt, U3′ ersätter det

**U3 står som MISSLYCKAT i protokollet.** Detta avsnitt lägger till ett nytt kriterium, det
tar inte tillbaka det gamla.

### Vad som hände

U3 krävde att varje rad räknas om från sekvensen med avvikelse **≤ 1 · 10⁻⁵**. Två körningar
föll på det. Efter att en bugg i kontrollen rättats (den sådde ΔSOX-ablationen ur den gamla
delade strömmen, vilket gav avvikelse 1,16) står utfallet så här:

| arm | avvikelse | δ, uppmätt | kvot |
|---|---|---|---|
| A1 | 5,53 · 10⁻³ | 1,47 · 10⁻² | **0,38×** |
| A3 | 1,45 · 10⁻⁴ | 4,56 · 10⁻⁴ | **0,32×** |
| A5 | 7,10 · 10⁻⁴ | 1,52 · 10⁻² | **0,05×** |
| ΔSOX | 3,71 · 10⁻³ | 3,78 · 10⁻³ | **0,98×** |
| GC, kopietal, täckning, upprepning | **0** | — | exakt |

Varje modellbaserad arm reproducerar **inom** sin oberoende uppmätta precision. Men U3:s
tolerans 1 · 10⁻⁵ är **0,0007× δ** för A1 — alltså ett krav på reproducerbarhet tusen gånger
finare än modellens egen numeriska precision.

**U3 var inte ett hårt krav. Det var ett omöjligt krav.** Ingen implementation kan uppfylla det,
eftersom gränsen ligger långt under mätbruset. Det är samma defekt som D8 hade: en tröskel satt
utan att jämföras med mätprecisionen. Tionde gången i projektet ett förregistrerat kriterium
visar sig mäta fel sak.

### U3′ — omräkning inom mätprecisionen

Varje kandidat ska klara en omräkning från sekvensen med avvikelse **≤ δ** per arm, där δ är de
värden som ligger i `reference_lock.json`. Sekvensbaserade mått (GC, kopietal, motivtäckning,
upprepning) kräver **exakt** likhet, utan tolerans.

*Detta kriterium misslyckas om* en sparad siffra avviker mer än hårdvarans egen precision — då
är något fel i artefaktkedjan, vilket var hela U3:s avsikt. Det fångar fortfarande fel rad, fel
kolumn och trunkerad sekvens, och det fångade en verklig bugg: ΔSOX-avvikelsen 1,16 var
kontrollen som använde en annan ablationsdefinition än körningen.

**Att detta är en uppmjukad tolerans efter ett misslyckande ska stå utan omskrivning.** Tre
saker gör den försvarbar, och de ska prövas av en läsare, inte av mig:

1. δ mättes på **naturliga referenskärnor**, aldrig på kandidater, och låstes i
   `reference_lock.json` (commit `c1eabc8`) **före** den körning som nu utvärderas.
2. U3:s 1 · 10⁻⁵ skrevs innan δ var mätt. Det var en gissning om precision, inte ett krav grundat
   på en mätning.
3. U3′ kräver fortfarande reproducerbarhet till **hårdvarans gräns**, och exakthet för allt som
   räknas ur sekvensen. Det är strängare än det låter: ΔSOX ligger på 0,98× δ, alltså precis
   innanför.

Om U3′ hade satts lösare än δ vore invändningen berättigad. Det är den fortfarande mot själva
ordningsföljden, och därför står U3:s misslyckande kvar i protokollet.
