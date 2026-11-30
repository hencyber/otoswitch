# Förregistrering: hur poängsätts en 200–350 bp designad sekvens?

**Skriven:** 2026-11-30, före mätning. **Committas före första körningen.**

---

## 1. Fällan

Regel 11 anger kandidatlängd **200–350 bp**, så att enhancern plus en minimal promotor ryms
inom AAV:s ~4,4 kb. Modellen tränades på **1 000 bp**.

`train_planb.one_hot` fyller alltid en (4 × 1000)-matris och lämnar resten **all-noll** — samma
kodning som används för `N`. En 300 bp-kandidat poängsätts alltså som *"300 bp sekvens följt av
700 N"*.

Mätt på verkliga enhancers med känd poäng:

| element | hela 1 000 bp | centrala 300 bp, nollutfylld |
|---|---|---|
| **Eh5** | **+3,448** | **+0,348** |
| Eh7 | +2,586 | +1,086 |
| Eh1 | −0,522 | −0,592 |

**Signalen kollapsar tiofalt vid Eh5.** Hade designpipelinen byggts på detta skulle kandidater ha
rankats efter hur mycket utfyllnadsartefakt de råkar överleva, inte efter sitt innehåll — och
varje poäng i AP3 hade varit meningslös.

Det är en förutsättning som måste vara löst innan designspecifikationen skrivs, inte efter.

---

## 2. Frågan

> Vilken inbäddningsstrategi låter en 300 bp-kärna poängsättas så att resultatet speglar
> kärnan, inte utfyllnaden?

**Valideringen är inbyggd:** för verkliga enhancers vet vi den fulla 1 000 bp-poängen. En
användbar strategi ska, applicerad på deras centrala 300 bp, återge en poäng som korrelerar med
den fulla.

---

## 3. Strategierna

Alla fyller 1 000 bp med kärnan centrerad.

| strategi | flank |
|---|---|
| **nollutfyllnad** | inget — kärnan först, resten all-noll *(negativ kontroll, nuvarande beteende)* |
| **blandad flank** | dinukleotidbevarande blandning av kärnan själv, symmetriskt |
| **upprepning** | kärnan upprepad till 1 000 bp |
| **fast neutral flank** | samma genomiska flank för alla kandidater, från en region som är stängd i samtliga tolv GSE150010-mätningar |

Den fasta neutrala flanken är den enda som är identisk mellan kandidater, vilket gör poängen
jämförbar mellan dem — men den riskerar att bidra med egen signal. Blandad flank är
kandidatmatchad i komposition men olika för varje kandidat. Avvägningen är hela skälet att mäta i
stället för att välja.

---

## 4. Mängd och mått

**Mängd:** 400 starka SC-selektiva toppar dragna ur klass 2-lika mängden
(`data/processed/klass2_lika_toppar.bed`) med frö `RANDOM_SEED = 20261122`, alla på
**chr6/chr18** — modellens undanhållna kromosomer.

**Referens:** modellens `log2(P1SC/P1HC)` på hela det 1 000 bp-fönster toppen sitter i.

**Mått per strategi:** Spearman ρ mellan strategins poäng på den centrala 300 bp-kärnan och
referenspoängen, med 95 %-bootstrap-CI (1 000 omdragningar).

---

## 5. Kriterier

### I1 — nollutfyllnaden duger inte

Nollutfyllnadens ρ ska vara **lägre** än minst en annan strategis, med icke-överlappande CI.

*Detta kriterium misslyckas om* nollutfyllnad är lika bra som allt annat. Då är problemet jag
mätte i avsnitt 1 inte representativt, och nuvarande beteende kan behållas. Kontrollkriterium:
det prövar om fällan är verklig på fler än tre element.

### I2 — minst en strategi är användbar

Den bästa strategins ρ ska vara **≥ 0,70** med undre CI-gräns över 0,60.

*Detta kriterium misslyckas om* ingen strategi når dit. Då kan modellen inte poängsätta korta
sekvenser alls på ett sätt som speglar deras innehåll, och **AP3 kan inte använda den här
modellen för kandidatpoäng.** Alternativet blir att träna om vid 300 bp, vilket är ett eget
arbete. Tröskeln 0,70 är satt så att rangordningen i huvudsak bevaras — en designpipeline
behöver rangordna rätt, inte återge absoluta tal.

### I3 — strategin förstör inte polariteten

För den bästa strategin ska `Eh5` och `Eh7` ge **positiv** `log2(P1SC/P1HC)` och `Eh1` och `Eh3`
**negativ**, på deras centrala 300 bp.

*Detta kriterium misslyckas om* tecknen kastas om vid de fyra element vi har oberoende uppmätt
polaritet för (H3K27ac +3,55/+4,14 mot −4,09/−8,84; ATOH1 CUT&RUN bundet mot noll). En strategi
med hög korrelation men fel tecken vid de kanoniska elementen duger inte.

### Utfall

- **Poängsättning löst:** I1, I2 och I3 passerar. Den vinnande strategin låses för all AP3-poäng,
  och designspecifikationen kan skrivas.
- **Delvis:** I2 passerar men I3 faller → korrelation finns men polariteten är opålitlig vid de
  element som betyder mest.
- **No-Go:** I2 faller → modellen kan inte poängsätta 300 bp. Omträning vid kandidatlängd krävs
  innan AP3.

Inga trösklar justeras efter körning. **Strategin väljs på I2 ensamt** — högst ρ vinner — så att
valet inte kan styras av I3-utfallet i efterhand.

---

## 6. Vad jag redan vet

De tre talen i avsnitt 1, mätta på Eh5, Eh7 och Eh1. Jag vet **inte** hur någon strategi beter
sig över 400 toppar, och jag har inte beräknat någon korrelation.

Jag noterar också att en snabbkontroll med en godtycklig genomisk flank gav Eh5 +3,845 (mot
referensens +3,448) men Eh7 +1,598 (mot +2,586) — alltså att flankvalet spelar roll. Den flanken
är inte någon av strategierna ovan, eftersom den var kandidatspecifik och godtyckligt vald.

## 7. Vad testet inte avgör

1. **Det prövar kärnor ur verkliga enhancers, inte designade sekvenser.** En designad sekvens kan
   bete sig annorlunda. Det är den bästa validering som finns utan MPRA.
2. **1 000 bp är modellens träningslängd, inte en biologisk sanning.** Att en strategi bevarar
   rangordningen betyder att den bevarar *modellens* bedömning.
3. **Ingen av strategierna är konstruktkontexten.** En riktig AAV-kassett har minimal promotor,
   ITR och WPRE omkring enhancern. Modellen har aldrig sett vektorsekvens, och att poängsätta i
   den kontexten vore att extrapolera.
