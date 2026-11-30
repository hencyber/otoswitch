# Resultat: urvalet till våtlabb — och ett fynd som stoppar leveransen

**Förregistrering:** `docs/urval_prereg.md`, commit `8f71663`. Urvalsskriptet committat `54d131a`,
innan någon kandidatlista fanns att titta på.
**Körd:** 2026-11-30. **Utfall: EJ LEVERERBAR.** U1 och U2 passerar, **U3 faller.**

**Listan ska inte skickas.** Och skälet är större än urvalet.

---

## 1. Urvalet i sig fungerade

| stratum | antal | marginal median | A1 median |
|---|---|---|---|
| 1 säte | **6** (alla godkända) | +0,0539 | +5,0609 |
| 2 säten | **10** | +0,0746 | +5,0565 |
| 3 säten | **14** (10 + 4 utfyllnad) | +0,0781 | +5,0578 |

| kriterium | krav | uppmätt | utfall |
|---|---|---|---|
| **U1** alla strata ≥ 3 | 3 | 6 / 10 / 14 | **PASS** |
| **U2** kvalitet bevarad | ≥ 80 % av topp-30 | **100,0 %** (0,0748 mot 0,0748) | **PASS** |
| **U3** varje rad omräknad | avvikelse ≤ 1e-5 | **se nedan** | **FAIL** |

U2 passerade med 100,0 % — stratifieringen kostade ingenting mätbart i marginal. Dos-responsserien
över kopietal 1/2/3 fanns alltså att få gratis.

---

## 2. U3 föll, och diagnosen är allvarligare än kriteriet

| arm | största avvikelse mot sparat värde |
|---|---|
| GC, kopietal, motivtäckning, upprepning | **0** |
| A3 | 1,4 · 10⁻⁴ |
| A5 | 7,5 · 10⁻⁴ |
| **A1** | **1,0 · 10⁻²** |
| **ΔSOX** | **8,8 · 10⁻¹** |

Allt som beräknas **ur sekvensen** stämmer exakt. Allt som går genom **modellen** avviker.

### Orsak 1: modellens svar beror på vilka andra sekvenser som delar batch

| jämförelse | största avvikelse i A1 |
|---|---|
| samma anrop två gånger | **0** |
| cuda, batch 512 mot batch 30 | **0** |
| cuda, batch 512 mot batch 8 | 7,2 · 10⁻⁴ |
| cuda mot cpu | 3,9 · 10⁻³ |
| sparat värde mot min omräkning | 1,0 · 10⁻² |

Modellen är **deterministisk** för en given enhet och batchindelning — samma anrop två gånger ger
bitidentiskt samma svar. Men den är **inte** oberoende av batchen: cuDNN väljer algoritm och
reduktionsordning efter tensorns form, så en sekvens får olika svar beroende på hur många andra
sekvenser som poängsätts tillsammans med den.

Spridningen över sex konfigurationer (cuda/cpu × batch 8/64/256/512), mätt på alla 290 godkända:

| arm | median | p95 | **max** |
|---|---|---|---|
| **A1** | 3,0 · 10⁻³ | 6,6 · 10⁻³ | **1,1 · 10⁻²** |
| A3 | 1,4 · 10⁻⁴ | 1,8 · 10⁻⁴ | 2,1 · 10⁻⁴ |
| A5 | 2,0 · 10⁻⁴ | 6,3 · 10⁻⁴ | 9,8 · 10⁻⁴ |

### Och det kolliderar med D8

D8:s tak är **+5,062 261**. Kandidaternas marginal till taket:

| | |
|---|---|
| median | **4,97 · 10⁻³** |
| minsta | 1,19 · 10⁻⁵ |
| **andel vars marginal är mindre än deras egen numeriska spridning** | **39,3 %** |

**För 114 av 290 kandidater avgörs D8 av vilken enhet och batchstorlek som råkade poängsätta
dem.** Det är inte ett utfall. Det är ett myntkast med fyra decimaler.

Att det uppstod är en direkt följd av att målfunktionen pressar A1 mot taket: när sökningen
optimerar *till* en gräns hamnar varje kandidat i gränsens omedelbara närhet, och då måste
mätprecisionen vara mycket finare än marginalen. Den är den inte.

### Orsak 2: ΔSOX är inte en egenskap hos kandidaten

ΔSOX avviker **0,88** — fyra storleksordningar mer än A1. Skälet är inte numeriskt.

`generera.dsox()` drar ablationsutfyllnaderna ur **en delad slumpström** i listans ordning. En
kandidat som är nummer 7 av 400 får andra utfyllnadssekvenser än om den är nummer 7 av 30.
ΔSOX är därmed en egenskap hos *kandidaten plus listan den råkade stå i*, inte hos kandidaten.

Det är samma klass av fel som jag fixade tidigare samma dag — då flyttade sig den betingade
medianen 9 % för att slumpgeneratorns tillstånd bytte, och jag åtgärdade det genom att
medelvärdesbilda fem dragningar. **Medelvärdet gjorde talet stabilare men inte oberoende av
ordningen**, och jag kontrollerade inte det andra.

---

## 3. Vad detta betyder för de 290 kandidaterna

Deras **sekvensbaserade** egenskaper står: GC, kopietal, motivtäckning och inre upprepning
stämmer exakt, så D4, D9a, D9b och D9c är orörda.

Deras **modellbaserade** egenskaper har en mätprecision som aldrig jämfördes med
tröskelmarginalerna:

| kriterium | tröskel | typisk marginal | numerisk spridning | robust? |
|---|---|---|---|---|
| D1 golv | +1,691 | ≈ +3,37 | 1,1 · 10⁻² | **ja** |
| D3 marginal | GC-grannarnas median | +0,075 | 2,1 · 10⁻⁴ | **ja** |
| D5 tak | +0,606 | ≈ 0,31 | 9,8 · 10⁻⁴ | **ja** |
| **D8 tak** | **+5,062** | **+0,005** | **1,1 · 10⁻²** | **NEJ** |
| **D2′ golv** | **+0,868** | ≈ +2,3 | **ordningsberoende** | **NEJ** |

Tre av fem kriterier har marginaler tusenfalt över bruset. **D8 och D2′ har det inte**, och de
kan därför inte bära en leverans.

---

## 4. Vad jag inte gör

Jag **sänker inte** D8:s tak för att skapa marginal, och jag **justerar inte** U3:s tolerans så
att körningen passerar. Bägge hade gjort listan leveransbar på papperet, och bägge hade varit
precis det regel 4 finns för att hindra.

Jag levererar inte heller de 30 kandidaterna med en fotnot. En lista där 39 % av raderna har ett
myntkast i ett säkerhetskriterium är inte en lista med ett förbehåll — den är fel sorts artefakt.

## 5. Vad som krävs, och varför det är en skärpning

Tre ändringar, alla förregistrerade i `docs/designspec_prereg.md` avsnitt 11 innan någon ny
körning:

1. **Kanonisk poängsättning.** Enhet och batchstorlek låses och skrivs in i
   `reference_lock.json`. En körning som använder något annat avbryts.
2. **D11, marginalkrav.** Ett tröskelutfall räknas bara när värdet ligger minst **δ** från
   tröskeln, där δ är den uppmätta numeriska spridningen för den armen. Kandidater inom ±δ
   rapporteras som **obestämda**, inte som godkända.
3. **ΔSOX blir en egenskap hos sekvensen.** Ablationsutfyllnaderna sås från sekvensens egen
   sha256, så värdet blir oberoende av listans ordning och storlek.

Punkt 2 och 3 gör kraven **strängare**, inte lösare. Konsekvensen är väntad och ska sägas i
förväg: eftersom målfunktionen pressar A1 mot taket kommer ett marginalkrav att göra en stor del
av de nuvarande kandidaterna obestämda, och sökningen måste i stället sikta **innanför** taket
med marginal. Antalet godkända kommer att falla.

## 6. Lärdomen

Regel 13 kräver att varje kriterium har ett konkret misslyckandescenario — att det mäter rätt
sak. **Den säger ingenting om att mätningen måste vara tillräckligt precis för att tröskeln ska
betyda något.** D8 mäter rätt sak, i rätt riktning, med ett biologiskt motiverat tak. Och
ändå var 39 % av utfallen brus, därför att sökningen pressade kandidaterna till en gräns vars
marginal är mindre än mätbruset.

Ett kriterium behöver alltså två saker, inte ett: ett misslyckandescenario, **och** en marginal
som är större än mätprecisionen. Det andra kontrollerade jag aldrig förrän en
valideringskontroll tvingade mig.

U3 fanns för att fånga "ett fel mellan körningen och filen". Den fångade något helt annat och
mycket viktigare. Det är argumentet för att skriva valideringskriterier även när man är säker på
att de kommer passera.

## Filer

- `results/urval_20261130-180404.json` (utfallet: EJ LEVERERBAR)
- `results/ap3/urval_vatlabb_20261130-180404.csv` (listan, **ska inte användas**)
- `results/ap3/godkanda_20261130-180317.csv` (alla 290 med sekvens)
- `scripts/urval.py`
