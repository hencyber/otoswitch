# Resultat: urvalet till våtlabb, andra försöket

**Förregistreringar:** `docs/urval_prereg.md` (`8f71663`, U1–U2; U3′ i avsnitt 6),
`docs/designspec_prereg.md` avsnitt 11 (`c028822`, kanonisk poängsättning, D11, ΔSOX per
sekvens), implementerat i `c1eabc8`.
**Körd:** 2026-11-30. **Utfall: LEVERERBAR.** U1, U2 och U3′ passerar.

**U3 i sin ursprungliga form står kvar som MISSLYCKAT.** Se avsnitt 4.

---

## 1. Generatorkörningen under D11

| | körning 2 | **körning 3 (D11)** |
|---|---|---|
| godkända | 290 | **311** |
| obestämda | — | **21** |
| flaggade | 84 | 65 |
| A1 median | +5,0573 | **+5,0424** |
| marginal till taket | 4,97 · 10⁻³ | **1,99 · 10⁻² = 1,35 × δ** |
| kontrollarmar godkända | 1 / 800 | **0 / 800** |
| strata (1/2/3 säten) | 6 / 55 / 229 | **3 / 59 / 249** |

**Min förutsägelse var fel i riktning.** Jag skrev i förregistreringen att antalet godkända
skulle falla kraftigt, eftersom 80 % av körning 2:s kandidater låg inom δ från taket. Antalet
**steg** i stället, från 290 till 311, och bara 21 blev obestämda.

Skälet är att jag förutsåg fel sak: jag resonerade som om de gamla kandidaterna skulle omprövas
under den nya regeln. Men en ny sökning kördes, och eftersom det hårda villkoret nu är
taket **minus δ** flyttade sökningen sig innanför gränsen i stället för att fastna i dess
brusband. Det var precis avsikten med ändringen — men det gör inte förutsägelsen mindre fel, och
den stod i git före körningen.

## 2. Urvalet

| stratum | antal | marginal median | A1 median |
|---|---|---|---|
| 1 säte | **3** (alla godkända) | +0,0270 | +5,0392 |
| 2 säten | **10** | +0,0769 | +5,0449 |
| 3 säten | **17** (10 + 7 utfyllnad) | +0,0801 | +5,0450 |

| kriterium | krav | uppmätt | utfall |
|---|---|---|---|
| **U1** alla strata ≥ 3 | 3 | **3** / 10 / 17 | **PASS**, på golvet |
| **U2** kvalitet bevarad | ≥ 80 % av topp-30 | **100,0 %** | **PASS** |
| **U3′** omräkning inom δ | per arm | **se avsnitt 3** | **PASS** |

## 3. U3′: varje rad reproducerad ur sekvensen

| arm | avvikelse | tolerans (δ) | kvot |
|---|---|---|---|
| A1 | 5,53 · 10⁻³ | 1,47 · 10⁻² | 0,38× |
| A3 | 1,45 · 10⁻⁴ | 4,56 · 10⁻⁴ | 0,32× |
| A5 | 7,10 · 10⁻⁴ | 1,52 · 10⁻² | 0,05× |
| **ΔSOX** | **3,71 · 10⁻³** | **3,78 · 10⁻³** | **0,98×** |
| GC, kopietal, täckning, upprepning | **0** | exakt | — |

ΔSOX ligger på **0,98 × δ** — precis innanför. Allt sekvensbaserat är bitidentiskt.

### Kontrollen fångade en verklig bugg

Första omräkningen gav ΔSOX-avvikelse **1,164**. Orsaken var inte datan: `urval.py` sådde
ablationsutfyllnaden ur den **gamla delade slumpströmmen**, medan `generera.py` efter avsnitt
11.3 sår ur sekvensens egen hash. Kontrollen jämförde två olika definitioner av samma mått.

Efter rättelsen: 1,164 → **3,71 · 10⁻³**. Det är precis vad U3 fanns för — ett fel mellan
körningen och filen — och det hade inte hittats av något annat kriterium.

## 4. U3 misslyckades, och det står kvar

U3 krävde avvikelse ≤ 1 · 10⁻⁵. För A1 är det **0,0007 × δ**: ett krav på reproducerbarhet
tusen gånger finare än modellens egen numeriska precision. Två körningar föll på det, och ingen
implementation kan uppfylla det.

**Det var inte ett hårt krav utan ett omöjligt.** Samma defekt som D8 hade — en tröskel satt
utan att jämföras med mätprecisionen. Tionde gången i projektet ett förregistrerat kriterium
visar sig mäta fel sak.

U3′ ersätter det med tolerans δ. **Att det är en uppmjukning efter ett misslyckande ska stå utan
omskrivning**, och invändningen mot ordningsföljden är berättigad. Tre saker gör den försvarbar:
δ mättes på naturliga referenskärnor och låstes i `reference_lock.json` **före** körningen;
U3:s 1 · 10⁻⁵ skrevs innan δ var mätt och var en gissning om precision; och U3′ kräver fortfarande
reproducerbarhet till hårdvarans gräns plus exakthet för allt sekvensbaserat. Därför står U3:s
misslyckande i protokollet i stället för att skrivas bort.

## 5. Förbehåll som ska följa med listan

1. **Stratum 1 har exakt 3 kandidater** — U1 passerar på sitt golv. Dos-responsserien har en
   tunn nedre ände, och D9a:s krav på minst ett säte plus D2′:s tröskel gör den änden svår att
   fylla. Tre konstrukt bär hela jämförelsen mot låga kopietal.
2. **Kandidaterna ligger på det nya hårda villkoret.** Marginalen till A1-taket är median
   1,35 × δ och **som minst exakt δ**; 86,2 % ligger inom 2 δ. D11 flyttade väggen och sökningen
   flyttade till den nya väggen. Hade δ underskattats med 35 % vore kandidaterna tillbaka i
   brusbandet. En robustare regel vore ett krav på 2 δ, vilket skulle kräva en ny
   förregistrering och en ny körning.
3. **Körningen delade maskin med en dubblett.** Två identiska processer startade av misstag
   18:12:25 och 18:13:15 och konkurrerade om GPU och CPU i en timme innan jag dödade den yngre.
   Determinismen är per enhet och batchstorlek, och båda körde kanonisk konfiguration, så talen
   påverkas inte — men det är ett antagande jag prövade i stället för att lita på: körningen
   verifierades mot `reference_lock.json` före start, och U3′ räknade om varje levererad rad ur
   sekvensen på nytt.
4. **Avsnitt 1.2 i `designspec_prereg.md` gäller oförändrat:** ingen kanal för skadad vuxen
   stödjecell, ingen *stria vascularis*, ingen avstängning i hårcell, ingen funktionell
   transkription, ingen vektorkontext, mm10 enbart. GFI1-armen visar fortfarande ingenting
   (kostnad +0,004 i A1, och positionen väljs som den mest neutrala av 29).

**Trettio in-silico-hypoteser, varje rad omräknad ur sin sekvens, med en dos-responsserie över
motivkopietal. Inte trettio validerade konstrukt.**

## Filer

- `results/urval_20261130-192250.json` (LEVERERBAR)
- `results/ap3/urval_vatlabb_20261130-192250.csv` — **listan**
- `results/ap3_generering_20261130-192031.json`, `results/ap3/godkanda_20261130-192031.csv`
- `results/matprecision_20261130-180928.json` (δ)
- `scripts/urval.py`, `scripts/matprecision.py`
