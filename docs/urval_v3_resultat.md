# Resultat: urvalet till våtlabb under D11′ (2δ)

**Förregistreringar:** `docs/designspec_prereg.md` avsnitt 12 (`5e4a67e`), implementerat i
`b82447d`. Urvalsregeln `docs/urval_prereg.md` (`8f71663`) med U3′ i avsnitt 6.
**Körd:** 2026-11-30. **Utfall: LEVERERBAR.** U1, U2 och U3′ passerar.

**Detta ersätter listan från körning 3.** Skälet står i avsnitt 4 och är inte kosmetiskt.

---

## 1. Utfallet

| | körning 3 (1 δ, δ över 400) | **körning 4 (2 δ, δ över 4 378)** |
|---|---|---|
| godkända | 311 | **285** |
| obestämda | 21 | **29** |
| flaggade | 65 | 87 |
| A1 median | +5,0424 | **+5,0136** |
| **marginal till A1-tröskeln** | 1,35 × δ(400) | **2,22 × δ, som minst 2,00 ×** |
| andel inom 2 δ från tröskeln | 86,2 % | **0,0 %** |
| kontrollarmar godkända | 0 / 800 | 1 / 800 |
| godkända per stratum (1/2/3) | 3 / 59 / 249 | **8 / 46 / 231** |

Det strängare kravet kostade **26 kandidater** av 311 — inte hälften, och inte det No-Go jag
flaggade som möjligt. Och det gav något oväntat tillbaka: **stratum 1 växte från 3 till 8
godkända.** Lägre A1-tak gör det lättare att nå kriterierna med ett enda SOX-säte, så
dos-responsseriens svaga ände blev dess starkaste förbättring.

## 2. Urvalet

| stratum | antal | marginal median | A1 median |
|---|---|---|---|
| 1 säte | **8** | +0,0531 | +5,0115 |
| 2 säten | **10** | +0,0723 | +5,0133 |
| 3 säten | **12** (10 + 2 utfyllnad) | +0,0826 | +5,0160 |

| kriterium | krav | uppmätt | utfall |
|---|---|---|---|
| **U1** alla strata ≥ 3 | 3 | **8** / 10 / 12 | **PASS**, inte längre på golvet |
| **U2** kvalitet bevarad | ≥ 80 % av topp-30 | **97,0 %** | **PASS** |
| **U3′** omräkning inom δ | per arm | största 0,58 × δ | **PASS** |

U2 blev 97,0 % i stället för 100,0 % — stratifieringen kostar nu något mätbart, eftersom
stratum 1 bidrar med åtta kandidater vars marginal är lägre. Det är priset för en verklig
dos-responsserie, och det är litet.

**U3′, varje rad omräknad ur sin sekvens:**

| arm | avvikelse | tolerans (δ) | kvot |
|---|---|---|---|
| A1 | 9,84 · 10⁻³ | 2,19 · 10⁻² | 0,45× |
| A3 | 1,50 · 10⁻⁴ | 5,53 · 10⁻⁴ | 0,27× |
| A5 | 1,01 · 10⁻³ | 1,63 · 10⁻² | 0,06× |
| ΔSOX | 6,71 · 10⁻³ | 1,16 · 10⁻² | 0,58× |
| GC, kopietal, täckning, upprepning | **0** | exakt | — |

## 3. Invändningen som drev omgången är åtgärdad

| | körning 3 | körning 4 |
|---|---|---|
| marginal till A1-tröskeln, median | 1,35 × δ(400) | **2,22 × δ** |
| samma, minimum | 1,00 × δ(400) | **2,00 × δ** |
| andel inom 1 δ | 0 % | **0 %** |
| andel inom 2 δ | 86,2 % | **0,0 %** |

Ingen kandidat ligger längre inom 2 δ från tröskeln, och minimimarginalen är exakt 2 δ.

**Men mönstret upprepas, och det ska sägas:** 94,4 % ligger inom 3 δ. Sökningen går alltid till
gränsen, var den än sätts — det är vad en optimerare gör. Att höja till 3 δ eller 4 δ flyttar bara
väggen igen och kostar A1 varje gång, utan att göra marginalen mer motiverad.

Den principiella stopppunkten är inte "så långt bort som möjligt" utan **en marginal som är
motiverad av en mätning**, och det är 2δ nu: δ är maxet över hela den naturliga kärnmängden, och
faktorn 2 motsvarar maxstatistikens egen urvalsspridning. Ytterligare iterationer vore siffror
utan nya skäl.

## 4. Varför listan från körning 3 ersätts

Körning 3 passerade sina kriterier och rapporterades som LEVERERBAR. Mätt mot det **korrekta**
δ (2,190 · 10⁻², över 4 378 kärnor) ser dess marginaler ut så här:

| | mot δ(400), som gällde då | **mot δ(4 378), som är rätt** |
|---|---|---|
| median | 1,35× | **0,91×** |
| minimum | 1,00× | **0,67×** |

**Körning 3:s kandidater låg alltså i brusbandet trots att de passerade D8.** De passerade mot
ett δ som underskattade spridningen med 1,49×. Utfallet var inte fel beräknat — det var rätt
beräknat mot ett fel tal.

Det är sjunde gången i dag ett resultat visat sig vila på en storhet jag inte kontrollerat
tillräckligt, och det enda som fångade det var att jag mätte δ:s urvalsberoende **innan** jag
höjde marginalen i stället för efter. Hade jag bara satt 2 × δ(400) hade ΔSOX-marginalen blivit
7,56 · 10⁻³ mot en faktisk spridning på 1,16 · 10⁻² — alltså fortfarande inne i bruset, i den arm
där underskattningen var störst.

## 5. Förbehåll som följer med listan

1. **Kandidaterna ligger på det nya hårda villkoret** (minimimarginal exakt 2 δ, 94,4 % inom
   3 δ). Väggen är flyttad och motiverad, inte avskaffad.
2. **GFI1-armen visar fortfarande ingenting** (kostnad +0,001 i A1; positionen väljs som den
   mest neutrala av 29 prövade). Frågan om hårcellsspecifik avstängning är obesvarad och kan
   inte besvaras med denna modell.
3. **En av 400 blandade kontrollsekvenser kvalificerade sig** (0,25 %), mot kandidaternas
   71,3 %. D6 passerar med två storleksordningar, men det är inte noll.
4. **Avsnitt 1.2 i `designspec_prereg.md` gäller oförändrat:** ingen kanal för skadad vuxen
   stödjecell, ingen *stria vascularis*, ingen funktionell transkription, ingen vektorkontext,
   mm10 enbart, orakel tränat på neonatala sorterade kokleaceller.

**Trettio in-silico-hypoteser över tre motivkopietal, varje rad omräknad ur sin sekvens inom en
uppmätt precision, med minst dubbel mätmarginal till varje modellbaserad tröskel. Inte trettio
validerade konstrukt.**

## Filer

- `results/urval_20261130-194343.json` (LEVERERBAR)
- `results/ap3/urval_vatlabb_20261130-194343.csv` — **listan**
- `results/ap3_generering_20261130-194323.json`, `results/ap3/godkanda_20261130-194323.csv`
- `results/matprecision_20261130-192942.json` (δ över 4 378 kärnor)
