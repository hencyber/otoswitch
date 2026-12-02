# Resultat: målet var inte flaskhalsen — finjusteringen var det

Förregistrering `d9a6a82` (`docs/mal_vs_komposition_prereg.md`), skript committat `bd49288`
och `9beb961` före körning, resultat `results/mal_vs_komposition_20261202-163022.json`.
Genombygge mm10. `chr6`/`chr18` **orörda**.

## 1. Utfall

Allt out-of-fold över `530` positiva och `2 646` GC-matchade negativa på `train`,
`4` kromosomhållna folds.

| arm | förträning | uppgiftsfönster | mål | AUROC | 95 %-CI |
|---|---:|---:|---|---:|---|
| `A` fryst ensemble | 199 956 | 0 | regression | 0,7819 | [0,7610; 0,8016] |
| **`A′` finjusterad** | 199 956 | ≈2 400 | **regression** | **0,8548** | [0,8367; 0,8716] |
| **`B` finjusterad** | 199 956 | ≈2 400 | **binärt** | **0,8548** | [0,8363; 0,8716] |
| `C` k-mer | 0 | ≈2 400 | binärt | 0,7448 | [0,7220; 0,7671] |
| `D` från grunden | 0 | ≈2 400 | binärt | 0,6947 | — |

| kriterium | krav | utfall | status |
|---|---|---|---|
| `T1` var målet flaskhalsen | `B − A′ ≥ +0,05`, CI utesluter noll | **`−0,0000`** [−0,0083; +0,0086] | **FAIL** |
| `T2` slår djupt k-mer | `≥ +0,05`, CI utesluter noll | **`+0,1100`** [+0,0864; +0,1326] | **PASS** |

Kontroller: GC `0,5008`, permuterade etiketter `0,5225`, k-mer på dinukleotidblandad
sekvens `0,5491`.

## 2. `T1`: målet spelar exakt ingen roll — och det är verifierat, inte antaget

En skillnad på `−0,0000` är precis den sorts tal som brukar betyda att två armar råkat bli
samma modell. Det kontrollerades (regel 12) genom att köra om fold 0 med ett frö och jämföra
poängvektorerna:

| | A′ | B |
|---|---|---|
| poängintervall | `−0,4507` … `3,9949` | `−10,5683` … `14,5814` |
| identiska värden | nej | |
| Spearman mellan armarna | **0,8577** | |
| AUROC på folden | 0,8136 | 0,8122 |

Modellerna är alltså genuint olika — olika skalor, olika inbördes rangordning (`ρ = 0,86`) —
men de **rangordnar lika bra**. Med samma förträning, samma fönster, samma steg och samma
förstärkning tillför bytet från sexkanalig regression till binärt mål ingenting.

Hypotesen att `P21cSC`-kanalens gleshet (öppen i `21,9 %` av fönstren) var det som höll nere
separationen får alltså **inget stöd**.

## 3. Det som ingen av kriterierna var riktad mot, och som betyder mest

**Finjusteringen lyfte `0,7819` → `0,8548`.** Det är `+0,0729`, med båda målen, och det
ligger över `O3`:s krav `0,85`.

Min tidigare diagnos (`docs/diagnos_kslump_resultat.md`) kallade `0,78` ett **tak** och
uteslöt en rad åtgärder på den grunden. Den slutsatsen var för vid, och formuleringen
*"modellen når inte 0,85 ens på de sekvenser den tränats på"* var missvisande: modellen hade
sett de fönstren **med regressionsmål**, men aldrig tränats på *denna diskriminering*. Taket
var en egenskap hos den **frysta** förtränade modellen, inte hos arkitekturen och inte hos
sekvensen. Rättelsen är införd i det dokumentet.

Det som står kvar från den diagnosen är det den faktiskt mätte: skillnaden mellan sett och
osett var liten (`train` `0,7819`, `val` `0,7519`, `test` `0,7474`), alltså ingen
överanpassning.

## 4. Vad `0,8548` **inte** betyder

> **Detta är inte ett godkänt `O3`.** `orakel_300` står kvar som `NO-GO`.

`0,8548` är out-of-fold på **träningskromosomerna**. Den finjusterade modellen har aldrig
utvärderats på `chr6`/`chr18`. Ingenting här ger stöd för att siffran håller där.

Projektets egen mätning visar att den inte kan antas göra det: den frysta modellen gick från
`0,7819` på train till `0,7474` på test, ett fall på `0,0345`. Ett lika stort fall från
`0,8548` landar på `≈ 0,82` — under kravet. Det är en **illustration av osäkerheten, inte en
förutsägelse**: fallet kan bli större eller mindre, och det enda sättet att veta är att mäta.

## 5. Testmängdens budget

`chr6`/`chr18` har nu burit `AP1`-utvärderingen och `orakel_300`-grinden. Varje ny prövning
där urholkar mängdens status som oberoende. En framtida prövning av en finjusterad modell är
möjlig men måste redovisa att det är tredje gången samma undanhållna kromosomer används, och
förregistrera hur det vägs in. Det är inte en formalitet: en undanhållen mängd som prövas om
tillräckligt många gånger är inte längre undanhållen.

## 6. Vad som nu är känt, och vad som inte är det

**Känt:**
- Målvariabeln är inte flaskhalsen (`T1`, verifierat att armarna skiljer sig).
- Sekvensen bär mer än k-mer-sammansättning: `+0,1100` [+0,0864; +0,1326] (`T2`).
  Av k-mer-armens `0,7448` ligger `0,5491` i ren dinukleotidsammansättning.
- Uppgiftsspecifik finjustering lyfter separationen `+0,0729` på träningskromosomerna,
  oberoende av mål.
- Förträning spelar stor roll: `D` (från grunden, `0,6947`) mot `B` (förtränad + finjusterad,
  `0,8548`) är `+0,16` på samma fönster och samma uppgiftsdata.

**Inte känt:**
- Om finjusteringen generaliserar till `chr6`/`chr18`.
- Om arkitekturen eller sekvenslängden begränsar något, eftersom taket visade sig vara
  frysningen snarare än någon av dem.
