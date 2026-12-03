# Förregistrering: omträning mot det kontinuerliga facitet

Skriven 2026-12-03, **före** en enda träningskörning. Genombygge **mm10**.
`chr6`/`chr18` berörs av **inget** kriterium och ingår inte i någon träning.

---

## 1. Frågan

`docs/radata_resultat.md` visade att den befintliga modellen förutsäger vårt eget,
läsningsbaserade facit **bättre** än det `narrowPeak`-baserade den tränades på: `ρ = +0,4442`
mot `+0,3973`, parat fall `−0,0470` [−0,0541; −0,0400].

> Ger en modell tränad på det kontinuerliga facitet en bättre prediktor än en identisk modell
> tränad på `signalValue`-facitet?

## 2. Premissen är redan mätt — och den höll av rätt skäl

`scripts/radata_malkvalitet.py`, `results/radata_malkvalitet_20261203-092623.json`.
Ingen tröskel, inget utfall; en premisskontroll före denna förregistrering.

Invändningen var att `R3`:s vinst kunde ligga i den **lätta** delen av signalen: råt täckning
domineras av promotorer och bakgrund, och en modell kunde bli bättre på att säga "promotorer är
öppna" och sämre på det celltypsspecifika. Det är projektregel 2 och regel 3 i samma fråga.

Vinsten (`ρ` mot vårt facit minus `ρ` mot deras), per skikt på `chr13`/`chr9`:

| skikt | n | deras | vårt | vinst [95 %-CI] |
|---|---:|---:|---:|---|
| alla | 38 234 | +0,3973 | +0,4442 | +0,0469 [+0,0411; +0,0534] |
| **promotornära (≤ 2 kb)** | 3 779 | +0,3265 | +0,3454 | **+0,0185 [−0,0073; +0,0439]** |
| distala (> 10 kb) | 28 441 | +0,3970 | +0,4564 | +0,0593 [+0,0504; +0,0671] |
| celltypsspecifika (\|deras\| ≥ 1) | 31 991 | +0,3718 | +0,4331 | +0,0610 [+0,0538; +0,0691] |
| **distala OCH specifika** | 24 982 | +0,3780 | +0,4472 | **+0,0692 [+0,0607; +0,0778]** |
| svag kontrast (\|deras\| < 0,5) | 3 827 | +0,0805 | +0,2520 | +0,1723 [+0,1301; +0,2088] |

Vinsten är **inte** signifikant vid promotorerna och är **störst** distalt och
celltypsspecifikt. Den befarade förklaringen är därmed motbevisad med mätning.

Störst av allt är vinsten där deras kvantisering förstörde mest information: vid svag
kontrast lyfts `ρ` från `0,0805` till `0,2520`.

**En variant prövades och förkastades före förregistrering:** lokalt bakgrundskorrigerad
täckning (`signalValue`:s dygd utan dess kvantisering) gav `ρ = +0,4229`, alltså **sämre** än
råt täckning (`+0,4442`). Den spåras inte vidare. Inbördes överensstämmelse mellan
facitvarianterna: råt mot bakgrundskorrigerad `+0,8937`, råt mot deras `+0,7444`,
bakgrundskorrigerad mot deras `+0,6691`.

## 3. Uppställningen — två armar som skiljer sig i exakt en sak

| | `A_deras` | `B_vart` |
|---|---|---|
| mål | `data/processed/peak_matrix.parquet` | `data/processed/radata_matrix.parquet` |
| arkitektur | `SmallCNN` (974 724 parametrar) | samma |
| hyperparametrar | 12 epoker, batch 128, `AdamW` `lr 1e-3`, `wd 1e-2`, cosine | samma |
| träningsfönster | `train` **minus `chr3`/`chr16`** | samma fönstermängd |
| checkpointval | lägsta `val`-förlust på `chr13`/`chr9` | samma |
| frön | 3 | 3 |

**`A_deras` är inte den frysta `planb`-modellen.** Den tränas om här under exakt samma villkor
som `B_vart`, därför att en jämförelse mot en modell tränad på en annan fönstermängd vore just
den konfundering som ogiltigförklarade klassificerarexperimentet (`docs/klassificerare_resultat.md`:
armarna skilde sig `84×` i träningsbudget). Den frysta modellen rapporteras som bakgrund, aldrig
som arm.

### 3.1 Den undanhållna mängden: `chr3` + `chr16`

Vald med en **förhandsbestämd regel som inte kan bero på utfallet**: av alla par av
träningsautosomer, det par vars sammanlagda fönsterantal ligger närmast den befintliga
testmängdens storlek. Det ger `chr3` + `chr16` = `46 570` fönster mot testmängdens `46 382`,
avvikelse `188`. Näst närmast var `chr4`+`chr19` (`46 633`).

Kromosomerna har aldrig använts som undanhållen mängd i projektet. **`chr6`/`chr18` rörs
inte**, och testmängdens budget står kvar på två användningar efter den här körningen.

### 3.2 Skalkontroll — och vad som trots den skiljer

Målet är `log1p(värden)` med `MSE`-förlust. Våra täckningstal ligger på en annan skala än
deras `signalValue`, så utan åtgärd hade jämförelsen mätt normalisering i stället för mål.

**Åtgärd 1, skalfaktor.** Våra värden multipliceras med
`k = median(deras > 0) / median(vårt > 0) = 1,0566 / 16,8442 = 0,062725`, beräknad på
`train`-fönster. Måttet som utvärderas (`log_ratio`) normaliserar varje profil till medelvärde
`1` först, så `k` påverkar **träningen** men inte utvärderingen.

**Åtgärd 2, winsorisering vid `p99.9` per population**, beräknad på `train`. Skälet är mätt:
`410` fönster per population (`0,100 %`) ligger `100`–`9 400×` över medianen — `P1SC` har max
`198 436` mot median `21` — och sådana fönster bidrar med en oproportionerlig andel av en
`MSE`-förlust, medan `signalValue` är implicit begränsad av MACS2:s lokala `lambda`.
Ingreppet är litet: `log1p`-fördelningens sd går från `0,471` till `0,468`.

**Vad som trots detta skiljer, och som inte normaliseras bort** (regel 13: allt som skiljer
armarna ska stå skrivet):

1. `log1p`-medel `0,837` (vårt) mot `0,409` (deras), sd `0,468` mot `0,630`. Deras större
   spridning kommer av att `61,6 %` av fönstren ligger på exakt noll. **Det är den egenskap
   som prövas** och får därför inte normaliseras bort.
2. Vårt mål är kontinuerligt; deras har `804`–`4 828` nivåer per population.
3. Vårt mål bär inriktningens bakgrundssignal; deras är bakgrundskorrigerat av MACS2.

## 4. Kriterier

### `O1` — slår `B_vart` `A_deras` på en **oberoende** datamängd? *(primärt)*

Cirkulariteten måste undvikas: utvärderas armarna mot vårt facit har `B` en fördel av
konstruktion, och mot deras facit har `A` det. Primärkriteriet mäts därför på **GSE157398**
(Waldhaus/Wang, annat labb, scATAC), som **ingen** av armarnas mål är härledd ur, begränsat
till toppar på `chr3`/`chr16`.

**Krav:** parad bootstrap av `ρ(B, GSE157398) − ρ(A, GSE157398)` över gemensamma toppar ska ha
95 %-CI som **utesluter noll positivt**, **och** alla tre `B`-frön ska överstiga alla tre
`A`-frön (9 av 9 parvisa jämförelser).

**Upplösningen är räknad före tröskeln** (lärdomen från `docs/avgorbarhet_resultat.md`):
`8 809` toppar på `chr3`/`chr16`, vilket vid `ρ ≈ 0,45` ger `SE ≈ 0,0085` och en marginell
CI-bredd omkring `0,033`. Den parade CI:n blir smalare, eftersom armarna delar toppar.
Kriteriet är alltså avgörbart för effekter ned mot ett par hundradelar.

**Ingen absolut tröskel på effektens storlek sätts.** Premissen mätte *facitets* kvalitet
(`+0,0469` till `+0,0692`), inte vad ett byte av *träningsmål* ger. Att överföra det talet till
ett annat experiment vore en gissning med auktoritet.

> *Detta kriterium misslyckas om* det kontinuerliga facitet är ett bättre **utvärderingsmål**
> men inte ett bättre **träningsmål** — till exempel om dess bakgrundssignal lär modellen
> generell tillgänglighet som inte överför till ett annat labbs celltypning. Då står den
> befintliga modellen kvar, och `radata_matrix.parquet` används enbart som
> utvärderingsfacit vid sidan av det gamla.

### `O2` — kontrollarmarna *(obligatoriskt, projektregel 2)*

För **varje** arm, på GSE157398 och på `chr3`/`chr16`: huvudsignalen `log2(P1SC/P1HC)` ska slå
naiv medelaktivitet, GC-halt, permuterade etiketter och fel kontrast (`P21cSC/P21uSC`) med
parad bootstrap.

> *Detta kriterium misslyckas om* en arm slår den andra utan att slå sina egna kontroller. Då
> jämför vi två öppenhetsdetektorer, och `O1`:s utfall säger inget om celltypsspecificitet.

### `O3` — håller vinsten mot båda facit? *(sekundärt)*

På `chr3`/`chr16`, alla fyra kombinationer: `ρ(A, deras)`, `ρ(A, vårt)`, `ρ(B, deras)`,
`ρ(B, vårt)`. En genuint bättre modell ska slå den andra **mot båda facit**, inte bara mot sitt
eget.

> *Detta kriterium misslyckas om* varje arm bara vinner mot sitt eget facit. Då mäter `O1`
> hemmaplansfördel och ingenting om kromatin.

### `O4` — fröspridning *(diagnostik, ingen tröskel)*

Spridningen mellan de tre frönen per arm rapporteras. Projektets självgranskning punkt 3 slog
fast att ett frö inte räcker; tre är minimum och spridningen ska stå vid sidan av medelvärdet.

## 5. Vad som inte ändras av den här körningen

- **`orakel_300` står kvar som `NO-GO`.** Den frågan rör 300 bp-ensemblen och berörs inte här.
- **`chr6`/`chr18` är orörda.** Budgeten står på två användningar.
- **Ingen kandidatgenerering startas** (projektregel 1), oavsett utfall.
- **De 30 kandidaterna ompoängsätts inte** i den här körningen. Byter oraklet måste
  `designref`, `D1`–`D11` och urvalet räknas om, och det är ett eget arbete med egen
  förregistrering.
- Ingenting sägs om vuxna celler.

Ett negativt utfall är ett giltigt utfall. Faller `O1` är beskedet att det kontinuerliga
facitet duger att **mäta** med men inte att **träna** på, och det är värt att veta.

---

## Rättelse 2026-12-03, före första träningskörningen

Avsnitt 3.2 anger `k = 0,062725` och `410` winsoriserade fönster per population. Båda talen
beräknades innan den undanhållna mängden var vald, alltså på hela `train`-splitten.

Det som binder är **regeln** — "beräknad på `train`" — och `train` för det här experimentet är
`train` **minus** `chr3`/`chr16`, `363 110` fönster. Att räkna gränserna på de undanhållna
fönstren vore projektregel 5:s läcka i maltransformen, och ett test i
`tests/test_traningsmal.py` låser fast att det inte sker.

Talen som faktiskt används, beräknade på de `363 110` träningsfönstren:

| | värde |
|---|---|
| `k` | **0,062549** |
| winsorgräns `P1SC` | 773,9 (`552` fönster över) |
| winsorgräns `P1HC` | 365,1 (`489`) |
| winsorgräns `P21cSC` | 234,9 (`480`) |
| winsorgräns `P21uSC` | 373,1 (`501`) |

Ingen tröskel och inget kriterium ändras. Fönstermängder: `train 363 110`,
`val 49 575` (`chr13`/`chr9`), undanhållet `46 570` (`chr3`/`chr16`).
