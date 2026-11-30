# Prestanda: var tiden går, och vilken enhet som faktiskt är snabbast

Regel 14 kräver att enhetsvalet är uppmätt och att talen skrivs in. Detta är talen.

**Mätt:** 2026-11-30, RTX 4070 Laptop (8 GB), 400 sekvenser per anrop.

---

## Profilen som startade detta

Den andra AP3-körningen var CPU-bunden: `nvidia-smi` visade **0 %** GPU-utnyttjande medan
processen låg på 100 % av en kärna. Modellen låg hela tiden på `cuda` (1 078 MiB allokerat) —
problemet var att CPU:n inte hann mata den.

Per 400 sekvenser, alltså en åttondel av ett sökningssteg:

| steg | tid | andel |
|---|---|---|
| **motivskanning, 8 motiv, Python-loop** | **2 745,5 ms** | **81,2 %** |
| ablation (`replace` + `find_hits`) | 223,0 ms | 6,6 % |
| `dinuc_fill` (300 bp) | 130,9 ms | 3,9 % |
| motivskanning, 8 motiv, numpy | 118,8 ms | 3,5 % |
| `longest_repeat` | 68,2 ms | 2,0 % |
| `one_hot` (1 000 bp) | 62,0 ms | 1,8 % |
| **modell framåt (400 × 1 000, GPU)** | **31,8 ms** | **0,9 %** |
| `gc` | 1,9 ms | 0,1 % |

**Det arbete som redan låg på GPU var 0,9 % av tiden.** GPU:n stod inte oanvänd för att arbete
låg på fel enhet, utan för att 99 % av tiden gick i Python-loopar som aldrig lämnade CPU:n.

---

## Enhetsvalet: GPU vann inte alltid

### Motivskanning (`otoswitch.motifscan`)

400 sekvenser × 8 motiv, båda strängarna:

| | tid | mot Python |
|---|---|---|
| Python-trippelloop (`find_hits`) | 2 228 ms | — |
| **numpy** | **137 ms** | **16,3×** |
| cuda | 173 ms | 12,9× |

**`cuda` är långsammare än numpy här.** Konvolutionen är för liten — 8 kärnor på 300 positioner —
så överföringen till enheten och den återstående Python-loopen över träffarna dominerar. Jag hade
påstått att en PWM-skanning är "precis vad GPU:n finns för"; mätningen sa något annat.

Vinsten låg i att **ta bort loopen**, inte i att byta hårdvara. Vid större batchar eller fler
motiv kan bilden ändras, och då ska den mätas om vid den batchstorlek som används.

### One-hot-kodning (`otoswitch.encoding`)

400 sekvenser × 1 000 bp med 4 % N:

| | tid | |
|---|---|---|
| `train_planb.one_hot` (loop över tecken) | 42,3 ms | — |
| **`one_hot_batch`** (tabellslagning) | **3,6 ms** | **11,8×** |

Över en full körning: 2,8 min → 0,2 min. Kodningen är en tabellslagning, inte en beräkning, så
den hör på CPU — tensorn ska till enheten ändå, en gång, i batch. Att flytta slagningen till
GPU skulle lägga till en överföring utan att ta bort arbete.

---

## Vad som inte går att flytta

| | varför |
|---|---|
| `dinuc_fill` (131 ms) | en Markovkedja: varje bas beror på den föregående. Går inte att vektorisera utan att ändra slumpströmmen, och då ändras varje tidigare rapporterat ΔSOX. |
| `longest_repeat` (68 ms) | binärsökning över k-mer-mängder. Vektoriserbar med hashning, men 2 % av tiden — inte värt risken ännu. |
| modellanropen (32 ms) | ligger redan på GPU. |

---

## Säkerheten: exakt likhet, bevisad med test

Båda de snabbare implementationerna har sin referens som facit i testsviten, och kravet är
**bitidentiskt** — inte "inom rimliga gränser". Mellanresultaten styr förregistrerade kriterier:
en motivträff mer eller mindre flyttar D9:s kopietal och ΔSOX-ablationen utan att någon ser det.

| modul | referens | test | täcker |
|---|---|---|---|
| `otoswitch.motifscan` | `motivberoende.find_hits` | `tests/test_motifscan.py`, 8 test | 300 och 1 000 bp, sekvenser med N, låg tröskel (avduplicering mellan strängar), konsensusträff, täckningsmåttet, kortare än motivet, tom lista |
| `otoswitch.encoding` | `train_planb.one_hot` | `tests/test_encoding.py`, 11 test | 300/999/1 000/1 500 bp, N blir all-noll, gemener, oväntade tecken, klippning, nollfyllnad, batch mot en-och-en, tom batch |

Ingen av dem används av en körning som redan startat. Regel 14 punkt 4: byt aldrig
mätimplementation mitt i en körning — kör klart, byt, kör nästa.

## Inkopplat 2026-11-30, med likheten bevisad på två nivåer

`designref.py` och `generera.py` använder nu `otoswitch.encoding` och `otoswitch.motifscan`.
Enhetsvalet är `SCAN_DEVICE = "cpu"`, med mätningen skriven i källkoden — regel 14 punkt 2.

**Nivå 1, komponenterna:** 19 test kräver bitidentisk utdata mot `motivberoende.find_hits`
respektive `train_planb.one_hot`.

**Nivå 2, hela pipelinen.** Jag körde den gamla och den nya koden mot varandra och jämförde
utdatan fält för fält:

| | gammal | ny | utdata |
|---|---|---|---|
| `designref.py`, 4 378 kärnor | — | **14,2 s** | **bitidentisk** mot den committade referensen från före bytet |
| `generera.py --dry-run` | 16,3 s | **7,3 s** | **JSON och topplista identiska** |

Jämförelsen gjordes genom att hämta den gamla `generera.py` ur git, köra båda med samma frö och
diffa resultat-JSON (alla fält utom tidsstämpel och commit) samt topplistans CSV. Ingen skillnad.

Torrkörningens 2,2× underskattar vinsten: den domineras av uppstart — modellinläsning och
flankhämtningen som läser alla tolv narrowPeak-filer — medan motivskanningen är 81 % av tiden
först i en full körning.

## Uppmätt effekt på generatorkörningen

Projektionen ovan sa "~12 min". Den uppmätta körtiden blev **11 min 6 s** (17:27:39–17:38:45),
mot den första D9-körningens **~1,5 h** — alltså ungefär **8×**. Samma budget, samma frö.

**Men siffran hamnade rätt av delvis fel skäl.** Projektionen räknade bara med motivskanningen
och `one_hot`. När skanningen försvann steg nästa post upp till ytan:

| per 400 sekvenser | andel av `shape()` efter bytet |
|---|---|
| motivskanning (numpy) | 118,8 ms | 64 % |
| **`longest_repeat`** | **68,2 ms** | **36 %** |

`longest_repeat` var **2,0 %** av den gamla profilen, och jag lät den stå med motiveringen
"inte värt risken ännu". Den motiveringen gäller inte längre: `shape()` kostar nu
187 ms × 8 varianter × 250 steg ≈ **6,2 min** av de 11, varav drygt två i `longest_repeat`.

### Och vektorisering var fel svar två gånger om

Mätt på 400 sekvenser × 300 bp, sju upprepningar, samma data:

| | tid | |
|---|---|---|
| `designref.longest_repeat` (Python, facit) | 59,0 ms | — |
| per sekvens, numpy | **84,2 ms** | **0,70× — långsammare** |
| **batch över sekvenser** | **22,9 ms** | **2,58×** |

Den första versionen jag skrev vektoriserade *inom* en sekvens: glidande fönster, matmul,
`np.unique`, per anrop. Den blev **långsammare** än Python-loopen. Skälet är att binärsökningen
bara gör ~5 varv och att mängdloopen avbryter vid första dubletten — numpys uppstartskostnad per
anrop hinner aldrig betala sig på 300 element.

Vinsten låg i att batcha **över** sekvenser: 400 × 300 koder i bas 5 på en gång, sortera varje
rad, jämföra grannar. Den förkastade versionen finns inte i koden, bara i den här tabellen och i
modulens docstring — men mätningen är värd att behålla, för den är det tredje exemplet samma dag
på att "vektorisera" och "snabbare" inte är samma sak.

`longest_repeat` för en enstaka sekvens delegerar nu till referensimplementationen, eftersom den
vinner i det fallet.

Lärdomen är generell nog att vara värd att skriva ner: **en profil är bara giltig för den
implementation den mättes på.** Att fixa flaskhalsen gör nästa post till flaskhals, och en andel
som var försumbar kan bli dominerande utan att koden ändrats.

## Reproducerbarhet, som föll ut gratis

Körningen med den nya koden gav **exakt** samma resultat som körning 2 med den gamla:

| | |
|---|---|
| resultat-JSON | identisk i alla fält utom ett (se nedan) |
| topplistans 50 rader | **identiska** |
| `alla_*.parquet`, 1 200 rader | **identiska** |

Det enda fältet som skilde var `reference_json_sha256` — och det var ett fel i mätaren, inte i
mätningen. `designref.json` bär sin egen tidsstämpel och git-commit, så **filhashen ändras vid
varje referenskörning även när varje tröskelvärde är oförändrat**. Kontrollerat: de två
referenskörningarna skiljer sig i precis `git_commit` och `timestamp_utc`, och en sha256 över
`reference`-trädet är identisk (`ce8de55dcdcfb593…`).

En härkomstkontroll som alltid utlöser läses inte av någon. `generera.py` loggar därför nu
`reference_content_sha256` över `reference`-trädet, som ändras bara när ett tröskelvärde faktiskt
ändras. Filhashen behålls, men är inte längre det man jämför.
