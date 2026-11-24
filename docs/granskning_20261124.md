# Kodgranskning 2026-11-24: sex fynd, åtgärdade, allt omräknat

**Omfattning:** `src/otoswitch/` och `scripts/`. Sex bekräftade fynd, alla åtgärdade.
Samtliga mognadsanalyser är omräknade med rättad kod.

**Ett förregistrerat utfall ändrades.** Det står först, eftersom det inte får begravas.

---

## 1. Replikeringens utfall ändrades: EJ REPLIKERAT → DELVIS REPLIKERAT

| kriterium | före rättning | efter rättning |
|---|---|---|
| R1 riktningen replikerar | −0,0412, **p = 0,011** → **FAIL** | −0,0481, **p = 0,0030** → **PASS** |
| R2 storleksordningen | 0,041 → FAIL | 0,048 → **FAIL** |
| R3 genassociationen | +0,020, p = 0,088 → FAIL | +0,012, p = 0,216 → **FAIL** |
| **Utfall** | **EJ REPLIKERAT** | **DELVIS REPLIKERAT** |

**Trösklarna i `a982bb0` är oförändrade.** Det som ändrades är implementationen av två
buggar (fynd 1 och 4 nedan). R1 krävde p < 0,01 och låg på 0,011 — precis över gränsen.
Med rättad kod ligger den på 0,0030.

### Vad det betyder, utan spinn

**Riktningen replikerar. Storleken gör det inte.**

Vårt ursprungsfynd var att klass 2-lika toppar tappar *mindre* H3K4me1 än matchad bakgrund,
med skillnaden −0,262. I GSE224563 är skillnaden −0,048: samma tecken, **2,7 gånger under**
det förregistrerade R2-fönstret [0,131; 0,524]. Och R3 faller tydligare än förut (p = 0,216
mot 0,088).

Så: att klass 2-lika toppar inte tappar *mer* än bakgrunden är nu bekräftat i två dataset
från två labb. Att skillnaden skulle vara så stor som −0,262 är det inte — den siffran är
specifik för GSE150010.

Det är en **mer precis** slutsats än gårdagens "ej replikerat", och den pekar samma väg som
syntesens huvudpoäng: premissen förutsäger snabbare nedstängning vid klass 2, och inget av
dataseten visar det.

### Varför detta inte är efterhandsräddning

Gränsen för att vara ärlig om detta: jag ändrade **kod**, inte trösklar, och jag ändrade den
för att en granskning hittade två verkliga buggar — varav den ena (asymmetrisk reproducerbarhet)
innebar att koden inte ens implementerade det villkor som stod i förregistreringen. Att rätta
det är att föra koden *till* förregistreringen, inte bort från den.

Men utfallet rörde sig över en tröskel, och det ska läsas med den vetskapen. Den som
misstror förändringen kan köra båda versionerna: `9875559` har den gamla koden, `HEAD` den nya,
och alla trösklar står i `a982bb0`.

---

## 2. De sex fynden

### Fynd 1 — `maturity.py:69`: hela regionen mättes inte

`n = (end - start) // bin_size` ignorerade tyst allt efter den sista hela binen: i snitt
**10,9 %** av varje klass 2-lik topp, som mest **49,7 %**. Eh5 (1096 bp) mättes som 1000 bp.
En 199 bp-topp mättes som 100 bp, och 263 av topparna är under 200 bp.

**Åtgärd:** bins avrundas uppåt. `hit`-filtret hindrar att något utanför regionen räknas med.
Sju tester i `tests/test_maturity.py`, inklusive att en topp som bara ligger i svansen nu syns.

### Fynd 2 — `maturity.py:70`: smal region gav tyst NaN

En region smalare än `bin_size` gav `n = 0`, tom profil, och `.mean()` på den gav NaN med
RuntimeWarning. NaN får K1–K3 att FAIL, vilket **ser ut som ett negativt vetenskapligt
utfall i stället för ett datafel**.

**Åtgärd:** `max(1, …)`, så en profil aldrig är tom. Regressionstester för 99 bp och 0 bp.

### Fynd 3 — `criteria.py:43`: NaN gav ogiltig JSON

`json.dumps` skriver NaN som bart `NaN`, vilket inte är giltig JSON. `jq` tolkar det som
null; JavaScript och R avvisar filen. Nåbart via K3 så snart medianen vid P1 inte överstiger
P21. Projektets rapporter ska bli preprintens tabeller.

**Åtgärd:** `_jsonable()` gör icke-finita tal till `null`, rekursivt genom `detail`.
Verifierat: alla fyra nya rapporter passerar `jq -e`.

### Fynd 4 — `klass2_genomtackande.py:151`: reproducerbarhet var asymmetrisk

Villkoret "anropad i båda P1SC-replikaten" var implementerat som "anropad i replikat 1 och
överlappande något i replikat 2". Mängden berodde därmed på filordningen i en modulkonstant:
**81 980** reproducerbara toppar med `GSM4519366` först, **92 441** med `GSM4519367` först.
En topp i replikat 2 som saknades i replikat 1 kunde aldrig komma in.

**Åtgärd:** `consensus_reproducible()` i `maturity.py` bygger union, slår ihop överlappande
intervall och kräver överlapp i samtliga replikat — symmetrisk av konstruktion. Sju tester,
inklusive att resultatet är identiskt oavsett ordning.

### Fynd 5 — `run_experiment_criteria.py:88`: dubblerad kod gav två svar

Skriptet återimplementerade `maturity._profile` med annan kantbehandling. Samma storhet fick
två värden: H3K27ac vid Eh5 blev +3,455 genom runnern men +3,55 fristående.

**I går beskrev jag den avvikelsen som "en binningsdetalj" och "en rimlig
konsistenskontroll". Det var fel** — det var två implementationer av samma sak, varav den ena
buggig. Efter rättningen ger runnern **+3,551 och +4,140**, identiskt med den fristående
mätningen.

**Åtgärd:** runnern anropar den delade funktionen.

### Fynd 6 — `gate_multiome_celltypes.py:94`: NaN-kvot vid ett enda kluster

`v[~m].mean()` på ett enda kluster ger NaN, och `NaN >= MIN_RATIO` är False — så grinden
hade rapporterat "EJ" för ett oberäkneligt värde. Samma sorts falskt negativ som regel 12
finns för, dolt av att warnings är avstängda i filen.

**Åtgärd:** kvoten blir `None`, rapporteras som "kvot ej beräkningsbar", och `identifiable()`
skiljer uttryckligen oberäkneligt från underkänt.

---

## 3. Vad omräkningen gav

### Genomtäckande klass 2 — alla slutsatser oförändrade

| | före | efter |
|---|---|---|
| klass 2-lika toppar | 4 567 | **4 378** |
| V3 SOX2-anrikning | 35,3 % mot 26,3 % | **37,6 % mot 28,9 %**, p = 0,0010 |
| M1 skillnad | −0,262 | **−0,248** |
| M3 skillnad | +0,106 | +0,092, p = 0,0010 |
| sekundärt P21c | −0,060 | −0,041 |
| **utfall** | NO-GO (M1 faller) | **NO-GO (M1 faller)** |

V1, V2, V3 passerar; M1, M2 faller; M3 passerar. Oförändrat.

### Mognadsaxeln del 1 — oförändrat

K1 PASS, K2 FAIL, K3 PASS → **FACIT HÅLLER INTE**. Eh7 har 91,3 % (var 91,5 %) av sin
nedgång klar vid P6. S4D-andelen med log2(P1/P6) > 0,5 går från 64,3 % till **65,4 %**.

### Regel 12-kontrollen — oförändrat

Eh5 går från 71,5:e till **76,0:e** percentilen, Eh7 från 90,5 till **90,0**. Båda kvar under
95. K2:s FAIL står.

### Kriterierunnern — nu konsistent

K0 passerar med median **+0,5438** (var +0,4878, ändringen kommer av både
trunkeringsfixen och den mindre toppmängden). Eh5 +3,551 och Eh7 +4,140 stämmer nu exakt med
den fristående mätningen.

---

## 4. Sammanfattat

Buggarna var verkliga. Fem av sex ändrade inga slutsatser — siffrorna rörde sig 0,01–0,02
log2-enheter, vilket är betryggande: utfallen vilade inte på felen.

Den sjätte gjorde det. Replikeringens R1 låg 0,001 över sin tröskel och ligger nu under.
Slutsatsen blev mer precis, inte mer gynnsam: **riktningen replikerar, storleken inte.**

Celltypsaxeln är oberörd av allt detta — den går genom `measured.py`, där fönstren är jämnt
delbara (524288/128 = 4096) och ingen trunkering uppstår.

**Testsviten:** 31 → **85 tester**. Nya: 22 i `tests/test_maturity.py`, 32 i
`tests/test_criteria.py`. Alla gröna, lint rent.
