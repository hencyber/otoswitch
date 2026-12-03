# Resultat: omträning mot det kontinuerliga facitet

Förregistrering `6e162e2` med rättelse i samma fil, skript `4de32ff` (träning) och
`9ecd208` (utvärdering), båda committade före körning.
Resultat: `results/omtraning_eval_20261203-112022.json`,
diagnos `results/omtraning_diagnos_20261203-112500.json`.
Genombygge **mm10**. `chr6`/`chr18` berörs inte. Undanhållet: `chr3`/`chr16`.

**Samlat utfall:** `O1` **FAIL** — `O2` **PASS**, `O3` **PASS**.

**Beslut enligt förregistreringen:** den befintliga modellen står kvar.
`data/processed/radata_matrix.parquet` används **enbart som utvärderingsfacit** vid sidan av
det gamla, inte som träningsmål.

---

## 1. En rättelse av mitt eget tidigare påstående

Jag skrev i går att `R3` pekade på ett tydligt nästa steg: att omträning mot det nya facitet
*borde* ge en bättre modell. **Det var en slutsats för långt, och den är nu falsifierad.**

`R3` mätte att det nya facitet är ett bättre **utvärderingsmål**. Att det därför vore ett
bättre **träningsmål** följer inte, och premisskontrollen i
`results/radata_malkvalitet_20261203-092623.json` kunde inte skilja de två frågorna — den
mätte också bara utvärderingssidan. Förregistreringens felscenario namngav just den
skillnaden, och den inträffade.

## 2. `O1` — **FAIL**, och i motsatt riktning *(primärt)*

GSE157398 (Waldhaus/Wang, annat labb, scATAC), `8 714` toppar på `chr3`/`chr16`.
Återskapandet av celldelningen ankrades mot de lagrade talen och träffade dem exakt:
`455` SC / `455` HC celler, `105 254` toppar, identiska valideringsvärden.

| arm | frö 20261122 | 20261123 | 20261124 | ensemble |
|---|---:|---:|---:|---:|
| `A_deras` | +0,4507 | +0,4551 | +0,4534 | **+0,4697** |
| `B_vart` | +0,4256 | +0,4320 | +0,4180 | **+0,4472** |

Parad skillnad `B − A` = **`−0,0226`** [−0,0331; −0,0125]. CI utesluter noll — på fel sida.
Alla nio parvisa jämförelser går åt A:s håll; frönas intervall (`0,4507`–`0,4551` mot
`0,4180`–`0,4320`) **överlappar inte alls**.

Kriteriet krävde att B skulle slå A. B är sämre, med marginal och utan överlapp.

## 3. `O3` — **PASS**: B är bättre, men bara inom datamängden *(sekundärt)*

`37 971` fönster på `chr3`/`chr16`:

| facit | `A_deras` | `B_vart` | parad `B − A` |
|---|---:|---:|---|
| deras (`signalValue`) | +0,4377 | **+0,4570** | +0,0193 [+0,0147; +0,0241] |
| vårt (täckning) | +0,4890 | **+0,5341** | +0,0451 [+0,0409; +0,0493] |

B slår A mot **båda** facit på de undanhållna kromosomerna. Vinsten är alltså verklig och inte
hemmaplansfördel — `O3` fanns till just för att skilja de två, och den skiljer dem.

**Mönstret är därmed entydigt: bättre inom datamängden, sämre över labbgränsen.** Det är samma
form som projektet redan mött en gång: `docs/generalisering_resultat.md` visade att
finjustering höjde prestandan på den sedda kontrasten (`+0,0728`) och **förstörde**
mognadsdiskrimineringen (`−0,1793`). Här är axeln en annan — labb i stället för kontrast — men
slutsatsen har samma form.

## 4. `O2` — **PASS**: båda armarna är verkliga celltypsprediktorer *(obligatoriskt)*

Varje arm mot sina fyra kontroller på GSE157398, parad bootstrap:

| arm | naiv | fel kontrast | GC | permutation |
|---|---|---|---|---|
| `A_deras` | +0,4916 [+0,4669; +0,5161] | +0,5355 [+0,5043; +0,5668] | +0,5894 [+0,5598; +0,6231] | ρ −0,0087 |
| `B_vart` | +0,4424 [+0,4213; +0,4644] | +0,5628 [+0,5301; +0,5948] | +0,5676 [+0,5370; +0,5966] | ρ −0,0102 |

Alla åtta marginaler utesluter noll. Ingen av armarna är en ren öppenhetsdetektor, så `O1`:s
utfall handlar om celltypsspecificitet och inte om att den ena armen råkat mäta tillgänglighet.

## 5. `O4` — fröspridning *(diagnostik)*

| arm | medel | sd | spann |
|---|---:|---:|---:|
| `A_deras` | +0,4530 | **0,0022** | 0,0044 |
| `B_vart` | +0,4252 | **0,0070** | 0,0140 |

B är `3,2×` mer frövariabel. Det är ett fynd i sig: det kontinuerliga målet ger inte bara sämre
överföring utan också mindre stabil träning. Hade spridningen varit i samma storleksordning som
armarnas skillnad vore `O1` oavgörbart — den är det inte (`0,0226` mot `sd 0,0022`/`0,0070`),
så kriteriet är avgjort.

## 6. Varför föll `O1`? Två förklaringar prövades. **Båda motbevisades.**

`scripts/omtraning_diagnos.py`, post hoc och märkt som sådan.

### Kandidat 1: lärde B generell tillgänglighet? **Nej.**

Förregistreringens felscenario sa: *"om dess bakgrundssignal lär modellen generell
tillgänglighet som inte överför till ett annat labbs celltypning"*. Vore det så skulle B:s
underskott vara koncentrerat till promotorer och GC-rika regioner. Det är det inte:

| skikt | n | `A` | `B` | `B − A` |
|---|---:|---:|---:|---|
| alla | 8 714 | +0,4697 | +0,4472 | −0,0225 [−0,0325; −0,0123] |
| promotornära | 1 433 | +0,2123 | +0,1738 | −0,0379 [−0,0788; **+0,0006**] |
| distala | 5 874 | +0,5002 | +0,4825 | −0,0176 [−0,0294; −0,0059] |
| GC hög | 2 895 | +0,2734 | +0,2404 | −0,0333 [−0,0575; −0,0104] |
| GC låg | 2 917 | +0,5729 | +0,5497 | −0,0232 [−0,0375; −0,0077] |
| svag kontrast | 4 357 | +0,1273 | +0,1329 | **+0,0064** [−0,0135; +0,0242] |
| **stark kontrast** | 4 357 | +0,5372 | +0,5057 | **−0,0316** [−0,0434; −0,0205] |

Underskottet är **störst där kontrasten är stark**, alltså i de mest celltypsspecifika
regionerna, och är obefintligt där den är svag. Promotorskiktets CI rymmer noll. Dessutom
korrelerar B:s huvudsignal **mindre** med GC än A:s (`−0,2587` mot `−0,3579`) och lika mycket
med TSS-närhet (`−0,2441` mot `−0,2478`).

Förklaringen jag skrev i förväg stämmer alltså inte, och den används inte.

### Kandidat 2: dämpade målets brus inlärningen? **Nej, och åt fel håll.**

`R4` mätte vårt facits replikatöverensstämmelse till `0,38`–`0,61`. Brus i målet dämpar
inlärningen, och dämpning slår hårdast där signalen är stor — vilket passade att underskottet
är störst vid stark kontrast. Provet: strata de externa topparna efter hur oeniga **våra egna**
replikat är i samma region (`7 329` toppar med överlappande konsensusfönster).

| skikt | n | `A` | `B` | `B − A` |
|---|---:|---:|---:|---|
| replikat **eniga** | 3 664 | +0,4657 | +0,4419 | **−0,0240** [−0,0393; −0,0094] |
| replikat **oeniga** | 3 665 | +0,4859 | +0,4820 | −0,0041 [−0,0196; +0,0120] |

Underskottet är **större där replikaten är eniga** och försvinner där de är oeniga. Vore
målbrus orsaken skulle det vara omvänt. Kandidaten faller.

### Vad som därför står: fallet är robust och **oförklarat**

`O1` står som FAIL. Orsaken är inte känd, och jag sätter ingen i dess plats. Tre kandidater är
**oprövade** och namnges därför som oprövade:

1. **Asymmetrin jag själv införde.** `B` winsoriserades vid `p99.9`; `A` fick inget ingrepp.
   Motivet var att `signalValue` är implicit begränsad, och ingreppet rör `0,1 %` av fönstren,
   men asymmetrin är verklig. En arm `B` utan winsorisering är ett eget, förregistrerbart prov.
2. **Labbspecifik kontraststruktur.** Vår täckning mäter GSE150010:s FACS-sorterade SC/HC-skillnad
   inklusive den sorteringens egen kontaminering; MACS2:s lokala bakgrundskorrigering kan ta bort
   en komponent som inte överför. Att underskottet är koncentrerat till stark kontrast är
   *förenligt* med detta — men förenlighet är inte evidens.
3. **Toppankringen.** Konsensusfönstren är definierade ur deras toppanrop, så vårt mål lever på
   deras koordinatval (självgranskningens punkt 6, `ρ`-fall `0,1057`).

En iakttagelse som nu blir en motiverad hypotes i stället för ett förkastat spår:
**bakgrundskorrigerad täckning**. Jag förkastade den före förregistreringen därför att den var
ett sämre *utvärderingsmål* (`ρ = +0,4229` mot råt täckningens `+0,4442`). `O1` visar att de två
frågorna skiljer sig, så det talet säger ingenting om dess värde som *träningsmål*. Det är nu
den främsta kandidaten till ett nästa prov — och det provet kräver sin egen förregistrering.

## 7. Vad detta betyder, och vad det inte betyder

**Betyder:**

- Den befintliga `planb`-modellen står kvar som projektets orakel. Inget byte.
- Det omräknade facitet duger att **mäta** med — `R1`–`R3` i `docs/radata_resultat.md` står —
  men inte att **träna** på i den form det har nu.
- Självgranskningens punkt 1 är fortfarande åtgärdad: vi har sett rådata, och det gav ett
  användbart utvärderingsfacit plus ett negativt besked om träning.
- Kontrollarmen fungerade som avsett: `A_deras` omtränad nådde `val 0,23805` mot den frysta
  modellens `0,23767`, trots `363 110` träningsfönster i stället för `409 680`.

**Betyder inte:**

- Att kontinuerlig täckning är ett dåligt träningsmål **i princip**. Tre oprövade kandidater
  står kvar, och en av dem är ett ingrepp jag själv införde.
- Något om `orakel_300`, som står kvar som `NO-GO`.
- Något om de 30 kandidaterna. De ompoängsätts inte; oraklet är oförändrat, så deras poäng
  står oförändrade.
- Något om vuxna celler.

`chr6`/`chr18` är orörda. Testmängdens budget står kvar på två användningar. `chr3`/`chr16` är
nu förbrukade som undanhållen mängd och får inte återanvändas som sådan.
