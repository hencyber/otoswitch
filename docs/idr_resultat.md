# Resultat: replikatöverensstämmelse i GSE150010 (självgranskningens punkt 2)

**Förregistrering:** [`docs/idr_prereg.md`](../docs/idr_prereg.md), commit `21fe3f7`.
**Körd på:** [`scripts/replikat_idr.py`](../scripts/replikat_idr.py), commit `73d229c`, genombygge `mm10`, `contains_alphagenome_output: false`, tidsstämpel `2026-12-02T01:20:40+00:00`.
**Rådata / rapport:** [`results/replikat_idr_20261202-022408.json`](../results/replikat_idr_20261202-022408.json).
**Utfall:** **GO (facitet är stabilt)** — `I0`, `I1`, `I3a` och `I3b` passerar. `V1` och `V2` faller som väntat på den syntetiska valideringen/kvantiseringen; ingen IDR-siffra beräknas eller rapporteras för GSE150010.

---

## 0. Buggrapport från första körningsförsöket (`CHROMSIZES` och `--dry-run`)

I ursprungsversionen av `scripts/replikat_idr.py` (`d798bf6`) kraschade steg `I1` med `FileNotFoundError` på rad 46:

- **Orsak:** `CHROMSIZES` pekade på `data/raw/ucsc_mm10/mm10.chrom.sizes`, som inte finns i projektet; den verkliga filen ligger på `data/raw/genome/mm10.chrom.sizes`.
- **Varför `--dry-run` missade felet:** `--dry-run` körde enbart `V1` och `V2` på syntetiska data och avslutade före `I1–I4` utan att verifiera att externa indatafiler existerade på disk.
- **Åtgärd (commit `73d229c`, före skarp körning):** `CHROMSIZES` ändrades till `ROOT / "data" / "raw" / "genome" / "mm10.chrom.sizes"`, och `--dry-run` utökades med `kontrollera_indatafiler()` som kontrollerar samtliga 11 nödvändiga filer (`CHROMSIZES`, `MATRIX`, `MODEL` samt de 8 `narrowPeak.gz`-filerna i `C.MEASURED`). Enhetstester som verifierar både filvägarna och att `--dry-run` returnerar felkod vid saknad fil lades till i `tests/test_replikat_intervall.py`.

---

## 1. Verktygsvalidering och gaffel (`V1`, `V2` och diagnosstegen)

Kört med `idr` 2.0.3 (`nboley/idr`, `numpy.int` → `int` på rad 293–294 i `idr/idr.py`) på syntetiska data (5 000 korrelerade + 5 000 oberoende regioner, frö `20261122`, spärr `IDR ≤ 0,05`).

### `V1` och `V2` (förregistrerade)

| steg | upplösning | gap | n kallade | recall | precision | krav | utfall |
|---|---|---|---|---|---|---|---|
| **V1** | kontinuerlig | 1,0 | 2 793 | 0,5296 | 0,9481 | recall ≥ 0,90 & precision ≥ 0,90 | **FAIL** |
| **V2** | 58 kvantiler | 1,0 | 2 972 | 0,5564 | 0,9361 | min(recall, precision) ≥ 0,70 | **FAIL (IDR otillämpligt)** |

### Diagnosstege (ej trösklad): separation × `GSM4519350`:s 48,6 %-tie-gitter

Eftersom `V1` föll vid `gap = 1,0` kördes den diagnostiska stegen (`--stege`) för att skilja ett trasigt `idr`-bygge från en för svår syntetisk separation respektive kollaps orsakad av tie-gittret i `GSM4519350` (där 48,6 % av topparna delar exakt samma `signalValue`).

| gap | arm | n kallade | recall | precision |
|---:|---|---:|---:|---:|
| 1,0 | kontinuerlig | 2 793 | 0,5296 | 0,9481 |
| 1,0 | `GSM4519350`-gitter | 1 638 | 0,3204 | 0,9780 |
| 2,0 | kontinuerlig | 4 849 | 0,9224 | 0,9511 |
| 2,0 | `GSM4519350`-gitter | 2 538 | 0,4932 | 0,9716 |
| 3,0 | kontinuerlig | 5 088 | 0,9898 | 0,9727 |
| 3,0 | `GSM4519350`-gitter | 2 634 | 0,5120 | 0,9719 |

**Tolkning:** På kontinuerliga poäng når `idr` 2.0.3 recall `0,9224` vid `gap = 2,0` och `0,9898` vid `gap = 3,0` (precision `0,9511`–`0,9727`) — verktyget och EM-konvergensen fungerar alltså. När exakt samma data läggs på `GSM4519350`:s verkliga gitter fastnar recall på `0,4932`–`0,5120`: nästan hälften av alla äkta reproducerbara toppar kan inte återfinnas vid IDR ≤ 0,05. I enlighet med förregistreringen rapporteras inga IDR-siffror för GSE150010, och överlapps- och replikatmått (`I1–I4`) används som primär prövning.

---

## 2. Replikatöverensstämmelse per population (`I1`)

Andel toppar i det mindre replikatet (`chr1–19`, `chrX`) som överlappar ≥ 1 bp i det större, mot 10 inom-kromosomala slumpdragningar med bevarad längdfördelning. Krav: kvot ≥ 2,0 **och** observerad andel > `noll_max` i alla fyra populationerna.

| population | n toppar (r1 / r2) | n frågetoppar | observerat överlapp | noll medel | noll max | kvot | utfall |
|---|---|---|---|---|---|---|---|
| `P1SC` | 174 997 / 141 370 | 141 245 | 0,6544 | 0,0474 | 0,0481 | 13,80× | **PASS** |
| `P1HC` | 112 658 / 419 011 | 112 501 | 0,6800 | 0,0577 | 0,0591 | 11,78× | **PASS** |
| `P21cSC` | 78 738 / 83 001 | 78 618 | 0,4454 | 0,0166 | 0,0174 | 26,86× | **PASS** |
| `P21uSC` | 130 838 / 211 151 | 130 715 | 0,5464 | 0,0411 | 0,0418 | 13,31× | **PASS** |

Alla fyra populationer passerar med 11,8×–26,9× över slumpnivå. Även i `P1HC`, där replikat 2 har 419 011 toppar, stannar slumpöverlappet vid `0,0591` (mot `0,6800` observerat); täthetsvarningen i `I1` utlöses alltså inte.

---

## 3. Enreplikatsstött facit över hela konsensusmatrisen (`I2`)

Samtliga `505 637` konsensusfönster i `data/processed/peak_matrix.parquet` (deskriptivt, ingen tröskel).

| population | båda replikaten | ett replikat | inget | andel av stödda som är enreplikat | samstämmighet med matris |
|---|---|---|---|---|---|
| `P1SC` | 0,1730 | 0,2111 | 0,6159 | **54,95 %** | 1,000000 |
| `P1HC` | 0,1395 | 0,4957 | 0,3648 | **78,04 %** | 1,000000 |
| `P21cSC` | 0,0672 | 0,1305 | 0,8023 | **65,99 %** | 1,000000 |
| `P21uSC` | 0,1451 | 0,2655 | 0,5894 | **64,67 %** | 1,000000 |

Samstämmigheten mellan `(mat[pop] > 0)` och `(r1 | r2)` är exakt `1,000000` för alla fyra populationerna. En majoritet av de stödda fönstren i varje population (55 %–78 %) har enbart toppanrop i ett av två replikat.

---

## 4. Huvudkriteriet: `I0`, `I3` och `I4` (`log2(P1SC / P1HC)` på `chr6` och `chr18`)

Utvärdering av fryst Plan B-modell (`results/planb/model_best.pt`) på testkromosomerna utan omträning.

| mängd | n | ρ modell | ρ naiv | ρ GC | parad skillnad (modell − naiv) | parad 95 %-CI | utesluter noll |
|---|---:|---:|---:|---:|---:|---|---|
| **T0_publicerat** | 37 210 | **+0,4084** | +0,3345 | +0,0696 | +0,0739 | [+0,0648; +0,0824] | ja |
| **T1_reproducerbar** | 11 118 | **+0,5137** | −0,1348 | −0,2803 | +0,6485 | [+0,6284; +0,6685] | ja |
| **T2_strikt** | 7 086 | **+0,5449** | −0,1947 | −0,3161 | +0,7396 | [+0,7152; +0,7637] | ja |
| **I4_komplement** *(diagnos)* | 30 124 | +0,3143 | +0,2788 | +0,0649 | +0,0355 | [+0,0263; +0,0447] | ja |

### Förregistrerade kriterier

| kriterium | krav | utfall | status |
|---|---|---|---|
| **V1_verktyget_validerat** | recall ≥ 0,90 & precision ≥ 0,90 (gap 1,0) | 0,5296 / 0,9481 | **FAIL** |
| **V2_idr_tillampligt** | min(recall, precision) ≥ 0,70 (58 nivåer) | 0,5564 | **FAIL** |
| **I0_reproduktion_av_publicerat_rho** | \|ρ(T0) − 0,4084\| ≤ 0,002 | +0,4084 (Δ = 0,0000) | **PASS** |
| **I1_overlapp_over_slumpniva** | kvot ≥ 2,0 & obs > noll_max i alla 4 pop | 11,78×–26,86×, alla > max | **PASS** |
| **I3a_rho_haller_pa_rent_facit** | ρ(T1) ≥ ρ(T0) − 0,05 & ρ(T2) ≥ ρ(T0) − 0,05 | +0,5137 & +0,5449 (≥ +0,3584) | **PASS** |
| **I3b_slar_naiv_pa_rent_facit** | parad 95 %-CI(modell − naiv) > 0 på T1 & T2 | [+0,6284; +0,6685] & [+0,7152; +0,7637] | **PASS** |

**Vetenskaplig tolkning av `I3` / `I4`:**
1. Att städa facitet till reproducerbara regioner sänker **inte** modellens korrelation — tvärtom stiger ρ från `+0,4084` (`T0`) till `+0,5137` (`T1`) och `+0,5449` (`T2`).
2. I `T0` hålls `ρ_naiv` konstlat uppe på `+0,3345` av de `30 124` enreplikatsfönstren (`I4_komplement`, där naiv `+0,2788` nästan når upp till modellens `+0,3143`, parad skillnad `+0,0355`). När dessa fönster tas bort i `T1` och `T2` kollapsar den naiva baslinjen (`−0,1348` och `−0,1947`) och GC-kontrollen (`−0,2803` och `−0,3161`), medan modellen behåller stark positiv förutsägelseförmåga och slår den naiva armen med `+0,6485` respektive `+0,7396`.
3. Enreplikatsanropen i `T0` späder alltså ut den egentliga celltypssignalen snarare än att bära den.

### 4.1 Rättelse 2026-12-02: `I3b`:s marginal är inte ett mått på modellens förmåga

`I3b` passerade som förregistrerat och står som `PASS`. Men marginalen `+0,6485` / `+0,7396`
får **inte** citeras som modellens försprång mot den naiva armen, och punkt 2 i tolkningen
ovan ("kollapsar den naiva baslinjen ... och slår den naiva armen med `+0,6485`") beskriver
mekanismen fel. Teckenbytet i den naiva armen är en egenskap hos **facitet**, inte hos
modellen.

Mätt direkt på det uppmätta facitet, helt utan modellen:

| mängd | n | bara `P1SC` | bara `P1HC` | båda | median `\|kontrast\|` | **ρ(uppmätt total, uppmätt kontrast)** |
|---|---:|---:|---:|---:|---:|---:|
| `T0` | 37 210 | 0,208 | **0,498** | 0,294 | 9,450 | **+0,4310** |
| `T1` | 11 118 | 0,236 | 0,065 | 0,699 | 1,750 | **−0,2329** |
| `T2` | 7 086 | 0,370 | 0,102 | 0,527 | 1,370 | **−0,2527** |

Mekanismen är kompositionell. I `T0` är `49,8 %` av fönstren `P1HC`-only, och de bär en
starkt negativ kontrast vid låg total signal — därför korrelerar total aktivitet `+0,431`
med kontrasten, och en naiv totalaktivitetsarm ser bra ut. `P1HC`-only-klassen består till
övervägande del av enreplikatsanrop (`GSM4519350` har `419 011` toppar mot `GSM4519349`:s
`112 658`), så den krymper till `6,5 %` / `10,2 %` i `T1` / `T2`. Då vänder korrelationen i
facitet själv till `−0,23` / `−0,25`. Den naiva armen följer den vändningen. En parad
skillnad mot en kontroll som av konstruktion pekar åt fel håll mäter urvalsregeln, inte
modellen.

**Vad som däremot står, och står starkare än rapporterat:** `I3a`. ρ stiger `+0,4084` →
`+0,5137` → `+0,5449` samtidigt som kontrastens spännvidd krymper med en faktor `6,9`
(median `\|kontrast\|` `9,450` → `1,370`). Områdesinskränkning sänker normalt en
rangkorrelation; här stiger den ändå. Det är ett starkare belägg för att facitets
enreplikatsfönster späder ut signalen än den parade marginalen någonsin var.

Detta är tolfte gången i projektet ett förregistrerat kriterium visar sig mäta en annan
storhet än den avsedda, och tredje gången felet är **en kontrollarm vars innebörd ändras när
urvalsregeln ändras**. Kriteriet står kvar som `PASS` — det prövades som det skrevs, och att
döpa om det i efterhand vore precis vad regel 4 ska hindra. Men siffran används inte.

---

## 5. Icke-trösklad diagnos: `I5_diagnos_p21` (mogna kontraster)

Samma `T0/T1/T2/komplement`-tabell (definierad på respektive kontrasts två populationer, utan påverkan på `verdict` eller `prereg_criteria`) för `log2(P21cSC / P1HC)` och vävnadskontrasten `log2(P21cSC / P21uSC)` på `chr6` och `chr18`.

### Kontrast `log2(P21cSC / P1HC)`

| mängd | n | ρ modell | ρ naiv | ρ GC | parad skillnad (modell − naiv) | parad 95 %-CI | utesluter noll |
|---|---:|---:|---:|---:|---:|---|---|
| `T0_publicerat` | 33 211 | +0,2182 | −0,0023 | +0,0277 | +0,2205 | [+0,2070; +0,2344] | ja |
| `T1_reproducerbar` | 6 712 | +0,4521 | +0,2408 | +0,1603 | +0,2113 | [+0,1877; +0,2338] | ja |
| `T2_strikt` | 5 200 | +0,4885 | +0,3072 | +0,2164 | +0,1813 | [+0,1580; +0,2047] | ja |
| `komplement` | 28 011 | +0,1349 | −0,0013 | +0,0180 | +0,1361 | [+0,1205; +0,1516] | ja |

### Kontrast `log2(P21cSC / P21uSC)` (koklea vs utrikel vid P21)

| mängd | n | ρ modell | ρ naiv | ρ GC | parad skillnad (modell − naiv) | parad 95 %-CI | utesluter noll |
|---|---:|---:|---:|---:|---:|---|---|
| `T0_publicerat` | 21 558 | +0,2141 | +0,0145 | +0,0159 | +0,1995 | [+0,1821; +0,2164] | ja |
| `T1_reproducerbar` | 6 763 | +0,3982 | +0,3247 | +0,2445 | +0,0735 | [+0,0538; +0,0937] | ja |
| `T2_strikt` | 5 213 | +0,4509 | +0,3806 | +0,3043 | +0,0703 | [+0,0491; +0,0909] | ja |
| `komplement` | 16 345 | +0,1363 | +0,0056 | −0,0215 | +0,1307 | [+0,1101; +0,1522] | ja |

**Observation:** Även för båda de mogna kontrasterna döljer `T0` en mycket starkare signal i `T2_strikt` (`+0,4885` resp. `+0,4509` mot `+0,2182` resp. `+0,2141` i `T0`), eftersom 76–84 % av fönstren ligger i `komplement` med svagare signal (`+0,1349` resp. `+0,1363`). Samtidigt stiger både den naiva baslinjen (`+0,3806`) och GC-kontrollen (`+0,3043`) kraftigt i `P21cSC / P21uSC` på `T2_strikt`, så den parade marginalen över naiv krymper till `+0,0703` [`+0,0491`; `+0,0909`].

---

## Beslutslogg

- **2026-12-01 (commit `21fe3f7`):** Förregistrering av V1/V2, I0–I4 och Go/No-Go-regler i `docs/idr_prereg.md`.
- **2026-12-02 (commit `73d229c`):** Rättade felaktig `CHROMSIZES`-sökväg (`ucsc_mm10` → `genome`) som orsakade `FileNotFoundError` i `I1`, utökade `--dry-run` till att kontrollera samtliga 11 externa indatafiler, lade till enhetstester i `tests/test_replikat_intervall.py` samt lade till den icke-trösklade diagnosen `i5_mogen_diagnos` (`I5_diagnos_p21`). Alla förregistrerade trösklar och formler i `V1`, `V2`, `I0–I4` lämnades orörda.
- **2026-12-02 (körning `results/replikat_idr_20261202-022408.json`):** `I0`, `I1`, `I3a` och `I3b` passerade. Enligt förregistreringens avsnitt 5 stängs självgranskningens punkt 2 med utfallet **GO (facitet är stabilt)**: nuvarande Plan B-tal behöver inte tränas om på grund av replikatbrus, men begränsningarna i `docs/idr_prereg.md` avsnitt 6 (peak-calls i stället för rådata, samt slumpregionsarmens degradering ovanpå) kvarstår.
