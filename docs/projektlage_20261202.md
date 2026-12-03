# Projektets läge 2026-12-02

**Vad detta dokument är:** en aktuell, källhänvisad sammanställning av vad OtoSwitch har visat,
vad som föll, och vad ett våtlabb skulle pröva. Det **ersätter** `docs/experiment_som_saknas.md`
(2026-11-24), som är skriven före allt nedan och dessutom bär två inaktuella tal (`4 567`
klass 2-toppar och sha256 `d2d00364…`; den faktiska mängden är `4 378`, sha256 `d2c845d1…`,
rättad i `docs/granskning_20261124.md`).

**Vad det inte är:** ett labbprotokoll, och inte ett påstående om att något är redo för klinik.
Jag är bioinformatiker. Varje siffra nedan bär sin källfil, och varje påstående som inte är mätt
i det här repot står utan tal.

**Läsanvisning för den som bara har fem minuter:** avsnitt 1, 6 och 7.

---

## 1. Frågan, och var projektet står

> Går det att designa en ~200–350 bp syntetisk enhancer som är aktiv i en skadad vuxen kokleär
> stödjecell, stänger av sig själv i den hårcell den skapar, och är tyst i CNS och *stria
> vascularis*?

Projektet är uppdelat i tre arbetspaket bakom en strikt stage-gate (projektregel 1). Läget:

| paket | fråga | status |
|---|---|---|
| **AP1** | kan en modell förutsäga kokleär kromatin ur sekvens? | **ja, med en egen modell** — AlphaGenome 2 föll |
| **AP2** | humana data | **ej startad** — ingen human inneröre-celltyp finns att konditionera på |
| **AP3** | generativ design | **kört på 1 kb-oraklet**, 30 hypoteser finns; **stoppad** för 300 bp-oraklet |

Det som finns att ta till ett labb i dag är **30 in-silico-hypoteser** med uppmätt
beräkningsmarginal, och ett **validerat regionurval** som säger var man ska mäta. Det som inte
finns är en enda våtlabbsmätning.

---

## 2. Det som står, med källa

### 2.1 Oraklet fungerar, och överför över tre labb

| mätning | ρ | n | källa |
|---|---:|---:|---|
| AlphaGenome 2, `log2(P1SC/P1HC)` | 0,239 | — | `docs/ap1_resultat_v2.md` — **NO-GO**, kravet var 0,30 |
| Egen modell (`planb`, 1 kb, 4 kanaler) på `chr6`/`chr18` | **0,408** | 37 210 | `docs/planb_resultat.md` — alla tre kriterier PASS |
| Extern validering, GSE157398 (Waldhaus/Wang) | 0,459 | — | `docs/extern_validering_resultat.md` |
| **Ny 2026-12-02:** GSE310785, 10x multiome scATAC, tredje labb | **0,3462** [+0,3263; +0,3659] | 7 882 | `docs/notch_subpop_resultat.md` |

Den sista raden är den starkaste överföringen projektet har, eftersom den byter **både** labb och
metod (bulk-ATAC → scATAC i 10x ARC) **och** celltillstånd (sorterade P1/P21-celler → P0-explantat).
Den slår alla fyra kontrollarmar — naiv medelaktivitet, fel kontrast, GC-halt och permuterade
etiketter — med **parad** bootstrap, där varje CI utesluter noll.

**Och den är mätt utan läckage.** Fönstren kommer ur oraklets egen träningsmatris, så kriteriet
beräknades enbart på valideringskromosomerna `chr13`/`chr9`. Diagnostiken visar varför det var
värt besväret och varför det inte dolde något: `ρ_train = 0,3559` mot `ρ_val = 0,3462` —
memoreringen blåser upp talet med `0,0097`. Det gör också den tidigare siffran `0,459`, som
beräknades över alla kromosomer, tolkbar för första gången.

`chr6`/`chr18` har använts två gånger (AP1-utvärderingen och `orakel_300`) och är i övrigt orörda.

**Bindande förbehåll för varje ρ i tabellen** (`docs/sjalvgranskning.md` punkt 6): samtliga är
mätta på toppankrade fönster. Utanför toppankring faller `ρ` med `0,1057` och marginalen mot den
naiva armen halveras (`docs/slumpregioner_resultat.md`). Det förregistrerade kriteriet `R1` föll
där, och följden är att ingen ρ i projektet får rapporteras utan den här raden vid sin sida.

### 2.2 Facitet är stabilt — replikaten är mätta, inte antagna

`docs/idr_resultat.md`, förregistrering `21fe3f7`. Utfall **GO**.

- `I0`: reproducerar det publicerade `ρ = 0,4084` med `Δ = 0,0000` (`n = 37 210`).
- `I1`: replikatöverlapp `11,78×–26,86×` över inomkromosomal slumpnivå i alla fyra populationer.
- `I3a`/`I3b`: rensning till reproducerbara toppar **höjer** korrelationen (`+0,5137`, `+0,5449`).

IDR-verktyget självt föll sin egen valideringsgrind (`V1`, `V2`), så ingen IDR-siffra rapporteras
för GSE150010. Det står som FAIL och döps inte om.

### 2.3 Klass 2-regionerna är validerade i tre oberoende datamängder

`data/processed/klass2_lika_toppar.bed` — **4 378** toppar, sha256 `d2c845d1c06112f5…`, definition
i `docs/klass2_genomtackande_prereg.md` (`ef05308`). Villkoren: reproducerbar i båda P1SC-replikaten,
inom 200 kb från en gen i artikelns Dataset S4D, signal över medianen, och
`log2((P1SC + golv)/(P1HC + golv)) ≥ 0,585`.

| validering | utfall | källa |
|---|---|---|
| Eh5/Eh7 (kanoniska klass 2) ingår, Eh1/Eh3 (klass 1) utesluts | PASS | `docs/klass2_genomtackande_resultat.md` |
| SOX2-motiv anrikat 35,3 % mot bakgrundens 26,3 % | `p = 0,001` | samma |
| SC-anrikad i H3K4me1 i oberoende dataset | `+0,669` | samma |
| **Ny:** SC-selektiv i GSE310785 scATAC, `+1,5856` mot poolens `+0,0895` | `p ≈ 4 × 10⁻²⁵³` | `docs/notch_subpop_resultat.md` |

Den sista raden är första gången mängden prövats mot data den inte härletts ur. Den höll.

**Förbehåll som följer med mängden:** dess **celltypsselektivitet** är belagd. Dess förmåga att
förutsäga **mognadsbeteende** är det inte — replikeringen av det föll (`docs/replikering_h3k4me1_resultat.md`).
Mängden får användas som regionurval, inte som prediktor.

### 2.4 Den konverterande cellen finns, och den är karakteriserad

Via författarnas egen annotering på gEAR-portalen (GSE310785 / `sciadv.aed3887`): en
transdifferentierande Deiters-cellspopulation (`rDC`) utgör **5,69 %** av Notch-hämmade celler mot
**0,44 %** i vehikel. Samtliga 3 566 annoterade celler matchar GEO-h5:ernas streckkoder.

På klass 2-axeln ligger `rDC` **mellan** stödjecell och hårcell: `SC → tDC` är `+0,58` och
`tDC → HC` är `+0,79`, båda specifika mot GC-matchad pool (`p < 10⁻⁴³`). Cellen har stängt ned
en del av sitt klass 2-program men inte hela — uppmätt på just de element designen handlar om.

---

## 3. Det som föll, och vad varje fall betyder

Det här avsnittet finns därför att det är den information en våtlabbsgrupp behöver mest. Alla
trösklar var committade före körning; git-tidsstämplarna är beviset (projektregel 4).

| gate | utfall | vad fallet betyder |
|---|---|---|
| **AP1 Test 1** (AlphaGenome 2) | **NO-GO** (`ρ = 0,239 < 0,30`) | AG2 slår alla kontroller men når inte tröskeln. Modellen har en `organ of Corti supporting cell`-condition; problemet är inte celltypen |
| **`orakel_300`** (300 bp, 3 frön) | **NO-GO** | `O2` `+0,4755` och `O4` `+0,1733` PASS; `O1` och `O3` FAIL |
| **`G1`** finjustering generaliserar | **FAIL** (`−0,1793`) | finjustering är **kontrastspecifik** och **förstör** mognadsdiskriminering (`0,6856 → 0,5063`) |
| **`T1`** målvariabeln var flaskhalsen | **FAIL** (`−0,0000`) | målet spelar exakt ingen roll — det var finjusteringen |
| **`A1_P21_KOLLAPS`** | **FAIL** (17/30, `p = 0,292`) | kandidaterna är lägre i `P21cSC` än `P21uSC` (30/30) men inte under naturlig mogen median |
| **`B2_NGUYEN_RETENTION`** | **FAIL** (`p = 0,0894`) | H3K4me1-delen replikerar starkt (`+1,026` mot `−0,642`, `p = 3,19 × 10⁻⁵²`); DMR-delen gör det inte |
| **`MOGEN_TF_TRIANGULERING`** | **FAIL** | `P21SC_CUTAC`-replikaten ger `r = 0,4167` — QC-fall, inte biologi |
| **`N2`** konverterande subpopulation | **FAIL** | vår markörpanel hittade inte cellen. Författarnas annotering gjorde det. Panelens fel |
| **`P2`** klass 2 öppnas i konverterande cell | **FAIL** | **kriteriet mätte fel sak** — se nedan |

### 3.1 `orakel_300`:s NO-GO vilar på exakt ett informativt delkriterium

`docs/avgorbarhet_resultat.md` räknade upplösningen i efterhand, och det ändrar inte utfallet men
det ändrar vad det *säger*:

| delkriterium | AUROC | krav | SE | 95 %-CI | tolkning |
|---|---:|---|---:|---|---|
| `vs_K_slump_300` | 0,7474 | ≥ 0,85 | 0,0439 | [0,661; 0,833] | **äkta FAIL** — CI utesluter kravet |
| `vs_BRAIN_open` | 0,6343 | ≥ 0,70 | — | [0,544; 0,723] | **oavgörbart** |
| `vs_K_blandad_300` | 0,8250 | ≥ 0,80 | 0,0390 | [0,749; 0,901] | PASS, men `0,64 SE` — inte upplöst |
| `O1 Arm B` | — | — | — | — | krävde `1,64×` den väntade effekten; `n = 1 659` behövdes, `263` fanns |

`NO-GO` står (förregistreringen kräver samtliga fyra). Men **endast en** av delgrindarna bär
information, och tre föreslagna åtgärder visade sig därmed meningslösa att genomföra.

### 3.2 `P2` är det mest instruktiva fallet, och det är mitt eget fel

`P2` krävde att klass 2-kärnorna skulle vara **mer** öppna i den konverterande cellen än i
stödjecellen. Utfall: `−0,5815` i `log2(tDC/SC)` mot `−0,2052` för GC-matchad kontroll,
`p = 5,2 × 10⁻⁹¹`. FAIL.

Tre förklaringar prövades före tolkning (`scripts/notch_p2_diagnos.py`):

1. **Urvalsartefakt?** Nej. Ommatchning på `SC_DMSO`-signal i stället för GC — identisk baslinje
   `0,7702` — ger `−0,3760` mot `−0,3763`. Artefaktens storlek är `ρ = −0,054`.
2. **Baslinjen?** Klass 2 var **redan öppet** i stödjecellerna (`0,7702` mot poolens `0,5028`;
   `67,9 %` över poolens median). Kriteriets felscenario förutsatte en stängd utgångspunkt.
3. **Regionmängdens definition?** Villkor 4 är **SC-selektivitet**. `P2` bad alltså
   SC-identitetselement att öppnas mer i celler som lämnar SC-identitet.

Utfallet står som FAIL. Den **förregistrerade tolkningen** — "ett tungt negativt besked om
designstrategin" — är tillbakadragen, därför att kriteriet inte kunde bära den. Lärdomen är
inskriven i projektregel 13.

---

## 4. Det nya fyndet, och den begränsning det lägger på designen

Vid P0 är klass 2 öppet i stödjeceller (`0,7702` mot poolens `0,5028`), och de konverterar ändå
inte utan Notch-hämning (`rDC` `0,44 %` i vehikel mot `5,69 %` i CompE).

> **Öppet klass 2 är inte tillräckligt för konvertering.**

Det avfärdar inte AP3, som siktar på *mogna* stödjeceller där elementen är stängda. Men det är en
testbar prediktion med konsekvens för konstruktionen: **en enhancer som enbart återöppnar klass 2
bör inte räcka.** Ett Notch-frisläppande steg behövdes i celler där elementen redan var öppna.

Det är den enda substantiella biologiska nyheten projektet producerat, och den är negativ för den
enklaste versionen av designlogiken.

---

## 5. Det som går att pröva i labb i dag

### 5.1 De 30 kandidaterna

`results/ap3/urval_vatlabb_20261130-194343.csv` — 30 rader, `docs/urval_v3_resultat.md`
(**LEVERERBAR**, U1/U2/U3′ PASS).

| stratum | antal | marginal median | A1 median |
|---|---:|---:|---:|
| 1 SOX-säte | 8 | +0,0531 | +5,0115 |
| 2 säten | 10 | +0,0723 | +5,0133 |
| 3 säten | 12 | +0,0826 | +5,0160 |

Varje rad är **omräknad ur sin egen sekvens** och avviker mindre än mätprecisionen δ: största
avvikelsen är `0,58 × δ`, och GC, kopietal, täckning och upprepning avviker exakt `0`.

Stratifieringen över motivkopietal är avsiktlig: listan är en **dos-responsserie**, så ett
våtlabb kan se om aktiviteten följer kopietalet. Det är ett hårdare test av modellen än 30
oberoende konstrukt vore.

**Vad listan inte är:** 30 validerade konstrukt. Det är 30 in-silico-hypoteser poängsatta med
1 kb-oraklet. `A1_P21_KOLLAPS` föll för dem (17/30 under naturlig mogen median, `p = 0,292`), och
`orakel_300` är `NO-GO`, varför ingen ny generation körts.

### 5.2 Och en sak modellen bevisligen gör, som en designer bör veta

`A2_SOX_SMUGGLING` **PASS**: modellen använder **kausalt** SOX2-säten under den nominella
tröskeln. Ableras `[0,65; 0,80) × max`-träffarna ovanpå `0,80`-ablationen faller `78,3 %` av
kvarvarande aktivitet (median `+1,1175`) mot `+0,2588` för lika många slumpade baser —
`4,3×` mer, `p = 1,54 × 10⁻¹⁶`, CMH `OR = 2,43`.

En kandidat med "ett SOX-säte" har i praktiken i genomsnitt **2,0** kausalt aktiva säten. Det
betyder att stratumetiketten i CSV:n underskattar motivinnehållet, och det bör stå i varje
tolkning av en dos-responskurva.

### 5.3 Motivsignaturen för mogna, persistenta SC-enhancers

`B1_MOTIV_SIGNATUR` **PASS**: 9 kanoniska 6-merer med FDR `< 0,05`, samtliga riktningskonsistenta
mot GC-matchad slump. Starkast **`AGGTCA`** (`27,2 %` mot `13,6 %`, `OR = 2,39`,
`FDR = 1,23 × 10⁻⁵`) — kärnmotivet för nukleära receptorer — plus AP-1 (`GACTCA`, `AGTCAC`).

Skiftet från neonatala transienta till mogna persistenta SC-enhancers markeras alltså av
**minskat SOX-innehåll** och anrikning av NR/AP-1. Det är en konkret ledtråd om vilka faktorer en
mogen-aktiv enhancer bör tala till, och den är oberoende av designen.

TF-trianguleringen som skulle namnge faktorerna föll dock sin QC-grind
(`P21SC_CUTAC`-replikat `r = 0,4167`), så inga enskilda faktorer är validerade. Fyra nådde 2/3:
`ATF3`, `RORB`, `NR2F2`, `ESRRA`.

---

## 6. Mätningen som fortfarande saknas

Specifikationen från 2026-11-24 står, och är nu **bekräftad av en mätning i stället för av en
litteratursökning**.

### 6.1 Varför ingen publik datamängd räcker — nu uppmätt, inte bara eftersökt

`docs/qc_mognadsmal_resultat.md`. Replikatöverensstämmelse (Spearman, 4 000 slumpade
`train`-fönster):

| prov | konsensusfönster | båda replikat `> 0` |
|---|---:|---:|
| `P1_SC_H3K4me1` | 0,7143 | 2 993 / 4 000 |
| `P21_SC_H3K4me1` | 0,7478 | 2 485 / 4 000 |
| `P1_SC_CUTAC` | 0,5710 | 1 511 / 4 000 |
| **`P21_SC_CUTAC`** | **0,2667** | **296 / 4 000** |

`P21_SC_CUTAC` är exakt det prov projektet behöver — tillgänglighet i **mogna** kokleära
stödjeceller — och dess två replikat är överens till `ρ = 0,27`, med signal i båda replikaten i
`7,4 %` av fönstren. Det går inte att normalisera bort: Spearman är rangbaserad, och restriktion
till fönster där båda har signal gör det **sämre** (`0,2185`).

En systematisk GEO-genomgång hittade ingen ersättning: E-utilities mot `db=gds` gav `66`
träffar på `cochlea AND ATAC AND mouse[orgn]`, `37` på `cochlea AND H3K27ac`, `14` på
`"inner ear" AND H3K27ac` och `0` på `"supporting cell" AND H3K27ac`; samtliga mus-serier i
H3K27ac-träffarna gicks igenom på provnivå (`docs/externa_data_mognadsaxeln.md`). Slutsatsen är
alltså inte "vi hittade inget" utan "det som finns är uppmätt otillräckligt".

### 6.2 Det ursprungliga experimentet

**H3K27ac (och om möjligt ATAC) på sorterade kokleära stödjeceller vid P1, P6 och P21, med ≥ 3
replikat, deponerat som bigWig och BAM.**

Båda halvorna är publicerade var för sig: Nguyen et al. (GSE224563) har sorteringen vid P1/P8/P21
med fyra CUT&Tag-märken, Tao et al. (GSE150010) har H3K27ac CUT&RUN på sorterade P1-stödjeceller.
Ingen har satt dem ihop. Kriterierna `K0`–`K4` är implementerade, testade och committade i
`src/otoswitch/criteria.py` (32 tester), och `K0` är redan körd på verklig data
(`Eh5 +3,551`, `Eh7 +4,140`, `Eh1 −4,009`, `Eh3 −8,838`).

**Deponeringskravet är det billigaste och viktigaste.** Toppanrop sänkte projektet två gånger: en
topp utan anrop i jämförelseprovet får värdet `0` i stället för sin faktiska täckning, vilket gav
22 000–28 000 "differentiella" toppar mot artikelns 6 208, och en binär närvaroregel uteslöt
**Eh5 och Eh7** — de kanoniska klass 2-enhancerna — därför att ett replikat hade ett svagt anrop
(`signalValue 2,87` mot `37,4`). Kontinuerlig täckning kostar diskutrymme, inte labbarbete.

### 6.3 Ett andra, nytt och billigare experiment

Det här är nytt sedan 2026-11-24 och följer direkt ur avsnitt 4.

GSE310785 visar att **hela uppställningen fungerar**: kokleaexplantat + Notch-hämmare + 10x
multiome ger en identifierbar konverterande population (`rDC`, `n = 139`), och vårt orakel
överför till den datan (`ρ = 0,3462`).

**Samma uppställning vid en mogen ålder** skulle avgöra projektets premiss utan ny
antikroppsutveckling och utan sortering: samma protokoll, samma analys, en annan ålder. Den
skulle ge, i en körning:

1. tillgänglighet i mogna stödjeceller — måttet avsnitt 6.1 visar saknas,
2. om klass 2 är stängt där (premissen), och
3. om en konverterande population alls uppstår vid den åldern.

Punkt 3 är den som avgör om AP3:s målcell existerar. Vårt `P1` är redan mätt i det systemet, så
oraklet behöver inte valideras om.

**Vad jag inte kan bedöma:** om explantat från en mogen koklea överlever, om cellantalet räcker,
och vad det kostar. Det är frågor för någon som gör detta. Jag noterar bara att uppställningen är
publicerad och att analysen på vår sida är byggd och körd på just den datatypen.

---

## 7. Varför ett våtlabb skulle vilja pröva detta

Fyra skäl, och inget av dem är "modellen är bra".

1. **Regionkoordinaterna är inte spekulativa.** Klass 2-mängden är validerad i tre oberoende
   datamängder, senast i en som den inte härletts ur. Det är var man ska mäta, oberoende av om
   designen håller.
2. **Hypoteserna är falsifierbara i en körning.** 30 sekvenser, 200–350 bp, stratifierade över
   motivkopietal, varje rad omräknad inom uppmätt precision. En MPRA eller reporterserie ger ett
   besked — och dos-responsstrukturen gör beskedet tolkbart även om nivån är fel.
3. **Projektets egna grindar har fallit, och fallen är specifika.** De nio grindar och kriterier
   som räknas upp i avsnitt 3 föll, varje gång med utskrivet skäl. Det är ett bättre utgångsläge än en oprövad positiv
   berättelse, eftersom varje fall pekar på en mätning.
4. **Det finns en ny, negativ prediktion att pröva.** Öppet klass 2 räcker inte för konvertering
   (avsnitt 4). Om en konstruktion som enbart återöppnar klass 2 fungerar i labb, är vår slutsats
   fel och det är värdefullt att veta. Om den inte fungerar, var det förutsagt.

---

## 8. Vad som inte påstås

- **Ingenting om vuxna celler.** All mätning är P0, P1, P6/P8 eller P21. `ρ = 0,3462` gäller
  P0-explantat mot ett orakel tränat på P1/P21.
- **Ingenting om att de 30 kandidaterna fungerar.** De är syntetiska och inte mätta någonstans.
- **Ingenting humant.** AP2 är inte startad. AlphaGenome 2 har noll inneröre-celltyper bland sina
  humana villkor.
- **`orakel_300` är `NO-GO`.** Ingen 300 bp-generation är körd, och ingen startas på ett fallet
  orakel (projektregel 1).
- **Klass 2-mängden är inte en mognadsprediktor.** Dess celltypsselektivitet är belagd; dess
  mognadsbeteende är det inte.
- **Ingen klinisk relevans påstås.** Det här är beräkningsarbete som pekar på ett experiment.

---

## 9. Öppen svaghet som står kvar

`docs/sjalvgranskning.md` punkt 1: **vi har aldrig sett rådata.** Allt facit kommer från
`narrowPeak`-filer som artikelförfattarna producerat, så varje siffra ärver deras metodval. Punkt 2
(replikatöverensstämmelse) är nu mätt och gav `GO`, men punkt 1 kräver att täckning räknas om ur
bigWig eller rå-FASTQ. Det är tungt och inte gjort.

Punkt 6 (utvärderingsregionerna är valda med hjälp av facit) är mätt: degraderingen utanför
toppar är `ρ`-fall på `0,1057`. Den gäller ovanpå allt som mäts på toppankrade fönster, inklusive
`P1` ovan.

---

# Uppdatering 2026-12-03

Tillagd dagen efter. Ingenting ovan dras tillbaka; nedan är vad som tillkommit och vad som
ändrat status.

## Självgranskningens punkt 1 är åtgärdad

`docs/radata_resultat.md`. `231 259 538` rå-läsningar hämtade från AWS SRA Open Data,
`vdb-validate` godkänd på alla åtta körningarna, egen `bowtie2`-inriktning ur projektets egen
`mm10.fa`, och egen täckningsmatris över de befintliga `505 637` konsensusfönstren.
Överlappningsgrad `82–98 %`, TSS-anrikning `3,38×`.

| kriterium | utfall |
|---|---|
| `R1` signalen per population | **PASS**, `73,2`–`91,0 %` av det uträknade taket |
| `R2` kontrasten | **PASS**, `ρ = +0,6750`, `68,2 %` av taket |
| `R3` modellen mot oberoende facit | **PASS**, `+0,4442` mot vårt mot `+0,3973` mot deras |
| `R0` pipelinegrinden | **FAIL** — mitt val av promotorer som markörer (regel 2) |

`R0`:s fall är diagnostiserat: promotorer är öppna i båda celltyperna (`3,09×` genomsnittet),
så ett råt täckningsmått trycker kvoten mot noll just där. Pipelinefel är uteslutet med
mätning. Följden står utskriven: `R1`–`R3` skyddas av efterhandsdiagnostik, inte av sin grind.

**Två saker visade sig sämre än projektet trodde.** Replikatöverensstämmelsen ur läsningarna är
bara `0,38`–`0,61` — toppanropen döljde spridning. Och deras `P1HC_2` har `419 011` toppar från
`12,1` miljoner läspar, seriens minsta bibliotek med flest toppar.

## Det nya facitet duger att mäta med, inte att träna på

`docs/omtraning_resultat.md` och `docs/malvarianter_resultat.md`. Fem armar prövade över två
förregistrerade körningar, utvärderade på GSE157398 (annat labb):

| mål | ensemble ρ, extern |
|---|---:|
| `signalValue` (deras) | **+0,4696** |
| egen täckning, winsoriserad | +0,4282 |
| egen täckning, rå | +0,4275 |
| bakgrundskorrigerad täckning | +0,4097 |

Varje täckningsvariant är **bättre inom datamängden** (mot båda facit) och **sämre över
labbgränsen**. Fyra kandidatförklaringar prövades; alla fyra motbevisades: generell
tillgänglighet, målbrus, min egen asymmetriska winsorisering (`−0,0008` [−0,0074; +0,0048]),
och labbspecifik bakgrund (`−0,0181`).

**Kvar som enda namngivna, oprövade förklaring:** toppankringen (punkt 6 nedan i avsnitt 9).

**Följd för läsaren:** `planb` står kvar som projektets orakel, de 30 kandidaterna är
oförändrade, och `orakel_300` är fortfarande `NO-GO`.

## Vad detta ändrar för ett våtlabb: ingenting, och det är poängen

Avsnitt 6 ovan — mätningen som saknas — står oförändrat. Två dagars arbete har gjort
beräkningssidan mer rigorös och uteslutit sex förklaringar, men det har inte flyttat den
bindande begränsningen en millimeter.

`P21_SC_CUTAC` ger replikat-`ρ = 0,2667`. Vårt eget bästa, ur läsningar vi själva riktat in, är
`0,3832`. Det finns ingen tillgänglighetsmätning i mogna kokleära stödjeceller som bär vikten
av projektets fråga, och ingen modellarkitektur, inget träningsmål och ingen statistik löser
det.

Testmängden `chr6`/`chr18` står fortfarande orörd på två användningar. `chr3`/`chr16` och
`chr4`/`chr19` är nu förbrukade som undanhållna mängder.

---

# Uppdatering 2026-12-03 (del 2): vad som öppnar i den konverterande cellen

Två parallella, förregistrerade analyser på `GSE310785` (P0-explantat, `139` `tDC_CompE`-celler
mot `1 632` `SC_CompE` och `671` `HC_CompE`; `chr6`/`chr18` uteslutna i kromatinanalysen).

## Kromatinöppnande i `tDC_CompE`: `K1`–`K3` FAIL, `K4` PASS

`docs/konvertering_oppnar_resultat.md` (förregistrering `d8fc72b`, JSON
`results/konvertering_oppnar_20261203-172355.json`). Identiskt utfall i primärläget `max` och
känslighetsläget `alla`:

| kriterium | utfall | nyckeltal (`max`) |
|---|---|---|
| `K1_OVER_SLUMP` | **FAIL** | `4 705` öppnande mot perm `p95 = 3 914,55` (`1,20×`, krav `≥ 2,0×`; `p_emp = 0,00498`) |
| `K2_REPLIKAT` | **FAIL** | `ρ = +0,0942` [+0,0869; +0,1013] över perm `p99 = +0,0167`, men `Fisher OR = 1,8245 < 2,0` (`p = 3,56e-90`) |
| `K3_TRANSIENT_KLASS` | **FAIL** | `tDC_UNIK = 3 534` mot perm `p95 = 3 301,80` (`1,07×`), `FDR_median = 87,0 %` (`FDR_p95 = 93,4 %`) |
| `K4_RNA_KOPPLING` | **PASS** | `OPPNAR_ALLA` RNA-median `0,0000` mot kontrollens `−0,1288` (`p = 9,48e-12`) |

- **Ingen stark, reproducerbar transient klass vid `log2 ≥ +1,0`.** Med `139` celler genererar
  celletikettpermutation (`N = 200`) i median `3 076,0` falska `tDC_UNIK`-fönster — cirka
  `87–93 %` av mängden är samplingsbrus. Först i den extrema svansen (`log2 ≥ +2,0`) ligger
  öppnandet tydligt över slump (`313` mot perm `p95 = 132,05`, `2,37×`).
- **Tidig ATOH1-aktivering dominerar den reproducerbara öppningen.** `tDC_TILL_HC` (`1 171`
  fönster mot perm-median `589,5`) är kraftigt anrikad för ATOH1 CUT&RUN-bindning: `47,48 %`
  union mot `5,81 %` i GC- och baslinjematchad kontroll (`OR = 14,66`, `p = 1,22e-126`;
  replikatsnitt `36,98 %` mot `2,90 %`, `OR = 19,62`, `p = 9,42e-108`).
- **Klass 2 öppnar inte vid konvertering:** `OPPNAR_ALLA` visar ingen anrikning av klass 2-kärnor
  (`2,15 %` mot `2,17 %`, `OR = 0,99`, `p = 1,0`).

## Transkriptionsfaktorer i `tDC_CompE`: `T1`–`T4` PASS

`docs/konvertering_tf_resultat.md` (förregistrering `0a24bec`, JSON
`results/konvertering_tf_20261203-172329.json`, `3 566` celler med `100 %` streckkodsträff).
Replikatöverensstämmelsen är stark (`ρ = 0,7483` över 33 projekt-TF:er; `ρ = 0,8817` genomvidt
med `97,22 %` teckenkonsistens), och permutation (`N = 500`) ger `0,064` falskt signifikanta
panelgener i snitt mot `18` observerade.

- **Hårcellsprogrammet stiger monotont (`TF_TILL_HC`):** `Pou4f3` (`+3,96`), `Atoh1` (`+2,72`),
  `Gfi1` (`+2,14`, tydligt högre i `HC_CompE` med `tDC/HC = −2,20`) och bZIP-repressorn `Bach2`
  (`+1,35`).
- **Mognads- och AP-1/NR-faktorer stänger vid konvertering (`TF_STANG`):** `12` av `25`
  mognadskandidater är signifikanta (`10` konverteringsspecifika), dominerade av nedreglering:
  `Rora` (`−2,30`), `Atf3` (`−1,82`), `Nr4a1` (`−1,75`), `Rorb` (`−1,58`), `Sox9` (`−1,52`),
  `Thra` (`−0,81`), `Junb` (`−0,68`) och `Jun` (`−0,50`), samt `Ikzf2` (`−1,70`).
- **Svag transient signal i projektpanelen:** `T3` klaras formellt via `Nfib` (`+0,53` mot SC,
  `+2,36` mot HC) och `Nr2f2` (`+0,44` mot SC, `+0,77` mot HC, men svagare än läkemedelseffekten
  `+0,72` i `SC_CompE vs SC_DMSO`).

## Designkonsekvens och stage-gate

Resultaten ger en samstämmig bild över både kromatin och RNA: i P0-konvertering finns ingen
stark, naturligt självavstängande `tDC_UNIK`-enhancerklass vid `log2 ≥ +1,0`. Öppnandet drivs av
tidig ATOH1-bindning mot hårcellstillståndet, samtidigt som mogna AP-1/NR-faktorer stänger av och
repressorerna `Gfi1`/`Bach2` slås på mot hårcell. En självavstängande enhancer kan därför inte
skördas som färdig transient klass ur P0-konvertering, utan behöver aktiv HC-repression ovanpå
SC-aktivatorer.

**Våg 2 (`konv-grammatik`) körs inte (projektregel 1).** Eftersom `K1_OVER_SLUMP`, `K2_REPLIKAT`
och `K3_TRANSIENT_KLASS` föll och `tDC_UNIK` vid `log2 ≥ +1,0` till `87,0 %` består av
samplingsbrus, saknas en godkänd regionmängd för motivgrammatisk karakterisering. Förbehållet
från avsnitt 8 kvarstår: allt detta är mätt i neonatala P0-explantat, inte vuxna stödjeceller.
`chr6`/`chr18` är fortsatt orörda på två användningar.
