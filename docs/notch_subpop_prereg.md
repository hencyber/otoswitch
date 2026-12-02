# Förregistrering: den Notch-responsiva subpopulationen som testmiljö

Skriven 2026-12-02, **före** all analys av GSE310785. Genombygge **mm10**.
`chr6`/`chr18` berörs inte av något kriterium här.

---

## 1. Vad detta är, och vad det inte är

GSE310785 (delserie av GSE327017, GEO 2026-04-30) är 10x multiome av **P0-kokleaexplantat**
behandlade med Notch-hämmare (CompE) eller vehikel (DMSO), två replikat vardera. Studien
definierar en **Notch-responsiv regenerativ subpopulation** av stödjeceller.

**Detta löser inte mognadsmålet.** Explantaten är neonatala, och ingenting i denna plan får
användas som om de vore vuxna. `orakel_300` står kvar som `NO-GO`, och ingen
kandidatgenerering startas (projektregel 1).

**De 30 kandidaterna kan inte mätas här.** De är syntetiska och har ingen uppmätt
tillgänglighet någonstans. Att påstå annat vore att hitta på. Vad som däremot går att pröva
är de två led som gör kandidatpoäng tolkbara alls:

1. **Gäller oraklet i detta cellsystem?** Nytt labb, ny metod (scATAC i stället för bulk
   ATAC), nytt celltillstånd.
2. **Är de regioner designen efterliknar öppna i de celler som faktiskt konverterar?**
   Hela AP3-logiken bygger på att klass 2-element kan återöppnas. Här finns för första
   gången celler som bevisligen byter öde.

## 2. Celltypsgrinden — och varför markörvalet står först

Den förra multiome-grinden (`GSE224563`, 2026-11-24) föll på för få celler och fel
vävnadssammansättning, och dess första kriterium gav rätt svar av fel skäl. Två lärdomar
tillämpas här **före** analys.

**Markörer får inte vara Notch-mål.** Detta är ett Notch-hämningsexperiment. `Hes5`, `Hes1`,
`Hey1` och `Heyl` undertrycks av behandlingen per konstruktion, och att använda dem som
stödjecellsmarkörer skulle få CompE-armens stödjeceller att försvinna som artefakt. Projektet
har redan straffats för exakt det felslutet en gång (`decisions.md`, noteringen om `Hes5` vid
P70). Även `Lfng` undviks: det är både en Notch-modulator och reporterlinjens gen.

Markörer som används, inga av dem kanoniska Notch-mål:

| roll | gener |
|---|---|
| stödjecell | `Sox2`, `Sox9`, `Slc1a3` |
| hårcell | `Atoh1`, `Pou4f3`, `Myo7a`, `Myo6` |
| icke-sensorisk kontroll | `Mpz` (Schwann), `Col1a1` (mesenkym) |

**Absoluta nivåer, inte anrikningskvoter.** Förra gången blev kvoten meningslös när alla
kluster annoterades som samma typ. Annotering sker på absoluta uttrycksnivåer per kluster.

### `N1` — finns tillräckligt med stödjeceller?

**Krav:** `≥ 500` celler annoterade som stödjeceller per behandlingsarm (replikat poolade).

> *Detta kriterium misslyckas om* explantaten, liksom `P70`-proverna, domineras av
> icke-sensorisk vävnad eller helt enkelt är för små. Då bär datan inte frågan, och inga
> fragmentfiler ska hämtas.

`500` är inte godtyckligt: pseudobulk över `500` celler med 10x multiomets typiska
fragmentdjup ger en täckningsprofil som närmar sig bulk, medan den förra grindens
`396–754` celler **totalt, alla celltyper** inte gjorde det.

### `N2` — finns den konverterande subpopulationen?

**Krav:** celler med stödjecellsidentitet **och** påslaget hårcellsprogram
(`Atoh1 > 0` och `Pou4f3 > 0`) ska utgöra en större andel i CompE än i DMSO
(Fishers exakta test, `p < 0,01`), och uppgå till `≥ 100` celler i CompE-armen.

> *Detta kriterium misslyckas om* konverteringen inte syns i våra händer med vår
> annotering. Studiens författare rapporterar den, så ett fall säger i första hand något om
> vår panel och vår klustring — precis som vid `P70` — och ska skrivas ut så, inte tolkas
> som att fyndet inte finns.

## 3. Vad som mäts om grinden håller

Pseudobulk-tillgänglighet byggs per population: `SC_DMSO`, `SC_CompE`, `tDC_CompE`
(konverterande), `HC`. Toppmatrisen i h5 används som den är; inga egna toppanrop.

### `P1` — gäller oraklet här? *(primärt)*

**Krav:** Spearman mellan oraklets `log2(P1SC / P1HC)` och den uppmätta
`log2(SC_DMSO / HC)`-kontrasten över gemensamma regioner ska vara `> 0` med
95 %-bootstrap-CI som utesluter noll, **och** slå alla fyra kontrollarmar
(naiv medelaktivitet, GC, permuterade etiketter, fel kontrast) med parad bootstrap.

> *Detta kriterium misslyckas om* oraklet inte överför till scATAC-pseudobulk. Då är varje
> uttalande om kandidater i detta system meningslöst, och punkt 2 nedan rapporteras utan
> orakelkoppling.

Ingen absolut tröskel på ρ sätts. Den externa valideringen mot GSE157398 gav `0,459` och
slumpregionsarmen visade att ρ beror starkt på regionurval; ett tak draget på en siffra här
vore en gissning med auktoritet (regel 13).

### `P2` — är designens målregioner öppna i de celler som konverterar? *(primärt)*

**Krav:** de klass 2-kärnor som AP3:s referensfördelning bygger på ska ha högre
pseudobulk-tillgänglighet i `tDC_CompE` än i `SC_DMSO` (parad Wilcoxon över regioner,
`p < 0,01`), och skillnaden ska överstiga den för GC-matchade kontrollregioner.

> *Detta kriterium misslyckas om* klass 2-elementen förblir stängda även i celler som
> bevisligen byter öde. Då är AP3:s premiss — att dessa element är rätt mål att återöppna —
> inte stödd ens i det mest gynnsamma system som finns mätt, och det är ett tungt negativt
> besked om designstrategin.

## 4. Vad som inte får sägas oavsett utfall

- Ingenting om **vuxna** stödjeceller. Explantaten är P0.
- Ingenting om att kandidaterna fungerar. De är inte mätta.
- `orakel_300` förblir `NO-GO`.

Negativt utfall är ett giltigt utfall (projektregel 1). Ett fall på `P2` är det mest
informativa, eftersom det träffar designpremissen och inte bara ett modellval.

---

# Tillägg 2026-12-02: författarnas annotering ersätter vår

Skrivet **efter** att `N2` fallit och **före** varje beräkning av `P1` eller `P2`.

`N2` står kvar som **FAIL**. Detta är inte en omkörning av kriteriet utan ett byte av
underlag: från vår handskrivna markörpanel till författarnas egen cellindelning.
Förregistreringens avsnitt 2 skrev i förväg att ett fall på `N2` *"säger i första hand något
om vår panel och vår klustring"*, och det visade sig stämma.

## T1. Källa och matchning — verifierat

Författarnas annotering hämtad från gEAR-portalen, som artikelns dataöverenskommelse pekar
ut vid sidan av GEO (`scripts/download_gear_notch.py`, sha256 i
`data/raw/gEAR_notch/MANIFEST.json`). Datamängd: *"Multimodal profiling of cochlear
supporting cells — Annotated Cell Subset"*, `3 566` celler.

Streckkodssuffixen mappar entydigt till proven (`_1` → DMSO_rep1, `_2` → DMSO_rep2,
`_3` → CompE_rep1, `_4` → CompE_rep2), och **samtliga 3 566 celler matchar GEO-h5:ernas
streckkoder**, inklusive alla `144` rDC. Matchningen är alltså inte en approximation.

Författarnas celltyper och vad vår grind missade:

| celltyp | CompE | DMSO |
|---|---:|---:|
| DC (Deiters) | 809 | 408 |
| IPhC/BC | 559 | 354 |
| PC (pelare) | 264 | 119 |
| OHC | 543 | 180 |
| IHC | 128 | 58 |
| **rDC** (transdifferentierande) | **139** | **5** |

`rDC` utgör `5,69 %` av CompE-cellerna mot `0,44 %` i DMSO. Populationen finns och är
kraftigt anrikad. Vår panel hittade den inte; det var panelen det var fel på.

## T2. Mappning till planens populationer — låst här

| planens namn | författarnas etiketter |
|---|---|
| `SC_DMSO` | `DC` + `PC` + `IPhC/BC`, behandling DMSO (`881` celler) |
| `SC_CompE` | samma tre, behandling CompE (`1 632`) |
| `HC_DMSO` | `IHC` + `OHC`, DMSO (`238`) |
| `tDC_CompE` | `rDC`, CompE (`139`) |

`rDC` i DMSO (`5` celler) används inte till något — för få.

## T3. Täckningskrav — satt före beräkning

Uppmätt pseudobulk-djup över toppmatrisen (`6 054`–`8 535` räkningar per cell):

| population | celler | räkningar |
|---|---:|---:|
| `SC_CompE` | 1 632 | 10 851 733 |
| `SC_DMSO` | 881 | 7 519 024 |
| `HC_CompE` | 671 | 4 062 162 |
| `HC_DMSO` | 238 | 1 492 972 |
| `tDC_CompE` | 139 | 889 796 |

En topp ingår i en jämförelse endast om summan av råa räkningar över de två jämförda
populationerna är `≥ 20`. Skälet är konkret: vid `1,5` miljoner räkningar över `~150 000`
toppar är medeltäckningen omkring `10` per topp i den tunnaste armen, och en log-kvot
beräknad på ensiffriga tal mäter samplingsbrus. Antalet toppar som klarar kravet
rapporteras.

Räkningar normaliseras per population till medelvärde 1 över de inkluderade topparna
(samma normalisering som `build_peak_matrix.py` använder), så djupskillnader inte blir
biologi.

## T4. `P1` och `P2` är oförändrade

Kraven i avsnitt 3 står ordagrant. Det enda som ändras är vilka celler som bildar varje
population. `P2`:s "klass 2-kärnor" är `data/processed/klass2_lika_toppar.bed`, samma mängd
AP3:s referensfördelning bygger på, lyft till toppmatrisens koordinater genom överlapp.

`orakel_300` står kvar som `NO-GO`. Explantaten är P0; ingenting sägs om vuxna celler.
Kandidaterna är syntetiska och mäts inte här.

## T5. Hinder som upptäcktes före beräkning: proven delar inga toppar

Uppmätt 2026-12-02, före varje statistik: de fyra h5-filernas toppmängder är
**disjunkta**. `159 471`, `129 153`, `156 958` respektive `92 101` toppar, och
**noll** intervall är identiska mellan alla fyra. CellRanger ARC har anropat toppar per
prov, så räkningar kan inte summeras på toppidentitet.

**Vald lösning, låst här:** räkningarna aggregeras till projektets **befintliga
konsensusfönster** (`data/processed/peak_matrix.parquet`, 1 000 bp, definierade ur
GSE150010 och helt oberoende av denna datamängd). En topps räkningar läggs till det fönster
den överlappar; toppar utan överlapp faller bort. Detta är ingen egen toppanropning —
förregistreringens krav står — utan en aggregering till en gemensam referens.

**Priset, som ska stå i rapporten:** mätningen sker därmed bara där GSE150010 hade toppar.
Det är samma toppankring som punkt 6 i självgranskningen mätte, och degraderingen utanför
toppar (`ρ` faller `0,1057`) gäller ovanpå det som mäts här.

**Oraklet som avses i `P1`:** `results/planb/model_best.pt` (1 000 bp, fyra kanaler), inte
300 bp-ensemblen. Skälet är att det är den modell vars överföring till ett annat labb redan
är uppmätt (GSE157398, `ρ = 0,459`), och `P1` frågar just om överföring. 300 bp-ensemblen
rapporteras som sekundär beskrivning utan kriterium.

## T6. Läckagespärr: `P1` får inte mätas på oraklets träningsfönster

Skrivet 2026-12-02, **före** varje beräkning av `P1` eller `P2`. Detta är en **skärpning**
av `P1`, inte en lättnad: kriteriet blir svårare att passera, och motivet beror inte på
något tal som ännu är beräknat.

**Problemet T5 skapade.** T5 låste aggregeringen till `data/processed/peak_matrix.parquet`.
Men det är exakt den matris `results/planb/model_best.pt` tränades på, och dess
`train`-fönster (`409 680` av `505 637`) bär modellens memorerade `P1SC`/`P1HC`-värden. En
hög `ρ` mot GSE310785 skulle då delvis mäta memorering av GSE150010:s kontrast, eftersom de
två datamängdernas SC/HC-kontrast är korrelerade med varandra. Det är projektregel 5:s
läcka, och den uppstår av koordinatsystemet — inte av något vi gör med cellerna.

Byte av koordinatsystem löser det inte. Läckan sitter på genomisk position, inte på
intervallidentitet: varje koklearopp som överlappar ett träningsfönster bär samma
memorering. Endast kromosomuppdelningen stänger den.

**Låst beslut:** `P1`:s kriterium beräknas **enbart på valideringskromosomerna
`chr13`/`chr9`** (`49 575` fönster före täckningskrav).

- `train`-skiktet beräknas och **rapporteras som diagnostik**, aldrig som kriterium.
  Skillnaden `ρ_train − ρ_val` är ett direkt mått på hur mycket memoreringen blåser upp
  talet, och den siffran är värd att ha.
- `chr6`/`chr18` **utesluts helt** ur den här körningen. Testmängdens budget
  (`decisions.md`, 2026-12-02) står kvar oförbrukad på två användningar. Ett tredje uttag
  ska förregistreras för sin egen skull, inte smygas in som bieffekt av ett byte av
  underlag.

**Vad `val` inte är.** `chr13`/`chr9` valde checkpoint genom early stopping. Det är en
selektion över epoker på en skalär, alltså en liten och avgränsad uppblåsning — inte
oberoende i strikt mening. Det skrivs i rapporten; det påstås inte vara en undanhållen
mängd.

> *Detta kriterium misslyckas om* `ρ_val` inte skiljer sig från noll medan `ρ_train` är
> tydligt positiv. Då är den uppmätta överföringen memorering, och `P1` ska falla — vilket
> den inte hade gjort med T5:s ursprungliga fönstermängd.

**`P2` berörs inte.** Där jämförs två uppmätta populationer (`tDC_CompE` mot `SC_DMSO`) utan
att någon modell är inblandad, så oraklets träningsmängd är irrelevant. `P2` beräknas över
alla autosomer utom `chr6`/`chr18`, som utesluts av samma budgetskäl.
