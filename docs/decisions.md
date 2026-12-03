# Beslutslogg och öppna frågor

Regeln: inget antagande flyttas hit som "faktum" utan en primärkälla. Underlagsrapporterna är
AI-genererade och får räknas som uppslag, inte som belägg.

## Kontrollerat 2026-11-22

- `alphagenome` 2.0.0 och `crested` 1.6.0 finns publicerade på PyPI.
- GSE157398, GSE150010, GSE251854, GSE213796, GSE214099 existerar i NCBI GEO och titlarna matchar
  den roll de tilldelats i planen. Se `data/datasets.yaml`.
- Hårdvara: RTX 4070 Laptop (8 GB VRAM), 22 kärnor, 15 GB RAM, ~72 GB ledigt. Räcker för AP1–AP2
  och för CREsted-träning på enstaka vävnader. Räcker inte för Evo 2 40B.

- **Celltillstånds-konditionering finns på riktigt.** `alphagenome.models.v2.dna_client.DnaClient`
  har `encode_cells()` som tar en `anndata.AnnData`, och `cell_conditioning` är en parameter på
  `predict_sequence`, `predict_interval`, `predict_variant`, `score_interval` och `score_variant`.
  Gränser i koden: `MAX_CONDITIONING_CELLS = 256`, `MAX_ENCODE_CELLS_PER_REQUEST = 1000`.
  Stödda sekvenslängder: 16 kb, 100 kb, 500 kb, 1 Mb. Rapportens beskrivning stämmer här.

## Kritiskt fynd 2026-11-22: AP1 kan inte köras på mus som planerat

`cell_conditioning` är hårdkodat till Homo sapiens i `dna_client.py`:

    if cell_conditioning is not None and organism != Organism.HOMO_SAPIENS:
        raise ValueError('Cell conditioning is only supported for Homo sapiens')

`encode_cells()` kräver dessutom human AnnData med Ensembl ENSG-id. Underlagsrapportens AP1
("mata in mus-scRNA P1 vs P21 via cell_conditioning") är alltsa inte genomforbar.

Dessutom: docstringen sager att cell_conditioning laser upp SC_GENE_EXPRESSION_DENOISED, alltsa
genuttryck. Att konditioneringen aven styr ATAC/SC_ATAC ar odokumenterat och maste testas.

Foljd: AP1 delas i AP1a (mus, ontologibaserad condition, utan konditionering) och AP1b
(human vavnad med facit, testar om konditionering alls paverkar epigenomiska spar).
Se docs/ap1_analysplan.md.

## Öppna frågor — måste avgöras innan AP2

1. **Är vuxen koklea inom modellens domän?** Rapporten uppger att vuxen koklea inte ingår bland
   träningsvävnaderna. Om så är fallet är AP1 inte en formalitet utan projektets verkliga risk.
2. **Licensen.** Gratis-API uppges vara begränsat till icke-kommersiell forskning. Läs de
   faktiska villkoren innan något publiceras eller patentsöks.
3. **Genomkoordinater.** Alla regioner i `datasets.yaml` är `null`. Hämta från Ensembl/UCSC och
   notera genombygge (mm39 vs mm10, hg38) — fel bygge ger tyst felaktiga resultat.
4. **P20-stödjeceller.** AP1 kräver mogna musstödjeceller med både RNA och ATAC. Kontrollera att
   någon av de verifierade seten faktiskt täcker den åldern, annars behövs ett till dataset.

## Avgjorda vägval

- **Python 3.12**, inte systemets 3.14: `alphagenome` kräver 3.11+, `crested[motif]` fungerar upp
  till 3.12.
- **Plan B inbyggd från start.** Om zero-shot-korrelationen i AP1 blir svag tränas en lokal
  CREsted-modell på mus-scATAC i stället. Projektet ska ge ett publicerbart resultat i båda fallen.

## Licensvillkor för AlphaGenome (lasta 2026-11-22, vid registrering)

Tre villkor som direkt styr projektets design:

1. **Endast icke-kommersiellt.** Tjansten far anvandas av privatpersoner och icke-kommersiella
   organisationer (universitet, forskningsinstitut), aldrig i kommersiell verksamhet eller
   forskning at ett foretag. Ett framtida bolag far inte vila pa AG2-output.
2. **Far inte anvandas for att trana ML-modeller** som forutsager varianteffekter pa liknande
   satt som AlphaGenome. Detta trutar direkt mot Plan B: **CREsted far tranas enbart pa riktig
   uppmatt ATAC-seq, aldrig pa AG2:s prediktioner.** Det ar dessutom vetenskapligt ratt - att
   trana pa modellens egen output vore cirkulart och vardelost som validering.
3. **Inte for kliniska syften.** Resultaten ar hypoteser for vatlabb, inte medicinska beslut.

Ovrigt: API-nyckeln ar personlig och far aldrig publiceras eller delas (darav .env + gitignore).
Output far publiceras och delas om AlphaGenome Output Terms of Use anges tydligt - sa en
framtida preprint maste ha en sadan notis.

## API-nyckel verifierad + koklea-conditions hittade (2026-11-22)

Nyckeln fungerar. `supported_conditions()` ger 2799 humana och 720 mus-conditions, sparade i
results/supported_conditions_{human,mouse}.csv.

**Mus har tre inneroreconditions:**

| condition | biosample_name | atac / sc_atac | cage |
|---|---|---|---|
| `UBERON:0002227_CL:0002490` | spiral organ of cochlea **organ of Corti supporting cell** | imputed_exploratory | observed |
| `UBERON:0002227_CL:0000589` | spiral organ of cochlea cochlear inner hair cell | imputed_exploratory | observed |
| `UBERON:0000395` | cochlear ganglion (tissue) | imputed_exploratory | observed |

Projektets exakta malcelltyp finns alltsa som condition i mus. Men samtliga epigenomiska spar
ar `imputed_exploratory` - modellens svagaste tillitsniva, inte validerad av DeepMind. Endast
CAGE ar `observed`.

**Manniska: noll inneroreconditions** bland 2799. Den humana epigenom-blinda flacken ar
bekraftad direkt i modellens egen tabell, inte bara i litteraturen. Det ar precis den lucka
AP2 ska fylla - och skalet till att AP1 maste valideras i mus.

Foljd for AP1a: KORBAR, och mot ratt celltyp. Fragan ar inte langre "finns koklea?" utan
"ar exploratory-imputering i koklea tillforlitlig nog?". Det ar ett battre och mer publicerbart
test an planerat.

### Bugg som nastan dolde detta

Forsta korningen rapporterade "INGEN traff". Orsaken var i mitt eget skript:
`text_cols = [c for c in df.columns if df[c].dtype == object]` gav tom lista, varpa sokstrangen
blev tom och allt matchade negativt. Falskt negativt, inte falskt positivt - den farligaste
sorten, for den ser ut som ett resultat.

Larrdom inskriven i CLAUDE.md: **ett negativt resultat fran egen kod maste verifieras lika hart
som ett positivt.** Hade vi litat pa utskriften hade projektet bytt till Plan B helt i onodan.

## Datainventering och koordinater (2026-11-22)

### Genombygge stammer - ingen liftover behovs
AlphaGenome mus = **GRCm38/mm10** (`dna_model.py` rad 42). GSE150010 och GSE157398 anger bada
`Genome_build: mm10` i GEO-metadatan. Samma bygge hela vagen. (Ensembl REST ger GRCm39 som
standard - den vagen hade gett tyst fel pa ~23 kb vid Atoh1. Anvand UCSC mm10 i stallet.)

Koordinater hamtade via `scripts/fetch_regions.py` -> `data/regions.json`, med spar och
tidsstampel. Atoh1 mm10: chr6:64,729,125-64,731,245 (ncbiRefSeqCurated, bekraftad av GENCODE VM25).

Tva koordinater ser misstankta ut och maste granskas innan bruk: Sox2 mm10 (117 kb) och
POU4F3 hg38 (138 kb). Bada generna ar sma; sannolikt en lang isoform eller readthrough-transkript.
Inte anvandbara forran kontrollerade.

### GSE150010 ar battre an vi trodde
Sorterade populationer med assay:

| population | ATAC | H3K4me1 | H3K27ac | H3K4me3 | H3K27me3 | RNA |
|---|---|---|---|---|---|---|
| P1SC (koklea stodjecell) | ja | ja | ja | ja | ja | ja |
| **P21cSC (koklea stodjecell, mogen)** | **ja** | **ja** | - | - | - | - |
| **P21uSC (utrikel stodjecell, mogen)** | **ja** | **ja** | - | - | - | - |
| P6SC | - | ja | - | ja | - | - |
| E17SC | - | ja | - | ja | - | - |
| P1HC (harcell) | ja | ja | ja | ja | ja | ja |

Detta besvarar oppen fraga 5: **mogna stodjeceller finns**, P21cSC med ATAC i tva replikat.

Dessutom en gratis kontrollarm som ingen planerat: **P21cSC vs P21uSC** - samma alder, samma
assay, men koklea (regenererar inte) mot utrikel (behaller viss formaga). Den kontrasten ar
precis vad en modell maste fanga om den forstar inneroreepigenetik.

### Kritisk designbegransning: AG2:s kokleaconditions ar alderslosa
Det finns EN condition for koklear stodjecell (`UBERON:0002227_CL:0002490`). Den har ingen
alderparameter. **AG2 kan darfor inte, via conditions, prediktera skillnaden mellan P1 och P21.**
Och cell_conditioning - som kunde ha gett alder via RNA - ar sparrat for mus.

AP1a maste darfor byggas om igen: huvudaxeln blir **celltyp** (stodjecell vs harcell), dar bada
conditions finns och bada matningarna finns (P1SC vs P1HC). Alder blir en beskrivande
sekundarfraga: liknar modellens enda kokleaprediktion mer P1SC eller P21cSC?

## Forsta skarpa API-anropet lyckades (2026-11-22)

`predict_interval(organism=MUS_MUSCULUS, condition="UBERON:0002227_CL:0002490",
requested_outputs=[ATAC])` over 131 072 bp vid Atoh1 returnerar ATAC i **1 bp-upplosning**,
tva spar (ENCODE paired/single-ended). Metadatan innehaller `imputation_mode:
imputed_exploratory` - tillitsnivan foljer med varje prediktion och ska loggas i varje
resultatfil, aldrig tappas bort pa vagen.

Sista tekniska osakerheten ar darmed borta: AP1 ar korbar som planerad.

## Facit nedladdat och QC-godkant (2026-11-22)

Atta narrowPeak-filer fran GSE150010, mm10, med sha256 i data/raw/GSE150010/MANIFEST.json.
QC via scripts/inspect_peaks.py -> results/tables/qc_peaks.csv.

Format och bygge korrekt: >99.9 % kanoniska kromosomer, chr-prefix, mm10-koordinater.

**Kand biologi syns i radatan.** Djupnormaliserat antal toppar inom 1 Mb kring Atoh1:

| population | toppar/100k | tolkning |
|---|---|---|
| P1SC | 48.1 | ung stodjecell, kromatinet oppet |
| P1HC | 29.2 | harcell |
| P21cSC | 22.9 | mogen koklear stodjecell - **halverat mot P1SC** |
| P21uSC | 21.8 | mogen utrikular stodjecell |

P1SC -> P21cSC ger 2.1x farre toppar. Enhancer decommissioning ar alltsa matbar i facit,
vilket ar en forutsattning for att AP1 ska kunna mata om modellen fangar den.
P21cSC-replikaten ar nastan identiska (22.86 / 22.89); P1SC-replikaten spretar (35.4 / 60.8)
och maste hanteras som replikat, inte slas ihop oreflekterat.

### Metodbeslut tvingat av datan: kvantitativ signal, inte peak-calls

Raa antal toppar var missvisande. Obearbetat sag P21uSC ut att ha dubbelt sa mycket oppet
kromatin som P21cSC (36 mot 18.5 toppar) - vilket snyggt hade bekraftat att utrikeln behaller
regenerationsformaga. **Efter djupnormalisering forsvinner hela skillnaden** (kvot 0.95).
Den "upptackten" var ett artefakt av att P21uSC-biblioteken har 2.1x fler toppar totalt.

Foljd for AP1: jamforelser ska goras pa **kvantitativ signalstyrka over fasta regioner**,
aldrig pa narvaro/franvaro av peak-calls, eftersom peak-calls beror pa sekvensdjup och
caller-installningar. Detta andrar inte nagon trosjkel i analysplanen - Test 1 och 2 var redan
definierade som korrelationer over regioner, inte som peak-overlapp.

## Primarkallor lasta 2026-11-22 (kvall) - tre rattelser

### 1. imputation_mode ar nu officiellt definierat

Kalla: <https://www.alphagenomedocs.com/user_guides/imputation.html>, last i webblasare.

- `observed`: "This exact channel was experimentally measured in this condition and used for
  training."
- `imputed_supported`: "Not measured here, but inferred from measured assays where the
  direction of imputation makes biological sense and has been benchmarked."
- `imputed_exploratory`: "Not measured here, and the condition's measured assays do not
  reliably constrain this readout. **Performance in this regime is not benchmarked and can be
  poor or systematically misleading.**"

Dokumentationens egna exempelfilter ar
`tidy.query('imputation_mode in ["observed", "imputed_supported"]')` - alltsa **DeepMinds
rekommenderade praxis utesluter exploratory-spar**. Det finns ocksa `output.filter_to_observed()`.

**Varfor koklea-ATAC ar exploratory.** Regeltabellen sager att ATAC/DNASE/SC_ATAC blir
`imputed_supported` nar conditionen har uppmatt *accessibility och/eller genuttryck*. Vara tre
kokleaconditions har varken - det enda `observed`-sparet ar CAGE, som star i listan "always
exploratory when unmeasured" och inte stodjer accessibility-imputering.

**Foljd for AP1-resultatet.** Vart NO-GO ar inte en overraskning - det ar precis vad
dokumentationen forutsager. Det andrar bidragets karaktar: fran "modellen presterade daligt"
till "vi har kvantifierat vad 'can be poor or systematically misleading' betyder i en konkret
vavnad". ro = 0.19, oskiljbart fran en naiv baslinje. Det ar ett battre och arligare bidrag.

### 2. RATTELSE: klass 1/2-enhancers ar definierade i ZEBRAFISK, inte mus

Kalla: PNAS 2024, "Long-range Atoh1 enhancers maintain competency for hair cell regeneration in
the inner ear", hamtad via NCBI E-utilities (PMC11665905).

Var analysplan och underlagsrapporten beskrev "klass 2-enhancers vid Atoh1" som en
mus-foreteelse som stangs mellan P1 och P14/P21. Bada delarna ar fel:

- Klasserna ar definierade vid **zebrafiskens atoh1a**: Class 1 = eh1-4 (harcellsspecifika,
  innehaller ATOH1-motiv, autoregulatoriska); Class 2 = eh5, eh7-9 (stodjecellsspecifika,
  **saknar** ATOH1-motiv).
- I mus sager artikeln att Atoh1 Class 2-enhancers ar "still open" i **P1 SCs** och "closed" i
  **P6 SCs**. Stangningen sker alltsa mellan P1 och P6 - inte P1 till P21.

Artikelns huvudtext innehaller **inga genomkoordinater**. De ligger i Dataset S1-S6 (xlsx).

### 3. Ett battre regionset finns - Dataset S4

Artikeln identifierade **6 208 "Class 2-like" ATAC-toppar i mus**, kopplade till 1 143 tidiga
harcellsgener, inom +/-200 kb fran TSS, i P1-stodjeceller. Motsvarande 5 834 i zebrafisk.

Det ar ett vida battre regionset B an vara +/-500 kb-fonster runt fyra gener: definierat i
primarlitteraturen, oberoende av vara data, och direkt kopplat till hypotesen.

**Blockerare:** PMC:s botskydd stoppar nedladdning av xlsx-filerna via skript. De maste hamtas
manuellt i webblasare fran artikelsidan (pnas.2418098121.sd04.xlsx med flera) och laggas i
data/raw/pnas2024/ med checksumma.

### Vad detta INTE andrar

Test 1 jamforde stodjecell mot harcell vid P1 - den axeln beror inte av klassnomenklaturen
eller av nar stangningen sker. Resultatet star. Det som andras ar hur regionmangd B ska
definieras i nasta version, och att formuleringar om "klass 2" i vara dokument maste beskriva
zebrafisk korrekt.

## PNAS-bilagorna inlasta - exakta enhancerkoordinater (2026-11-22)

Bilagorna hamtades manuellt och ligger i data/raw/pnas2024/ (gitignorerat; forlagsfiler
ska inte versioneras). Inlasning: scripts/ingest_pnas.py -> data/enhancers.json.

**Genombygge belagt, inte antaget.** SI Appendix: "Mouse data obtained from GEO: GSE150010".
GEO-metadatan for GSE150010 anger `Genome_build: mm10`. Det ar samma dataset som redan ligger
i data/raw/GSE150010/ och samma bygge som AlphaGenome anvander. Kedjan ar sluten.

### Mus-enhancers vid Atoh1 (mm10), avstand fran genens 3-prim-ande

| enhancer | koordinat | langd | avstand | klass |
|---|---|---|---|---|
| Eh1 | chr6:64,733,919-64,735,537 | 1618 | 2.7 kb | 1 |
| Eh2 | chr6:64,798,886-64,800,138 | 1252 | 67.6 kb | 1 |
| Eh3 | chr6:64,822,805-64,823,797 | 992 | 91.6 kb | 1 |
| Eh4 (3 delar) | chr6:64,863,183-64,865,864 | 2681 | 131.9-134.0 kb | 1 |
| **Eh5** | **chr6:64,910,151-64,911,247** | 1096 | **178.9 kb** | **2** |
| Eh6 | chr6:64,914,597-64,915,007 | 410 | 183.4 kb | - |
| **Eh7** | **chr6:64,917,064-64,917,690** | 626 | **185.8 kb** | **2** |

### FYND: Test 1:s Atoh1-fonster missade atta av nio enhancers

Analysplanen sager att regionmangd B ar "+/-500 kb runt Atoh1". Koden anvander
`WINDOW = 131_072` (AG2:s SEQUENCE_LENGTH_100KB), alltsa **+/-65.5 kb**. Fonstret blev
chr6:64,664,649-64,795,721.

Av nio mus-enhancers lag **endast Eh1** inne. Bada klass 2-enhancerna - de som hela
projektets hypotes handlar om - lag 113 respektive 120 kb utanfor.

Detta ar en avvikelse mellan plan och implementation, inte ett matfel: planen skrev 500 kb,
koden korde 65.5 kb, och ingen jamforde. Test 1:s slutsats star kvar (celltypsaxeln, poolad
over tolv fonster, dar huvudsignalen inte slog den naiva baslinjen), men pastaendet att
regionmangd B tackte de relevanta enhancerna var fel.

**Atgard:** `SEQUENCE_LENGTH_500KB` (524 288 bp, +/-262 kb) tacker samtliga nio. En omkorning
med det fonstret ar nasta konkreta steg, och da pa verkliga enhancerkoordinater i stallet for
generiska genfonster.

### Dataset S5: Class 2-toppar i mus ar SOX-drivna

HOMER-anrikning av kanda motiv i mus Class 2-toppar, topp 5:

| motiv | konsensus | p |
|---|---|---|
| Sox3 (HMG) | CCWTTGTY | 1e-631 |
| Sox10 (HMG) | CCWTTGTYYB | 1e-581 |
| **Sox2 (HMG)** | **BCCATTGTTC** | **1e-527** |
| Sox21 (HMG) | BCCWTTGTBYKV | 1e-499 |
| Sox15 (HMG) | RAACAATGGN | 1e-492 |

Hela topplistan ar SOX-familjen. Det ar oberoende stod for OtoSwitch-designens PA-sida:
enhancern ska kannas igen av stodjecellens egna SOX-faktorer. Vi har redan SOX2-matrisen
(JASPAR MA0143.5) i data/motifs/.

## ALLVARLIGT FEL I KOORDINATERNA, upptackt 2026-11-22 kvall

Vid forberedelsen av den externa valideringen kravdes strand (TSS beror pa den). Den
kontrollen avslojade att `scripts/fetch_regions.py` litade pa UCSC:s **luddiga soktraff**
i stallet for att bekrafta genidentiteten. Tre av tio koordinater var fel:

| gen | vi hade | korrekt | fel |
|---|---|---|---|
| **Gfi1 (mm10)** | **chr2:28,609,450** | **chr5:107,716,654** | **fel kromosom - det var Gfi1b** |
| Sox2 (mm10) | chr3:34,560,381 (117 kb) | chr3:34,649,994 (2,5 kb) | det var Sox2ot, 89.6 kb fel |
| GFI1 (hg38) | chr9:132,945,531 | chr1:92,473,042 | fel kromosom |
| POU4F3 (hg38) | chr5:146,203,605 (138 kb) | chr5:146,338,838 (2,9 kb) | 135 kb fel |

Dessutom: `Myo7a` ar minus-strandad. Utan strand hade dess TSS hamnat 58 kb fel.

### Varfor det inte upptacktes tidigare

Jag flaggade Sox2 och POU4F3 redan 2026-11-22 formiddag, eftersom deras **langd** sag
orimlig ut. Men Gfi1b ar 12,5 kb - fullt rimlig storlek for Gfi1. **Storlekskontrollen
kunde inte upptacka fel gen pa fel kromosom.** Det kravdes en oberoende kontroll av
genidentiteten, och den gjordes forst nu.

### Rackvidd

`Gfi1`-fonstret ingick i regionmangd B i Test 1 och Test 4, som ett av tolv fonster:

| korning | fonster | rho |
|---|---|---|
| Test 1 (131 kb) | chr2:28,550,180-28,681,252 | +0.119 |
| Test 1 (524 kb) | chr2:28,353,572-28,877,860 | +0.192 |

Det var alltsa inte ett slumpfonster utan **Gfi1b-lokuset** - en paralog som uttrycks i
blodceller, inte i innerorat.

**Slutsatserna star.** Test 1 gav NO-GO pa en poolad signal over tolv fonster; att ett av dem
var fel gen andrar inte utfallet, och per-fonster-varden lag nara medianen. Test 4 delade in
bins efter ENCODE-cCRE, inte efter gen. Plan B anvande aldrig regions.json for traning eller
utvardering, och jamforelsen anvande bara Atoh1 och Pou4f3 - bada korrekta.

Men **pastaendet att regionmangd B bestod av fyra inneroregener var falskt**. Den bestod av
tre, plus ett blodcellslokus.

### Atgard

`fetch_regions.py` bekraftar nu varje traff mot `ncbiRefSeqCurated` med exakt matchning pa
`name2`, och lagrar strand och TSS. Soktraffen sparas som `search_hit_was` sa att avvikelser
syns. Regionerna ar omhamtade.

**Lardom:** rimlighetskontroll pa storlek racker inte for att verifiera identitet. En
koordinat ar verifierad forst nar genens namn bekraftats i en annotationsdatabas - inte nar
den "ser rimlig ut".

---

## 2026-11-23: Data hamtad fran det parallella Flotoswitch-projektet

Ett systerprojekt (`~/Skrivbord/Flotoswitch`, `github.com/hencyber/Flotoswitch`) hade redan
laddat ned primardata som detta projekt saknar. Mappen och repot ar skrivskyddade for oss och
har inte andrats.

### Vad som hamtades

| katalog | innehall | filer |
|---|---|---|
| `data/raw/GSE150010_histones` | H3K4me1, H3K27ac, H3K27me3, H3K4me3, ATOH1 CUT&RUN; P1HC, P1SC, **P6SC**, P21cSC, P21uSC, E17HC | 22 |
| `data/raw/GSE150010_permissive` | P1SC 48 h permissiv/icke-permissiv ATAC och H3K27ac CUT&RUN | 6 |
| `data/raw/ENCODE_brain_mm10` | ENCODE P0 mushjarna ATAC (`ENCSR310MLB`) och H3K27ac (`ENCSR094TTT`), IDR- och replikerade toppar | 4 |

Allt ar mm10, samma bygge som vi redan anvander (regel 7). Varje fil bar `MANIFEST.json` med
GSM/ENCFF-accession, kall-URL, md5, sha256, bygge och toppantal.

### Verifiering

Samtliga 32 sha256-summor rakmades om oberoende i detta repo mot manifestens varden: 32 OK,
0 fel. Filnamnen kommer fran GEO:s egna suppl-filnamn, sa stadie-etiketterna (`P1SC`, `P6SC`,
...) ar forfattarnas, inte patsatta i efterhand. Datan ar gitignorerad (regel 10).

`ENST00001118702` ("TBX2-208") sag ut som ett paphittat Ensembl-ID. Det kontrollerades mot
Ensembl REST och **ar aktat**: protein_coding, GRCh38, chr17, `ENSG00000121068`. Misstanken
var fel, och det ar skalet att kontrollera i stallet for att pasta.

### Vad som medvetet INTE hamtades

- **Resultat, matt och slutsatser.** I Flotoswitch ligger forregistreringarna och resultaten i
  *samma* commit (`d004f64`, hela repot har tre commits). Regel 4 vilar pa att git-tidsstampeln
  visar att troskeln sattes fore berakningen. Den bevisningen finns inte dar, vilket inte
  betyder att nagon troskel flyttades - bara att det inte gar att visa att den inte gjordes.
  Varje siffra vi vill anvanda rakmas om har, under egen forregistrering.
- **Tranade `SmallCNN v2/v3`-vikter.** 12 kanaler och annan arkitektur an var modell; inte
  jamforbara med vara matt utan omtraning.
- **AP3-artefakter** (MPRA-bibliotek, AAV-plasmider, Pareto-kandidater). Regel 1: stage-gaten
  for AP3 ar inte oppnad.
- **Human scRNA** (`GSE207817`, `GSE244056`, `GSE213796`, 301 MB). Tillhor AP2 och lamnas
  kvar tills AP1 ar avklarad. Sokvagen ar kand nar gaten oppnas.

### Varfor detta spelar roll for mognadsaxeln

P1 -> P21 har varit outvarderat eftersom vi bara hade ATAC. Nu finns H3K4me1 for **P1SC, P6SC,
P21cSC och P21uSC** - och litteraturen sager att klass 2 stangs mellan P1 och **P6**, inte P1
och P21. P6-ledet ar det som gor axeln matbar.

En forsta orienterande matning (signalviktad tackning vid vara mm10-koordinater, normaliserad
mot filens medianpeak) pekar i vantad riktning:

| stadium | klass 1 (n=6) | klass 2 (Eh5, Eh7) | kvot k2/k1 |
|---|---|---|---|
| P1SC | 2,625 | 3,257 | 1,241 |
| P6SC | 1,192 | 1,370 | 1,150 |
| P21cSC | 0,801 | 0,506 | 0,631 |
| P21uSC | 1,406 | 1,082 | 0,770 |

Eh7 enskilt: 3,53 (P1SC) -> 0,62 (P6SC) -> 0,30 (P21cSC).

**Detta ar inte ett resultat.** Det ar en forhandsblick som visar att datan racker for att
stalla fragan. Tva invandningar ar redan synliga: klass 1 sjunker ocksa (en global nedgang,
darfor ar kvoten det intressanta maattet, inte nivan), och spridningen mellan replikat ar stor
- P6SC-replikaten ger 0,454 mot 2,286 for klass 2, en femfaldig skillnad pa n=2 utan IDR.
Siffrorna ovan far darfor inte citeras, och ingen troskel har satts utifran dem. Mognadsaxeln
forregistreras separat, med nollfordelning och de kontrollarmar regel 2 kraver.

---

## 2026-11-23: Granskning av Flotoswitch — vad som holl, vad som inte gar att visa

Genomgang av systerprojektet `~/Skrivbord/Flotoswitch` (14 500 rader kod, 741 rader docs, 3
commits, allt daterat 2026-11-23). Mappen och repot ar skrivskyddade for oss och ar oforandrade.
Notering: arbetstradet dar hade 30 ocommittade andringar innan vi borjade - lasning kan inte ha
orsakat dem, men osparat arbete finns.

### Det som holl, verifierat sjalvstandigt

**1. ATOH1 CUT&RUN skiljer klass 1 fran klass 2 i mus.** Detta ar granskningens viktigaste fynd.
Egen matning pa `GSM4519392/93_E17HC_ATOH1_CutnRun`, hogsta overlappande `signalValue` per
element, bada replikaten:

| element | klass | rep 1 | rep 2 |
|---|---|---|---|
| Eh1 | 1 | 35,7 | 50,6 |
| Eh2 | 1 | 25,2 | 42,0 |
| Eh3 | 1 | 57,6 | 77,3 |
| Eh4 (3 delar) | 1 | **0,0** | **0,0** |
| Eh5 | 2 | 0,0 | 0,0 |
| Eh6 | - | 0,0 | 0,0 |
| Eh7 | 2 | 0,0 | 0,0 |

Hittills har klass 1/2-etiketten i `data/enhancers.json` varit **overford fran zebrafisk** - det
star uttryckligen i filens `_provenance`. Nu finns fysiskt uppmatt ATOH1-bindning i mus som
stodjer uppdelningen: klass 1 Eh1-Eh3 ar ATOH1-bundna, klass 2 Eh5/Eh7 ar det inte.

**Och en rattelse:** `Eh4` ar markt klass 1 hos oss men binder inte ATOH1 alls. Klass 1 ar
alltsa inte en homogen grupp i mus, och tre av vara sex klass 1-element ar Eh4-delar. Varje
analys som anvander "klass 1" som kontrastgrupp hade varit halvt sammansatt av element som inte
hor dit. Flotoswitch rapporterar hogre absoluttal (55,9 / 47,6 / 127,3) an vi far, formodligen
annan aggregering an max - men nollorna ar exakta i bada matningarna och monstret ar identiskt.

**2. Normaliseringsfallan.** Flotoswitch varnar att per-fonster-normalisering blaser upp Eh5 i
tysta P21cSC-fonster, och har en separat `measure_genome_normalized_signal()` for det. Vi provade
bada satten pa samma data:

| element | per fonster, log2(P1SC/P21cSC) | genomnormaliserat |
|---|---|---|
| Eh5 | **-1,00** (stiger 2x) | **+1,93** (faller 3,8x) |
| Eh7 | +0,15 | +3,03 |

**Motsatt tecken pa projektets centrala pastaende.** Orsaken: hela Atoh1-lokuset tystas 6,8x fran
P1SC till P21cSC (fonstermedel 0,234 -> 0,090 -> 0,034), och per-fonster-normalisering dividerar
bort precis det.

Vart `measured.py::population_signal` normaliserar per fonster. Det ar **ratt for celltypsaxeln**
- P1SC och P1HC delar lokusets nivaa, sa fonstermedlet ar ren djupskillnad - och **fel for
mognadsaxeln**. Funktionen andras inte, eftersom redan rapporterade celltypsresultat vilar pa
den; mognadsaxeln far en egen vag. Se `docs/mognadsaxel_prereg.md` avsnitt 3.

Siffrorna i foregaende anteckning (orienterande H3K4me1-tackning) anvande en tredje variant,
skalning mot filens medianpeak. De ar darmed inte jamforbara med nagon av raderna ovan och far
inte citeras.

**3. Replikatkonkordans i H3K4me1-facit**, egen matning, chr6+chr18, 1 kb-bins, bins kallade i
bada replikaten: P1SC 0,629 · P1HC 0,658 · P6SC 0,560 · P21cSC 0,563 · **P21uSC 0,407**.
Detta ar reproducerbarhetstaket och det ar det som satter troskeln i forregistreringen, inte en
gissning. P21uSC ar svagast i hela materialet.

**4. `ENST00001118702` ("TBX2-208")** - kontrollerad mot Ensembl REST, akta (se foregaende
anteckning).

### Det som inte gar att visa, och darfor inte hamtas

**Forregistreringarna och resultaten ligger i samma commit** (`d004f64`; repot har tre commits,
alla samma dag). Regel 4 vilar helt pa att git-tidsstampeln visar att troskeln sattes fore
berakningen. Den bevisningen finns inte. Det betyder inte att nagon troskel flyttades - bara att
det inte gar att visa att den inte gjordes, och en siffra utan den bevisningen ar inte starkare
an ett efterhandsnarrativ.

Darfor hamtas inga matt, inga slutsatser och inga trosklar. Konkret galler det aven de
pastaenden som ser mest anvandbara ut: `SmallCNN v2/v3`-resultaten, Test E1/E2/E3-siffrorna,
`Lfng RE1-RE3`-koordinaterna (PNAS 2025, artikeln har vi inte - koordinater vi inte kan spara
till primarkalla anvands inte), Dataset S4D:s 82,5 % (ska lasas ur vart eget `sd04.xlsx` innan
den citeras), samt samtliga PMID-, FDA- och ClinicalTrials-uppgifter, varav flera ligger efter
var kunskapsgrans och ingen ar kontrollerad har.

Inte heller: tranade `SmallCNN v2/v3`-vikter (12 kanaler, annan arkitektur - inte jamforbara med
vara matt), AP3-artefakter (MPRA-bibliotek, AAV-plasmider; regel 1, stage-gaten ar inte oppnad),
eller human scRNA (AP2).

### Noterat utan att hamtas

Tva av Flotoswitchs egna utfall ar varda att komma ihag for att de pekar mot vara begransningar,
inte mot vara styrkor: deras Test C1/C2 ger `FAIL` for att `SmallCNN` inte slar AG2 pa AUROC
over oselegerade rutor vid Atoh1/Pou4f3 (vi matte aldrig oselegerade rutor), och deras Test A1
ger `FAIL` pa replikatkonkordans i ATAC-facit. Bada ror svagheter vi redan listat i
`sjalvgranskning.md`. De ar namnda hos oss som andrahandsuppgift, inte som resultat.

---

## 2026-11-23: Dataset S4D:s 82,5 % verifierad ur primarkallan

Systerprojektet citerade "82,5 % (5 124 / 6 208) av klass 2-lika toppar tappar tillganglighet
mellan P1 och P6". Siffran lastes nu ur var egen kopia av artikeln
(`data/raw/pnas2024/pnas.202418098.pdf`, huvudtexten):

> "revealed 6,208 Class 2-like peaks associated with 1,143 early HC [genes] ... 82.5 % of
> Class 2-like peaks (5,124) lost accessibility in SCs (log2FC < -0.5) from P1 to P6"

**Akta, och korrekt citerad.** Tva preciseringar: matningen galler **ATAC-tillganglighet**, inte
H3K4me1, och artikelns text sager 1 143 gener medan `sd04.xlsx` ark "Dataset S4D" har 1 142
datarader. Var egen H3K4me1-matning ger 64,3 % over 2 593 toppar pa chr6/chr18 - samma riktning,
lagre magnitud, annat marke.

Aven hamtat: `data/raw/ucsc_mm10/ncbiRefSeqCurated.txt.gz` (sha256 i MANIFEST.json) for TSS till
S4D-generna och for TSS-avstand i den matchade bakgrunden. Enskilda API-anrop per gen gar inte
for 1 142 gener; tabellen ar samma kalla och samma spar som `fetch_regions.py` anvander.

---

## 2026-11-23: GSE150010 har ingen P6 SC ATAC - en lucka i den publicerade dokumentationen

PNAS 2024 anger i metoderna (SI Appendix, "Differentially accessible peaks near HC genes") att
klass 2-lika toppar bestamdes med DiffBind pa "previously published HC and SC chromatin
accessibility data(15)", och Fig. 6:s legend sager "Class 2 peaks are selectively accessible in
P1 SCs versus P1 HCs and **P6 SCs**". Ref 15/39 ar GSE150010.

**Vi gick igenom samtliga prover i GSE150010:** 81 stycken via GEO `targ=gsm`, och dess tre
delserier GSE150000 (48), GSE150001 (7), GSE150002 (26) - 48+7+26 = 81, alltsa komplett tackning.
P6SC finns **enbart** som `H3K4me1_CutnRun` och `H3K4me3_CutnRun`. **Ingen P6 SC ATAC-seq
existerar i studien.**

Antingen anvande forfattarna H3K4me1 vid P6 som tillganglighetsmatt utan att skriva det, eller
data som aldrig deponerades. Det gar inte att avgora harifran, och det gar inte att losa med
berakning: aven SRA saknar lasningarna, eftersom provet inte finns.

Dessutom: GEO deponerade **bara `.narrowPeak`** for samtliga prover (inga BAM, inga bigWig), sa
DiffBind gar inte att kora om. Ett forsok att emulera med `signalValue`-kvoter gav 22 000-28 000
toppar nastan oberoende av troskel, mot artikelns 6 208 - orsaken ar att en topp som inte ar
*anropad* i P1HC far vardet 0 i stallet for sin faktiska tackning. **Toppanrop kan inte emulera
lasningsbaserad differentialanalys.**

Lokalt finns varken bowtie2, bwa, hisat2, macs2, samtools, bedtools eller sra-toolkit.

**Konsekvens for projektet:** artikelns 82,5 %-matning kan inte reproduceras av nagon utifran det
publika materialet. Var mognadsmatning gors pa H3K4me1, det enda marke som finns vid P6, och far
darfor inte jamforas med 82,5 % som om de matte samma sak. Se
`docs/klass2_genomtackande_resultat.md`.

### Rattelse till del 1

Del 1 beskrev klass 1 som "harcellsenhancers som aldrig var SC-aktiva". Det galler
ATOH1-**bindning** (Eh1-Eh3 binder, Eh5/Eh7 inte alls), men **inte tillganglighet**: i P1-ATAC ar
Eh1 och Eh3 oppna i bade SC (11-23) och HC (7-14). Artikelns Fig. 6-legend bekraftar detta -
klass 1 definieras av att stanga vid P6, inte av HC-selektivitet. Felet andrar inte del 1:s
utfall, eftersom klass 1 inte anvandes som kontrastgrupp dar, men resonemanget var fel.

---

## 2026-11-23: GSE224563 loser accessibility-axeln; H3K27ac efter P1 finns inte

Systematisk GEO-sokning efter den data syntesen konstaterade saknas. Se
`docs/externa_data_mognadsaxeln.md` for full inventering och verifierade filstorlekar.

**Fyndet:** GSE224563 (Nguyen et al., *PNAS* 2023, PMID 37549271, mm10) har sorterade
stodjeceller vid **P1, P8 och P21** med CUTAC H3K4me2 (tillganglighet), H3K4me1, H3K27me3 och
WGBS - tva replikat per ruta, allt som **bigWig**. Plus scMultiome ATAC vid P1, P8, **P70
wildtype och P70 dovad**.

Tre hinder faller samtidigt: (1) tillganglighet vid mogna aldrar i sorterade stodjeceller, som
GSE150010 saknar helt; (2) H3K4me1 vid samma tre aldrar fran **annat labb och annat protokoll**,
alltsa en oberoende replikering av vart negativa resultat med riktningen forutsagd i forvag;
(3) bigWig i stallet for toppanrop, vilket loser pseudocount-problemet som gjorde
DiffBind-emuleringen omojlig. `pyBigWig 0.3.30` finns redan i `.venv`.

**H3K27ac efter P1 finns inte.** Samtliga mus-serier i GEO med H3K27ac och koklea genomgangna pa
provniva: sorterad stodjecell med H3K27ac finns enbart vid P1. Det enda vuxna H3K27ac ar hel
koklea i ett replikat (GSE303887), dar hårceller, stodjeceller, *stria vascularis* och neuron
blandas. Tvastegshypotesen i syntesens avsnitt 5 gar darfor inte att prova direkt - men CUTAC
mater tillganglighet, det andra ledet i samma hypotes.

**Notering om artikeln:** Nguyen et al. skriver sjalva att forlusten av transdifferentieringsformaga
tidigare kopplats *"in part"* till H3K4me1-dekommissionering, och lagger fram DNA-metylering som
det som ersatter H3K27me3-repression. Faltet har alltsa sjalvt flyttat sig bort fran H3K4me1 som
hela forklaringen. Vart negativa resultat ligger i linje med den rorelsen.

### Metodnotering: 403 ar inte "filen saknas"

NCBI:s FTP-spegel svarade `403` pa slumpmassigt olika filer vid varje forsok. Forst sag det ut som
att flera prover saknade filer. Vid omkorning flyttade felen sig - ren hastighetsbegransning - och
GEO:s egen nedladdningssida (`/geo/download/?acc=GSM...`) bekraftade samtliga 14 filer. Samma sorts
falska negativ som regel 12 finns for, och katalogslistning via FTP fungerade inte heller som
kontroll. **Anvand GEO:s nedladdningssida, inte FTP-HEAD, for att avgora om en fil finns.**

---

## 2026-11-24: H3K4me1-resultatet replikerade INTE i GSE224563

Forregistrering `a982bb0` med **riktningen forutsagd i forvag**. Utfall: P1 (positiv kontroll)
PASS, R1/R2/R3 FAIL. Se `docs/replikering_h3k4me1_resultat.md`.

Vid det forregistrerade primarmattet P8 ar skillnaden **-0,041** mot originalets **-0,262** -
tecknet stammer, storleken ar en sjattedel, och p = 0,011 nar inte gransen 0,01.

**Den positiva kontrollen passerar**, och det ar det som gor utfallet skarpt. Klass 2-lika
toppar, definierade ur GSE150010:s ATAC, ar H3K4me1-anrikade i P1SC mot P1HC i GSE224563 med
median +0,669. De tva labben sorterar jamforbara celler och SC-selektivitet overfors mellan
marken. Det ar inte ett tekniskt misslyckande - det ar mognadsaxeln som inte replikerar.

**Atgard, enligt forregistreringen:** klass 2-mangden far inte anvandas som om den forutsade
dekommissionering. Vad som ar provat och haller ar dess celltypsselektivitet (P1 i bada dataset,
plus SOX2-anrikning 35,3 % mot 26,3 %). Vad som inte haller ar kopplingen till mognad. Mangden
ar darmed anvandbar som en SC-selektiv, SOX-anrikad regionmangd - inget mer. scATAC-sparet ska
inte koras med den som mognadsprediktor.

### En rad jag inte lyfte fram

Vid P21 ar skillnaden -0,291 (p = 0,001), nastan exakt originalets -0,262. Det ar INTE en
replikering: P8 var forregistrerat som primarmatt, och aldersmonstret ar omvant mellan
dataseten (GSE150010 stark vid P6 och borta vid P21c; GSE224563 borta vid P8 och stark vid P21).
Med fyra aldersjamforelser over tva dataset ar en slumpmassig likhet i storlek inget fynd.
Noterat har sa att det inte kan plockas upp senare som om det vore ett.

---

## 2026-11-24: multiome-grinden faller - fragmentfilerna hamtas inte

De fyra multiome-h5 (199 MB) hamtades fore fragmentfilerna (5 GB) som en avsiktlig grind. 4/4
sha256 OK. Grinden faller. Se `docs/externa_data_mognadsaxeln.md` avsnitt 8.

**Orsak:** multiome-proven ar hel koklea, inte sorterad sensorisk epitel. Vid P8 ar **51,9 % av
cellerna Mpz+** (Schwannceller). Vid P70 finns **inga harceller alls** (Pou4f3 och Atoh1 i 0,0 %
av cellerna), och hela provet ar 396 respektive 754 celler varav 41-48 % icke-sensorisk epitel.

Mitt forsta kriterium (">= 3x anrikning mot ovriga celler") gav ratt svar av fel skal: vid P70wt
annoterades alla sex kluster som stodjecell, vilket gor en kvot mot ovriga meningslos. Kontrollen
mot absoluta markornivaer bekraftade nejet men bytte orsak - fran "ingen anrikning" till "fel
vavnadssammansattning och for fa celler".

**Rattelse:** jag skrev i gar att P70-dovad ar "OtoSwitch:s faktiska malcell ... och den finns
matt". Det var for optimistiskt, skrivet efter provlistan och artikelns sammanfattning men fore
matning i filerna. Datan finns men bar inte fragan.

**Notering om Hes5:** fran 0,3 % vid P70 far INTE dras slutsatsen att Sox2+-cellerna inte ar
stodjeceller. Hes5 ar ett Notch-mal i neonatala stodjeceller och sjunker med mognaden - precis den
sortens markorfelslut som regel 13 och klustringen redan straffat oss for.

**Avgransning:** forfattarna identifierade uppenbarligen stodjeceller i dessa prover. Att vi inte
kan det sager i forsta hand nagot om var panel och vart cellantal.

---

## 2026-11-24: H3K27ac vid P1 bekraftar klass 1/2-uppdelningen - andra oberoende market

Vid specificeringen av det saknade experimentet behovde jag ett forvantat utfall for
celltypskontrollen, och citerade forst systerprojektets siffror. Enligt beslutet 2026-11-23 far
deras matt inte anvandas, sa talen matees om ur primardata (GSE150010, genomnormaliserad H3K27ac,
bada replikaten, vara mm10-koordinater):

| element | klass | P1SC | P1HC | log2(SC/HC) |
|---|---|---|---|---|
| Eh5 | 2 | 1,541 | 0,122 | **+3,55** |
| Eh7 | 2 | 1,331 | 0,066 | **+4,14** |
| Eh1 | 1 | 0,308 | 5,383 | **-4,09** |
| Eh3 | 1 | 0,000 | 4,565 | **-8,84** |

**Klass 2 ar kraftigt SC-specifik i aktiv enhancer-markering, klass 1 kraftigt HC-specifik** -
over 12 log2-enheters spann. Tillsammans med ATOH1 CUT&RUN (Eh1-Eh3 bundna, Eh5/Eh7 noll) ger
**tva oberoende marken samma uppdelning**. Det ar projektets bast belagda biologiska fynd.

**Och en notering om jamforbarhet:** Flotoswitch anger +5,69 / +6,02 for Eh5/Eh7 och -2,46 /
-6,41 for Eh1/Eh3. Tecken och monster stammer exakt; magnituderna skiljer ~2 log2-enheter
genomgaende. Sannolikt en annan normalisering. Att tva matningar pa samma rader kan vara
konsistenta i riktning men inte i niva ar ett konkret argument for att alltid ange
normaliseringen explicit.

---

## 2026-11-24: kriterierna K0-K4 som kod; tva buggar hittade av testerna

`src/otoswitch/criteria.py` (rena funktioner), `tests/test_criteria.py` (32 tester mot
for hand raknade svar), `scripts/run_experiment_criteria.py` (korning + utvarderingsbarhet).
Se `docs/experiment_som_saknas.md` avsnitt 10.

**K0 ar korbar i dag** och kord: median log2(P1SC/P1HC) = +0,4878 over 4 567 toppar, med
Eh5 +3,46, Eh7 +3,95, Eh1 -4,01, Eh3 -8,84. Inom 0,2 log2-enheter fran den oberoende
matningen samma dag - tva implementationer som mots inom den toleransen.

### Bugg 1: permutationstestet degenererar pa bimodal data

`permutation_p` pa tva skarpt separerade konstanta fordelningar gav **p = 0,47 trots en
skillnad pa 5,0**. Orsak: slas de ihop hamnar medianen av varje slumpad halva vid gransen
mellan modera och hoppar mellan dem. K1 och K2 anvander darfor bootstrap-CI. Varning i
docstringen, och ett test laser fast degenerationen sa att den inte tystas bort.

**Paverkar INTE tidigare resultat.** Kontrollerat: klass 2-analysens log2(P1SC/P6SC)-
fordelning har 89,5 % unika varden, vanligaste vardet i 5,8 % av fallen, jamna kvantiler.
Kontinuerlig, inte bimodal. De rapporterade p-vardena star.

### Bugg 2: "NO-GO" for ett experiment som aldrig gjorts

`verdict()` behandlade ett **saknat** kriterium som ett **fallet**, sa en korning med bara
K0 rapporterade "NO-GO (K1 faller)". Det hade kunnat lasas som ett vetenskapligt utfall.

Fixat med uttrycklig precedens: K0 faller -> EJ TOLKBART; K1 faller -> NO-GO; saknas nagot
obligatoriskt -> EJ UTVARDERAT. De tva forsta galler aven nar senare kriterier inte kordes.
Regressionstest tillagt.

Buggen fanns bara i rapporteringen, inte i matningen. **Ett kriterium som inte kunnat koras
ar inte ett negativt resultat** - och koden far inte kunna pasta nagot annat.

---

## 2026-11-24: kodgranskning gav sex fynd; ett forregistrerat utfall andrades

Full redovisning: `docs/granskning_20261124.md`. Sex bekraftade fynd i `src/otoswitch/` och
`scripts/`, alla atgardade, samtliga mognadsanalyser omraknade.

**Replikeringens utfall gick fran EJ REPLIKERAT till DELVIS REPLIKERAT.** R1 kravde p < 0,01
och lag pa 0,011 - strax over. Med rattad kod ligger den pa 0,0030. Troskarna i `a982bb0` ar
oforandrade; tva buggar i implementationen ar rattade.

Slutsatsen blev mer precis, inte mer gynnsam: **riktningen replikerar (-0,048, samma tecken som
originalets -0,248), storleken inte** (2,7x under R2-fonstret [0,131; 0,524]). R2 och R3 faller
fortfarande.

Att vara tydlig om granserna: jag andrade kod, inte trosklar, och en av buggarna innebar att
koden inte ens implementerade det villkor som stod i forregistreringen. Men utfallet rorde sig
over en troskel, och det ska lasas med den vetskapen. Gammal kod: `9875559`. Ny: HEAD.

### De tva som betydde nagot

**1. `maturity._profile` matte inte hela regionen.** `(end - start) // bin_size` ignorerade allt
efter sista hela binen - i snitt 10,9 % av varje klass 2-lik topp, som mest 49,7 %. Eh5 (1096 bp)
mattes som 1000 bp. Regioner smalare an bin_size gav dessutom tom profil och darmed NaN, vilket
far kriterier att FAIL och ser ut som ett negativt vetenskapligt utfall i stallet for ett datafel.

**2. Reproducerbarhetsvillkoret var asymmetriskt.** "Anropad i bada P1SC-replikaten" var
implementerat som "anropad i replikat 1 och overlappande nagot i replikat 2". Mangden berodde pa
filordningen: 81 980 mot 92 441 reproducerbara toppar. Nu `consensus_reproducible()`, symmetrisk
av konstruktion.

### Ovriga

NaN gav ogiltig JSON i rapporterna (nu `null`); runnern dubblerade profilkoden och gav darfor
andra svar an modulen; multiome-grindens kvot blev NaN vid ett enda kluster och lastes tyst som
ett nej.

### Vad omraknade siffror gav

Klass 2: 4 567 -> 4 378 toppar, M1 -0,262 -> -0,248, SOX2 35,3/26,3 % -> 37,6/28,9 %. **Alla
slutsatser oforandrade** (NO-GO). Del 1 oforandrat. Regel 12-kontrollen oforandrad (Eh5 76,0:e
och Eh7 90,0:e percentilen, bada under 95). Celltypsaxeln helt oberord - den gar genom
`measured.py`, dar 524288/128 = 4096 gar jamnt upp.

### Rattelse av min egen formulering fran i gar

Jag beskrev avvikelsen mellan runnern och den fristaende matningen (Eh5 +3,455 mot +3,55) som
"en binningsdetalj" och "en rimlig konsistenskontroll". Det var fel. Det var tva implementationer
av samma sak, varav den ena buggig. Efter rattningen ger bada +3,551. **Tva olika svar pa samma
fraga ar inte en konsistenskontroll - det ar ett fel som inte undersoktes.**

Testsviten: 31 -> 85 tester.

---

## 2026-11-24: AGENTS.md ar en symlink till CLAUDE.md, inte en kopia

En otrackad `AGENTS.md` dok upp i repot, byte-identisk med `CLAUDE.md` - sannolikt speglad av
nagot verktyg. Tre alternativ, och valet handlar om vad som hander nar filerna glider ifran
varandra.

| alternativ | risk |
|---|---|
| gitignorera | Filen blir oversionerad och kan sta kvar med gamla regler nar CLAUDE.md andras. Ett verktyg som laser AGENTS.md foljer da **inaktuella projektregler**, tyst. |
| committa som kopia | Tva filer med samma innehall som maste halls i synk for hand. Glidning ar inte en risk utan en tidsfraga. |
| **symlink** | Ingen glidning ar mojlig. Bada filnamnen fungerar, en enda sanningskalla. |

**Valt: symlink**, relativ, `AGENTS.md -> CLAUDE.md`. Git lagrar den som mode 120000.

Skalet att det ar det *sakraste* och inte bara det snyggaste: projektets regler styr varje
analys i repot. En andra kopia av dem som tystnar och blir gammal ar precis den sorts fel som ar
svar att upptacka - ingen larmklocka ringer nar ett verktyg foljer fel regelfil. Skulle
symlinken daremot inte fungera nagonstans (Windows-checkout, verktyg som inte foljer lankar)
misslyckas den **synligt** i stallet for att tyst ge foraldrade regler. Hogt fel ar battre an
tyst fel.

Kontrollerat fore bytet: ingen kod, inget CI-steg och ingen konfiguration laser nagon av
filerna (grep over *.py, *.yml, *.toml), och CI kor pa ubuntu-latest dar symlinkar fungerar.

---

## 2026-11-24: toppanropen forklarar bara 16 % av magnitudfallet - gissningen var mestadels fel

Forregistrering `5ef6bdf`, resultat `docs/representationstest_resultat.md`.

Projektet har sagt att replikeringens magnitudfall (-0,248 mot -0,048) "troligast" var en
artefakt av GSE150010:s toppanrop. Det var en gissning. Nu matt, helt inom GSE224563 sa att
labb, protokoll och aldrar ar konstanta och bara representationen varierar:

| arm | skillnad |
|---|---|
| A kontinuerlig bigWig-tackning | **-0,0481** |
| B samma data, troskladd sa att genomandelen matchar GSE150010:s toppteckning | **-0,0796** |
| GSE150010 (narrowPeak) som referens | -0,248 |

Trosklingen forstorar 1,65x. For att na -0,248 hade den behovt forstora 5,2x. **Representationen
star for 16 % av gapet; resten ligger i labb, protokoll eller P6 mot P8.** Utfall:
DELFORKLARING (P1 och R1 PASS, R2 FAIL).

**Arm A gav -0,0481 - exakt replikeringens varde.** Samma data genom en annan kodvag, samma svar
till fyra decimaler. Det var testets referenspunkt och det som gjorde resultatet avgorbart.

### Varfor referenspunkten var avgorande

Fyra konfigurationer gav fyra svar: arm A spann fran **+0,091 till -0,098**, arm B fran +0,011
till -0,271, och andelen av gapet fran -51 % till 115 %. Vid n i hundratal ar en medianskillnad
pa 0,05 inte skattbar - CI:erna overlappade genomgaende.

Bara den fulla genomtackande korningen reproducerade arm A:s referensvarde. **Utan ett
forspecificerat tal att traffa hade vilken som helst av de fyra kunnat valjas och motiveras i
efterhand.** Det ar det konkreta skalet att en analys ska ha en inbyggd kontroll mot ett kant
varde, inte bara forregistrerade trosklar.

### En avvikelse jag gjorde och tog tillbaka

Tva av korningarna begransades till chr6+chr18 - infort under felsokning for att matcha var
trosklarna kalibrerats, men det stod INTE i forregistreringen och kapade n fran 4 378 till 463.
Rattat genom att kalibrera trosklarna genomtackande i stallet; malfraktionerna (4,79 % / 4,06 %)
ar de lasta.

---

## 2026-11-24: Flotoswitch v0.5.0 - kodflodet gar OtoSwitch -> Flotoswitch

Full granskning: `docs/granskning_flotoswitch_v050.md`. Mappen och repot oforandrade; enbart
lasningar.

**Fyndet som andrar allt annat:** Flotoswitch v0.5.0:s `src/otoswitch/criteria.py` innehaller
identifierare jag myntade i DETTA projekt i dag - `K0_celltypskontroll`, `K1_tappar_h3k27ac`,
`K2_specifik_mot_bakgrund`, `failure_scenario` (7 forekomster i bada), `consensus_reproducible`,
samma `REQUIRED`-tupel, plus var NaN-rattning och var kalibermatchning. Var fil skapades **10:08**
(`07e0f10`), deras **18:02** (`9ad6b8c`) - atta timmar senare. Deras README anger att de laser
`../OtoSwitch`.

Att samma person kopierar sitt eget arbete mellan sina egna repon ar legitimt. Den epistemiska
konsekvensen ar inte forhandlingsbar: **Flotoswitchs fas 5 kan inte vara oberoende bekraftelse av
nagot i OtoSwitch.** Deras analyser anvander vara kriterier och vara trosklar.

**Och jag var nara att rakna den som det.** Under granskningen beskrev jag forst deras fas 5-FAIL
pa metylering som "oberoende konvergens" med vara H3K4me1-resultat. Det var fel - det ar var egen
metod pa ett annat marke. Precis den cirkularitet regel 2 finns for.

### Vad som ar vart att ta: pekaren till metyleringsaxeln

Verifierat mot GEO, inte mot deras pastaende. GSE224563 har, som bigWig i mm10:

- **WGBS** vid P1_HC, P1_SC, **P6_SC**, P21_SC och **P6_SC_DAPT** (10 filer)
- **H3K27me3** CUT&Tag vid P1_HC, P1_SC, P8_SC, P21_SC (8 filer)

**DNA-metylering finns vid P6** - exakt den alder litteraturen pekar pa, och det marke Nguyen et
al. utpekar som mekanismen. Plus en Notch-inhiberad perturbation.

### Rattelse av ett faktafel i var egen syntes

`mognadsaxel_syntes.md` sa "mognadsaxeln kan alltsa bara matas i H3K4me1". Det ar fel. Det som
inte finns vid P6 ar **tillganglighet och acetylering**; metylering och H3K27me3 finns.

Varre: **var egen inventering motsager pastaendet.** `externa_data_mognadsaxeln.md` har raden
`| WGBS (metylering) | ✓✓ | – (P6 ✓✓) | ✓✓ |`. Vi noterade att datan fanns och skrev sedan en
slutsats som bortsag fran det. Eget fel, men det var genomgangen av deras fas 5 som avslojade det.

### Metodlardom

**Kodateranvandning mellan egna projekt gor dem beroende, och beroendet ar osynligt i
resultatfilerna.** Ingen av deras JSON-rapporter anger att kriterierna kommer harifran. Hade jag
inte kant igen mina egna identifierarnamn hade jag raknat deras fas 5 som oberoende.

Argument for att varje resultatfil ska bara harkomst for sin **metod**, inte bara for sin data -
pa samma satt som var CI redan kraver `git_commit` och `genome_build`.

---

## 2026-11-24: metyleringsaxeln provad mot EXTERNA DMR-anrop - klass 2 ar utarmade

Forregistrering `f53153c`, resultat `docs/dmr_anrikning_resultat.md`.

Granskningen av Flotoswitch avslojade att metylering finns vid P6. I stallet for ett fjarde
kontinuerligt signaltest - och i stallet for att lita pa deras fas 5, som bygger pa var egen kod -
anvandes **forfattarnas egna DMR-anrop**, deponerade i GSE224563: en extern regionmangd beraknad
av dem, med deras metoder, pa deras data.

| DMR-mangd | klass 2 | bakgrund | anrikning | p |
|---|---|---|---|---|
| **de novo SC-specific** | 0,55 % | 1,14 % | **0,48x** | 0,999 |
| de novo HC-specific | 0,82 % | 1,76 % | 0,47x | 1,000 |
| de novo common | 4,77 % | 5,59 % | 0,85x | 0,958 |
| pre-established | 1,60 % | 1,17 % | **1,37x** | 0,057 |

**E1 faller.** Klass 2-lika toppar ar inte anrikade i de novo SC-specifika DMR:er - de ar
utarmade. Matchningen holl (ATAC-median 1,2550 mot 1,2128), och eftersom bakgrunden ocksa ar
ATAC-oppna toppar ar den generella hypometyleringen av oppet kromatin kontrollerad.

**E2 passerade men betyder ingenting**: bada varden ar utarmningar (0,48 mot 0,47), sa
"SC mer an HC" ar sant pa tredje decimalen av tva nastan identiska negativa tal. Femte exemplet
i projektet pa att ett kriterium kan passera av fel skal.

`pre-established` ar enda mangden med anrikning (1,37x) men p = 0,057 mot forregistrerade 0,01 -
inget resultat, noterat for att det ar det enda som pekar at annat hall.

**Lagesbild:** fyra tester, tre marken, tva dataset, och nu en extern regiondefinition. Premissens
prediktion har inte fatt stod i nagot av dem. Det ar inte samma sak som att premissen ar fel, men
det ar fyra oberoende forsok att finna stodet dar det borde finnas.

### Hazard: omkastade etiketter i GSE224563:s DAPT-prover

GSM7026040 har titel `..._TDT_GFP_WGBS_rep1` men filnamn `..._TDT-cSC-...`; GSM7026042 har det
omvanda. GSM7026044 har titeln `P6_SC_DAPT...` men `developmental stage: P0`, plus explant-kultur
och Lfng-creERT2/Atoh1-GFP mot P6_SC:s in vivo NuTRAP. **Ingen DAPT-kontrast ar saker fran det
publika materialet**, och den kontrast som skulle varit renast (GFP+ mot GFP- i samma explant) ar
just den med omkastade etiketter. Skulle ha inverterat hela analysen om den anvants.

---

## 2026-11-25: modellen skiljer oppet fran stangt vid AUROC 0,96

Forregistrering `330b4d6`, resultat `docs/bakgrundstest_resultat.md`.

Plan B tranades enbart pa toppar och hade aldrig utvarderats pa en stangd region. Pastaendet
rho = 0,4255 handlade darmed om relativ signal BLAND toppar. For projektets mal - en syntetisk
enhancer - kravs ett orakel som kan bedoma en KONSTRUERAD sekvens, och en rangordnare av kanda
toppar duger inte.

6 391 oppna mot 6 391 stangda 1 kb-fonster pa chr6/chr18. Stangt = ingen overlapp med nagon topp
i nagon av 30 matningsfiler (164 466 sammanslagna intervall).

| arm | AUROC | 95 %-CI |
|---|---|---|
| **modellen** | **0,9594** | [0,9562; 0,9627] |
| GC-halt | 0,7910 | [0,7837; 0,7984] |
| permuterad | 0,4957 | - |

**B1, B2, B3 passerar.** Modellen generaliserar till en regionklass den aldrig tranats pa. Forsta
klart positiva forregistrerade utfallet pa tva dagar - och det galler verktyget, inte premissen.

### Tva saker som inte ska overtolkas

**Slumpmassigt genom ar ett latt negativ.** GC-halt ensam nar 0,79, vilket visar att negativen
skiljer sig i bassammansattning. Den svara uppgiften for design - att skilja en sekvens som SER UT
som en enhancer fran en som fungerar - testas inte och kraver MPRA.

**B3 gav +0,5736 mot referensens 0,4255.** Det ar INTE en forbattring utan en delvis lattare
regionmangd (konsensustoppar pa chr6/chr18 centrerade till 1 kb). Kriteriet var satt som ett
intervall 0,25-0,65 just for att fanga bade sankning och orimlig hojning. Talet som galler ar
fortfarande 0,4255 pa referensmangden.

Stanger en lucka i `sjalvgranskning.md` (ny punkt 10).

---

## 2026-11-25: modellens SC-selektivitet ar SOX-driven - designregeln haller

Forregistrering `fa292ec` med tillagg `f293f60`, resultat `docs/motivberoende_resultat.md`.

| mangd | n | d_sox | d_rand | skillnad | 95 %-CI |
|---|---|---|---|---|---|
| **A klass 2-lika** | 2 018 | 0,2587 | 0,0073 | **+0,2572** | [+0,2247; +0,2892] |
| B matchad bakgrund | 1 322 | 0,0636 | 0,0036 | +0,0679 | - |

Att forstora SOX2-stallen sanker log2(P1SC/P1HC) med 0,26; att forstora lika manga baser nagon
annanstans sanker med 0,007. Effekten ar **3,8x storre i klass 2-lika toppar** an i matchade
icke-klass-2. Dinukleotidblandning sanker 1,97 - golvet fungerar, modellen laser ordning.

**S1', S2', S3' passerar.** Tredje positiva utfallet i rad pa verktygssidan:
(1) slar AG2 med +0,198, (2) AUROC 0,9594 oppet mot stangt, (3) SOX-beroende regel.

Det var den tredje som saknades for att design ska vara forsvarbar. En kandidat som ar bra av
okant skal kan man inte forbattra, felsoka eller forsvara.

### Originaldesignen var inte utvarderingsbar

Forsta korningen gav NO-GO, ogiltigt: SOX2-traffar per element var 1, 0, 0, 1. Klass 2-toppar har
0,64 traffar i snitt och 46,2 % har minst en, sa fyra element var for lite. Tillagget bytte
ANALYSENHET till ~2 000 toppar med parad design. Inga trosklar andrade. Bada ligger i git i
ordning.

Sjatte gangen ett forregistrerat kriterium matt fel sak - forsta gangen orsaken var for lite data
per enhet snarare an fel jamforelse.

### En observation vard att komma ihag

Eh7 har **noll** SOX2-traffar men behaller +2,586 i selektivitet. Dess selektivitet kommer alltsa
fran nagot annat an SOX2 MA0143.5 - forenligt med att artikelns topprankade motiv ar **Sox3**, och
att SOX-familjen delar karnmotivet CCWTTGT. En familjeomfattande ablation vore starkare.

Modellen ger ocksa Eh5/Eh7 positiv och Eh1/Eh3 negativ selektivitet - samma polaritet som var
H3K27ac-matning och som ATOH1 CUT&RUN. Tre oberoende matt pa samma uppdelning.

## 2026-11-25: CNS-kanalen fungerar men kan inte intyga tystnad - AP3 oppnas inte

Forregistrering `2b4901f`, resultat `docs/hjarnkanal_resultat.md`. Sexkanalsmodell tranad pa
531 985 fonster (430 607 train), 975 238 parametrar, GPU, basta val-forlust 0,25516 vid epok 8.

**C1 PASS:** hjarnkanalen ger rho = +0,5111 [0,5026; 0,5188] mot naiv 0,2371, GC 0,1814,
permutation 0,0030. Icke-overlappande intervall.

**C2 PASS:** celltypsaxeln oforandrad, rho = +0,4311 [0,3931; 0,4744] pa exakt de 1 809 fonster
referensen anvande (0,4255). Sex utgangar kostade ingenting.

**C3 FAIL:** Eh5 och Eh7 mater **exakt noll** i P0-hjarna men predikteras pa **65,8:e och
75,9:e percentilen**.

### Regel 12-kontroll: inte en troskelartefakt

Modellen KAN predicera lagt (14,5 % av testfonstren far exakt 0) och separerar verkligt
(median 0,0754 for uppmatt stangda mot 0,8749 for oppna - **11,6x**). Men bara 30,5 % av de
uppmatt stangda hamnar under p25, och Eh5/Eh7 ligger over MEDIANEN. Aven ett krav pa "under
medianen" hade fallit.

**Trolig orsak:** Eh5/Eh7 ar starka, oppna, SOX-rika element. Modellen har lart sig att sadant
ser ut som en enhancer, och enhancer-lik sekvens ger utslag i VARJE vavnadskanal. Att Eh1 far
hogst varde av alla fyra och faktiskt ar det enda med uppmatt hjarnsignal visar att kanalen inte
ar blind - men den kan inte saga nej.

**Det ar precis det fellaget som gor AP3 oforsvarbart.** En designad enhancer ar maximalt
enhancer-lik. En screening som inte kan saga nej ar ingen screening.

### Foljd

**AP3 oppnas inte.** Stage-gaten star, nu av ett matt skal i stallet for ett formellt.

Nasta steg enligt forregistreringen: negativ vavnad som delar epitelial kontext med koklean.
ENCODE P0 forebrain ar hel vavnad dominerad av neuroner och glia - en modell som ska lara sig
"inte aktiv i CNS men aktiv i stodjecell" riskerar att i stallet lara sig skilja hjarna fran
epitel.

Sexkanalsmodellen kan anda ersatta fyrkanalsmodellen: den kostar inget i celltypsaxeln och
rangordnar CNS-risk, aven om den inte kan intyga tystnad.

## 2026-11-25: styrka forutsager promiskuitet - forregistreringens nasta steg var fel atgard

Diagnos efter C3-felet, fore nasta forregistrering. `docs/exklusivitet_prereg.md` avsnitt 1.

C3-forregistreringen angav nasta steg som "negativ vavnad som delar epitelial kontext med
koklean". **Den diagnosen holl inte vid kontroll.** Uppmatt data pa chr6/chr18:

| P1SC-styrka | n | andel med hjarna = 0 |
|---|---|---|
| p50-p75 | 7 545 | 85,1 % |
| p90-p95 | 2 467 | 53,6 % |
| p95-p99 | 1 966 | **32,3 %** |
| p99-p100 | 490 | **21,0 %** |

**Ju starkare kokleara topp, desto mer sannolikt oppen ocksa i hjarnan.** Bland de starkaste 5 %
ar bara 30,1 % hjarnstangda.

Modellen underanpassar alltsa inte - den har lart sig ett verkligt samband. Att den ger Eh5/Eh7
hoga hjarnvarden ar den regeln tillampad, och Eh5/Eh7 (percentil 99,4 och 99,6, hjarna = 0)
tillhor undantaget pa 21 %.

**Mer negativ vavnad av samma slag fixar inte det.** Problemet ar inte att hjarnan ar ett daligt
negativ, utan att vavnadsexklusivitet ar det sallsynta fallet bland starka enhancers.

### Tva foljder

**For designen:** en sekvens optimerad for hog SC-aktivitet kommer att likna den starka
majoriteten, som oftast ar promiskuos. "Hog aktivitet + CNS-tystnad" ar darmed inte bara svart
att verifiera - det kan vara intrinsiskt sallsynt, uppnatt av ~21-30 % av de starkaste naturliga
kokleara enhancers. Designmalet maste optimera MOT promiskuitet, inte bara FOR aktivitet.

**For nasta test:** fragan ar omformulerad. Inte "kan modellen saga nej" utan "gar
vavnadsexklusivitet att forutsaga ur sekvens, med styrkan bortkontrollerad". Forregistrerat i
`docs/exklusivitet_prereg.md` med P1SC-styrka som obligatorisk jamforelsearm - det ar den regel
som faller C3, och slar sekvensen inte den har vi inget nytt.

## 2026-11-25: vavnadsexklusivitet GAR att forutsaga ur sekvens - AP3:s sakerhetsarm ar byggbar

Forregistrering `afa5d9f`, resultat `docs/exklusivitet_resultat.md`.

| arm | AUROC | informationsinnehall |
|---|---|---|
| **sekvens** | **0,8614** [0,8482; 0,8747] | **0,3614** |
| GC-halt | 0,2168 [0,1993; 0,2340] | 0,2832 |
| P1SC-styrka | 0,3807 [0,3553; 0,4039] | 0,1193 |
| permuterad | 0,5008 | 0,0008 |

GC och styrka ligger UNDER 0,5 - bada forutsager promiskuitet. Darfor jamfors
informationsinnehall, avstand fran 0,5. Sekvensens undre CI (0,8482) overstiger GC:s OVRE
informationsgrans (0,8007) och styrkans (0,6447) - haller aven strangt.

**E1, E2, E3 passerar.** Klassificeraren hittar Eh5 pa 89,7:e och Eh7 pa 98,3:e percentilen -
precis de element regressionsmodellen missade i C3. Precision 0,659 vid 50 % kanslighet mot
basandel 0,292, alltsa 2,3x lyft.

**AP3:s sakerhetsarm ar darmed byggbar i princip** - inte genom att be regressionsmodellen saga
nej, utan genom en egen exklusivitetsklassificerare. Det var fragan som blockerade.

### Den invandning som vager tyngst

**GC-halt ensam ger informationsinnehall 0,2832 av sekvensens 0,3614.** En stor del av signalen
ar kompositionell: "exklusiv" ar till betydande del "inte GC-rik, inte CpG-oliknande".

Foljden for design ar konkret: en optimerare som far poang for exklusivitet kan na dit genom att
sanka GC-halten, utan att sekvensen blir CNS-tyst i en cell. **Modellen kan rankas mot, men den
kan luras.** En designpipeline maste darfor hålla GC fix (eller matcha naturliga klass
2-enhancers) och krava att poangen stiger INOM den begransningen.

### Traningen var instabil, resultatet robust

Basta epok ar 2. Valideringsforlusten svanger 0,56-1,29 medan traningsforlusten faller monotont -
overanpassning pa 20 610 fonster. Men ett rokprov med EN epok gav AUROC 0,8707 mot den fulla
korningens 0,8614, sa signalen lars nastan omedelbart och slutsatsen vilar inte pa ett lyckligt
checkpointval.

## 2026-11-25: GC-invandningen provad - exklusivitetssignalen ar mer an bassammansattning

Forregistrering `47199c7`, resultat `docs/gc_kontroll_resultat.md`.

Jag rapporterade GC-beroendet som den tyngsta invandningen mot exklusivitetsresultatet. I stallet
for att lata det sta som ett forbehall provades det.

| mangd | sekvens-AUROC | GC-AUROC |
|---|---|---|
| omatchad (2 637) | 0,8614 | 0,2168 |
| **GC-matchad (680 par)** | **0,7723** [0,7462; 0,7972] | **0,4993** |

**G1, G2, G3 passerar.** Matchningen kontrollerades i stallet for att forutsattas: median-GC
0,4495 i bada klasserna, storsta parskillnad 0,004, och GC:s egen AUROC blev 0,4993 - i praktiken
slantsingling.

GC forklarar **0,089** av de 0,8614, inte huvuddelen. Och Eh5/Eh7 ligger kvar pa 85,0:e och
96,7:e percentilen bland 500-tals toppar med nara identisk GC-halt - klassificeraren hittar dem
alltsa inte pa deras komposition.

**Slutsatsen att AP3:s sakerhetsarm ar byggbar star, och star starkare** eftersom dess uttalade
svaghet nu ar provad.

Kravet pa GC-matchad jamforelse i designpipelinen kvarstar, men som en motiverad
forsiktighetsatgard i stallet for en raddning.

**Nasta naturliga steg:** vi vet att nagot utover GC finns, inte vad. En motivanalys av vad som
skiljer exklusiva fran promiskuosa starka enhancers ar oprovad.

## 2026-11-30: exklusivitet ar distal och CpG-fattig - signalen ar forklarlig

Forregistrering `9b15e63`, resultat `docs/exklusivitet_motiv_resultat.md`. 679 GC-matchade par.

| matt | exklusiva | promiskuosa | skillnad | p | utfall |
|---|---|---|---|---|---|
| SOX2-traffar (median) | 0,0000 | 0,0000 | +0,0000 | 1,0000 | FAIL |
| **CpG obs/forv** | **0,2111** | **0,3472** | **-0,1352** | **0,0010** | PASS |
| **log10 TSS-avstand** | **4,4681** | **3,2279** | **+0,6807** | **0,0010** | PASS |

**2 av 3 -> signalen ar forklarlig.** Promiskuosa starka enhancers ligger i median **1,7 kb**
fran en TSS, exklusiva **29 kb**. Och de promiskuosa ar CpG-rikare vid samma GC-halt, alltsa
CpG-oliknande. Det som gor en stark kokleara region oppen ocksa i hjarnan ar att den ar en
promotor, inte en vavnadsspecifik enhancer.

### M1 foll pa fel statistik, inte pa fel hypotes

Medianen ar 0 i bada klasserna eftersom halften av regionerna saknar SOX2-traff. Regel
12-kontroll med statistik som tal nollorna:

- medel-traffar 0,649 mot 0,489
- andel med >= 1 traff 48,6 % mot 37,8 %
- parat teckentest pa 390 oavgjorda par: exklusiv hade mer i 237 (60,8 %), **p < 0,0001**

**SOX2 AR anrikat i exklusiva.** Men forregistreringen angav ett mediantest, och det foll. Att i
efterhand byta statistik och kalla kriteriet godkant vore precis det regel 4 finns for att
hindra - utfallet star pa 2 av 3. Diagnosen rapporteras separat, for att skriva "SOX2 skiljer
inte klasserna" vore sakligt fel.

Sjunde gangen ett forregistrerat kriterium matt fel sak, och forsta gangen felet var valet av
TESTSTATISTIK snarare an av jamforelse, region eller enhet.

### Designregeln ar nu tvadelad och belagd

| egenskap | regel | belagd |
|---|---|---|
| SC-selektivitet | SOX-grammatik | dSOX +0,2572, 3,8x over bakgrund |
| CNS-exklusivitet | distal, CpG-fattig | 29 kb mot 1,7 kb; CpG 0,21 mot 0,35 |

Och de ar INTE oberoende - SOX2 ar anrikat i bada, vilket gor designproblemet lattare an M1:s
misslyckandescenario forutsatte. Konkret: en kandidat ska bara SOX-grammatik OCH se distal och
CpG-fattig ut. Att maximera SOX utan att halla CpG nere riskerar en promotorliknande sekvens -
alltsa precis den promiskuosa klassen.

## 2026-11-30: poangsattning av 300 bp-kandidater - fast neutral flank, last for AP3

Forregistrering `c78f196`, resultat `docs/inbaddning_resultat.md`.

**Fallan:** regel 11 anger kandidatlangd 200-350 bp, modellen tranades pa 1 000 bp, och
`one_hot` fyller resten med all-noll - samma kodning som N. En 300 bp-kandidat poangsatts alltsa
som "300 bp sekvens foljt av 700 N". Eh5 faller fran +3,448 till +0,348.

**Utfall**, 400 toppar pa chr6/chr18, centrala 300 bp mot egen fullangdspoang (median +0,961):

| strategi | Spearman | medianpoang |
|---|---|---|
| nollutfyllnad | 0,7347 | **+0,116** |
| blandad flank | 0,7424 | +0,686 |
| upprepning | 0,7621 | +1,103 |
| **fast neutral flank** | **0,8219** | **+1,078** |

I1, I2, I3 passerar. **Vald strategi: fast neutral flank** (chr19, stangd i samtliga tolv
matningar), last for all AP3-poangsattning.

### I1 passerade med 0,0012 - och det andrade tolkningen

Nollutfyllnadens CI slutar pa 0,7786, fast neutrals borjar pa 0,7798. Formellt
icke-overlappande, i praktiken pa gransen.

Det tvingade en arligare formulering: nollutfyllnad bevarar RANGORDNINGEN forvanansvart val
(0,7347). Vad den forstor ar STORLEKEN - median +0,116 mot +0,961. Fallan var verklig men inte av
det skal jag trodde. **Hade jag bara matt korrelation och inte medianpoang hade jag dragit fel
slutsats i bada riktningarna.**

### Praktisk regel som foljer

Magnituden komprimeras aven med basta strategin: Eh5 ger +1,855 mot fullangdens +3,448.

1. Fast neutral flank, samma for varje kandidat
2. Kandidater rangordnas MOT VARANDRA, aldrig mot genomiska fullangdsvarden
3. Trosklar satts pa kandidatfordelningen, inte pa lanade genomiska tal

Punkt 2 och 3 ar den forvaxling som annars hade gett falsk trygghet: en kandidat som ser svag ut
mot Eh5:s +3,448 kan vara likvardig.

## 2026-11-30: P21uSC ar UTRICULUS, inte ett andra moget kokleart stadium

Upptackt vid kontroll infor AP3:s designspecifikation, efter att ha anvants hela projektet utan
verifiering. GEO:s `Sample_source_name`, bade ATAC och histoner:

| population | organ | alder | celltyp |
|---|---|---|---|
| P1SC | Cochlea | P1 | stodjeceller (Lfng-GFP) |
| P1HC | Cochlea | P1 | harceller |
| P21cSC | **Cochlea** | P21 | stodjeceller | <- "c" = cochlea
| P21uSC | **UTRICULUS** | P21 | stodjeceller | <- "u" = utricle, INTE "untreated"

Jag har genomgaende beskrivit armen P21cSC-mot-P21uSC som "tva mogna stadier". Det ar fel - det
ar tva ORGAN vid samma alder.

### Paverkar det nagot resultat? Nej - och armen var battre an jag trodde

Armen anvands som ortogonal kontroll i `maturity_axis_part1`, `klass2_genomtackande`,
`external_validation` och `eval_planb`, overallt med samma syfte: en kontrast som INTE ska
korrelera med huvudsignalen. Som koklea-mot-utriculus ar den en **vavnadskontrast**, vilket ar
ett starkare sadant negativ an tva redundanta aldrar skulle vara. Kontrollen gjorde sitt jobb;
beskrivningen var osaklig.

Rattat i `config.py` (med `TISSUE`-karta), `docs/mognadsaxel_prereg.md` och
`docs/mognadsaxel_resultat.md`. Utfall oforandrade.

### Och det ar en tillgang for AP3

Modellens fjarde kanal ar alltsa **utrikular stodjecell** - ett icke-kokleart sensoriskt organ.
Regel 11 kraver kokleaspecificitet, och utriculus ar ett VASENTLIGT narmare negativ an hel
framhjarna: samma celltyp, samma markor (Lfng-GFP), samma alder, annat organ.

Designspecifikationen kan darfor fa en off-target-arm jag inte visste att vi hade. Hade jag
skrivit specifikationen utan den har kontrollen hade den bade innehallit ett sakfel och missat en
tillgang.

**Lardom:** en forkortning i ett filnamn ar inte en verifierad etikett. Samma klass av fel som
regel 7 finns for (mm10 mot mm39) - och den har levde i projektet i atta dagar.

## 2026-11-30 - Peakmangdens sha256 i tre dokument ar foraldrad

Vid skrivandet av `docs/designspec_prereg.md` kontrollerade jag hashen for
`data/processed/klass2_lika_toppar.bed` i stallet for att kopiera den fran ett tidigare
dokument. Den stammer inte.

| kalla | sha256 | n toppar |
|---|---|---|
| `replikering_h3k4me1_resultat.md`, `dmr_anrikning_prereg.md`, `experiment_som_saknas.md` | `d2d0036444b77568...` | 4 567 |
| **filen pa disk, matt 2026-11-30** | **`d2c845d1c06112f5...`** | **4 378** |

Forklaringen finns i resultat-JSON:erna: `replikering_h3k4me1_20261124-002627.json` anger
`d2d00364...`, och omkorningen samma dag, `replikering_h3k4me1_20261124-104338.json`, anger
`d2c845d1...`. Filen genererades om mellan korningarna och krympte fran 4 567 till 4 378
toppar. Samtliga senare JSON:er (`representationstest`, `dmr_anrikning`) anvander den nya.

Dokumenten beskriver korningar som faktiskt anvande den version de citerar. De rattas darfor
**inte** i efterhand - det vore att skriva om vad som mattes. Men varje nytt dokument maste
ange den verifierade nuvarande hashen, och `designspec_prereg.md` avsnitt 2.1 forklarar
skillnaden pa plats.

**Lardom:** en hash kopierad fran ett tidigare dokument ar ingen kontroll av filen, bara en
kopia av en tidigare kontroll. Filen hade bytt innehall utan att nagon citering foljde med.
Samma klass av fel som P21uSC-etiketten: ett varde som sag verifierat ut for att det stod
nedskrivet.

## 2026-11-30 - Referenskorningen: ett kriterium om, ett negativt fynd avvisat

`scripts/designref.py` korde referensfordelningen for AP3:s designfilter. Tre beslut foll ut.

**1. D2 skrivs om till D2' (tillagg i `designspec_prereg.md` avsnitt 8).** Kriteriets troskel
var 25:e percentilen av de naturliga karnornas dSOX. Den percentilen ar 0,000, liksom medianen
och p75: bara 24,0 % av 300 bp-karnorna har ett SOX2-sate alls. Samma nollinflation som fallde
M1. D2' kraver minst ett sate och dSOX over den BETINGADE medianen (+0,876). Andringen ar gjord
innan nagon kandidat existerar - referenskorningen poangsatter enbart naturliga enhancers - och
det ar skillnaden mot att flytta en malstolpe.

**2. GFI1-nollan ar verklig och far sta.** Saten finns i 0,7 % av karnorna vid 80 % av maxpoang
och 2,4 % vid 65 %. Kontrollerat over fem trosklar enligt regel 12. Motivet som
sjalvavstangningen vilar pa finns alltsa nastan inte i de enhancers vi efterliknar. Det ar ett
negativt fynd om projektets centrala mekanism, och det ar det slutgiltiga skalet att D7 inte
grindar: det finns ingen naturlig jamforelsefordelning att satta en troskel mot.

**3. Ett blockerande fynd var en fellasning - och jag hade nastan tagit det.**
`rho(300 bp-karna, fullangd)` for exklusivitetspoangen blev 0,55. Oraklets motsvarande krav var
0,70. Rakt last: D3 oanvandbar, CNS-screening omojlig, AP3 stoppat. Den DIREKTA matningen
(`scripts/a3_vid_300bp.py`) ger AUROC **0,7827** [0,7665; 0,7997] vid 300 bp mot 0,8614 i
fullangd, med GC-kontroll 0,2922 och permutation 0,5010. Klassificeraren fungerar.

Skillnaden ar omradesrestriktion: klass 2-mangden ar selekterad pa styrka, och en korrelation
inom en avsmalnad fordelning sjunker aven nar signalen ar oforandrad. **Jag rattade mig sjalv pa
exakt det felet en gang tidigare i projektet** (anvandbarhetsregeln som krade stigande
konkordans i topp-bins) och var nara att gora om det, nu med ett negativt utfall som hade
stoppat AP3.

**Lardom:** regel 12 galler aven nar proxyn ar negativ. Ett lagt vardes pa ett ombudsmatt far
inte doma ut ett verktyg nar den direkta matningen finns, ar billig och svarar pa fragan.

## 2026-11-30 - AP3-korningen: GO pa papperet, nej i sak

Generatorn korde den lasta budgeten en gang. 173 av 400 kandidater godkanda, D6 passerar med
0 av 800 kontrollsekvenser godkanda. Det forregistrerade utfallet ar GO.

**Listan ska inte till vatlabb.** Kandidaterna bar 5 SOX2-saten i median, max 13. Ingen naturlig
klass 2-karna bar fler an 3. Tretton saten ar 91 av 300 baser ren konsensus - en motivstapel,
inte en enhancer. D2' kravde SOX-beroende, inte ett kopietal inom naturligt intervall, och en
girig sokning hittar forstas att fler kopior ger mer.

**Kontrollen andrade min forsta slutsats.** Jag misstankte att dSOX var ett artefaktmatt: fem
saten ablerar 35 bp, ett ablerar 7. motivberoende.py hade redan ratt kontroll - delta-slump med
lika manga baser utanfor satena - och jag hade utelamnat den. Kord i efterhand:

| | dSOX | delta-slump | kvot |
|---|---|---|---|
| kandidater | +4,674 | +1,147 | **4,1x** |
| naturliga | +0,896 | +0,216 | **4,2x** |

Per sate ar kandidaterna naturlika. Misstanken holl inte, och kritiken blev skarpare i stallet
for svagare: problemet ar kopietalet, inte matningen.

**D8 stoppade extrapolation i poang men inte i sekvens.** A1 ligger pa taket +5,062 for samtliga
400 med fyra decimalers precision (sd 0,0004). Taket gjorde sitt jobb som filter, men som
styrning var straffvikten for svag (186 av 400 over taket under sokning), och A1 forlorade all
sarskiljande formaga. Rangordningen vilar nu pa en A3-marginal som spanner 0,05.

Nya kriterier kravs, och ingetdera far laggas till i denna korning: D9 motivkopietal inom
naturligt intervall, D10 hard projektion i stallet for straff. Budgeten var last till en
korning, och nya trosklar kraver ny forregistrering.

**Lardom, nionde gangen ett forregistrerat kriterium matt fel sak - men pa en ny niva:** ett tak
pa UTFALLET hindrar inte en modell fran att nas via en vag ingen biologi tar. Att begransa
poangen ar inte samma sak som att begransa sekvensen.

## 2026-11-30 - AP3 korning 2: motivstapeln borta, men allt ligger pa granserna

290 av 400 godkanda, D6 passerar (1 av 800 kontrollsekvenser). SOX-kopietal 3 i median mot
forra korningens 5 (max 13). Delta-slump-kontrollen: kvoten dSOX/delta-slump ar 3,65x for
kandidater och 4,16x for naturliga - beroendet ar naturlikt, inte uppblast. Topplistan ar 50
oberoende sekvenser (parvis identitet 0,2533).

**Invandningen som star kvar:** varje bindande villkor ar mattat. A1 ligger pa taket (sd
0,0074), kopietalet pa taket (3 av 3 tillatna i 229 av 290). Naturliga karnor har 0 saten i
median och 1 % har tva eller fler - kandidaterna ligger vid 99,9:e percentilen av naturligt
kopietal. Formellt innanfor holjet, i dess yttersta horn. D9c och D4 ar INTE mattade, sa
mattnaden uppstar dar malfunktionen har nagot att vinna, inte overallt.

**Och taket pa tre ar inte nodvandigt:** kandidater med ETT sate klarar D2' i 100 % av fallen,
med dSOX +1,778 mot troskeln +0,868. Bland de godkanda finns 6 med ett sate och 55 med tva. Ett
stratifierat urval over kopietal skulle ge vatlabbet en dos-responsserie. Det urvalet gors INTE
nu: rangordningen var forregistrerad pa exklusivitetsmarginalen, och att byta urvalsregel efter
att ha sett utfallet ar vad regel 4 finns for att hindra. Det kraver egen forregistrering.

## 2026-11-30 - Referensen las: trosklarna lag i en gitignorerad fil

Samtliga trosklar i D1-D9 lases ur `data/processed/designref.json`. Den filen ar
**gitignorerad** (`data/processed/*`) och varje korning av `designref.py` skriver over den.
En andring i hur ett arm-matt beraknas, en annan peakmangd eller ett annat fro gav darmed nya
trosklar - och `generera.py` laste dem utan att nagot stoppade den.

Det ar inte ett hypotetiskt problem. Under dagen flyttade sig den betingade dSOX-medianen fran
+0,876 till +0,797 enbart for att en slumpgenerator bytte tillstand, och motivtackningen och
upprepningsmattet lades till i efterhand. Varje sadan andring skrev over trosklarna tyst. Att
korningarna anda blev korrekta berodde pa att jag kontrollerade manuellt varje gang - inte pa
att nagot hindrade felet.

**reference_lock.json** i repo-roten ar nu committat och innehaller innehallshashen over
referensens `reference`-trad, de 18 grindande talen (bada referenserna), samt peakmangdens,
flankens och bada modellernas sha256. `reflock.verify()` jamfor **utan tolerans** och avbryter
med namnet pa den troskel som flyttat sig. `generera.py` kor det innan nagot annat;
`designref.py` kontrollerar och kraver `--update-lock` for att skriva om laset, sa att en
avsedd andring syns i en diff.

Tolerans ar noll med avsikt: trosklarna beraknas med samma fro och samma kod, sa de ska vara
bitidentiska. En tolerans hade dolt precis den drift laset finns for att fanga.

**Vakten ar provad genom att utlosa den, inte genom att den var tyst.** 16 test kraver att
verify() AVBRYTER vid flyttad troskel (aven 1e-9), bytt peakmangd, bytt modell, bytt flank,
andrat antal ablationsdragningar, saknad eller tillkommen troskel och saknat las. Dessutom
provat i den riktiga pipelinen: med D1-golvet manipulerat +0,5 vagrar `generera.py` starta och
namner bade talet och atgarden. Referensen aterstalldes darefter och hashen kontrollerades mot
en sparad sha256.

**Lardom:** det som ett resultat vilar pa ska vara last och kontrollerbart, inte underforstatt.
Att jag kontrollerade manuellt varje gang ar inte en kontroll - det ar ett beroende av att jag
inte glommer.

## 2026-11-30 - D8:s utfall ar brus for 39 % av kandidaterna

U3 i urvalsforregistreringen krävde att varje rad raknas om fran sekvensen. Den foll - och
fangade nagot helt annat an den var skriven for.

**Modellen ar deterministisk per enhet och batchindelning, men inte oberoende av batchen.**
Samma anrop tva ganger ger bitidentiskt svar; cuda mot cpu ger 3,9e-3 i A1, och batch 512 mot
batch 8 ger 7,2e-4. Over sex konfigurationer (cuda/cpu x batch 8/64/256/512) ar A1:s spridning
median 3,0e-3, p95 6,6e-3, max 1,1e-2. cuDNN valjer algoritm och reduktionsordning efter
tensorns form.

**Och D8:s marginal ar mindre an det.** Taket ar +5,062261; kandidaternas marginal till det ar
median 4,97e-3 och minst 1,19e-5. **114 av 290 (39,3 %) har mindre marginal till taket an sin
egen numeriska spridning.** For dem avgors D8 av vilken enhet och batchstorlek som rakade
poangsatta dem. Det ar inte ett utfall.

Orsaken ar strukturell: malfunktionen pressar A1 mot taket, sa varje kandidat hamnar i gransens
omedelbara narhet - och da maste matprecisionen vara mycket finare an marginalen.

**Andra fyndet: dSOX ar inte en egenskap hos kandidaten.** Ablationsutfyllnaderna dras ur en
delad slumpstrom i listans ordning, sa en kandidat som ar nummer 7 av 400 far andra utfyllnader
an som nummer 7 av 30. Avvikelsen blev 0,88. Samma klass av fel som jag fixade tidigare samma
dag genom att medelvardesbilda fem dragningar - medelvardet gjorde talet stabilare men inte
oberoende av ordningen, och det andra kontrollerade jag inte.

Jag sanker INTE D8:s tak och justerar INTE U3:s tolerans. Bagge hade gjort listan leveransbar pa
papperet.

**Lardom, och den galler regel 13:** ett kriterium behover tva saker, inte ett - ett konkret
misslyckandescenario OCH en marginal som ar storre an matprecisionen. D8 mater ratt sak, i ratt
riktning, med ett biologiskt motiverat tak, och anda var 39 % av utfallen brus. Regel 13 tackte
det forsta men inte det andra, och jag kontrollerade aldrig det andra forran ett
valideringskriterium tvingade mig.

U3 var skriven for att fanga "ett fel mellan korningen och filen" och var forvantad att passera.
Det ar argumentet for att skriva valideringskriterier aven nar man ar saker pa utfallet.

## 2026-11-30 - Urvalet leveransbart, U3 omojligt, min forutsagelse fel

**Korning 3 under D11: 311 godkanda, 21 obestamda, 0 av 800 kontrollsekvenser godkanda.**
Kandidaternas marginal till A1-taket ar nu 1,35x delta i median mot korning 2:s 0,34x.

**Min forutsagelse var fel i riktning.** Jag skrev i forregistreringen att antalet godkanda
skulle falla kraftigt, eftersom 80 % av korning 2:s kandidater lag inom delta fran taket.
Antalet STEG, fran 290 till 311. Jag resonerade som om de gamla kandidaterna skulle omprovas
under den nya regeln - men en ny sokning kordes, och eftersom det harda villkoret nu ar taket
minus delta flyttade sokningen sig innanfor gransen i stallet for att fastna i brusbandet. Det
var avsikten med andringen, men forutsagelsen stod i git fore korningen och var fel.

**U3 var ett omojligt krav, inte ett hart.** Toleransen 1e-5 ar 0,0007x delta for A1 - alltsa
reproducerbarhet tusen ganger finare an modellens egen numeriska precision. Tva korningar foll
pa det. Samma defekt som D8: en troskel satt utan att jamforas med matprecisionen. Tionde
gangen i projektet ett forregistrerat kriterium mater fel sak.

U3' ersatter med tolerans delta. Uppmjukningen efter ett misslyckande ar en berattigad
invandning och U3:s misslyckande star kvar i protokollet. Forsvaret: delta mattes pa naturliga
karnor och lastes i reference_lock.json FORE korningen, U3:s 1e-5 skrevs innan delta var matt,
och U3' kraver fortfarande reproducerbarhet till hardvarans grans plus exakthet for allt
sekvensbaserat. dSOX ligger pa 0,98x delta.

**U3 fangade en verklig bugg innan den mjukades upp.** Forsta omrakningen gav dSOX-avvikelse
1,164 - urval.py sadde ablationen ur den GAMLA delade strommen medan generera.py sar ur
sekvensens hash. Kontrollen jamforde tva definitioner av samma matt. Efter rattelsen 3,71e-3.
Det ar precis vad U3 fanns for, och inget annat kriterium hade hittat det.

**Tva processfel av mig, bada noterade:** jag startade korningen tva ganger (18:12:25 och
18:13:15) sa de konkurrerade om GPU och CPU i en timme, och jag kunde inte uppskatta aterstaende
tid eftersom stdout var buffrad. Harefter: pgrep-kontroll fore start, och python -u vid
filloggning.

**Kvarstaende invandning som inte ar lost:** kandidaterna ligger PA det nya harda villkoret
(marginal som minst exakt delta, 86,2 % inom 2 delta). D11 flyttade vaggen och sokningen
flyttade till den nya vaggen. En robustare regel vore 2 delta, vilket kraver ny forregistrering
och ny korning.

## 2026-11-30 - 2 delta: korning 3:s lista ersatts, och varfor den maste det

**Korning 4 under D11' (2 delta, delta over 4 378 karnor): 285 godkanda, 29 obestamda, D6
passerar. Urvalet LEVERERBART med 8/10/12 over kopietal 1/2/3.**

Det strangare kravet kostade 26 kandidater av 311 - inte halften, och inte det No-Go jag
flaggade. Och det gav nagot tillbaka: stratum 1 vaxte fran 3 till 8 godkanda, eftersom ett lagre
A1-tak gor kriterierna lattare att na med ett enda SOX-sate. Dos-responsseriens svagaste ande
blev dess storsta forbattring.

**Korning 3:s lista ersatts, och skalet ar inte kosmetiskt.** Matt mot det korrekta delta
(2,190e-2, over 4 378 karnor) hade dess kandidater marginal 0,91x i median och 0,67x som minst -
alltsa INNE i brusbandet, trots att de passerade D8. Utfallet var inte fel beraknat; det var
ratt beraknat mot ett fel tal.

Det enda som fangade det var att jag matte delta:s urvalsberoende INNAN jag hojde marginalen i
stallet for efter. Hade jag bara satt 2 x delta(400) hade dSOX-marginalen blivit 7,56e-3 mot en
faktisk spridning pa 1,16e-2 - fortfarande inne i bruset, i den arm dar underskattningen var
storst (3,05x).

**Kvarstaende, och det ar en principfraga:** 94,4 % av kandidaterna ligger inom 3 delta.
Sokningen gar alltid till gransen, var den an satts - det ar vad en optimerare gor. Att hoja
till 3 eller 4 delta flyttar bara vaggen igen och kostar A1 varje gang utan att gora marginalen
mer motiverad. Stopppunkten ar inte "sa langt bort som mojligt" utan en marginal som ar motiverad
av en matning, och det ar 2 delta nu: delta ar maxet over hela naturliga karnmangden och faktorn
2 motsvarar maxstatistikens egen urvalsspridning. Ytterligare iterationer vore siffror utan nya
skal.

**Lardom:** nar ett resultat vilar pa en uppmatt storhet ska den storhetens EGEN
skattningsosakerhet matas, inte antas liten. delta var ett max, och ett max vaxer med
urvalsstorleken - det ar elementart, och jag anvande det anda i tre korningar innan jag
kontrollerade det.

## 2026-11-30 - Toppankringen flaterar: R1 foll, punkt 6 ar matt

Punkt 6 i sjalvgranskningen, oppen sedan 22 november, ar nu matt. Invandningen holl, och mer an
jag trodde.

| arm | modell | naiv | parad skillnad |
|---|---|---|---|
| toppankrad, n = 37 204 | +0,4048 | +0,3164 | +0,0884 [+0,0803; +0,0963] |
| slumpad med signal, n = 4 185 | +0,2991 | +0,2530 | +0,0461 [+0,0219; +0,0706] |
| slumpad, allt, n = 20 000 | +0,0641 | +0,0441 | +0,0200 [+0,0092; +0,0310] |

**En fjardedel av korrelationen forsvinner (+0,1057) utanfor toppankrade fonster, och marginalen
mot naiv halveras.** R1 - icke-overlappande marginal-CI - FOLL.

**R1 star kvar som misslyckat.** Den parade bootstrappen utesluter noll i alla tre armarna, sa
modellen ar inte bara en oppenhetsdetektor - men marginal-CI var det test som forregistrerades,
och att byta till parad bootstrap i efterhand och kalla kriteriet godkant vore precis vad regel
4 finns for. Diagnosen rapporteras separat, som vid M1.

Elfte gangen ett forregistrerat kriterium valt fel matredskap, och den gang det spelar mest
roll: resultatet ar negativt, sa frestelsen att statistik-shoppa ar som storst.

**Bindande foljd:** varje rho i projektet ska rapporteras med slumpregionsarmen vid sin sida.
Formuleringen som ersatter ensamma "rho = 0,43" star i slumpregioner_resultat.md avsnitt 4.

**Tva processfel av mig, bada tysta:**

1. Pgrep-skyddet jag lade till for att forhindra dubbletter matchade sin EGEN kommandorad,
   eftersom kommandot innehöll bade "[s]lumpregioner.py" och den oskyddade sokvagen
   scripts/slumpregioner.py (i nohup-delen och i commit-meddelandet). Korningen startade aldrig,
   processen rapporterade exit 0, och det sag lyckat ut. Tjugo minuter forlorade.
2. Vantaren led av samma fel och hade vantat i evighet.

Lardom: ett skydd mot ett hogljutt fel kan orsaka ett tystare. En korning som aldrig startar ser
ut som en korning som gar bra. Monstret far forekomma i EN form i kommandot, och vantaren
anvander nu "slumpreg[i]oner" i ett kommando som inte namner skriptet nagon annanstans.

---

## 2026-12-01 – 2026-12-02: Replikatöverensstämmelse (punkt 2 i självgranskningen) — GO

Förregistrering `docs/idr_prereg.md` (`21fe3f7`), resultat `docs/idr_resultat.md` och
`results/replikat_idr_20261202-022408.json` (commit `73d229c`, `mm10`, `contains_alphagenome_output: false`).

- **2026-12-01 (commit `21fe3f7`):** Förregistrerade `V1`/`V2`, `I0–I4` och Go/No-Go-regler i
  `docs/idr_prereg.md` innan ändringar i körskriptet.
- **2026-12-02 (commit `73d229c`):** Rättade felaktig `CHROMSIZES`-sökväg (`ucsc_mm10` →
  `genome`) som orsakade `FileNotFoundError` i `I1`, utökade `--dry-run` till att kontrollera
  samtliga 11 externa indatafiler, lade till enhetstester i `tests/test_replikat_intervall.py`
  samt lade till den icke-trösklade diagnosen `i5_mogen_diagnos` (`I5_diagnos_p21`). Alla
  förregistrerade trösklar och formler i `V1`, `V2`, `I0–I4` lämnades orörda.
- **2026-12-02 (körning `results/replikat_idr_20261202-022408.json`):** `V1` (`0,5296 / 0,9481`)
  och `V2` (`0,5564 < 0,70`) föll enligt plan eftersom `idr 2.0.3` är otillämpligt på det
  kvantiserade tie-gittret i `GSM4519350` (`48,6 %` delade `signalValue`). `I0` (`+0,4084`),
  `I1` (`11,78×–26,86×` över slumpnivå), `I3a` (`T1 ρ = +0,5137`, `T2 ρ = +0,5449`) och `I3b`
  (parad skillnad `+0,6485` resp. `+0,7396`) passerade. Enligt förregistreringens avsnitt 5
  stängs självgranskningens punkt 2 med utfallet **GO (facitet är stabilt)**: nuvarande Plan B-tal
  behöver inte tränas om på grund av replikatbrus, men begränsningarna i `docs/idr_prereg.md`
  avsnitt 6 (peak-calls i stället för rådata, samt slumpregionsarmens degradering ovanpå) kvarstår.

---

## 2026-12-02: Utvärdering av moget kromatinorakel (`P21cSC`, Plan B) — NO-GO

Förregistrering `docs/mogen_orakel_prereg.md` (`fc7884d`), resultat `docs/mogen_orakel_resultat.md`
och `results/mogen_orakel_20261202-022712.json` (`mm10`, `contains_alphagenome_output: false`).

- **2026-12-02 (`fc7884d`):** Förregistrerade `M0`, `M1_HC`, `M2_NEONATAL_SEP`, `M3_UTR` och
  sekundära `M4_EXT` med parad bootstrap (`N = 2000`, `RANDOM_SEED = 20261122`) och
  konsensusnormalisering över `505 637` fönster i `mm10` före all kod och körning.
- **2026-12-02 (`e7c6c36`):** Implementerade och verifierade `scripts/eval_mogen_orakel.py`
  (`--dry-run` + syntetiska tester) samt `tests/test_mogen_orakel.py` (154/154 tester passerade).
- **2026-12-02 (`results/mogen_orakel_20261202-022712.json`):** Skarp körning gav `M0` PASS
  (`+0,4084`), `M2_NEONATAL_SEP` PASS (`+0,1799` / `+0,3125`), `M3_UTR` PASS (`+0,2141`),
  `M4_EXT` PASS (`+0,1766`), men **`M1_HC` FAIL** (`K_HC` Arm A `ρ = +0,2182 < 0,30`, Arm B
  `ρ = +0,1576`). Stage-gate-beslut: **`NO-GO`** för mogen enhancerdesign baserad enbart på
  `results/planb/model_best.pt`.

---

## 2026-12-02: Audit av AP3 v3 (`P21cSC` och sub-threshold SOX2) samt mogen SC-grammatik

Förregistrering `docs/ap3_v3_audit_prereg.md` (`4114308`), resultat `docs/ap3_v3_audit_resultat.md`
och `results/ap3_v3_audit_20261202-022735.json` (`mm10`, `contains_alphagenome_output: false`).

1. **Git-ordning och noll läckage följdes strikt:** `docs/ap3_v3_audit_prereg.md` committades i
   `4114308` före kod/tester (`0076465`), följt av en engångs-buggfix för saknad `gc_core`-kolumn
   i `sample_random_distal_controls` (`4952ee4`) före den skarpa körningen
   (`2026-12-02T01:27:35+00:00`, i `results/ap3_v3_audit_20261202-022735.json`). Inga kriterier
   eller trösklar ändrades efter körning.
2. **Konsekvens för AP3-generering:**
   - **SOX2-taket D9a (`0,80 × max`) måste kompletteras med sub-threshold-kontroll ned till
     `0,65 × max`** (eller direkt mätning av `dSOX_65`), eftersom optimeraren annars smugglar in
     degenererade `[0,65; 0,80)`-SOX2-säten som står för **`78,3 %`** av kvarvarande `A1` i
     `godkanda_285` (`A2_SOX_SMUGGLING` PASS: CMH `OR = 2,43`, `p = 2,47e-03`; Wilcoxon
     `p = 1,54e-16`).
   - **AP3 v3:s kandidater kan inte antas vara aktiva i mogna kokleära stödjeceller
     (`P21cSC`):** `100,0 %` (`30/30`) av våtlabbskandidaterna har `P21cSC < P21uSC` (`A1_P21_KOLLAPS`
     FAIL med `56,7 %` under `M_PERSIST`-median `0,1203` i `urval_30`, `66,0 %` i `godkanda_285`),
     och dessutom underpredikterar nuvarande `SmallCNN`-orakel `P21cSC` även på genuina
     `M_PERSIST`-enhancers (`0,120` vs `0,378` för `K_slump_300`). En ny modell/träning eller
     förbättrad 300 bp-representation för `P21cSC` behövs innan `P21cSC`-selektiv design kan drivas.
   - **Biologisk ledtråd för mogen kokleär stödjecellsdesign:** Naturliga `M_PERSIST`-enhancers
     (`591` fönster på `train`, bekräftade genom ökande `H3K4me1` P1→P8→P21 i Nguyen et al.
     `GSE224563`, `log2(P21SC/P1SC) = +1,026` mot `−0,642`, `p = 3,19e-52`, även om
     DMR-delkriteriet i `B2_NGUYEN_RETENTION` föll på `p = 0,0894`) har **lägre** SOX2-täthet än
     transient neonatalelement (`OR = 0,63` vid `0,65 × max`) och är i stället kraftigt anrikade
     på **`AGGTCA`** (nukleära receptorer, `OR = 2,39`, `FDR = 1,23e-05`) och **AP-1
     (`GACTCA`/`AGTCAC`)** (`B1_MOTIV_SIGNATUR` PASS).

---

## 2026-12-02: Triangulering av mogna kokleära stödjecells-TF:er (`M_PERSIST` på `train`) — `MOGEN_TF_TRIANGULERING = FAIL`

Förregistrering `docs/tf_mogen_prereg.md` (`9e2086b`), kod/tester/motivbank `38c6f6b`, resultat
`docs/tf_mogen_resultat.md` och `results/tf_mogen_20261202-143529.json` (gren `swarm/tf-mogen`,
`aee66b5`; `mm10`, `contains_alphagenome_output: false`).

1. **Strikt git-ordning, noll läckage och inga flyttade målstolpar:** `docs/tf_mogen_prereg.md`
   committades separat (`9e2086b`) före skript, tester och `data/motifs_mogen/` (`38c6f6b`) och före
   den skarpa körningen (`timestamp_utc: 2026-12-02T13:35:29+00:00`). Skikt 1 kördes enbart på
   `split == "train"` (`430 607` fönster, `0` fönster från `chr6`, `chr18`, `chr9`, `chr13`).
   `T0_SCRNA_QC` (`GSE137299`) passerade (`P1`: `n_SC=883`, `n_HC=875`, kvoter `12,6×` / `142,8×`;
   `P7`: `n_SC=81`, `n_HC=235`, kvoter `8,9×` / `249,2×`), men `T0_TSS_QC` föll på `P21SC_CUTAC`
   (`r = 0,4167 < 0,50`) och **`MOGEN_TF_TRIANGULERING` rapporteras som `FAIL`** (`0`
   `VALIDERAD_MOGEN_AKTIVATOR`, `GFI1` = `EJ_STODD`).
2. **Diagnostik av JASPAR-matriser och promotorfilter:**
   - Fyra faktorer klarar både `TF1_PWM` (300 bp `0,80` och `0,70 × max`) och `TF3_UTTRYCK` i P7-SC
     (`DELVIS` 2/3): **`ATF3`** (`MA1988.2`, `OR = 3,58`/`2,12`, `FDR = 3,67e-06`/`1,84e-04`, `37,0 %`
     P7-SC), **`RORB`** (`MA1150.2`, `OR = 2,13`/`2,17`, `34,6 %` P7-SC, `log2FC = +2,00`),
     **`NR2F2`** (`MA1111.2`, `OR = 3,32`/`2,60`, `17,3 %` P7-SC) och **`ESRRA`** (`MA0592.4`,
     `OR = 4,30`/`2,46`, `6,2 %` P7-SC), med **`RORA`** (`MA0072.2`) precis på `0,70`-gränsen i
     300 bp (`FDR = 5,52e-02`, men `1,04e-03` i 1 000 bp och `87,7 %` uttryck i P7-SC).
   - `FOS::JUN` (`MA1126.2`) och `FOSL2::JUNB` (`MA1139.2`) kodar det palindromiska CRE-motivet
     (`ATGACGTCAT`, `OR = 0,40–0,50`) i JASPAR CORE snarare än det 7 bp TRE-motiv (`TGACTCA`) som
     `ATF3` (`MA1988.2`) fångar; korta halvsätesmatriser för `AGGTCA` fångar signalen medan `15–18 bp`
     DR-dimermatriser (`THRB`, `THRA`, `NR2F1`, `RARA`) ger `0–0,2 %` träffar.
   - `TF2_PROMOTOR` (`P21SC_H3K4me1 >= P1HC_H3K4me1` och `P21SC_CUTAC >= P1HC_CUTAC`) föll för `26/27`
     faktorer (inklusive `SOX2`, `PROX1`, `SOX9`) och ska **inte** användas som hårt filter i
     framtida förregistreringar; använd i stället `P6SC_H3K4me3` (`r = 0,9731`), `P21cSC_H3K4me1`
     (`r = 0,8924`) och `P21SC_H3K4me1` (`r = 0,8590`) mot aktiv promotornivå.

---

## 2026-12-02: Inhemskt 300 bp replikatrent ensemble-orakel (`orakel_300`) och Fas 3 Stage-Gate-stopp — `NO-GO`

Förregistrering `docs/orakel_300_prereg.md` (`b1a71a1`), kod/tester `882ef32`, tränade vikter
`5d64cbb`, resultat `docs/orakel_300_resultat.md` och `results/orakel_300_eval_20261202-150245.json`
(gren `swarm/orakel-300`, `4bb48c2`; `mm10`, `contains_alphagenome_output: false`, `cuda`).

1. **Matrisbyggnad och träning utan testläckage:** Byggde `data/processed/matrix_300_repro.parquet`
   (`249 537` fönster á `300 bp`: `199 956` `train`, `25 363` `val` på `chr9`/`chr13`, `24 218` `test`
   på `chr6`/`chr18`, inklusive `40 000` äkta stängda negativ med `0 bp` överlapp mot 34 peak/bed-filer)
   och tränade 3-frö-ensemblen `SmallCNN300` (`20261122`, `20261123`, `20261124`, `874 182`
   parametrar) med replikatmaskning, online dinukleotidblandad negativ augmentering (`p = 0,15`),
   invers-prevalensbalanserad MSE och parvis kontrast-MSE.
2. **Utvärdering på `chr6`/`chr18` (`O1–O4`):**
   - **Tydligt metodlyft:** `T0_300_repro = +0,6089`; **`O2_K_UTR` PASS** (`ρ = +0,4755`, alla 4
     kontroller utesluter 0 positivt); **`O4_EXT_MOGNAD` PASS** (`ρ = +0,1733`, `+0,2516` över
     neonatal `P1SC/P1HC`); `O1` Arm A `ρ = +0,4500` (mer än dubbelt mot tidigare `+0,2182`);
     `M_PERSIST_TEST` (`n = 46`) slår `K_slump_300` (`n = 230`) med **`3,1068×`** mediankvot,
     `K_blandad_300` med `AUROC = 0,8250` (`PASS`) och `M_TRANSIENT_TEST` (`n = 44`) med
     `AUROC = 0,7347` (`PASS`). Alla tre frön har `same_sign = True`.
   - **Fällda stage-gate-kriterier:** **`O1_K_HC_REPRO` FAIL** på grund av lågt stickprov i `Arm B_300`
     (`n = 263` reproducerbara av `20 000` slumpade 300 bp-fönster, `Δnaiv = +0,0810 [−0,0798; +0,2470]`),
     och **`O3_SLUMP_OCH_PERSIST` FAIL** på `vs_K_slump_300` (`AUROC = 0,7474 < 0,85`) och
     `vs_BRAIN_open` (`AUROC = 0,6343 < 0,70`).
3. **Stage-Gate-beslut (Regel 1):** Både `tf-mogen` och `orakel-300` stannar vid **`FAIL` / `NO-GO`**
   utan efterhandsjustering av trösklar. **Ingen `ap3-v4`-generator startas på `orakel-300`**
   (se syntes i `docs/fas3_mogen_design_syntes.md`). Nästa steg kräver dels våtlabb enligt
   `docs/experiment_som_saknas.md`, dels en dedikerad 300 bp hjärnexklusivitetsklassificerare och
   starkare separering mot stängt GC-matchat DNA om `O3` ska nå `≥ 0,85 / 0,70`.

## 2026-12-02 — Oberoende kontroll av Fas 2 och Fas 3, och en rättelse i `I3b`

Kontroll av det svärmarbete som lades på `develop` (`5391436`, `4d7fd82`), gjord utan att
lita på sammanfattningen: git-tidsordning, testsvit, och huvudtalen mot rådata.

**Det som höll.** Alla fem körningar har förregistreringen committad före koden och koden
före resultatets `timestamp_utc`. `ruff` rent, `171/171` tester gröna. `CHROMSIZES`-buggen
(`ucsc_mm10` → `genome`) var min, och är lagad i `73d229c`. Stage-gate-regeln hölls: två
NO-GO (`mogen-orakel`, `orakel-300`) stoppade AP3 v4.

**Rättelse i `I3b`.** Den parade marginalen `+0,6485` / `+0,7396` beskrevs som modellens
försprång mot den naiva armen. Den är det inte. `P1HC`-only-fönstren är `49,8 %` av `T0` men
`6,5 %` / `10,2 %` av `T1` / `T2`, eftersom de till övervägande del är enreplikatsanrop
(`GSM4519350`: `419 011` toppar mot `GSM4519349`: `112 658`). Korrelationen mellan uppmätt
total signal och uppmätt kontrast vänder därför i **facitet självt**, räknat utan modellen:
`+0,4310` → `−0,2329` → `−0,2527`. Den naiva armen följer den vändningen. Kriteriet står
kvar som `PASS` — det prövades som det skrevs — men talet används inte.
`I3a` står, och starkare än rapporterat: ρ stiger trots att kontrastens spännvidd krymper
`6,9×`.

**Lärdom:** en kontrollarm är definierad av urvalsregeln lika mycket som av sin formel. När
urvalsregeln är det som prövas byter kontrollen innebörd mitt i jämförelsen. Lägg till i
regel 13:s checklista: *ändrar detta kriterium urvalet av de enheter kontrollarmen mäts på?*

**Avvikelse mellan chattsammanfattning och repo.** Sammanfattningen av `motiv-audit` återgav
`P21cSC`-kollapsen som etablerad. `docs/ap3_v3_audit_resultat.md` har den riktigt:
`A1_P21_KOLLAPS` är **FAIL**, därför att andra delkravet föll på `urval_30` (`17/30`,
`p = 0,292`). Dokumenten i repot gäller, inte referat av dem.

## 2026-12-02 — CI föll: två tester läste nedladdad data

Första röda CI-körningen i projektet (`46903873693` på `develop`, `46904412110` på `main`).
Lokalt gick 171/171. Orsaken var inte en skillnad i beroenden utan i **data**:
`test_indatafiler_innehall_och_chromsizes` och `test_dry_run_fangar_saknad_fil` byggde på
`kontrollera_indatafiler() == []`, vilket bara är sant om de elva gitignorerade indatafilerna
ligger på disk. De provade alltså om datan var nedladdad, inte om spärren fungerar.

Det är samma feltyp som punkt 13 handlar om, fast i testlagret: assertionen var formellt
riktig och mätte fel sak. Och den var osynlig här, därför att den alltid var sann på min
maskin — `ci.yml` säger uttryckligen att testerna *"ska gå att köra av vem som helst som
klonar repot"*.

**Åtgärd.** Testerna bygger nu sitt eget kompletta indataträd i `tmp_path` och patchar
`CHROMSIZES`, `MATRIX`, `MODEL` och `C.RAW` dit. Spärren prövas på kontrollerade filer:
komplett träd → `[]`, en fil borttagen → exakt den filen, `main()` ger `1` respektive `0`.
Strukturtestet behåller sökvägskontrollen (inklusive `genome` i stället för `ucsc_mm10`) men
har ingen filsystemsberoende assertion kvar.

**Verifierat, inte antaget.** Fixen prövades i en kopia som bara innehåller spårade filer
(`git ls-files | tar`), alltså utan data, vilket är exakt CI:s villkor: gamla testerna faller
där, nya går igenom (15 skippade, samma antal som CI rapporterar). Att köra testsviten i
projektkatalogen kan inte skilja de två fallen åt.

**Lärdom:** ett test vars utfall beror på vad som råkar ligga nedladdat provar miljön, inte
koden. Repot har redan rätt mönster — 15 tester skippar när data saknas — och dessa två
följde det inte.

## 2026-12-02 — Avgörbarhetsanalys av `orakel_300`:s NO-GO

`docs/avgorbarhet_resultat.md`, `scripts/avgorbarhet.py`, `results/avgorbarhet_20261202-155026.json`.
Ingen ny körning: aritmetik på redan inskrivna tal, med Hanley-McNeils SE validerad mot
simulering vid de faktiska mängdstorlekarna (`tests/test_avgorbarhet.py`).

**Utfallet står.** `NO-GO` oförändrat. Det som klarnade är vad det vilar på.

- `O1 Arm B` (`n = 263`) krävde effekt `≥ +0,1634` för att utesluta noll, medan punkt 6:s
  uppmätta degradering utanför toppar (`0,521×`) ger en väntad effekt på `+0,0999`. Kriteriet
  krävde `1,64×` den effekt det letade efter och kunde inte avgöras. `1/√n`-skalningen
  prövades mot den observerade `arm_B_300_raw` (kvot `0,931`), inte antagen.
- `O3 vs_BRAIN_open`: `AUROC = 0,6343`, `95 %-CI [0,547; 0,721]` innehåller kravet `0,70`.
  Oavgörbart vid `n_pos = 46`.
- `O3 vs_K_blandad_300`: passerade med `0,64 SE` — inom sitt eget brus.
- **`O3 vs_K_slump_300` är det enda informativa:** `0,7474`, `CI [0,661; 0,833]` utesluter
  `0,85`. Samma vägg som AP3 v3-auditen såg från andra hållet (`M_PERSIST` får `P21cSC = 0,120`
  mot GC-matchad slump `0,378`).

**Beslut:** nästa insats läggs på `K_slump`-separationen, inte på att förstora `Arm B`
(`≈ 126 000` slumpfönster för 80 % styrka) eller hjärnmängden. Att åtgärda de oavgörbara
armarna vore att optimera mot mätbrus.

**Rättelse under arbetet:** jag hårdkodade `K_blandad`-kravet till `0,85`. Förregistreringen
säger `0,80`. Läst ur `orakel_300_prereg.md` rad 132 och rättat före rapportering — tecknet på
avståndet vände därmed från `+0,64 SE` till `−0,64 SE`.

**Lärdom till regel 13:** räkna upplösningen *innan* tröskeln låses. `O1` och `O3` hade
välskrivna misslyckandescenarier men ingen siffra på vilken effekt de kunde upplösa vid sin
`n`. Hittills har precisionen kontrollerats i efterhand varje gång (`D11`, `D11'`, `U3'`).

## 2026-12-02 — Diagnos: `K_slump`-taket gäller redan på träningsdatan

`docs/diagnos_kslump_resultat.md`, `scripts/diagnos_kslump.py`,
`results/diagnos_kslump_20261202-160305.json`. Diagnos, inget kriterium; `NO-GO` oförändrat.

`AUROC` för `pred_P21cSC`, `M_PERSIST` mot GC-matchad stängd, samma konstruktion som `O3`:
`train` `0,7819` [0,758; **0,806**], `val` `0,7519`, `test` `0,7474`. Spann `0,0345`.
GC-kontrollen ligger på `0,5008` / `0,5000` och uppmätt `P21cSC` på `1,0000`, så mängderna är
de avsedda och separationen kommer inte från baskomposition.

**Modellen når inte kravet `0,85` ens på fönster den tränats på** — trainarmens övre
CI-gräns är `0,806`, och kravet ligger `5,5 SE` över punktskattningen vid `n = 530`.
Alltså ett tak, inte överanpassning.

**Beslut:** regularisering, fler frön, fler GC-matchade negativ och en större `Arm B`-pool
är uteslutna som åtgärder — inget av dem kan lyfta ett tak som gäller på träningsdatan.
Kvar står arkitektur, målvariabel (`P21cSC` är öppen i bara `21,9 %` av giltiga
träningsfönster men har median `3,163` bland de öppna) eller sekvenslängd. Nästa experiment
skiljer dem åt: en dedikerad binär klassificerare på exakt denna diskriminering, tränad på
`train`, mätt på `val`. Förregistreras före körning.

**Eget processfel, upprepat.** Väntesnurran `until ! pgrep -f "scripts/diagnos_kslump.py"`
matchade sin egen kommandorad och kunde aldrig avslutas. Exakt samma fälla som
2026-11-30 (`slumpregioner`), där ett `pgrep`-skydd matchade sig självt. Analysen var klar och
sparad; det var bara snurran som hängde. Lärdomen från den gången var formulerad men inte
tillämpad: **matcha aldrig på en sträng som finns i den egna kommandoraden** — vänta på pid,
eller på att en utfil innehåller sin slutrad.

## 2026-12-02 — Klassificerarexperimentet: båda kriterierna föll, tolkningen höll inte

`docs/klassificerare_resultat.md`, förregistrering `1d5aea5`, skript `82fccfb`,
resultat `results/klassificerare_20261202-161342.json`.

Out-of-fold `AUROC = 0,6947` [0,6703; 0,7181] mot ensemblens `0,7819` på samma fönster;
parad skillnad `−0,0873` [−0,1136; −0,0610]. `K1` och `K2` **FAIL**, och de står som fallna.

**Men den förregistrerade tolkningen är ogiltig.** Avsnitt 5 sade att ett dubbelt fall talar
för att `300 bp` inte bär distinktionen. Det följer inte: ensemblen tränades på `199 956`
fönster, klassificeraren på `≈ 2 400` per fold — faktor `84`. Förregistreringen låste
arkitektur, mängder, folds och trösklar men inte **träningsbudgeten**, så armarna skilde sig
i mer än det som prövades.

Felet skrevs samma dag som lärdomen i `avgorbarhet_resultat.md`. Rutinen som fattades:
**lista allt som skiljer armarna åt, inte bara det som är tänkt att skilja dem åt.**

**Det som står oberoende av confounden:** klassificeraren når `AUROC = 0,5792` på
dinukleotidblandade sekvenser medan GC ensamt ger `0,5008`. Signalen är alltså till
övervägande del k-mer-sammansättning bortom GC, inte motivarrangemang — samstämmigt med
`B1_MOTIV_SIGNATUR`, som fann 6-mer-frekvenser (`AGGTCA`, `GACTCA`), inte syntax.

**Nästa steg:** ny förregistrering där båda armarna utgår från **samma förtränade vikter**
och endast målet skiljer (fryst sexkanalig `pred_P21cSC` mot finjusterat enkanaligt huvud).
Inte "mer n tills det vänder" — borttagning av en confound som gör utfallet otolkbart.

## 2026-12-02 — Målet var inte flaskhalsen; finjusteringen var det

`docs/mal_vs_komposition_resultat.md`, förregistrering `d9a6a82`, skript `bd49288`/`9beb961`,
resultat `results/mal_vs_komposition_20261202-163022.json`.

`T1` **FAIL**: `B − A′ = −0,0000` [−0,0083; +0,0086]. Med samma förträning, fönster, steg och
förstärkning spelar bytet från sexkanalig regression till binärt mål **ingen** roll.
Verifierat att det inte är ett rörmokerifel (regel 12): armarna har olika poängskalor
(`−0,45…3,99` mot `−10,57…14,58`) och `Spearman = 0,8577` mellan sig, men rangordnar lika bra.

`T2` **PASS**: `+0,1100` [+0,0864; +0,1326]. Den djupa modellen slår en linjär modell på
2 080 kanoniska 6-merer. Av k-mer-armens `0,7448` ligger `0,5491` i dinukleotidsammansättning.

**Det viktigaste låg utanför båda kriterierna:** finjustering på uppgiften lyfte `0,7819` →
`0,8548`, oavsett mål. Min tidigare diagnos kallade `0,78` ett tak och uteslöt åtgärder på den
grunden. Det var för vitt: modellen hade sett fönstren med *regressionsmål*, aldrig tränats på
*diskrimineringen*. Rättelse införd i `diagnos_kslump_resultat.md`.

**`0,8548` är inte ett godkänt `O3`.** Det är out-of-fold på träningskromosomerna; den
finjusterade modellen har aldrig mätts på `chr6`/`chr18`. Den frysta modellen föll `0,0345`
från train till test; ett lika stort fall landar under kravet. `orakel_300` står kvar som
`NO-GO`.

**Testmängdens budget:** `chr6`/`chr18` har nu burit AP1-utvärderingen och `orakel_300`.
En tredje prövning måste förregistrera hur upprepad användning vägs in. En undanhållen mängd
som prövas om tillräckligt många gånger är inte längre undanhållen.

## 2026-12-02 — Finjusteringen är kontrastspecifik: G1 föll, och testmängden sparades

`docs/generalisering_resultat.md`, förregistrering `7328a9a`, skript `176317f`,
resultat `results/generalisering_20261202-164748.json`. `chr6`/`chr18` orörda.

Återskapandekontrollen gav `+0,0728` mot väntat `+0,0729`, så uppställningen återger exakt
den tidigare mätningen.

| negativ klass | sedd | `A` fryst | `A′` | vinst |
|---|---|---:|---:|---:|
| `K_slump` | ja | 0,7819 | 0,8548 | +0,0728 |
| `M_TRANSIENT` | nej | 0,6856 | **0,5063** | **−0,1793** |
| `K_blandad` | nej | 0,8084 | 0,8142 | +0,0058 |
| `BRAIN_open` | nej | 0,2644 | 0,6683 | +0,4039 |

**`G1` FAIL, och värre än misslyckandescenariot förutsåg:** vinsten uteblev inte, den vändes.
Finjusteringen raderade förmågan att skilja mogna persistenta från neonatalt transienta
enhancers (`0,6856` → `0,5063`, slantsingling) — exakt den förväxling AP3 kräver.
`G2` PASS (CNS), `G3` deskriptivt (`+0,0058`, CI innehåller noll).

**Slutsats:** `0,8548` var ingen bättre orakelkandidat, bara en bättre öppenhetsdetektor.
Testmängden spenderas inte på den — det stod i förregistreringen före körning.

**Nytt fynd:** den frysta modellens `pred_P21cSC` rangordnar CNS-öppna fönster **högre** än
äkta mogna kokleära enhancers (`AUROC = 0,2644`). Det motsäger inte `O3`:s `0,6343`, som
mätte kontrasten mot `BRAIN`-kanalen — men det betyder att `P21cSC` ensam saknar
CNS-exklusivitet, och att en generator måste bära en explicit CNS-spärr.

**Metodvinst värd att behålla:** att ställa den billiga frågan (andra negativa klasser,
inom train) före den dyra (testmängden) sparade tredje användningen av `chr6`/`chr18` på en
modell som är sämre på projektets egentliga fråga. Den ordningen bör vara förstahandsvalet
varje gång ett resultat ser ut att motivera att undanhållen data spenderas.

## 2026-12-02 — Mognadsmålet ur GSE224563: premissen föll på replikatkvalitet

`docs/qc_mognadsmal_resultat.md`, `scripts/qc_mognadsmal.py`,
`results/qc_mognadsmal_20261202-170013.json`. Premisskontroll, inget kriterium.

Planen var att ersätta det kvantiserade `P21cSC`-målet (58 nivåer, öppet i 21,9 % av
fönstren) med kontinuerlig täckning ur GSE224563. Kontrollen före förregistrering fällde den.

`P21_SC_CUTAC` — provet projektet behöver — har replikat-Spearman **`0,2667`** över
konsensusfönster, och bara `296 / 4 000` fönster har signal i båda replikaten. Restriktion
till fönster med signal ger `0,2185`. **Spearman är skalinvariant, så det går inte att
normalisera bort.** `H3K4me1` är stabilt (`0,71–0,75`) men korrelerar bättre med neonatal
ATAC (`+0,4020`) än med mogen (`+0,2148`), vilket är väntat för ett primingmärke och gör det
olämpligt som mognadsmål.

Oberoende stöd: `T0_TSS_QC` i `tf_mogen_resultat.md` fällde samma prov på promotornivå
(`r = 0,4167 < 0,50`, övriga fem `0,8335–0,9731`). Två mätningar, olika regionmängder, samma
prov.

Tidigare resultat som använt GSE224563 (`O4_EXT_MOGNAD`, `B2_NGUYEN_RETENTION`) använde
`H3K4me1` och står.

**Metodvinst:** premisskontrollen tog en kvart. Att bygga matris, mål och träning hade tagit
dagar och gett en modell tränad mot något vars egna replikat är överens till `ρ = 0,22`.
GSE224563 förblir dessutom oberoende valideringsmängd, eftersom den aldrig blev träningsdata.
**Mät målet innan du tränar mot det.**

## 2026-12-02 — GSE310785: N1 passerade, N2 föll på min egen definition

`docs/notch_subpop_resultat.md`, förregistrering `9eca0ee`, skript `9dca3f5`,
resultat `results/grind_notch_subpop_20261202-172139.json`. 410 MB hämtat med sha256.

`N1` **PASS** (`36 833` respektive `21 164` stödjeceller — mot `396–754` celler *totalt* i
P70-grinden). `N2` **FAIL** (`68` mot `32`, `OR = 1,22`, `p = 0,204`).

**Två fel, båda mina.** (a) Argmax över råa markörmedelvärden annoterade `96,8 %` av cellerna
som stödjecell och gav **noll** Schwannceller i tre av fyra prov; `score_genes` ger
`3 105–3 832` Schwannceller per prov. Samma fel som dokumenterades vid P70 2026-11-24.
(b) `N2` krävde stödjecellsidentitet **och** påslaget hårcellsprogram, men en konverterande
cell slutar per definition se ut som en stödjecell — kriteriet valde en tunn skiva mitt i
övergången. Trettonde gången ett förregistrerat kriterium mäter fel storhet.

Diagnos (regel 12, ej kriterium): andelen celler med `Atoh1 > 0` och `Pou4f3 > 0` är
`1,310 %` i CompE mot `1,120 %` i DMSO, `OR = 1,17`, `p = 0,0225` — rätt riktning, under
`α = 0,01`, liten effekt. Motsägelse som står utskriven: korrigerad annotering ger **fler**
hårceller i DMSO_rep1 (`3 022`) än i CompE (`1 007`, `688`), vilket är motsatsen till väntat.

**Beslut:** inga fler definitionsjusteringar — det vore statistikshopping. Författarnas egen
cellannotering finns inte i GEO-serien; den ska hämtas ur artikelns tilläggsmaterial innan
`P1`/`P2` körs, så att de prövar oraklet och inte vår förmåga att återskapa deras klustring.

**Lärdom:** en markörpanel som argmax:as över råa medelvärden mäter vilken uppsättning som
har högst baslinje, inte vilken celltyp klustret är. Använd baslinjekorrigerad poängsättning.
Detta är andra gången samma fel kostar en grind.

## 2026-12-02 — Författarnas annotering hämtad; rDC finns, vår panel var felet

`scripts/download_gear_notch.py`, `data/raw/gEAR_notch/MANIFEST.json` (970 MB, sha256).

Artikelns dataöverenskommelse pekar ut **gEAR-portalen** vid sidan av GEO. Där ligger
*"Multimodal profiling of cochlear supporting cells — Annotated Cell Subset"*: `3 566` celler
med författarnas egna subtyper.

**Den konverterande populationen finns: `rDC`, `139` celler i CompE mot `5` i DMSO**
(`5,69 %` mot `0,44 %`). `N2` föll alltså helt på vår markörpanel, precis som
förregistreringen skrev i förväg att ett fall skulle betyda. `N2` står kvar som FAIL.

**Matchningen är exakt:** streckkodssuffixen `_1`–`_4` mappar entydigt till proven, och
**samtliga 3 566 celler** återfinns i GEO-h5:ernas streckkoder, inklusive alla 144 rDC.

**Hinder uppmätt före beräkning:** de fyra h5-filernas toppmängder är disjunkta — `92 101`
till `159 471` toppar per prov och **noll** gemensamma intervall. CellRanger ARC anropar
toppar per prov. Räkningarna aggregeras därför till projektets befintliga 1 000 bp
konsensusfönster (oberoende av denna datamängd). Priset är toppankring, och det ska stå i
rapporten tillsammans med punkt 6:s degradering.

**Lärdom:** per-prov-toppanrop i 10x ARC kan inte summeras på identitet. Kontrollera
överlappet mellan toppmängder innan en pseudobulkplan läggs, inte efter.

## 2026-12-02 — `P1` passerade, `P2` föll på sin egen riktning

`docs/notch_subpop_resultat.md`, förregistrering `9eca0ee` + `T6` `3488327`, skript
`054290f`, resultat `results/notch_p1p2_20261202-223458.json`. `chr6`/`chr18` orörda.

**`P1` PASS.** Oraklet (`results/planb/model_best.pt`) överför till 10x-multiome-scATAC
från ett annat labb, `ρ = 0,3462` [+0,3263; +0,3659] på `chr13`/`chr9`, `n = 7 882`. Alla
fyra kontrollarmar slås med parad bootstrap.

**`T6`:s siffra:** `ρ_train = 0,3559` mot `ρ_val = 0,3462`. Memoreringen av oraklets
träningsfönster blåser upp talet med `0,0097`. Läckan fanns i uppställningen men inte i
utfallet — och det kunde ingen veta i förväg. Spärren kostade ingenting och gjorde talet
tolkbart. Den tidigare externa valideringen (`GSE157398`, `ρ = 0,459`) beräknades över alla
kromosomer och bär alltså samma, nu kvantifierade, uppblåsning.

**`P2` FAIL — och kriteriet mätte fel sak.** Klass 2-kärnorna är `−0,5815` i
`log2(tDC_CompE/SC_DMSO)`, mot `−0,2052` för GC-matchad kontroll.

Tre förklaringar prövades före tolkning (`scripts/notch_p2_diagnos.py`, `4c861c0`):

1. **Urvalsartefakt:** nej. Ommatchning på `SC_DMSO`-signal i stället för GC ger `−0,3760`
   mot `−0,3763`. Korrelationen signal/log-kvot i poolen är `−0,0540`.
2. **Baslinjen:** klass 2 var redan öppet i `SC_DMSO` vid P0 (`0,7702` mot poolens
   `0,5028`). Felscenariot förutsatte en stängd utgångspunkt.
3. **Regionmängdens definition:** villkor 4 i `klass2_genomtackande_prereg.md` (`ef05308`)
   är SC-selektivitet. `P2` bad SC-identitetselement att öppnas mer i celler som lämnar
   SC-identitet.

Regel 13:s feltyp igen, men en ny variant: riktningen ärvdes från **regionmängdens egen
definition**, inte från en tröskel. Kriteriet var formellt korrekt och skrivet i god tro.
Det förregistrerade felscenariot fångade det inte, eftersom scenariot självt byggde på den
felaktiga premissen att elementen var stängda vid utgångspunkten. Lärdom: när ett kriterium
jämför en regionmängd mellan två celltillstånd, skriv ut vad mängdens **definition** redan
säger om den jämförelsen — annars är riktningen bestämd innan biologin får ett ord med.

**Vad körningen visade i stället.** Klass 2-definitionen replikerar i oberoende data
(`SC_DMSO/HC_DMSO`: `+1,5856` mot poolens `+0,0895`, `p ≈ 4 × 10⁻²⁵³`) — första gången
mängden prövats mot data den inte härletts ur. Den konverterande cellen ligger mellan
stödjecell och hårcell på klass 2-axeln (`SC → tDC` `+0,58`, `tDC → HC` `+0,79`). Och: vid
P0 är klass 2 öppet i stödjeceller som ändå inte konverterar utan Notch-hämning (`rDC`
`0,44 %` i DMSO mot `5,69 %` i CompE), så **öppet klass 2 är inte tillräckligt för
konvertering**. Det är en begränsning för AP3:s designlogik, inte ett avfärdande av den.

`N2` och `P2` står kvar som FAIL. `orakel_300` står kvar som `NO-GO`. Inget sägs om vuxna
celler; explantaten är P0.

## 2026-12-03 — Facitet räknat om ur rådata: `R0` föll på mitt grindval, `R1`–`R3` passerade

`docs/radata_resultat.md`. Förregistrering `f94120b` + `623c041` + `558b813`, skript `279f696`
och `9813490`, resultat `results/radata_jamfor_20261203-074024.json`, diagnos
`results/radata_diagnos_20261203-074328.json`. `chr6`/`chr18` orörda.

Självgranskningens punkt 1 är inte längre sann i bokstavlig form: `231 259 538` läspar hämtade
från AWS SRA Open Data, `vdb-validate` godkänd, egen `bowtie2`-inriktning ur projektets egen
`mm10.fa`, och täckning över de befintliga `505 637` konsensusfönstren.

**`R0` FAIL (6/8 tecken).** `Myo7a` (`+0,5066`) och `Gfi1` (`+0,0957`) kom ut positiva där
deras data ger `−0,9439` och `−1,4562`.

**Orsaken är mitt grindval, och projektets regel 2 namnger den i klartext.** Markörerna är
**promotorer**, och promotorer är öppna i nästan alla celltyper. Uppmätt i vår täckning:
promotornära fönster bär `3,09×` genomsnittets signal och medianen är `65,42` i `P1SC` mot
`42,86` i `P1HC` — höga i båda. Ett råt täckningsmått trycker kvoten mot noll just där, medan
`signalValue` (fold enrichment med nollgolv) behåller ett stort tal.

Jag tillämpade regel 2 på huvudsignalen och missade den i min egen valideringsgrind. **En
valideringsgrind behöver samma granskning som ett resultat.**

**Pipelinefel är uteslutet, med mätning:** TSS-anrikning `3,38×`, överlappningsgrad `82–98 %`,
och kontrasten återkommer med rätt tecken i alla fyra skikten `D3` prövade — HC-specifika
distala fönster ger `−0,9591` över `137 386` fönster. Samma åtta markörer mätta **distalt**
ger `7/8` rätt tecken; `Myo7a` vänder till `−0,7068` och `Gfi1` till `−0,4538`.

`R0a` står som **FAIL**. Men dess förregistrerade följd — att `R1`–`R5` då är meningslösa och
körningen är ett pipelinefel — följer inte, eftersom varje orsak den vilade på är motbevisad.
Samma mönster som `P2` dagen före. Konsekvensen skrivs ut: `R1`–`R3` är rapporterbara men
skyddas av efterhandsdiagnostik, inte av sin grind.

**`R1` PASS:** `0,7961` / `0,7064` / `0,5850` / `0,7467`, alltså `73,2`–`91,0 %` av det
uträknade taket. Taket var avgörande: `P21cSC` har `80,1 %` nollor och kan aldrig överstiga
`0,6971`, så en absolut tröskel på `0,80` hade fallit av ren struktur.

**`R2` PASS:** kontrasten `ρ = +0,6750` [+0,6732; +0,6767], `68,2 %` av taket `0,9897`.
Två oberoende härledningar delar `68 %` av rangordningen — resten är pipelineberoende, och den
tredjedelen var tidigare okänd.

**`R3` PASS, och bättre än väntat:** modellen ger `ρ = +0,3973` mot deras facit och
**`+0,4442` mot vårt**. Parat fall `−0,0470` [−0,0541; −0,0400], alltså en **vinst**.
Invändningen var att modellen kunde ha lärt sig `narrowPeak`-signaturen; den presterar bättre
mot ett oberoende facit. Rimligaste läsningen är att deras kvantisering (`58` nivåer, `48,6 %`
på ett värde) kostade prestanda. Omträning mot det nya facitet är en egen körning med egen
förregistrering — den smygs inte in här.

**`R4`, nytt och nyktert:** replikat-Spearman ur läsningarna är `0,5837` / `0,5115` / `0,3832`
/ `0,6060`. `idr_resultat.md` mätte `11,78×`–`26,86×` överlapp på toppanrop och gav `GO`;
kontinuerligt är överensstämmelsen måttlig. Toppanropen döljer spridning. Jämför
`P21_SC_CUTAC` i `GSE224563` (`0,2667`, bedömt oanvändbart): vårt svagaste, `P21cSC` vid
`0,3832`, är bättre men inte med mycket.

**`R5` beskrivande:** vi anropar `2`–`7,6×` färre toppar. Deras `P1HC_2` har `419 011` toppar
från `12,1` miljoner läspar — minsta biblioteket med flest toppar i serien — och det är
exakt det prov där vår Jaccard är lägst (`0,2616`).

**Eh5 och Eh7 håller i vår egen inriktning:** `+4,1139` och `+4,6525` mot deras `+4,4257` och
`+5,0765`. Alla åtta Eh-element har samma tecken i båda härledningarna. Beskrivande,
förregistrerat som sådant, inget beslut beror på dem.

**Verktygsnotering:** `sra-tools 3.4.1` segfaultar på alla sina verktyg i den här miljön;
`3.2.1` läser samma filer utan problem. Ett segfaultande integritetsverktyg ser ut som en
trasig nedladdning — filstorlekarna kontrollerades mot metadatan innan versionen byttes.

**GPU-notering:** bootstrappen flyttades till `cuda`, uppmätt `11,8×` (`7,6` mot `90,6` ms per
iteration vid `n = 409 680`). Viktigare: den **naiva** porten var fel. `argsort`-rang gav
`ρ = 0,2971` där scipy ger `0,2441` — `5,3 × 10⁻²` — eftersom `61,6 %` av fönstren ligger på
noll och medelrang krävs. `R1`:s gräns för `P1SC` är `0,4375`; ett fel på `0,05` hade flyttat
en förregistrerad jämförelse tyst. `src/otoswitch/spearman_torch.py` har exakt
bindningshantering, bitidentisk med `scipy.stats.rankdata` i test vid `0`, `30`, `61,6`,
`80,1` och `95 %` bindningar.

## 2026-12-03 — Omträning mot det kontinuerliga facitet: `O1` föll, och förklaringen saknas

`docs/omtraning_resultat.md`. Förregistrering `6e162e2`, skript `4de32ff` och `9ecd208`,
resultat `results/omtraning_eval_20261203-112022.json`, diagnos
`results/omtraning_diagnos_20261203-112500.json`. Undanhållet `chr3`/`chr16`; `chr6`/`chr18`
orörda.

**Rättelse av mitt eget påstående.** Jag skrev att `R3` pekade på att omträning mot det nya
facitet *borde* ge en bättre modell. Fel slutsats: `R3` mätte att facitet är ett bättre
**utvärderingsmål**, inte ett bättre **träningsmål**. Förregistreringens felscenario namngav
skillnaden, och den inträffade.

**`O1` FAIL, i motsatt riktning.** På GSE157398 (annat labb, `8 714` toppar på `chr3`/`chr16`)
ger `A_deras` ensemble `+0,4697` och `B_vart` `+0,4472`. Parad skillnad `−0,0226`
[−0,0331; −0,0125]. Frönas intervall överlappar inte (`0,4507`–`0,4551` mot `0,4180`–`0,4320`),
och alla nio parvisa jämförelser går åt A:s håll.

**`O3` PASS.** På de undanhållna kromosomerna slår `B` `A` mot **båda** facit: `+0,0193` mot
deras, `+0,0451` mot vårt. Vinsten är verklig men lokal till datamängden.

Mönstret — bättre inom datamängden, sämre över labbgränsen — har samma form som
`generalisering_resultat.md`:s `G1`: finjusteringen höjde den sedda kontrasten (`+0,0728`) och
förstörde mognadsdiskrimineringen (`−0,1793`). Axeln är en annan, slutsatsen densamma.

**`O2` PASS** för båda armarna mot alla fyra kontroller, så ingen av dem är en
öppenhetsdetektor. **`O4`:** `B` är `3,2×` mer frövariabel (`sd 0,0070` mot `0,0022`) — det
kontinuerliga målet ger också mindre stabil träning.

**Två förklaringar prövades i efterhand. Båda motbevisades.**

1. *Generell tillgänglighet* (det förregistrerade felscenariot): nej. Underskottet är störst
   vid **stark** kontrast (`−0,0316`) och obefintligt vid svag (`+0,0064`); promotorskiktets CI
   rymmer noll; och `B` korrelerar **mindre** med GC än `A` (`−0,2587` mot `−0,3579`).
2. *Målbrus dämpar inlärningen*: nej, och åt fel håll. Underskottet är större där **våra egna**
   replikat är **eniga** (`−0,0240`) och försvinner där de är oeniga (`−0,0041`).

**Fallet är robust och oförklarat.** Ingen förklaring sätts i stället. Tre oprövade kandidater
namnges som oprövade: den asymmetriska winsoriseringen (`B` winsoriserad, `A` inte — ett
ingrepp jag själv införde), labbspecifik kontraststruktur, och toppankringen.

**En hypotes blir motiverad av fallet:** bakgrundskorrigerad täckning. Den förkastades före
förregistreringen därför att den var ett sämre *utvärderingsmål* (`+0,4229` mot `+0,4442`) —
men `O1` visar att utvärderings- och träningsmål är skilda frågor, så det talet säger inget om
dess värde som träningsmål. Nästa prov, med egen förregistrering.

**Beslut:** den befintliga `planb`-modellen står kvar som orakel. `radata_matrix.parquet`
används enbart som utvärderingsfacit. De 30 kandidaterna ompoängsätts inte. `orakel_300` står
kvar som `NO-GO`. `chr3`/`chr16` är nu förbrukade som undanhållen mängd.

## 2026-12-03 — `O1`:s fall var inte min winsorisering, och inte labbspecifik bakgrund

`docs/malvarianter_resultat.md`. Förregistrering `df0f12d`, skript `883f8ab` och `e31c58c`,
resultat `results/malvarianter_eval_20261203-144818.json`. Undanhållet `chr4`/`chr19`;
`chr6`/`chr18` orörda.

Fyra armar, tre frön var, identiska i allt utom målet. GSE157398, `10 228` toppar:
`A_deras +0,4696`, `B_winsor +0,4282`, `C_rat +0,4275`, `D_bgkorr +0,4097`.

**`P2` FAIL — och det var frågan.** `ρ(C_rat) − ρ(B_winsor) = −0,0008` [−0,0074; +0,0048].
Winsoriseringen hade ingen mätbar effekt. `O1`:s slutsats är alltså **inte** en artefakt av den
asymmetri jag själv införde. Det förregistrerade felscenariot beskrev exakt detta utfall, så
tolkningen är inte efterhandskonstruerad.

**`P1` FAIL, starkare än `O1`.** Den rena facitjämförelsen utan ingrepp någonstans:
`ρ(C_rat) − ρ(A_deras) = −0,0421` [−0,0504; −0,0328], mot `O1`:s `−0,0226`. Utan winsorisering
blir underskottet större. Frönas intervall överlappar inte.

**`P3` FAIL i båda leden.** `D_bgkorr − C_rat = −0,0181` [−0,0258; −0,0107] och
`D_bgkorr − A_deras = −0,0598`. Bakgrundskorrigeringen gör det **sämre** och `D_bgkorr` är sämst
av alla fyra. Hypotesen som `O1` motiverade är motbevisad.

**`P4` PASS** för alla fyra armarna mot alla fyra kontroller. **`P5`:** fröspridning
`sd 0,005`–`0,012`, mindre än varje avgjord effekt.

**Sekundärt, och det är det mest generella fyndet:** på de undanhållna fönstren slår **varje**
täckningstränad arm `A_deras` mot **båda** facit (`B +0,4248/+0,4753`, `C +0,4266/+0,4740`,
`D +0,4151/+0,4683` mot `A +0,4067/+0,4392`). Mönstret "bättre inom datamängden, sämre över
labbgränsen" är alltså en egenskap hos täckningsmålet som sådant, uppmätt i tre oberoende
varianter — inte en följd av någon behandling.

**Två av tre kandidater uteslutna.** Kvar som enda namngivna, oprövade: **toppankringen**
(självgranskningens punkt 6, `ρ`-fall `0,1057`).

**Ny hypotes, namngiven som obeprövad:** om det inte är bakgrundsnormaliseringen som ger
`signalValue` sin överförbarhet är närmast liggande kandidat dess **tröskling** — MACS2 kastar
signal under `p < 0,01` helt, medan vår täckning behåller allt inklusive vad som i ett annat
labb är brus. Prövbart med ett tröskelsatt täckningsmål, egen förregistrering.

**Beslut:** `planb` står kvar som orakel. `radata_matrix.parquet` är utvärderingsfacit.
Kandidaterna ompoängsätts inte. `orakel_300` `NO-GO`. `chr3`/`chr16` och `chr4`/`chr19`
förbrukade som undanhållna mängder.

**Avgränsning:** tre körningar i rad har gett mer precisa svar om varför ett träningsmål
fungerar sämre, utan att göra oraklet bättre. Det som binder projektet är frånvaron av en
tillgänglighetsmätning i mogna stödjeceller, inte beräkning.

## 2026-12-03 — Granskning av dagens rapportering mot de lagrade resultaten

Inget nytt experiment. En kontroll av att det jag rapporterat stämmer med vad skripten
faktiskt skrev, eftersom tre körningar på en dag ger många tal som citeras vidare.

**31 tal granskade** mot `results/radata_jamfor_20261203-074024.json`,
`results/omtraning_eval_20261203-112022.json`,
`results/malvarianter_eval_20261203-144818.json`,
`results/radata_diagnos_20261203-074328.json` och
`results/omtraning_diagnos_20261203-112500.json`: `R1`–`R4`, `Eh5`/`Eh7`, `O1`/`O3`/`O4`,
`P1`–`P3`, sekundärtalen, `D2`:s TSS-anrikning och båda diagnosskikten.

**Inga avvikelser.** Varje tal i `radata_resultat.md`, `omtraning_resultat.md`,
`malvarianter_resultat.md` och dagens posterna här återfinns identiskt i JSON-filerna.

**Ett fel hittades, och det låg utanför repot.** Jag uppgav muntligt `318` tester; det korrekta
antalet är **`333`** över 22 filer, verifierat med två oberoende räkningar. Felet var att jag
citerade ett tal från före `tests/test_traningsmal.py` (15 tester) lades till. Talet förekommer
inte i något dokument, så ingenting i repot behövde rättas — men det är värt att notera att ett
tal jag inte hade räknat var det enda som visade sig fel av dagens rapportering.

Lärdomen är smal men konkret: siffror som rör **koden** (testantal, filantal) kontrollerades
inte med samma disciplin som siffror som rör **resultaten**, därför att de senare går genom
JSON-rapporter och de förra inte gör det. Räkna dem, eller nämn dem inte.

## 2026-12-03 — Konverterande stödjeceller i GSE310785: kromatin (`K1`–`K3` FAIL) och TF-uttryck (`T1`–`T4` PASS); Våg 2 stoppad

Två förregistrerade analyser slogs ihop till `develop`:

1. **Kromatinöppnande (`docs/konvertering_oppnar_resultat.md`, prereg `d8fc72b`, JSON
   `results/konvertering_oppnar_20261203-172355.json`, `chr6`/`chr18` uteslutna):**
   - `K1_OVER_SLUMP` **FAIL** (`4 705` öppnande mot perm `p95 = 3 914,55`, `1,20× < 2,0×`),
     `K2_REPLIKAT` **FAIL** (`ρ = +0,0942`, men `Fisher OR = 1,8245 < 2,0`),
     `K3_TRANSIENT_KLASS` **FAIL** (`tDC_UNIK = 3 534` mot perm `p95 = 3 301,80`,
     `FDR_median = 87,0 %`, `FDR_p95 = 93,4 %`), `K4_RNA_KOPPLING` **PASS** (`p = 9,48e-12`).
     Identiskt utfall i både `max` och `alla`.
   - Den reproducerbara öppningen drivs av tidiga ATOH1-bundna `tDC_TILL_HC`-element (`47,48 %`
     union mot `5,81 %` i matchad kontroll, `OR = 14,66`, `p = 1,22e-126`; replikatsnitt
     `36,98 %`, `OR = 19,62`). Klass 2 är inte anrikat (`OPPNAR_ALLA`: `OR = 0,99`, `p = 1,0`).
   - Endast i den extrema svansen (`log2 ≥ +2,0`) ligger signalen tydligt över slump (`313` mot
     perm `p95 = 132,05`, `2,37×`).

2. **TF-uttryck (`docs/konvertering_tf_resultat.md`, prereg `0a24bec`, JSON
   `results/konvertering_tf_20261203-172329.json`, `3 566` celler):**
   - `T1`–`T4` **PASS**. Replikat-`ρ = 0,7483` i panelen och `0,8817` genomvidt (`97,22 %`
     teckenkonsistens); permutation (`N = 500`) ger `0,064` falskt signifikanta i snitt mot `18`
     observerade.
   - `TF_TILL_HC`: `Pou4f3` (`+3,96`), `Atoh1` (`+2,72`), `Gfi1` (`+2,14`, sen HC-uppgång
     `tDC/HC = −2,20`) och `Bach2` (`+1,35`).
   - `TF_STANG`: mogna/AP-1-/NR-faktorer stänger av (`Rora −2,30`, `Atf3 −1,82`, `Nr4a1 −1,75`,
     `Rorb −1,58`, `Sox9 −1,52`, `Thra −0,81`, `Junb −0,68`, `Jun −0,50`, `Ikzf2 −1,70`).
   - Transienta projekt-TF:er begränsade till `Nfib` (`+0,53` mot SC / `+2,36` mot HC) och
     `Nr2f2` (`+0,44` mot SC, svagare än läkemedelseffekten `+0,72`).

**Beslut (Regel 1 — stage-gate):** Våg 2 (`konv-grammatik`, motivgrammatisk analys på
`tDC_UNIK`) körs **inte**. När `K1_OVER_SLUMP`, `K2_REPLIKAT` och `K3_TRANSIENT_KLASS` faller och
`tDC_UNIK` vid `log2 ≥ +1,0` domineras av samplingsbrus (`FDR_median = 87,0 %`) vore en
efterföljande motivanalys på den mängden att tolka brus. Designkonsekvensen är att
självavstängning inte kan hämtas som färdig `tDC_UNIK`-klass från P0-konvertering utan måste
byggas med aktiv HC-repression (`Gfi1`/`Bach2`) ovanpå SC-aktivatorer. `orakel_300` förblir
`NO-GO`, `planb` och de 30 kandidaterna är oförändrade, och `chr6`/`chr18` är fortfarande orörda.
