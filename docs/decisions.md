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
