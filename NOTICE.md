# Villkor för data, modeller och resultat

Koden i detta repo står under MIT (se LICENSE). Följande gäller **utöver** det och styr vad
resultaten får användas till.

## Projektets hallning: privat bruk

Detta projekt drivs som **privat, icke-kommersiell forskning**. Inget publiceras, delas eller
sprids. Repot ar privat och ska forbli det tills annat beslutas.

Det gor efterlevnaden enklare, inte svarare:

| villkor | galler oss nu? |
|---|---|
| Icke-kommersiellt | **Ja.** Privat forskning ar precis det villkoren tillater |
| Far inte trana ML-modeller pa Output | **Ja.** CREsted tranas enbart pa uppmatt ATAC |
| Inte for kliniska syften | **Ja.** Alltid |
| Nyckeln ar personlig, far ej delas | **Ja.** .env + gitignore + CI-sparr |
| Conspicuous notice vid publicering | **Nej, inte an.** Galler forst om vi publicerar |
| Far inte vilseleda om ursprung | Ja, men irrelevant nar inget sprids |

Notiskravet nedan star kvar i results/README.md eftersom det ar latt att gloma den dagen nagot
*ska* delas - da ligger texten redan dar.

En konsekvens varu att vara medveten om: villkorens enda vag till kommersiell nytta gar via
*"a scientific publication, open source release or to support journalism"*. Sa lange allt ar
privat finns ingen sadan vag oppen. Det ar ett medvetet val nu, och kan omprovas senare.

> **Obligatorisk notis vid publicering.** AlphaGenome Output Terms of Use, punkt 3, kräver
> "conspicuous notice" när Output eller Derivatives publiceras eller distribueras. Exakt
> formulering ur villkoren:
>
> *"By using this information, you agree to AlphaGenome Output Terms of Use found at
> http://deepmind.google.com/science/alphagenome/output-terms"*
>
> Detta gäller allt i `results/` som härrör ur AG2-anrop, och varje figur eller siffra
> som bygger på dem.

## AlphaGenome Output Terms of Use

Läst i primärkällan (PDF, version daterad 9 oktober 2026) 2026-11-22:
<https://deepmind.google.com/science/alphagenome/output-terms>

**"Output Derivatives"** är brett definierat: *"any visual representations, computational
predictions, descriptions, modifications, copies, or adaptations that are substantially derived
from Output."* Våra resultatfiler, mått och figurer är alltså Derivatives, inte bara råa
API-svar.

### 1. Icke-kommersiellt — med ett uttryckligt undantag för publicering

*"We make Output available free of charge, for non-commercial use only."*

Förbjudet är användning *"On behalf of a commercial organization or in connection with any
commercial activities, including research on behalf of commercial organizations"*.

Men villkoret fortsätter: **"in each case aside from indirectly via a scientific publication,
open source release or to support journalism."** Att publicera resultaten öppet är alltså
uttryckligen tillåtet, även om kommersiella aktörer därefter drar nytta av dem indirekt.

För OtoSwitch: akademisk publicering och öppen källkod är tillåtet. Ett bolag byggt på
AG2-output är det inte.

### 2. Förbud mot att träna modeller — bredare än vi först skrev

Tidigare version av denna fil påstod att förbudet gällde modeller som förutsäger
varianteffekter "på liknande sätt som AlphaGenome". **Det var fel, och fel åt det tillåtande
hållet.** Den faktiska lydelsen förbjuder att använda Output eller Derivatives:

*"To train machine learning models or related technology, except that you may use Output and
Output Derivatives to train models that function in a similar manner to AlphaGenome provided
the model weights and parameters for those models are used in accordance with and governed by
the AlphaGenome Model Parameters Terms of Use."*

Alltså: **all** träning av maskininlärningsmodeller på AG2-output är förbjuden. Undantaget
gäller enbart modeller som fungerar som AlphaGenome, och bara om deras vikter i sin tur lyder
under Model Parameters Terms.

Konsekvens för Plan B: **CREsted tränas enbart på uppmätt ATAC-seq.** Regeln stod redan i
CLAUDE.md av vetenskapliga skäl — att träna på modellens egen output vore cirkulärt — men den
är också ett licenskrav, och ett strängare sådant än vi trodde.

### 3. Inte för kliniska syften

*"AlphaGenome, Output and Derivatives are for theoretical modelling only. These are not
intended, validated, or approved for clinical use."*

Allt här är hypoteser för våtlabb. Inte medicinsk rådgivning.

### 4. Övrigt

Förbjudet att vilseleda om ursprung eller relation till Google, och att sprida *"misleading
claims of expertise or capability made particularly in sensitive areas (e.g., health)"*.
API-nycklar är personliga och får aldrig publiceras eller delas (därav `.env` + gitignore).

### Olöst

Atlas-sidan hänvisar till *"Permissive Use Downloadable Artifacts for Commercial and
Non-Commercial Use"* i AlphaGenome Services Additional Terms of Service. **Den formuleringen
finns inte i Output Terms**, och Services-villkoren har vi inte läst i primärkällan. Tills dess
gäller den strängare tolkningen ovan.

## Data

Rådata laddas ned från NCBI GEO och versioneras inte här — bara checksummor och härkomst i
`data/raw/*/MANIFEST.json`.

| dataset | källa |
|---|---|
| GSE150010 | NCBI GEO — enhancer decommissioning, muskoklea |
| GSE157398 | NCBI GEO — muskoklea multiomik |

## Medicinskt förbehåll

Ingenting i detta repo är medicinsk rådgivning eller underlag för behandlingsbeslut.
