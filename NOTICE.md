# Villkor för data, modeller och resultat

Koden i detta repo står under MIT (se LICENSE). Följande gäller **utöver** det och
styr vad resultaten får användas till.

## AlphaGenome 2

Resultat producerade med AlphaGenome-API:t lyder under AlphaGenome Services Additional
Terms of Service och AlphaGenome Output Terms of Use. I korthet:

- **Endast icke-kommersiell forskning.** Privatpersoner och icke-kommersiella
  organisationer. Inte kommersiell verksamhet, och inte forskning utförd åt ett företag.
- **Får inte användas för att träna modeller** som förutsäger varianteffekter på ett
  sätt som liknar AlphaGenome. Därav regeln i CLAUDE.md: CREsted tränas enbart på
  uppmätt ATAC-seq, aldrig på AG2-output.
- **Inte för kliniska syften.** Allt här är hypoteser för våtlabb, inte medicinsk rådgivning.
- API-nycklar är personliga och får aldrig publiceras eller delas.

En publikation som bygger på detta repo måste ange att resultaten lyder under
AlphaGenome Output Terms of Use.

## Data

Rådata laddas ned från NCBI GEO och versioneras inte här — bara checksummor och
härkomst i `data/raw/*/MANIFEST.json`. Datasetens egna villkor gäller vid
återpublicering.

| dataset | källa |
|---|---|
| GSE150010 | NCBI GEO, Tao et al. — enhancer decommissioning, muskoklea |
| GSE157398 | NCBI GEO — muskoklea multiomik |

## Medicinskt förbehåll

Ingenting i detta repo är medicinsk rådgivning eller underlag för behandlingsbeslut.
