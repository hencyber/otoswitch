# AP1 — förregistrerad analysplan (v2)

**Status:** utkast. Låses genom commit innan första prediktionen körs.
**Regel:** trösklarna nedan får inte ändras efter att resultat setts. Git-historiken är beviset.

Version 1 byggde på att konditionera AG2 på mus-scRNA (P1 vs P21). Den planen är ogiltig:
`cell_conditioning` är spärrat till människa, och AG2:s enda koklea-condition saknar
åldersparameter. Se `docs/decisions.md`. Denna version testar det modellen faktiskt kan göra.

---

## Vad vi vet innan vi börjar

**AG2 har tre koklea-conditions för mus**, alla med `imputed_exploratory` för varje
epigenomiskt spår (modellens svagaste tillitsnivå; endast CAGE är `observed`):

| condition | celltyp |
|---|---|
| `UBERON:0002227_CL:0002490` | organ of Corti **supporting cell** |
| `UBERON:0002227_CL:0000589` | cochlear **inner hair cell** |
| `UBERON:0000395` | cochlear ganglion (vävnad) |

**Facit finns i GSE150010** (mm10, sorterade populationer, 2 replikat per assay):
P1SC, P1HC, P21cSC, P21uSC. Samma genombygge som AG2 använder.

**Människa har noll inneröre-conditions** av 2799. Det är luckan AP2 ska fylla — och skälet
till att valideringen måste ske i mus.

---

## Den vetenskapliga frågan

> Kan AlphaGenome 2, vars koklea-prediktioner är märkta `imputed_exploratory`, skilja
> **stödjecell** från **hårcell** i vuxen-relevant kokleär kromatin på ett sätt som matchar
> uppmätt ATAC — och är den skillnaden specifik för koklea?

Ingen har publikt besvarat detta. Svaret styr om AP2 är meningsfull.

---

## Test 1 (primärt): celltypsaxeln SC vs HC

**Prediktion:** `predict_interval(organism=MUS_MUSCULUS, condition=<SC|HC>,
requested_outputs=[ATAC, CHIP_HISTONE], interval=1 Mb)`. Ingen mätdata matas in.

**Facit:** uppmätt ATAC, P1SC mot P1HC (GSE150010).

**Primärmått — delta mot delta:**

> Spearman ρ mellan *predikterad* log-kvot (SC/HC) och *uppmätt* log-kvot (P1SC/P1HC),
> över förhandsdefinierade regioner.

Nivåkorrelation (predikterad mot uppmätt absolut signal) rapporteras som sekundärmått. Den är
uppblåst av promotorer och CpG-öar och får aldrig vara rubriken.

**Sekundärmått:** AUROC för att klassificera SC-specifika mot HC-specifika toppar.

### Tre regionmängder, rapporterade var för sig

| mängd | definition | partiskhet |
|---|---|---|
| **A. Oberoende** | unionen av alla ATAC-toppar i båda populationerna, kaklad i 2 kb-fönster | ingen |
| **B. Förspecificerad** | ±500 kb runt *Atoh1*, *Pou4f3*, *Gfi1*, *Lfng* ur `data/regions.json` | vald ur litteratur, före resultat |
| **C. Facitdefinierad** | de 1000 mest differentiella topparna mellan P1SC och P1HC | **urvalet använder facit** — redovisas alltid som sådant |

Mängd A är huvudresultatet. C får aldrig presenteras utan A bredvid.

## Test 2: vävnadsspecificitet (koklea mot utrikel)

AG2 har en condition för *kokleär* stödjecell, ingen för utrikulär. Facit finns för båda
(P21cSC och P21uSC, samma ålder, samma assay).

**Hypotes:** prediktionen för kokleär stödjecell ska korrelera **bättre** med P21cSC än med
P21uSC.

Detta är projektets skarpaste specificitetstest. En modell som bara lärt sig "generisk
sinnesepitel-kromatin" klarar det inte. Rapporteras som skillnad i ρ med bootstrap-CI över
regioner.

## Test 3 (beskrivande, ej kontrollerat): ålder

AG2 kan inte betingas på ålder. Vi kan bara fråga: liknar modellens enda koklea-SC-prediktion
mer P1SC eller P21cSC? Rapporteras som observation, aldrig som ett test av om modellen
"förstår mognad". Får inte ingå i Go/No-Go.

---

## Obligatoriska kontrollarmar

Ingen siffra rapporteras utan alla fyra. Kontrollerna körs på exakt samma regioner och mått.

| arm | vad den utesluter | förväntan |
|---|---|---|
| **Fel celltyp:** condition = lever + hjärna | att prediktionen är celltypsgenerisk | klart sämre än koklea |
| **Permuterade etiketter:** facitetiketter blandade | bakgrundsnivå från regionstruktur | ρ ≈ 0 |
| **Naiv baslinje:** medel-ATAC över alla conditions | att vi slår "gissa genomsnittet" | klart sämre |
| **Sekvensbaslinje:** GC-halt + avstånd till TSS | att vi slår trivial sekvensstatistik | klart sämre |

Konfidensintervall genom bootstrap över regioner, n = 1000.

---

## Go / No-Go — fastställt före körning

**Go till AP2** kräver samtliga fyra:

1. **Test 1, mängd A:** delta-ρ ≥ **0,30**, nedre 95 %-CI > 0.
2. **Test 1:** huvudsignalen slår alla fyra kontrollarmar med icke-överlappande 95 %-CI.
3. **Test 2:** ρ(koklea) > ρ(utrikel), skillnadens 95 %-CI utesluter 0.
4. **Riktning:** tecknet stämmer vid de förspecificerade generna i mängd B. Ett mått som pekar
   åt fel håll ogiltigförklarar resultatet oavsett storlek.

Tröskeln 0,30 är satt lägre än v1:s 0,40 av ett uttalat skäl: samtliga koklea-spår är
`imputed_exploratory`, och vi jämför över en åldersskillnad (modellens condition är ålderslös,
facit är P1). Tröskeln är förhandlad **innan** data setts och ändras inte efteråt.

**No-Go → Plan B:** lokal CREsted-modell tränad **enbart på uppmätt ATAC** (aldrig på AG2:s
output — se licensvillkoren i `decisions.md`). Publiceras som negativt fynd: första publika
kvantifieringen av AG2:s domängräns mot innerörat.

Ingen tredje kategori. Inget "nästan". Inga justerade trösklar.

---

## Reproducerbarhet

Varje körning skriver `results/ap1_<tidsstämpel>.json` med: git-commit, `alphagenome.__version__`,
genombygge, condition-strängar, dataset-ID och filchecksummor, regionmängd och dess storlek,
slumpfrön, samtliga mått per arm med CI, samt körtid. En körning som inte kan återskapas ur den
filen räknas inte som ett resultat.

## Kvarstående innan planen låses

1. ~~Bekräfta att `predict_interval` returnerar ATAC för dessa conditions.~~ **Klart 2026-11-22:**
   anropet lyckas. 100 kb-fönstret är 131 072 bp, ATAC returneras i **1 bp-upplösning** med två
   spår (ENCODE paired-ended och single-ended). Metadatan bär `imputation_mode:
   imputed_exploratory`, så tillitsnivån följer med i varje resultat och kan loggas automatiskt.
2. Klass 2-enhancerkoordinater ur PNAS 2024, lästa ur primärkällan. Tills dess används mängd B
   som ±500 kb-fönster runt genkroppar, inte som "enhancers".
3. Granska de två misstänkta koordinaterna (Sox2 mm10, POU4F3 hg38).
