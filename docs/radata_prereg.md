# Förregistrering: facitet räknas om ur rådata

Skriven 2026-12-02, **före** nedladdning av en enda FASTQ-fil och före varje beräkning.
Genombygge **mm10**. Inget kriterium nedan berör `chr6`/`chr18`.

---

## 1. Vad detta prövar

`docs/sjalvgranskning.md` punkt 1 är projektets sista obesvarade invändning:

> Allt facit kommer från `narrowPeak`-filer som artikelförfattarna producerat. Varje siffra i
> projektet ärver deras metodval.

Det gäller bokstavligt. `data/processed/peak_matrix.parquet` — modellens träningsmål, varje
`ρ`, hela klass 2-definitionen — är härledd ur `signalValue` i åtta `narrowPeak`-filer. Vi har
aldrig sett en läsning.

Den här körningen hämtar **rå-FASTQ**, bygger en egen inriktning, och räknar om täckning över
projektets **befintliga** 1 000 bp-konsensusfönster. Fönstren ändras inte; bara talen i dem
räknas om från grunden.

**Vad det inte prövar.** Att två pipelines håller med varandra visar inte att någon av dem har
rätt. Konsensusfönstren är dessutom definierade ur deras toppanrop, så *var* vi mäter ärver
fortfarande deras metod. Det är självgranskningens punkt 6, uppmätt till `ρ`-fall `0,1057`
utanför toppankring, och den här körningen rör inte den invändningen.

## 2. Vad som faktiskt finns — verifierat mot primärkälla före beslut

| fråga | svar | hur det verifierades |
|---|---|---|
| Finns bigWig eller BAM för ATAC? | **Nej** — enda supplementärfilen är `narrowPeak.gz` | GEO FTP-listning av `GSM4519366/suppl/`, HTTP 200 |
| Finns rå-läsningar? | **Ja**, 16 ATAC-körningar under `PRJNA630881` | SRA `efetch rettype=runinfo` över 81 prover |
| Finns P6-ATAC? | **Nej, inte heller som läsningar** | samtliga 16 ATAC-körningars provtitlar lästa ur SRA-XML |
| FASTQ med oberoende checksummor? | **Ja**, ENA serverar `fastq.gz` + md5 | ENA `filereport`, md5 per fil |

De 16 ATAC-körningarna är våra åtta, plus `E17HC_ATOH1_CutnRun` ×2 (felmärkta som ATAC-seq i
SRA) och `P1SC_{control,nonpermissive,permissive}_48h` ×2 vardera. **Påståendet att P6-ATAC
aldrig deponerades håller nu på läsningsnivå**, inte bara på toppnivå.

En anmärkning som hör hit, eftersom den nästan ledde fel: `https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi`
svarade `HTTP 200` med en reCAPTCHA-sida. Hade den tolkats som innehåll hade slutsatsen blivit
"inga supplementärfiler finns". Det är projektregel 12:s feltyp, och den undveks genom att byta
till FTP och E-utilities, som är maskinläsbara.

## 3. Pipeline — författarnas, så långt den är specificerad

Författarnas egen beskrivning (`GSE150010_family.soft.gz`, `!Sample_data_processing`):

> *"For ATACseq, reads were trimmed based on quality score and then aligned to reference mouse
> genome (mm10) using bowtie2. PCR-duplicates were removed by Sambamba, and then peaks were
> called by MACS2 from individual replicate using filter p value < 0.01."*

Vår pipeline, med verktygsbilder låsta på digest:

| steg | verktyg | digest |
|---|---|---|
| trimning | `fastp 1.0.1` | `sha256:d17d1ef366c69cfee83684f117bc6657ddf0c8182950c6986b11366dfcd43d9b` |
| inriktning | `bowtie2 2.5.5` | `sha256:d1f46765ab7c21ac43c5ae12f7291b80d2e07f2aba5d277eb3db5534c3f26eed` |
| sortering/täckning | `samtools 1.25` | `sha256:d9652375d1cccafca56738b2c7c4fe6c5234dd798af3c3874f96f5f49f92c8a1` |
| dedup | `sambamba 1.0.1` | `sha256:c10cc00a218b682cf8d5a255fd53a5e73ef6f5f720a12e20b354b040a6a33fe9` |
| toppanrop | `macs2 2.2.9.1` | `sha256:5009013d700d473c4aa4ceb514fd28cbe31919125578c4bc1866efcfee5ff2d2` |

Indexet byggs ur projektets **egen** `data/raw/genome/mm10.fa` (sha i manifestet), inte ur ett
hämtat färdigindex. Skälet är projektregel 7: vi vet exakt vilket bygge det är.

### 3.1 Deklarerade avvikelser — allt som skiljer och som inte är det vi mäter

Detta avsnitt finns därför att regel 13 kräver att allt som skiljer armarna skrivs ut, inte bara
det som är meningen ska skilja.

1. **Trimningsverktyg och parametrar är ospecificerade hos författarna.** Vi använder `fastp`
   med standardinställningar och automatisk adapterdetektion. Deras val är okänt.
2. **bowtie2-parametrar är ospecificerade.** Vi kör `--very-sensitive -X 2000` (`-X 2000` därför
   att ATAC-fragment regelbundet överstiger standardgränsen `500`, vilket annars kastar bort
   riktiga par).
3. **Måttet skiljer sig principiellt.** Vårt tal per fönster är summerat basdjup, djupnormaliserat
   per prov. Deras tal är MACS2:s `signalValue`, alltså *fold enrichment* mot ett lokalt `lambda`.
   Det är **inte** en monoton funktion av täckning: ett fönster i en lokalt brusig region straffas
   hos dem men inte hos oss. Detta är den största förväntade källan till oenighet, och den är
   inte ett fel i någon av pipelinerna.
4. **Ingen Tn5-skiftning (`+4/−5`)** tillämpas. Vid 1 000 bp fönsterbredd är effekten andra
   ordningen; deras val är okänt.
5. **Ingen blacklist-filtrering.** Författarna nämner ingen.
6. **`samtools bedcov` räknar basdjup, inte fragmentmittpunkter.** Ett vanligt ATAC-val är
   mittpunkter; summerat djup är en monoton proxy vid den här upplösningen.

## 4. Taket på överensstämmelse — uträknat före trösklarna

Deras värden är kvantiserade, och det sätter en **övre gräns** för hur hög en Spearman mot dem
kan bli, oavsett hur rätt vår mätning är. Taket är beräknat ur deras egen matris
(`train`-kromosomer, `n = 409 680`) som korrelationen mellan deras bundna rangordning och en
kontinuerlig ordning som är fullt förenlig med den:

| population | nivåer | största bindning | nollor | **tak för ρ** |
|---|---:|---:|---:|---:|
| `P1SC` | 4 828 | 61,6 % | 61,6 % | **0,8750** |
| `P1HC` | 804 | 36,4 % | 36,4 % | **0,9654** |
| `P21cSC` | 876 | 80,1 % | 80,1 % | **0,6971** |
| `P21uSC` | 4 481 | 58,7 % | 58,7 % | **0,8928** |
| `log2(P1SC/P1HC)` | 35 455 | 21,5 % | — | **0,9897** |

**Detta är skälet att inte sätta en absolut tröskel.** En gräns på `ρ ≥ 0,80` för alla
populationer hade fallit för `P21cSC` av ren struktur — `80,1 %` av fönstren ligger på noll — och
fallet hade sagt noll om mätningen. Trösklarna uttrycks därför som **andel av det uträknade
taket**.

Det är samma feltyp som tre gånger tidigare i projektet (regel 13), och den upptäcktes den här
gången genom att räkna upplösningen *före* låsningen i stället för efter.

## 5. Kriterier

Allt nedan beräknas på `train`- och `val`-kromosomer. `chr6`/`chr18` ingår i **inget** kriterium.

### `R0` — fungerar vår pipeline alls? *(grind: faller den tolkas inget annat)*

Två delar. `R0a` är oberoende av författarnas toppanrop; `R0b` är avsiktligt beroende av dem.

**`R0a` markörpromotorer (TSS ± 2 kb, vår egen täckning).** Panelen är vald **mot deras data
före körning**, enligt projektets egen regel att markörer inte väljs ur minnet. Fyra kandidater
föll den kontrollen och är uteslutna: `Fgfr3` (`log2 = −0,871`), `Prox1` (`−0,739`),
`Myo6` (`+0,150`) och `Ikzf2` (`+0,632`).

| roll | gener | deras `log2(P1SC/P1HC)` |
|---|---|---|
| stödjecell | `Sox2`, `Fabp7`, `Lfng`, `Hes5` | +0,933 / +11,422 / +3,899 / +1,371 |
| hårcell | `Myo7a`, `Gfi1`, `Otof`, `Ocm` | −0,944 / −1,456 / −1,334 / −2,194 |

**Krav:** i vår täckning ska medel-`log2(P1SC/P1HC)` vara `> 0` över SC-panelen och `< 0` över
HC-panelen, **och** minst `7` av `8` enskilda tecken ska stämma.

`7 av 8` och inte `8 av 8`: de två svagaste elementen ligger på `|log2| ≈ 0,94`, alltså knappt en
faktor två, och en annan normalisering kan vända ett sådant tecken. Elva log2-enheter vid `Fabp7`
kan den inte vända. Att **alla** åtta skulle vända kräver ett fel i pipelinen.

`Lfng` är dessutom reporterlinjens gen (`Lfng-GFP`, författarnas sorteringsprotokoll), så dess
tecken är en direkt kontroll av att rätt celler hamnat i rätt prov.

> *Detta kriterium misslyckas om* prover förväxlats, läspar matchats fel, fel genombygge använts
> eller inriktningen i praktiken misslyckats. Då är varje tal i `R1`–`R5` meningslöst, och
> körningen rapporteras som ett pipelinefel — inte som ett resultat om facitet.

**`R0b` klass 2-mängden (`train`, deklarerat cirkulärt).** Median `log2(P1SC/P1HC)` över de
klass 2-lika topparna ska vara `> 0` i vår täckning. Cirkulärt därför att mängden är definierad
ur deras SC-selektivitet — och det är just därför det är en pipelinekontroll och inte ett
biologiskt fynd. Det skrivs ut som sådant i rapporten.

### `R1` — håller signalen per population? *(sekundärt)*

**Krav:** Spearman(vår täckning, deras värde) `≥ 0,50 × taket` för **varje** population, med
taket ur avsnitt 4. Det ger de förhandsberäknade gränserna `0,4375` / `0,4827` / `0,3486` /
`0,4464`.

`0,50` är inte en godtycklig halva: avvikelse nummer 3 i avsnitt 3.1 — `signalValue` är fold
enrichment mot lokalt `lambda`, inte täckning — är en icke-monoton transform, och den kan
ensam kosta en stor del av rangöverensstämmelsen utan att något är fel. Under hälften av det
uppnåeliga är däremot mer än vad en känd transform rimligen förklarar.

> *Detta kriterium misslyckas om* en population visar sig bära huvudsakligen pipelinespecifikt
> innehåll. `P21cSC` är den mest utsatta (`80,1 %` nollor, lägst tak), och ett fall där betyder
> att projektets mognadskanal vilar på deras toppanrop i högre grad än på läsningarna.

### `R2` — håller **kontrasten**? *(primärt)*

**Krav:** Spearman(vår `log2(P1SC/P1HC)`, deras `log2(P1SC/P1HC)`) `≥ 0,60 × 0,9897 = 0,5938`.

Kontrasten är det primära måttet därför att det är vad modellen tränades på och vad varje
rapporterad `ρ` i projektet jämförs mot. Kvantiseringen är här nästan irrelevant (tak `0,9897`),
och det lokala `lambda` som stör `R1` kancellerar delvis, eftersom båda populationerna mäts i
samma genomiska regioner.

`0,60`: under det ligger mindre än en tredjedel av den delade rangvariansen (`0,60² = 0,36`)
gemensam mellan de två härledningarna, och då är träningsmålet i högre grad en egenskap hos
`narrowPeak`-pipelinen än hos kromatinet.

> *Detta kriterium misslyckas om* kontrasten inte är robust mot hur den härleds. Då är modellens
> träningsmål delvis en artefakt av MACS2:s bakgrundsmodell, och varje `ρ` i projektet — inklusive
> `0,408`, `0,459` och `0,3462` — ska läsas med det förbehållet utskrivet.

### `R3` — överlever modellens huvudresultat en oberoende härledning av facitet? *(primärt)*

`results/planb/model_best.pt` utvärderas på `chr13`/`chr9` mot **två** facit: deras och vårt,
över exakt samma fönster.

**Krav:** (i) `ρ(prediktion, vårt facit) > 0` med 95 %-bootstrap-CI som utesluter noll, och
(ii) det **parade** fallet `ρ(deras) − ρ(vårt)` ska vara `< 0,1057`.

`0,1057` är inte valt: det är projektets **största redan uppmätta** metodologiska degradering —
`ρ`-fallet utanför toppankrade fönster (`docs/slumpregioner_resultat.md`, självgranskningens
punkt 6). Kostar en oberoende härledning av facitet mer än den största degradering vi redan
mätt och accepterat, är det en ny storhet och inte brus.

Modellen tränades på `train`; `chr13`/`chr9` är valideringskromosomer, och memoreringens storlek
är uppmätt till `0,0097` (`docs/notch_subpop_resultat.md`). `chr6`/`chr18` berörs inte.

> *Detta kriterium misslyckas om* modellen presterar väsentligt sämre mot ett facit som härletts
> oberoende. Då har den delvis lärt sig `narrowPeak`-pipelinens signatur snarare än kromatinets
> sekvensberoende, och det är ett tungt besked som träffar hela AP1.

### `R4` — replikatöverensstämmelse ur läsningarna *(diagnostik, ingen tröskel)*

Spearman mellan våra två replikat per population, över konsensusfönster. `docs/idr_resultat.md`
mätte `11,78×`–`26,86×` överlapp på deras toppanrop; en kontinuerlig korrelation ur läsningarna
säger om det var datan eller toppanropen som satte gränsen. Ingen tröskel sätts, eftersom ingen
siffra kan motiveras i förväg.

### `R5` — eget toppanrop *(beskrivande, ingen tröskel)*

MACS2 `p < 0,01` per replikat, som författarna anger. Antal toppar och Jaccard mot deras
`narrowPeak` rapporteras. **Ingen tröskel**, därför att deras exakta MACS2-anrop är
ospecificerat (`-f BAMPE`? `--nomodel`? `--shift`?) och en tröskel på ett okänt anrop vore en
gissning med auktoritet.

## 6. Vad som rapporteras oavsett utfall

- Eh1–Eh7 ligger samtliga på `chr6`. De mäts och rapporteras i vår täckning som **beskrivande,
  utan kriterium**, och inget beslut i den här körningen beror på dem. Det skrivs här i förväg
  så att det inte kan bli ett efterhandsval.
- Täckningsmatrisen deponeras som `data/processed/radata_matrix.parquet` med manifest, så varje
  framtida körning kan välja facit explicit.
- Faller `R2` eller `R3` ersätts **inget** befintligt resultat tyst. Varje berörd siffra får ett
  utskrivet förbehåll, och det nya facitet rapporteras vid sidan av det gamla.
- Ett utfall där vårt facit ger **högre** `ρ` än deras är inte ett fel och ska inte rättas bort.

## 7. Vad detta inte ändrar

`orakel_300` står kvar som `NO-GO`. `N2` och `P2` står kvar som `FAIL`. Ingenting sägs om vuxna
celler. Testmängdens budget (`chr6`/`chr18`, två användningar) är oförändrad efter den här
körningen.

---

# Tillägg: hämtningsrutten bytt till AWS, med starkare integritetskontroll

Skrivet 2026-12-02, **före** nedladdning och före varje beräkning. **Inget kriterium ändras** —
`R0`–`R5` står ordagrant. Det som ändras är varifrån läsningarna hämtas och hur deras integritet
kontrolleras.

## Varför: uppmätt, inte antaget

| källa | en ström | fyra parallella |
|---|---:|---:|
| ENA (`ftp.sra.ebi.ac.uk`) | 0,36–0,44 MB/s | **0,03 MB/s** |
| AWS SRA Open Data (`sra-pub-run-odp`) | 1,57 MB/s | **19,3 MB/s** |
| NCBI (`sra-download.ncbi.nlm.nih.gov`) | — | HTTP 404 |

ENA blir **sämre** med fler strömmar, alltså finns ingen parallellisering att hämta där. 14 GB
fastq.gz hade tagit omkring tio timmar. AWS levererar samma läsningar som `.sra` (8,8 GB) på
minuter.

## Vad som förloras, och vad som ersätter det

ENA:s fördel var en **md5 per fastq-fil, publicerad av en annan organisation** än den som
producerade datan. `fasterq-dump`-utdata är inte byteidentisk med ENA:s fastq.gz, så den
checksumman kan inte användas på AWS-rutten.

Tre kontroller ersätter den, och tillsammans är de hårdare:

1. **`vdb-validate`** kontrollerar `.sra`-formatets **interna** checksummor, alltså att filen är
   exakt den NCBI skrev. Det är en starkare garanti än en extern md5 över en konverterad kopia.
2. **Läs- och bastal korskontrolleras** mot `spots` och `bases` i SRA:s `runinfo` **och** mot
   `read_count`/`base_count` i ENA:s `filereport` — två oberoende metadatakällor. En avvikelse på
   en enda läsning stoppar körningen.
3. **sha256 över `.sra`-filen** skrivs i vårt eget manifest, så framtida körningar kan bevisa att
   de läste samma byte.

## Följd för pipelinen

`.sra` behålls som arkiverad rådata (`data/raw/GSE150010_sra/`, gitignorerad). FASTQ skapas med
`fasterq-dump` **per körning inne i inriktningssteget** och raderas direkt efteråt, eftersom
okomprimerad FASTQ för alla åtta körningarna är omkring 45 GB medan `.sra` är 8,8 GB.

Verktyg: `sra-tools 3.4.1`,
digest `sha256:a0bea7ab01218629ac25ecec77e35f30ededf330aeb8820eada5b13af6e1edcb`.

Avvikelse 1 i avsnitt 3.1 står kvar oförändrad: `fastp` körs på `fasterq-dump`-utdata precis som
den hade körts på ENA:s fastq.

---

# Tillägg: `sra-tools 3.4.1` är trasig i denna miljö, `3.2.1` används

Skrivet 2026-12-02, **före** varje beräkning. Inget kriterium ändras.

`sra-tools 3.4.1` segfaultar på **alla** verktyg i den här miljön — `vdb-validate`, `vdb-dump`
och `sra-stat` — oberoende av om containern körs som anroparen eller som root, och oberoende av
om `HOME` är skrivbart. Felet är alltså verktyget, inte filerna och inte behörigheterna.

Att filerna är hela verifierades på två oberoende sätt innan versionen byttes, så slutsatsen inte
vilar på att ett nytt verktyg råkade säga ja:

1. **Storlek mot metadata.** Alla åtta `.sra`-filerna matchar `size_MB` ur SRA:s `runinfo` med
   kvot `1,000`–`1,001`.
2. **`sra-tools 3.2.1` läser samma filer utan problem** och ger rätt tal: `SRR11714299` har
   `12 144 408` läspar och `911 468 879` baser, vilket stämmer mot både SRA och ENA.
   `vdb-validate 3.2.1` rapporterar `md5 ok` för varje kolumn och `is consistent`.

**Låst:** `sra-tools 3.2.1`,
digest `sha256:d388f70b57293aaaab21275ebfc7e6bde9f51103561cda9a36cb410375c12179`.

Detta är värt att skriva ned av ett skäl utöver spårbarheten: ett segfaultande
integritetsverktyg ser ut som en trasig nedladdning. Hade jag läst det som "filen är korrupt"
hade jag hämtat om 8,6 GB och fått samma fel igen. Ett verktyg som faller är inte ett utfall om
datan — samma feltyp som projektregel 12 beskriver, fast i verktygslagret.
