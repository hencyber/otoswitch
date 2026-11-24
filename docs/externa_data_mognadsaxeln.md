# Extern data för mognadsaxeln: vad som finns publicerat

**Sökt:** 2026-11-23, efter att både del 1 och den genomtäckande klass 2-analysen gett NO-GO och
syntesen konstaterat att det avgörande måttet saknas i GSE150010.

Varje accession och varje filstorlek nedan är kontrollerad mot GEO:s egna poster, inte mot minnet
eller mot en sammanfattning.

---

## Kort

**Accessibility-axeln är löst.** GSE224563 (Nguyen et al., *PNAS* 2023) har sorterade
stödjeceller vid **P1, P8 och P21** med både en tillgänglighetsmätning (CUTAC) och H3K4me1 —
som **bigWig**, alltså kontinuerlig täckning, inte toppanrop. Samma genombygge som vårt (mm10).

**H3K27ac-axeln är det inte.** Uttömmande sökning i GEO: H3K27ac från sorterade kokleära
stödjeceller finns **enbart vid P1**. Ingenstans vid P6 eller senare.

Dessutom: bigWig löser det andra hindret från klass 2-analysen — med kontinuerlig täckning
behövs ingen pseudocount, och kvoter blir ändliga.

---

## 1. Hur sökningen gjordes

GEO E-utilities mot `db=gds`, antal träffar:

| sökning | träffar |
|---|---|
| `cochlea AND ATAC AND mouse[orgn]` | 66 |
| `"organ of Corti" AND ATAC` | 12 |
| `cochlea AND H3K27ac` | 37 |
| `"inner ear" AND H3K27ac` | 14 |
| `"supporting cell" AND H3K27ac` | 0 |

Alla mus-serier i H3K27ac-träffarna gicks igenom på provnivå. Plus litteratursökning.

---

## 2. Huvudfyndet: GSE224563

**Nguyen et al., "DNA methylation in the mouse cochlea promotes maturation of supporting cells
and contributes to the failure of hair cell regeneration", *PNAS* 2023.**
DOI `10.1073/pnas.2300839120`, PMID `37549271`. 52 prover, **mm10 / GRCm38**.

### Mognadsaxeln i sorterade stödjeceller

| märke | P1 SC | P8 SC | P21 SC |
|---|---|---|---|
| **CUTAC H3K4me2** (tillgänglighet) | ✓✓ | ✓✓ | ✓✓ |
| **H3K4me1** | ✓✓ | ✓✓ | ✓✓ |
| **H3K27me3** | ✓✓ | ✓✓ | ✓✓ |
| **WGBS** (metylering) | ✓✓ | – (P6 ✓✓) | ✓✓ |

Två replikat per ruta. Dessutom P1 HC (CUTAC, H3K4me1, H3K4me3, H3K27me3, WGBS), E13.5
prosensoriskt, och P0/P6 SC efter DAPT.

### Verifierade filer — alla 14 vi behöver, alla bigWig

| prov | GSM | storlek |
|---|---|---|
| P1_SC_H3K4me1 rep1 / rep2 | GSM7026018 / 19 | 15,4 / 30,2 Mb |
| P8_SC_H3K4me1 rep1 / rep2 | GSM7026028 / 29 | 35,1 / 34,5 Mb |
| P21_SC_H3K4me1 rep1 / rep2 | GSM7026030 / 31 | 15,6 / 13,2 Mb |
| P1_HC_CUTAC rep1 / rep2 | GSM7026032 / 33 | 44,2 / 63,3 Mb |
| P1_SC_CUTAC rep1 / rep2 | GSM7026034 / 35 | 30,3 / 9,0 Mb |
| P8_SC_CUTAC rep1 / rep2 | GSM7026036 / 37 | 21,7 / 37,6 Mb |
| P21_SC_CUTAC rep1 / rep2 | GSM7026038 / 39 | 2,3 / 6,7 Mb |

**Totalt 359 MB.** `pyBigWig 0.3.30` finns redan i `.venv` — inga nya verktyg behövs.

En anmärkning om verifieringen: NCBI:s FTP-spegel svarade `403` på slumpmässigt olika filer vid
varje försök. Det såg först ut som saknade filer. Vid omkörning flyttade felen sig, vilket
avslöjade ren hastighetsbegränsning — och GEO:s egen nedladdningssida
(`/geo/download/?acc=GSM...`) bekräftade samtliga 14. **Ett `403` är inte ett besked om att en
fil saknas.** Samma sorts falska negativ som regel 12 finns för.

### Enkelcellsdata i samma serie

| prov | fil |
|---|---|
| P1 cochlea scMultiome ATAC + RNA | `atac_fragments.tsv.gz`, 1 052 MB |
| P8 cochlea scMultiome ATAC + RNA | fragmentfil |
| **P70 wildtype** scMultiome ATAC + RNA | fragmentfil |
| **P70 deafened** scMultiome ATAC + RNA | fragmentfil |

Fragmentfiler, inte toppmatriser — alltså aggregerbart per celltyp med egen klustring.

---

## 3. Varför detta är precis vad som fattades

Tre saker låser upp samtidigt.

**1. Tillgänglighet vid P8 och P21 i sorterade stödjeceller.** Det var det som inte fanns.
GSE150010 har ATAC vid P1 och P21 men **inte vid P6**, och H3K27ac bara vid P1. CUTAC vid P1, P8,
P21 ger den axel vi försökte mäta. P8 ligger nära det P6-fönster litteraturen pekar på.

**2. Oberoende replikering av vårt negativa resultat.** H3K4me1 vid P1, P8 och P21 SC — samma
märke vi mätte, **annat labb, annat protokoll** (CUT&Tag mot CUT&RUN), egen sortering. Om vårt
fynd (klass 2-lika toppar tappar *mindre* H3K4me1 än matchad bakgrund) håller där också, är det
inte en artefakt av Tao et al:s toppanrop. Det är den starkaste kontroll som finns att få.

**3. bigWig i stället för toppanrop.** Hela DiffBind-problemet i klass 2-analysen kom av att en
topp utan anrop i P1HC fick värdet 0 i stället för sin faktiska täckning. Med kontinuerlig
täckning försvinner det. Det är också den metod artikeln själv använde (`bigwigCompare`).

**4. Vuxen och *dövad* vuxen stödjecell.** P70 wildtype mot P70 deafened scMultiome ATAC. Enligt
artikelns sammanfattning återställer hårcellsförlust i en kroniskt dövad modell tillgängligheten
**delvis**. Det är OtoSwitch:s faktiska målcell — den skadade vuxna stödjecellen — och den finns
mätt.

### Och artikelns egen formulering är värd att notera

Sammanfattningen säger att förlusten av transdifferentieringsförmåga tidigare kopplats
*"in part"* till H3K4me1-dekommissionering, och lägger fram DNA-metylering som det som ersätter
H3K27me3-repression i mogna stödjeceller.

Fältet har alltså självt flyttat sig bort från H3K4me1 som hela förklaringen. **Vårt negativa
resultat ligger i linje med den rörelsen, inte emot den.** Det är ingen validering av vår
mätning — men det gör utfallet mindre överraskande än det såg ut igår.

---

## 4. H3K27ac efter P1 finns inte

Uttömmande genomgång av samtliga mus-serier i GEO med H3K27ac och koklea/inneröra:

| serie | H3K27ac finns vid | sorterat? |
|---|---|---|
| GSE150010 (Tao) | P1 SC, P1 HC, P1 SC +48 h | ja |
| GSE149254 (Yap/Tead) | E12,0 PG, E13,5 PG | ja |
| GSE150386 / GSE150391 (POU4F3) | P1 HC | ja |
| **GSE305205** (kromatinarkitektur) | **P0** hel koklea | nej |
| **GSE303887** (SIX1 adult) | **vuxen** hel koklea, 1 replikat + IgG | **nej** |
| GSE108130 (Six1) | embryo / koklea, ålder oklar | nej |

**Sorterad stödjecell med H3K27ac finns bara vid P1.** Det enda vuxna H3K27ac är hel koklea i ett
replikat (GSE303887) — där blandas hårceller, stödjeceller, *stria vascularis* och neuron, så det
kan inte bära en stödjecellsspecifik fråga.

Slutsatsen från syntesen står därmed: **den tvåstegshypotesen — priming kvar, acetylering borta —
går inte att pröva med publicerad data.** Men CUTAC mäter tillgänglighet, vilket är det andra
ledet i samma hypotes och närmare artikelns eget mått.

---

## 5. Vad detta inte löser

1. **CUTAC är inte ATAC.** H3K4me2-riktad klyvning vid tillgängligt kromatin. Korrelerar med ATAC
   men är ett eget mått, och måste behandlas så — inte tystas in som "ATAC".
2. **Fortfarande ingen P6.** P8 i stället. Litteraturen placerar klass 2-stängningen mellan P1 och
   P6; P8 ligger efter fönstret, inte i det.
3. **Replikatobalansen är stor.** P21_SC_CUTAC rep1 är 2,3 Mb mot rep2:s 6,7 Mb; P1_SC_CUTAC rep1
   30,3 Mb mot rep2:s 9,0 Mb. Filstorlek är inte djup, men en 3-faldig skillnad är en varningsflagga
   som måste kvantifieras som replikatkonkordans innan något mäts — exakt som vi gjorde för
   GSE150010 (0,56–0,63).
4. **Annan sortering, annat labb.** Fördelen för replikering är nackdelen för jämförbarhet.
   Batcheffekt mot GSE150010 kan inte uteslutas, så de två serierna får inte blandas i en och
   samma mätning.
5. **Ingen H3K27ac efter P1.** Se ovan.

---

## 6. Nästa steg, om det ska göras

Egen förregistrering krävs, och den har två delar som ska hållas isär:

**A. Replikering.** Håller vårt H3K4me1-resultat i GSE224563? Samma fråga, samma märke, annat
labb. Här finns en förregistrerad förväntan att mäta mot — vilket är ovanligt och värdefullt:
klass 2-lika toppar ska tappa *mindre* H3K4me1 än matchad bakgrund. En replikering med en
riktning förutsagd i förväg är ett starkare test än någonting vi hittills kört.

**B. Den nya frågan.** Stänger klass 2-lika toppar sin *tillgänglighet* (CUTAC) P1 → P8 → P21,
mer än matchad bakgrund? Det är den fråga del 1 och klass 2-analysen inte kunde ställa.

Ordningen spelar roll. A först: faller replikeringen vet vi inte vad vi mäter i B.

Före bådadera: replikatkonkordans per prov och ålder, som i `maturity_part1`. Reproducerbarhetstaket
sätter trösklarna, inte en gissning.

## Källor

- [Nguyen et al., PNAS 2023 (DOI 10.1073/pnas.2300839120)](https://www.pnas.org/doi/10.1073/pnas.2300839120)
  · [PubMed 37549271](https://pubmed.ncbi.nlm.nih.gov/37549271/)
- GEO: [GSE224563](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE224563),
  [GSE182202](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE182202),
  [GSE303887](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE303887),
  [GSE305205](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305205)
- [Tao et al., Dev Cell 2021 (GSE150010), PubMed 34331868](https://pubmed.ncbi.nlm.nih.gov/34331868/)

---

## 7. Nedladdat och QC:at 2026-11-24

Samtliga 14 bigWig hämtade (359,2 MB), `scripts/download_gse224563.py`, manifest med sha256 per
fil. **14/14 sha256 OK**, och **14/14 har mm10-kromosomlängder** (chr1 = 195 471 971; mm39 skulle
ge 195 154 279). Genombygget är alltså verifierat mot kromosomlängd, inte bara mot GEO:s etikett.

NCBI gav `403` på fyra av fjorton filer under nedladdningen. Backoffen löste samtliga — ett `403`
är hastighetsbegränsning, inte en saknad fil.

### QC-utfallet ändrar planen

`scripts/qc_gse224563.py`, replikatkonkordans på chr6+chr18, 1 kb-bins, bins > 0 i båda:

| stadium | märke | n bins | alla | topp 25 % | topp 10 % |
|---|---|---|---|---|---|
| P1SC | **H3K4me1** | 80 175 | **0,633** | +0,480 | +0,328 |
| P8SC | **H3K4me1** | 132 193 | **0,673** | +0,745 | +0,681 |
| P21SC | **H3K4me1** | 48 367 | **0,684** | +0,513 | +0,423 |
| P1HC | CUTAC | 206 812 | 0,125 | **−0,358** | **−0,357** |
| P1SC | CUTAC | 48 178 | 0,169 | −0,138 | +0,046 |
| P8SC | CUTAC | 116 789 | 0,163 | **−0,261** | **−0,202** |
| P21SC | CUTAC | 5 597 | 0,128 | **−0,295** | **−0,338** |

**H3K4me1 håller. CUTAC gör det inte.**

H3K4me1 ger 0,633–0,684 — i princip identiskt med vår egen mätning på GSE150010 (0,629 / 0,560 /
0,563), fast annat labb och annat protokoll. Två oberoende dataset, samma reproducerbarhetstak.
Det är en stark ömsesidig validering av båda.

CUTAC ger 0,125–0,169 totalt, och **negativ korrelation i de starkaste binsen** (−0,20 till
−0,36). Det är inte låg styrka — det är signaturen av ingen delad signal: replikatens toppar
ligger på olika ställen. P21SC CUTAC har dessutom bara 5 597 användbara bins mot P1HC:s 206 812,
en 37-faldig skillnad, vilket stämmer med att P21-filerna är 2,3 och 6,7 MB mot upp till 63 MB.

Kontrollen gjordes vid både 200 bp och 1 kb, och vid båda upplösningarna håller mönstret.
**Det är alltså inte en artefakt av binningen** — det var den misstanke som motiverade kontrollen,
eftersom CUTAC är punktat och H3K4me1 brett.

### En rättelse av mitt eget användbarhetskriterium

Första versionen krävde att konkordansen skulle **stiga** mot de starkaste binsen. Den regeln
förkastade P1SC- och P21SC-H3K4me1 trots konkordans på 0,63 och 0,68, och den var fel: urvalet
"hög i något av replikaten" ger områdesbegränsning, så korrelationen sjunker mot toppen även för
äkta signal. Bara P8SC råkade stiga.

Det diagnostiska är **negativ** korrelation. Kriteriet ändrades till "≥ 0,40 totalt och fortsatt
positiv i topp 10 %", och ändringen är gjord efter att siffrorna setts. Det är tillåtet här —
detta är en QC-regel om datans användbarhet, inte ett förregistrerat hypoteskriterium — men det
ska stå, inte passera tyst.

### Konsekvens

| arm | status |
|---|---|
| **Replikering av vårt H3K4me1-resultat** (P1 → P8 → P21) | **Användbar.** Går att förregistrera. |
| **Accessibility-axeln via CUTAC** | **Inte användbar** ur dessa bigWig. |

Det var accessibility-armen som var hela skälet att leta efter datan. Den faller på
reproducerbarhet, inte på biologi.

**Kvarstående väg till tillgänglighet:** scMultiome ATAC-fragmentfilerna i samma serie — P1, P8,
P70 wildtype och **P70 dövad**. Det är verkliga ATAC-fragment, aggregerbara per celltyp med egen
klustring, och inte beroende av de CUTAC-bigWig som nu visat sig oanvändbara. Pris: ~1 GB per
prov och en egen celltypningspipeline, med klustringens lärdom att hårcellssidan måste bära
separationen (Ocm 47,3×).

Att detta upptäcktes **före** förregistreringen och inte efter är hela poängen med att mäta
replikatkonkordans först.

---

## 8. Multiome-grinden 2026-11-24: fragmentfilerna hämtas inte

De fyra multiome-`.h5` hämtades först (199 MB), eftersom ett 10x multiome-h5 bär **båda**
modaliteterna för samma celler — genuttryck för celltypning och en toppmatris för tillgänglighet.
Fragmentfilerna är 5 GB och behövs bara om man vill anropa toppar vid egna regioner. Ordningen
var en avsiktlig grind: går stödjeceller inte att identifiera finns ingen mognadsaxel att mäta,
och 5 GB vore bortkastade.

4/4 sha256 OK, båda modaliteterna närvarande (`Gene Expression`, `Peaks`), mm10.

### Grinden faller

`scripts/gate_multiome_celltypes.py`, driven av genuttryck (klustringens lärdom), Leiden på
PCA, markörpanel per celltyp:

| stadium | celler | stödjecell | hårcell |
|---|---|---|---|
| P1 | 10 043 | **OK** | **OK** |
| P8 | 9 673 | EJ | EJ (22 celler) |
| P70 wildtype | **396** | EJ | EJ |
| P70 deafened | **754** | EJ | EJ |

### Varför — och det är inte mitt kriterium som faller

Mitt första kriterium var "≥ 3× anrikning mot övriga celler". Vid P70wt annoterades **alla sex
kluster** som stödjecell, vilket gör en kvot mot övriga meningslös per konstruktion. Det var
alltså värt att kontrollera om nejet var en artefakt. Absoluta markörnivåer:

| stadium | celler | Sox2+ | Hes5+ | Pou4f3+ | Atoh1+ | Mpz+ | Epcam/Krt8 > 0,5 |
|---|---|---|---|---|---|---|---|
| P8 | 9 673 | 7,5 % | 2,3 % | 1,2 % | 0,6 % | **51,9 %** | 24 % |
| P70wt | 396 | 15,7 % | 0,3 % | 0,3 % | **0,0 %** | 3,3 % | **41 %** |
| P70deaf | 754 | 30,6 % | 0,1 % | 0,0 % | **0,0 %** | 2,9 % | **48 %** |

Nejet är verkligt, men av en annan orsak än kriteriet antydde:

1. **Multiome-proven är hel koklea, inte sorterad sensorisk epitel.** Vid P8 är **51,9 % av
   cellerna Mpz+** — Schwannceller. Mesenkym och Schwann dominerar. Den sensoriska epitelen är
   en liten minoritet.
2. **Vid P70 finns inga hårceller alls** (Pou4f3 och Atoh1 i 0,0 % av cellerna). Det finns ingen
   celltypsaxel att mäta där.
3. **Cellantalet är för litet.** 396 och 754 celler totalt, varav Sox2+ 15,7 % och 30,6 % — alltså
   ungefär 60 respektive 230 kandidater. Att jämföra med GSE157398:s 1 367 FACS-sorterade celler,
   där vår egen klustring ändå förkastades två gånger.

**Att Hes5 är frånvarande vid P70 är sannolikt väntad biologi, inte ett argument.** Hes5 är ett
Notch-mål i neonatala stödjeceller och sjunker med mognaden. Det får inte användas som bevis för
att Sox2+-cellerna inte är stödjeceller.

**Och en ärlig avgränsning:** författarna identifierade uppenbarligen stödjeceller i dessa prover
— det är grunden för deras slutsats om dövade möss. Att vi inte kan isolera en användbar
population säger i första hand något om vår markörpanel och vårt cellantal, inte nödvändigtvis
om deras analys. Påståendet här är begränsat: **med vår panel och vid dessa cellantal går det
inte att få ut en stödjecellspopulation av användbar storlek.**

### Beslut

**Fragmentfilerna (~5 GB) hämtas inte.** Begränsningen sitter i cellpreparationen, inte i
filformatet — fragment av samma celler löser varken frånvaron av hårceller vid P70 eller de 396
cellerna.

### Rättelse av avsnitt 3 och 6 i detta dokument

Där skrev jag att scMultiome-fragmenten var "den enda kvarvarande vägen till tillgänglighet vid
mogna åldrar" och att "P70-dövad är OtoSwitch:s faktiska målcell — den skadade vuxna
stödjecellen — och den finns mätt".

**Det var för optimistiskt.** Datan finns, men den bär inte den frågan: 754 celler hel koklea,
48 % icke-sensorisk epitel, noll hårceller. Jag skrev det efter att ha läst provlistan och
artikelns sammanfattning, innan jag hade mätt något i filerna. Det är precis den sortens
andrahandsoptimism som regel 12 finns för.
