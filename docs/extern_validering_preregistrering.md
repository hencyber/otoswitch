# Extern validering — förregistrering

**Låses av commiten som inför denna fil, före all analys av GSE157398.**

## Varför detta är den viktigaste kvarvarande frågan

Allt vi visat bygger på GSE150010: ett labb, ett protokoll, en peak-caller. Kromosomhållen
uppdelning hindrar sekvensläckage men inte batch- eller protokolleffekter. Om modellen lärt
sig GSE150010:s egenheter snarare än innerörats biologi syns det bara här.

## Datamängden är genuint extern

| | GSE150010 (träning) | GSE157398 (extern test) |
|---|---|---|
| labb | Neil Segil, USC | Waldhaus / Wang; kontakt Rivera, Mass General Brigham |
| metod | sorterade populationer, bulk-ATAC | scATAC-seq, 1 367 celler, 106 254 toppar |
| ålder | P1 / P21 | P2 |
| bygge | mm10 | mm10 |

Olika labb, olika institutioner, olika metod. Det är den starkaste externa validering som
finns tillgänglig för denna vävnad.

## Problemet: celltyperna måste härledas

GEO levererar toppar, streckkoder och matris — **ingen celltypsannotering**. Musen bär
`Fgfr3-iCre; Ai14; Atoh1-GFP`, alltså genetisk märkning av stödje- respektive hårceller, men
den informationen följer inte med i filerna.

Vi måste därför dela cellerna själva. Det är analysens svagaste led och måste valideras,
inte antas.

### Uppdelningsregel, fastlagd i förväg

Per cell beräknas en poäng som summan av läsningar i toppar inom ±5 kb från TSS för:

- **Hårcellsmarkörer (delning):** *Atoh1*, *Pou4f3*
- **Stödjecellsmarkörer (delning):** *Sox2*, *Fgfr3*

Celler sorteras på differensen (HC-poäng − SC-poäng). Översta tredjedelen blir HC-gruppen,
understa tredjedelen SC-gruppen, mittersta tredjedelen kastas. Fast tredjedelsindelning,
ingen tröskeljustering.

### Valideringssteg — måste passera innan huvudanalysen körs

Celltypningen valideras på **oberoende markörer som inte användes för delningen**:

- HC-gruppen ska ha högre tillgänglighet vid *Myo6*, *Myo7a*
- SC-gruppen ska ha högre tillgänglighet vid *Lfng*, *Hes5*

Båda riktningarna måste stämma. Gör de inte det är celltypningen fel, och **huvudanalysen
körs inte** — då rapporteras att extern validering inte kunde genomföras med denna metod,
inte ett negativt resultat om modellen.

### Uteslutning för att undvika cirkularitet

Alla toppar inom ±50 kb från *Atoh1*, *Pou4f3*, *Sox2*, *Fgfr3* utesluts ur huvudanalysen.
Cellerna delades på dessa loci; att sedan mäta modellens träffsäkerhet där vore cirkulärt.

## Huvudanalysen

Pseudobulk per grupp (summa läsningar per topp, normaliserat till medelvärde 1). Modellen
förutsäger per topp, och måttet är detsamma som tidigare: Spearman ρ mellan predikterad
log2(SC/HC) och uppmätt log2(SC/HC).

Samma fyra kontrollarmar som alltid: naiv medelaktivitet, fel kontrast (P21c mot P21u),
sekvens-GC, permuterade etiketter.

Modellen är den redan tränade — **ingen omträning, ingen finjustering** på denna data.
Alla tre frön utvärderas, och medelvärde med spridning rapporteras.

## Kriterier — fastlagda före analys

**Extern validering godkänd** kräver samtliga:

1. Valideringssteget ovan passerar i båda riktningarna.
2. ρ ≥ **0,25** på den externa datamängden, medelvärde över tre frön.
3. Slår alla fyra kontrollarmar med icke-överlappande 95 %-CI.
4. Alla tre frön ger ρ > 0.

Tröskeln 0,25 är satt **lägre** än 0,35 på den interna testmängden, av tre uttalade skäl:
scATAC-pseudobulk är brusigare än sorterad bulk-ATAC, celltypningen är härledd i stället för
genetiskt sorterad, och P2 skiljer sig något från P1. Ett tapp är väntat. Att kräva samma
nivå vore att sätta upp testet för att misslyckas.

**Ej godkänd** → modellen generaliserar inte över experiment, och huvudresultatet ska därefter
alltid rapporteras med den begränsningen. Ingen omträning för att rädda siffran.

## Vad som inte får göras

- Ingen justering av uppdelningsregeln efter att ha sett ρ.
- Ingen omträning eller finjustering på GSE157398.
- Ingen uteslutning av celler eller toppar utöver vad som står ovan.
- Analysen körs **en gång**.
