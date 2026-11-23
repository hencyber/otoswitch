# Förregistrering: replikering av H3K4me1-resultatet i GSE224563

**Skriven:** 2026-11-24, före mätning. **Committas före första körningen.**

---

## 1. Vad som replikeras

Den genomtäckande klass 2-analysen gav ett oväntat utfall: klass 2-lika toppar tappar **mindre**
H3K4me1 mellan P1 och P6 än matchad bakgrund.

| mängd | n | median log2(P1SC/P6SC) |
|---|---|---|
| klass 2-lika | 4 567 | +0,443 |
| kalibermatchad bakgrund | 4 212 | +0,705 |
| **skillnad** | | **−0,262** (p = 1,0000 enkelsidigt mot hypotesen) |

*Källa: `results/klass2_genomtackande_20261123-232520.json`, förregistrering `ef05308`.*

Det bygger på ett enda dataset (GSE150010, Tao et al.) och på författarnas toppanrop. Två
förklaringar står öppna:

1. **Verklig biologi.** Klass 2-enhancers behåller sin priming medan tillgängligheten stängs —
   förenligt med en tvåstegsmodell.
2. **Artefakt av GSE150010.** Toppanropen, djupskillnaderna eller sorteringen i just den studien.

GSE224563 (Nguyen et al., *PNAS* 2023) skiljer dem åt: **annat labb, annat protokoll** (CUT&Tag
mot CUT&RUN), egen sortering, samma märke, samma genombygge (mm10), tre åldrar (P1, P8, P21).

---

## 2. Förutsagd riktning — detta är testets styrka

**Prediktion, låst nu:** skillnaden (klass 2-lika minus matchad bakgrund) i
log2(P1SC/P8SC) H3K4me1 är **negativ**.

Det är ovanligt för det här projektet att ha en riktning förutsagd före mätning. Ett
replikeringstest med förutsagd riktning är starkare än varje enskild analys vi hittills kört:
det kan inte räddas av en efterhandstolkning, eftersom båda utfallen är definierade i förväg.

Om skillnaden blir **positiv** är vårt ursprungsresultat inte replikerat, och klass 2-mängden —
som är definierad ur GSE150010:s ATAC — blir suspekt. Det skulle också innebära att varje
framtida analys som använder den mängden ärver problemet, inklusive scATAC-spåret.

---

## 3. Data och reproducerbarhetstak

Nedladdat och QC:at: `docs/externa_data_mognadsaxeln.md` avsnitt 7,
`results/qc_gse224563_*.json`. 16/16 sha256 OK, 16/16 mm10-kromosomlängder verifierade mot
chr1 = 195 471 971.

Replikatkonkordans (chr6+chr18, 1 kb-bins), som sätter taket:

| arm | konkordans | används |
|---|---|---|
| P1SC H3K4me1 | **0,633** | ja |
| P8SC H3K4me1 | **0,673** | ja |
| P21SC H3K4me1 | **0,684** | ja |
| P1HC H3K4me1 | **0,677** | ja, positiv kontroll |
| alla fyra CUTAC-armar | 0,125–0,169, **negativ korrelation i de starkaste binsen** | **nej** |

CUTAC utesluts. Det var accessibility-armen som var skälet att hämta datan, och den faller på
reproducerbarhet, inte biologi. Beslutet är fattat i QC-steget, före denna förregistrering, och
dokumenterat där.

Våra egna GSE150010-tal för samma märke: 0,629 / 0,560 / 0,563 / 0,407. Taken är alltså
jämförbara — snarast något högre i GSE224563.

---

## 4. Metod

**Toppmängden ändras inte.** Samma klass 2-lika mängd som i `ef05308`, återskapad från samma
låsta villkor (reproducerbar i båda P1SC ATAC-replikaten; inom 200 kb från en Dataset
S4D-gens TSS; genomnormaliserad P1SC-signal ≥ medianen; log2((P1SC+golv)/(P1HC+golv)) ≥ 0,585).
Definitionen är deterministisk, så mängden blir densamma. Den exporteras till fil och dess
sha256 loggas, så att båda analyserna bevisligen använde samma toppar.

**Bakgrunden byggs om på GSE224563:s egen H3K4me1**, kalibermatchad ±25 % på P1SC-nivå i
*detta* dataset. Att återanvända GSE150010:s bakgrundsnivåer hade blandat två dataset i samma
matchning.

**Signal:** bigWig-medelvärde över toppen, varje replikat skalat med sitt eget genomtäckande
medelvärde. Filerna är redan ~1x-normaliserade (medel 5,9–6,1 över alla 16), så skalningen är
nära identitet — men den görs ändå, för att vara samma operation som i `maturity.py`.

**Mått:** `log2((tidigt + 0,01) / (sent + 0,01))`, median per mängd, skillnad mellan mängderna,
permutationstest med 1 000 omdragningar av gruppetiketterna.

**Åldrar:** P8 är primärt (närmast GSE150010:s P6 och litteraturens P1→P6-fönster). P21
rapporteras sekundärt.

---

## 5. Kriterier

### P1 — positiv kontroll: datasetens celltypning stämmer överens

Klass 2-lika toppar ska ha **högre** H3K4me1 i P1SC än i P1HC i GSE224563 (median av
log2(P1SC/P1HC) > 0).

*Detta kriterium misslyckas om* mängden inte är SC-anrikad i det nya datasetet. Klass 2-lika
toppar definierades som SC-selektiva i GSE150010:s ATAC; om de inte är SC-anrikade i
GSE224563:s H3K4me1 sorterar de två studierna olika celler, eller så överförs inte
SC-selektivitet från ATAC till H3K4me1. I båda fallen är R1 och R2 inte tolkbara, och
analysen stannar här.

### R1 — riktningen replikerar

Skillnaden (klass 2-lika minus matchad bakgrund) i log2(P1SC/P8SC) ska vara **negativ**, med
permutationstest **p < 0,01** i den riktningen.

*Detta kriterium misslyckas om* skillnaden är positiv eller inte skiljer sig från noll. Då var
vårt resultat specifikt för GSE150010 — toppanrop, djup eller sortering i just den studien — och
inte en egenskap hos klass 2-lika toppar. Det är ett fullt möjligt utfall: vårt mått vilade på
andras toppanrop utan IDR, vilket står som en öppen svaghet i `sjalvgranskning.md`.

### R2 — storleksordningen stämmer

Skillnadens absolutvärde ska ligga mellan **0,131 och 0,524** log2-enheter, alltså inom en
faktor 2 från vårt −0,262 i båda riktningarna.

*Detta kriterium misslyckas om* riktningen replikerar men effekten är en tiondel så stor —
säg −0,02. Då stämmer tecknet medan storleken inte gör det, och att kalla det samma fenomen vore
att luta sig mot ett p-värde i stället för en effekt. Det misslyckas också om effekten är fem
gånger större, vilket skulle peka på att något annat än klass 2-status driver skillnaden i det
nya datasetet.

### R3 — genassociationen beter sig som förut

Klass 2-lika toppar ska ha **högre** median log2(P1SC/P8SC) än kontrollmängden > 500 kb från
varje S4D-TSS, som i den ursprungliga M3 (+0,106, p = 0,001).

*Detta kriterium misslyckas om* avlägsna SC-selektiva toppar faller lika mycket eller mer. Då
replikeras inte heller M3, och närheten till en tidig hårcellsgen tillför inget i något av
datasetterna.

### Utfall

- **Replikerat:** P1, R1, R2 och R3 passerar.
- **Delvis:** P1 och R1 passerar, R2 eller R3 faller → riktningen håller men inte storleken
  eller specificiteten. Rapporteras som sådant.
- **Ej replikerat:** R1 faller → vårt ursprungsresultat är dataset-specifikt. Då ska klass
  2-mängdens giltighet omprövas innan den används igen, scATAC-spåret inkluderat.
- **Ej tolkbart:** P1 faller → analysen stannar, inget utfall om R1–R3 rapporteras.

Inga trösklar justeras efter körning.

---

## 6. Rapportering

JSON till `results/`: toppmängdens sha256 och antal, alla fyra kriterier, medianer och
permutationsfördelningar, replikatkonkordans, filernas sha256, genombygge, git-commit,
tidsstämpel. Plus `docs/replikering_h3k4me1_resultat.md` med utfallet, inklusive de kriterier
som faller.
