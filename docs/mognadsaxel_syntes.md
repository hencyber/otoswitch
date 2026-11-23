# Syntes: mognadsaxeln

**Skriven:** 2026-11-23, efter att både del 1 och den genomtäckande klass 2-analysen gett NO-GO.
Sammanställer vad som är mätt, vad som är motbevisat, och var gränsen går.

Alla siffror är hämtade ur `results/`-filerna, inte ur minnet. Källan står vid varje tabell.

---

## 1. Varför mognadsaxeln är projektets fråga

OtoSwitch bygger på en premiss: klass 2-enhancers vid *Atoh1* är öppna i den neonatala
stödjecellen och **stängs av när cellen mognar**. Det är det fönstret en syntetisk enhancer skulle
återöppna. Utan den nedstängningen finns ingenting att designa mot.

Fram till igår var allt projektet mätt celltypsaxeln — stödjecell mot hårcell vid P1. Mognadsaxeln
P1 → P21 var helt outvärderad. Den är nu mätt, två gånger, och svaret är inte det vi hoppades.

---

## 2. Vad som är etablerat

### 2.1 Klass 1/2-uppdelningen har fysiskt stöd i mus

Detta är det starkaste nya fyndet. Klassetiketten i `data/enhancers.json` var **överförd från
zebrafisk** — det stod uttryckligen som förbehåll i filen. ATOH1 CUT&RUN i E17-hårceller
(GSM4519392/93, båda replikaten, högsta överlappande `signalValue`):

| element | klass | rep 1 | rep 2 |
|---|---|---|---|
| Eh1 | 1 | 35,7 | 50,6 |
| Eh2 | 1 | 25,2 | 42,0 |
| Eh3 | 1 | 57,6 | 77,3 |
| Eh4 (3 delar) | 1 | **0,0** | **0,0** |
| Eh5 | 2 | 0,0 | 0,0 |
| Eh6 | – | 0,0 | 0,0 |
| Eh7 | 2 | 0,0 | 0,0 |

Klass 1 Eh1–Eh3 är ATOH1-bundna, klass 2 Eh5/Eh7 är det inte. Uppdelningen är inte längre en
artöverföring.

**Och en rättelse:** `Eh4` är märkt klass 1 men binder inte ATOH1. Klass 1 är inte homogen i mus,
och tre av våra sex klass 1-element är Eh4-delar.

*Källa: egen mätning, `docs/decisions.md` 2026-11-23.*

### 2.2 Nedstängningen är verklig, men bred

| mätning | värde | källa |
|---|---|---|
| H3K4me1 log2(P1SC/P6SC), Eh7 | **+2,424** | `maturity_part1_...230312.json` |
| H3K4me1 log2(P1SC/P21cSC), Eh7 | +3,168 | samma |
| andel av Eh7:s nedgång klar vid P6 | **91,5 %** | samma |
| hela Atoh1-lokusets fönstermedel P1SC → P6SC → P21cSC | 0,234 → 0,090 → **0,034** | samma |
| andel av alla P1SC-toppar kring S4D-gener med log2(P1/P6) > 0,5 | **64,3 %** (n = 2 593) | samma |

Permutation av stadieetiketter (n = 20) gav medel −0,659, spann [−3,03; +2,14] mot observerat
+2,531 — **nedstängningen är inte brus.**

Men den är bred. 64 % av alla P1SC-toppar kring dessa gener faller. Eh7 är inte unikt; det följer
en genomgripande rörelse.

### 2.3 En genomtäckande klass 2-mängd går att bygga, och den är validerad

4 567 toppar, definierade ur P1SC-mot-P1HC ATAC och närhet till Dataset S4D-gener.
Tre oberoende grindar:

| validering | uppmätt | artikelns referens |
|---|---|---|
| Eh5, Eh7 ingår | båda | de kanoniska klass 2-enhancerna |
| Eh1, Eh3 uteslutna | båda | klass 1 är ej SC-selektiv i ATAC |
| **SOX2-motiv** | **35,3 %** mot bakgrundens 26,3 %, p = 0,0010 | 42,98 % (Sox2-konsensus, Dataset S5B) |

*Källa: `klass2_genomtackande_20261123-232520.json`.*

Mängden fångar samma trans-kod som artikelns. Det är det som gör nästa punkt till ett resultat
och inte till ett metodfel.

---

## 3. Vad som är motbevisat

### 3.1 Nedstängningen vid klass 2 är inte specifik

| jämförelse | klass 2 | kontroll | utfall |
|---|---|---|---|
| Eh5 mot kalibermatchad bakgrund | +1,894 | median +1,015 | **71,5:e percentilen** (krav > 95) |
| Eh7 mot kalibermatchad bakgrund | +3,168 | median +0,923 | **90,5:e percentilen** (krav > 95) |
| 4 567 klass 2-lika toppar, log2(P1SC/P6SC) | **+0,443** | matchad bakgrund **+0,705** | **−0,262, fel riktning** |

*Källor: `maturity_part1_regel12_...230542.json`, `klass2_genomtackande_...232520.json`.*

Med n = 2 var utfallet svagt. Med n = 4 567 är det entydigt: klass 2-lika toppar tappar
**mindre** H3K4me1 mellan P1 och P6 än matchade toppar som är öppna i både cellslag. Vid P21c
försvinner skillnaden helt (−0,060, p = 0,979).

### 3.2 Kontrastgruppen höll inte

Antagandet att stödjecellens identitetsregioner står kvar genom mognaden är inte uppfyllt:

| gen | log2(P1SC/P21cSC) |
|---|---|
| Lfng | **−0,222** (håller) |
| Sox2 | +0,553 |
| Fgfr3 | +1,086 |
| Hes5 | +1,410 |
| Prox1 | **+3,607** |

Fyra av fem tappar priming, `Prox1` mer än Eh7. K1 passerade bara därför att kriteriet satt på
*medianen*; på max hade det fallit.

Detta är samma biologi som klustringen visade: tillgänglighet och priming vid stödjecellsgener
skiljer inte det man hoppas vid dessa åldrar. **Tre oberoende analyser pekar nu på samma sak.**

---

## 4. Gränsen: datan finns inte

Detta styr allt ovan och är den viktigaste enskilda slutsatsen.

**GSE150010 saknar P6 SC ATAC-seq helt.** Samtliga 81 prover genomgångna, plus de tre delserierna
(GSE150000 = 48, GSE150001 = 7, GSE150002 = 26; summan stämmer, täckningen är komplett). P6SC
finns enbart som `H3K4me1_CutnRun` och `H3K4me3_CutnRun`.

Artikelns metoder och Fig. 6-legend säger likväl "accessible in P1 SCs versus P1 HCs and P6 SCs".
**Artikelns 82,5 %-mätning kan därmed inte reproduceras av någon utifrån det publika materialet.**
SRA hjälper inte — provet existerar inte.

Dessutom: bara `.narrowPeak` är deponerat, inga BAM eller bigWig. DiffBind går inte att köra om.

| märke | P1SC | P1HC | P6SC | P21cSC | P21uSC |
|---|---|---|---|---|---|
| ATAC | ✓ | ✓ | **–** | ✓ | ✓ |
| H3K4me1 | ✓ | ✓ | ✓ | ✓ | ✓ |
| H3K27ac | ✓ | ✓ | **–** | **–** | **–** |
| H3K27me3 | ✓ | ✓ | – | – | – |

Mognadsaxeln kan alltså bara mätas i **H3K4me1**. Och H3K4me1 är priming, inte aktivitet.

---

## 5. Den hypotes resultatet pekar mot

Tao et al. beskriver nedstängningen som **tvåstegs**: borttagen H3K4me1-priming *plus*
H3K27-deacetylering. Vårt resultat — klass 2-lika toppar behåller sin H3K4me1 bättre än
bakgrunden medan artikeln rapporterar att deras tillgänglighet försvinner — är förenligt med att
**H3K4me1 inte är det steg som stänger klass 2.** Priming kan sitta kvar medan tillgänglighet och
acetylering går.

Det vore goda nyheter för premissen: ett element som behåller priming är lättare att återöppna än
ett som förlorat den.

**Men det är en hypotes, inte ett fynd, och den kan inte prövas med det vi har.** H3K27ac finns
bara för P1. Att presentera detta som stöd för premissen vore exakt det efterhandsnarrativ hela
förregistreringsdisciplinen finns för att stoppa.

---

## 6. Var projektet står

| axel | status | starkaste tal | källa |
|---|---|---|---|
| **Celltypsaxeln** (SC mot HC, P1) | **Mätt och validerad** | Plan B ρ = 0,4255 mot AG2 0,2279, parad skillnad **+0,1976** [+0,1418; +0,2513] | `planb_headtohead_...212435.json` |
| Extern validering, annat labb | **Godkänd** | ρ = 0,4709 / 0,4527 / 0,4532; Null A max 0,2232, Null B max 0,4599, p = 0,005 | `permutation_test_...230602.json` |
| AlphaGenome 2 zero-shot, mus-koklea | **NO-GO** | ρ = 0,2393 [0,2133; 0,2642] mot naiv 0,1751 | `ap1_test1_...203552.json` |
| **Mognadsaxeln** | **NO-GO i H3K4me1** | klass 2-lika +0,443 mot bakgrund +0,705 | `klass2_genomtackande_...232520.json` |
| Egen scATAC-klustring | Förkastad, 2 försök | hårcellsidentitet fastställd: Ocm **47,3×** | `cluster_eval_v2.json` |

Celltypsaxeln står. Mognadsaxeln gör det inte — i det märke som går att mäta.

**Kvarstående svagheter på celltypsaxeln** (oförändrade, ur `sjalvgranskning.md`): marginalen mot
naiv baslinje är internt bara +0,073, Null B:s högsta värde låg 0,011 under observerat ρ, facit
är andras toppanrop utan IDR, och ingen omräkning från rå-FASTQ har gjorts.

---

## 7. Vad som faktiskt skulle flytta frågan

Inte en ny analys av samma filer. Tre vägar, i ordning efter hur mycket de avgör:

1. **H3K27ac eller ATAC vid P6 och P21 i stödjeceller.** Det är den direkta mätningen, och den
   finns inte publicerad. Kräver nytt labbarbete eller en annan studie vi ännu inte hittat.
2. **Rå-FASTQ från SRA, omjusterad.** Löser DiffBind-problemet och en punkt på
   `sjalvgranskning.md`, men **inte** P6-luckan — läsningarna finns inte. Kräver verktyg som inte
   är installerade (`bowtie2`, `macs2`, `samtools`, `sra-toolkit`).
3. **scRNA i stället för kromatin.** Uttryck diskriminerar stödjeceller där tillgänglighet inte
   gör det — det är lärdomen från klustringen. GSM4764088/89 ligger i samma GEO-serie,
   onedladdade. Egen förregistrering krävs.

---

## 8. Metodlärdomar som generaliserar

Dessa kostade mest och är värda mest.

**Normaliseringen kan vända tecknet.** Per-fönster-normalisering ger Eh5 log2(P1SC/P21cSC) =
**−1,00** (stiger 2×), genomtäckande normalisering ger **+1,93** (faller 3,8×). Orsaken: hela
lokuset tystas 6,8×, och per-fönster-normalisering dividerar bort just det. `population_signal`
är rätt för celltypsaxeln och fel för mognadsaxeln. Lämnad orörd; mognadsaxeln fick en egen väg.

**Decilmatchning är inte matchning i fördelningens svans.** Del 1:s K2 matchade bakgrund på decil
av P1SC-nivå. Båda målregionerna låg i översta decilen, som är bred — bakgrunden fick median
0,40 mot målens 2,53. Kalibermatchning (±25 %) gav verkligt matchad bakgrund. **Utfallet stod
sig**, men det visste jag inte förrän jag kontrollerade.

**Binära närvaroregler är hostage åt peak-callern.** En definition "anropad i båda P1SC-replikat,
i inget P1HC-replikat" uteslöt Eh5 och Eh7 — de element den skulle generalisera — därför att
P1HC-replikat 2 hade ett svagt anrop (2,87 mot SC:s 37,4). Förkastad före mätning.

**Ett negativt utfall måste verifieras lika hårt som ett positivt** (regel 12). Regel 12-kontrollen
av K2 avslöjade ett verkligt fel i min egen förregistrering. Att utfallet inte ändrades var tur,
inte metod. Asymmetrin skrevs in i skriptet: kontrollen får bara **stärka** ett FAIL.

**Förregistrering skyddar mot att flytta målstolpen, inte mot att rita den på fel ställe**
(regel 13). Fyra kriterier har nu visat sig mäta fel sak: absolut tak på en nollfördelning,
markörer valda utan kontroll mot datan, symmetriskt krav på asymmetrisk biologi, och nu
decilmatchning i en svans. Alla skrivna i god tro och före beräkning.

---

## 9. Ärlig sammanfattning

Mognadsaxeln är mätt så långt GSE150010 tillåter. Nedstängningen av klass 2-enhancers finns, den
är inte brus, och för Eh7 sker den tidigt som litteraturen anger. Men i H3K4me1 är den inte
specifik för klass 2 — den är en del av en bred omställning av stödjecellens kromatin, och klass
2-lika toppar följer den något *långsammare* än genomsnittet.

Det avgör inte premissen. Det avgör att **H3K4me1 inte är måttet**, och att det mått som skulle
avgöra saken inte finns i det publika materialet.

Två förregistrerade NO-GO på en dag, plus två förkastade klustringar. Ingen av dem flyttade en
tröskel i efterhand. Det är vad disciplinen är till för — och det är billigare att veta detta nu
än efter att ha designat enhancers mot en premiss ingen mätt.
