# Förregistrering: genomtäckande klass 2-definition

**Skriven:** 2026-11-23, efter att del 1 gav NO-GO på n = 2. **Committas före mätningen.**

---

## 1. Varför

Del 1 föll på K2: Eh5 och Eh7 stänger ned, men inte mer än matchad bakgrund. Den tyngsta
invändningen mot det utfallet var **n = 2**. Två element bär inget specificitetstest.

Artikeln (PNAS 2024) löste samma problem med en genomtäckande mängd: 6 208 klass 2-lika toppar
kring 1 143 tidiga hårcellsgener. Detta är ett försök att bygga motsvarande mängd och köra om
specificitetsfrågan med n i tusental.

---

## 2. Vad som INTE går att reproducera, och varför

Två oberoende hinder, båda verifierade mot primärkällan. De är skälet att detta inte kan bli en
trogen replikering.

### 2.1 Det finns ingen P6 SC ATAC-seq

Artikelns mått är `log2FC < −0,5` i **tillgänglighet** mellan P1 och P6 SC, och metoden anger
"previously published HC and SC chromatin accessibility data (15)" där ref 15 = GSE150010.

Vi gick igenom **samtliga 81 prover** i GSE150010 via GEO (`targ=gsm`) och dess tre delserier
(GSE150000 = 48, GSE150001 = 7, GSE150002 = 26 prover; 48 + 7 + 26 = 81, alltså komplett).
**P6SC finns enbart som `H3K4me1_CutnRun` och `H3K4me3_CutnRun`. Ingen P6 ATAC-seq existerar
i studien.**

Fig. 6:s legend säger ändå "Class 2 peaks are selectively accessible in P1 SCs versus P1 HCs
and P6 SCs". Antingen använde författarna H3K4me1 vid P6 som tillgänglighetsmått utan att skriva
det, eller data som aldrig deponerades. **Detta är en diskrepans i den publicerade
dokumentationen, inte något vi kan lösa med beräkning.** Att hämta rådata från SRA hjälper inte:
läsningarna för P6 ATAC finns inte heller.

Konsekvens: mognadsmätningen görs på **H3K4me1**, det enda märke som finns vid P6. Vår siffra
kan därför inte jämföras med artikelns 82,5 % som om de mätte samma sak.

### 2.2 DiffBind kräver läsningar, inte toppanrop

Artikeln använde DiffBind på `log2FC`. GEO deponerade **enbart `.narrowPeak`** för samtliga
prover (verifierat i `!Sample_supplementary_file_1` för ATAC- och CUT&RUN-prover); BAM och bigWig
finns inte, bara rå SRA.

Vi provade att approximera med `signalValue`-kvoter över en konsensustoppmängd. Det gav
**27 769 toppar vid tröskel 0,25 och 22 221 vid 2,0** — 3,6–4,5× för många, och nästan oberoende
av tröskeln. Orsaken: en topp som inte är *anropad* i P1HC får värdet 0, inte sin faktiska
täckning, så log2-kvoten blir enorm oavsett tröskel. DiffBind räknar läsningar i alla
konsensustoppar och får ett ändligt värde. **Toppanrop kan inte emulera DiffBind.**

Lokal verktygsinventering: ingen `bowtie2`, `bwa`, `hisat2`, `macs2`, `samtools`, `bedtools`
eller `sra-toolkit` finns installerat, och 60 GB fritt diskutrymme. En omjustering från SRA är
därmed ett eget projekt — och löser ändå inte 2.1.

---

## 3. Definitionen som används (vår egen, deklarerad som avvikelse)

En topp är **klass 2-lik** om alla fyra villkor gäller:

1. **Reproducerbar:** anropad i båda P1SC ATAC-replikaten (GSM4519366, GSM4519367).
2. **Genassocierad:** toppens mittpunkt ligger inom **200 kb** från TSS för en gen i
   Dataset S4D (1 142 gener; artikelns 1 143). TSS ur `ncbiRefSeqCurated` (mm10), exakt
   `name2`-matchning, strandmedvetet.
3. **Verklig topp:** genomnormaliserad P1SC-signal ≥ **0,674** = medianen av toppsignalen över
   alla 174 930 P1SC-toppar. Utesluter den svagaste hälften av anropen.
4. **SC-selektiv:** `log2((P1SC + golv) / (P1HC + golv)) ≥ 0,585` (= 1,5×), med samma golv
   0,674 som pseudocount.

Golvet är det som gör skillnaden mot 2.2: i stället för pseudocount 0,01 — som gör ett saknat
HC-anrop till en oändlig kvot — används medianens toppsignal. En topp som saknas i HC får då
kvoten `(s + 0,674) / 0,674`, vilket är ändligt och proportionerligt.

### Varför just dessa tal

1,5× är den minsta skillnad som överstiger ATAC-replikatbruset i detta material.
Mediangolvet är parameterfritt — det är datans egen mittpunkt, inte en vald siffra.

**Kalibreringen är gjord, och vad den byggde på ska stå klart:** tröskelvalen prövades mot
(a) att mängdens storlek hamnar i samma storleksordning som artikelns 6 208, och (b) att de
två positiva och två negativa kontrollerna i avsnitt 4 faller ut rätt. Den rör **inte** H3K4me1
eller något mognadsmått. Resultatet blir **4 567 toppar** (0,74× artikelns 6 208).

Utfallet är dessutom inte knivskarpt: Eh5/Eh7 ingår och Eh1/Eh3 utesluts vid **samtliga** prövade
trösklar (ratio 0,585–2,0 × golv 0,674–1,348, åtta kombinationer, n från 157 till 4 567).

---

## 4. Valideringsgrindar

Mängden måste klara dessa innan M1–M3 får tolkas.

**V1 (positiv kontroll, utfall redan känt):** `Eh5` och `Eh7` ska ingå. De är de kanoniska klass
2-enhancerna; en definition som utesluter dem generaliserar inte dem. **Känt: båda ingår.**

Detta villkor sänkte ett tidigare förslag. En binär regel ("anropad i båda P1SC-replikaten,
i inget P1HC-replikat") gav 4 060 toppar men **uteslöt både Eh5 och Eh7**, eftersom P1HC-replikat
2 har ett svagt anrop (signalValue 2,87 respektive 2,15) där P1SC har 37,4/25,2 och 46,5/28,4 —
13× och 21× mer. En binär närvaroregel är hostage åt peak-callerns tröskel i det svagaste
replikatet. Den regeln förkastades därför innan något mättes.

**V2 (negativ kontroll, utfall redan känt):** `Eh1` och `Eh3` ska **inte** ingå. I ATAC är de
öppna i både P1SC och P1HC (SC 11–23, HC 7–14) och alltså inte SC-selektiva — vilket stämmer med
Fig. 6:s legend, där klass 1 definieras av att stänga vid P6, inte av HC-selektivitet.
**Känt: båda uteslutna.**

*(Detta rättar ett resonemang i del 1, där jag beskrev klass 1 som "hårcellsenhancers som aldrig
var SC-aktiva". Det gäller ATOH1-bindning, inte tillgänglighet.)*

**V3 (blind):** SOX2-motivet (JASPAR `MA0143.5`) ska förekomma i klass 2-lika toppar
**signifikant oftare än i matchad bakgrund** (permutationstest, 1 000 omdragningar, p < 0,01).
Artikeln rapporterar SOX som topprankat motiv i mus klass 2-toppar och SOX-motiv i **över 60 %**
av dem; Dataset S5B ger Sox3-konsensus i 65,08 % (4 040 / 6 208) och Sox2-konsensus i 42,98 %
(2 668 / 6 208). Vår frekvens rapporteras mot dessa tal.

*Detta är inte beräknat.* Motivscanning: PWM log-odds mot bakgrundsfrekvens 0,25 per bas,
tröskel 80 % av maxpoäng, båda strängar, `mm10.fa`.

**V3 misslyckas om** SOX2-frekvensen i vår mängd ligger på bakgrundsnivå. Då har definitionen
fångat SC-selektiva toppar utan den trans-kod som gör klass 2 till klass 2, och mängden är inte
artikelns mängd under ett annat namn — den är något annat. Då rapporteras det, och M1–M3 tolkas
inte som ett utfall om klass 2.

---

## 5. Huvudfrågan: kriterier M1–M3

Mått: `log2(P1SC / P6SC)` och `log2(P1SC / P21cSC)` i **H3K4me1**, genomnormaliserat per
replikatfil, pseudocount 0,01, som i `src/otoswitch/maturity.py`.

**Matchad bakgrund:** för varje klass 2-lik topp dras en bakgrundstopp ur de reproducerbara
P1SC-toppar som **inte** är klass 2-lika, **kalibermatchad** på P1SC-H3K4me1-nivå inom ±25 %
(inte decil — det var felet i del 1) och på samma kromosom. Frö `RANDOM_SEED = 20261122`.

### M1 — mängden stänger mer än matchad bakgrund

Medianen av `log2(P1SC/P6SC)` i klass 2-lika toppar ska överstiga bakgrundens median, med
permutationstest (1 000 omdragningar av gruppetiketterna), **p < 0,01**.

*Detta kriterium misslyckas om* medianerna sammanfaller. Då stänger klass 2-lika toppar ned i
takt med vilken reproducerbar P1SC-topp som helst med samma H3K4me1-nivå, och "klass 2" är ingen
egenskap som förutsäger dekommissionering — bara en etikett på SC-selektiv tillgänglighet.
Det är ett fullt möjligt utfall: del 1 visade att 64 % av alla P1SC-toppar kring dessa gener
faller, och med en så hög bakgrundsfrekvens finns lite kvar att särskilja.

### M2 — skillnaden är stor nog att betyda något

Medianskillnaden mot matchad bakgrund ska vara **≥ 0,5 log2-enheter**.

*Detta kriterium misslyckas om* skillnaden är statistiskt säker men försvinnande liten. Med
n ≈ 4 500 blir nästan varje skillnad signifikant; p-värdet ensamt säger inget om storlek.
Gränsen 0,5 är artikelns egen gräns för att kalla en topp "lost accessibility" — den minsta
förändring de själva behandlade som verklig.

### M3 — effekten sitter i genassociationen, inte i SC-selektiviteten

Kontrollmängd: toppar som uppfyller villkor 1, 3 och 4 (reproducerbara, verkliga, SC-selektiva)
men ligger **> 500 kb** från varje S4D-TSS. Klass 2-lika toppar ska stänga ned **mer** än denna
mängd, permutationstest p < 0,01.

*Detta kriterium misslyckas om* avlägsna SC-selektiva toppar stänger ned lika mycket. Då mäter vi
"SC-selektiv tillgänglighet försvinner under mognad" — ett generellt fenomen — och närheten till
en tidig hårcellsgen tillför inget. Det vore samma fel som del 1:s K2, bara med större n, och det
är den invändning som faktiskt måste besvaras.

### Go / No-Go

- **Go:** V3 passerar och M1, M2, M3 passerar.
- **Delvis:** V3 passerar, M1 och M2 passerar, M3 faller → nedstängningen är verklig och
  tillräckligt stor men inte specifik för klass 2. Rapporteras som sådant.
- **No-Go:** V3 faller, eller M1 faller.

Inga trösklar justeras efter körning. Ingen tredje definition. Faller detta står del 1:s NO-GO
som projektets besked om mognadsaxeln i H3K4me1, och nästa steg kräver data som inte finns
(H3K27ac vid P6/P21) — inte en ny analys av samma filer.

---

## 6. Rapportering

JSON till `results/`: definitionens fyra villkor med sina tal, mängdstorlek, V1–V3, M1–M3,
matchningens faktiska kvalitet (bakgrundens H3K4me1-median mot målens), permutationsfördelningar,
alla sha256, genombygge, git-commit, tidsstämpel. Plus
`docs/klass2_genomtackande_resultat.md`, inklusive de kriterier som faller.
