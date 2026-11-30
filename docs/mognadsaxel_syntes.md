# Syntes: mognadsaxeln

**Skriven:** 2026-11-23, efter att både del 1 och den genomtäckande klass 2-analysen gett NO-GO.
**Reviderad 2026-11-24** två gånger: först efter att replikeringsförsöket i GSE224563 fallit,
sedan efter att multiome-grinden fallit. Revideringarna är markerade i texten; ingenting är tyst
omskrivet, och de ursprungliga formuleringarna står i git-historiken.

Sammanställer vad som är mätt, vad som är motbevisat, och var gränsen går.

Alla siffror är hämtade ur `results/`-filerna, inte ur minnet. Källan står vid varje tabell.

> **Revidering 1 i en mening:** fyndet att klass 2-lika toppar tappar *mindre* H3K4me1 än
> matchad bakgrund (−0,262) **replikerade inte** i ett annat labbs data (−0,041 vid det
> förregistrerade primärmåttet). Det står därmed som en observation i GSE150010, inte som en
> egenskap hos klass 2-lika toppar — och tvåstegshypotesen i avsnitt 5 är **återtagen**.
>
> **Revidering 2 i en mening:** samtliga tre vägar till en tillgänglighetsmätning vid mogna
> åldrar är nu prövade och stängda. Slutsatsen är inte "vi har inte hittat datan" utan
> **"vi har letat systematiskt och den finns inte"** — se avsnitt 4 och 7.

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

**Tillagt vid revidering 2: H3K27ac vid P1 ger samma uppdelning, oberoende av ATOH1-bindningen.**
Egen mätning ur GSE150010, genomnormaliserad, båda replikaten:

| element | klass | log2(P1SC/P1HC) H3K27ac |
|---|---|---|
| Eh5 | 2 | **+3,55** |
| Eh7 | 2 | **+4,14** |
| Eh1 | 1 | **−4,09** |
| Eh3 | 1 | **−8,84** |

Klass 2 är kraftigt stödjecellsspecifik i aktiv enhancer-markering, klass 1 kraftigt
hårcellsspecifik — ett spann på över 12 log2-enheter. **Två oberoende märken ger samma
uppdelning**, och det är nu projektets bäst belagda biologiska fynd.

*Källa: egen mätning, verifierad mot primärdata. Systerprojektet anger samma tecken och mönster
men magnituder ~2 log2-enheter högre, sannolikt annan normalisering; talen ovan är våra.*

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

Mängden fångar samma trans-kod som artikelns.

**Revidering 2026-11-24:** valideringen håller, och den har nu stärkts av ett fjärde oberoende
test. I GSE224563 är samma mängd H3K4me1-anrikad i P1SC mot P1HC med median **+0,669** — ett
annat labb, ett annat protokoll, ett annat märke än det mängden definierades i. Mängdens
**celltypsselektivitet** är alltså ovanligt väl belagd.

Men formuleringen *"det är det som gör nästa punkt till ett resultat"* var för stark. Att en
mängd är rätt mängd på celltypsaxeln gör den inte till en giltig prediktor på mognadsaxeln.
Precis den skillnaden avgjorde replikeringen. Se avsnitt 3.1.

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

**Revidering 2026-11-24 — detta replikerade inte.** Prövat i GSE224563 (annat labb, annat
protokoll) med riktningen förutsagd i förväg, förregistrering `a982bb0`:

| mått | GSE150010 (vårt) | GSE224563 | p |
|---|---|---|---|
| log2(P1SC / P6 resp. P8 SC) — **primärt** | **−0,248** | **−0,048** | **0,0030** |
| log2(P1SC / P21 SC) — sekundärt | −0,041 | −0,253 | 0,0010 |

*Omräknat 2026-11-24 efter kodgranskning (`docs/granskning_20261124.md`). Trösklarna är
oförändrade; två buggar i implementationen är rättade.*

*Källa: `replikering_h3k4me1_20261124-002627.json`,
`docs/replikering_h3k4me1_resultat.md`.*

**Reviderat 2026-11-24:** med rättad kod **passerar R1** (riktningen replikerar, p = 0,0030),
medan R2 faller — effekten är 2,7× under det förregistrerade fönstret. Utfallet är därmed
*delvis replikerat*, inte *ej replikerat*: **riktningen håller i två dataset, storleken bara i
ett.** Åldersmönstret är fortfarande omvänt mellan dataseten (stark vid P6 och svag vid P21c i
vårt, svag vid P8 och stark vid P21 i deras), så det är inte samma fenomen förskjutet i tid.

Att P21-talet (−0,291) ligger nära vårt original (−0,262) är **ingen replikering**: P8 var
förregistrerat som primärmått, och med fyra åldersjämförelser över två dataset är en slumpmässig
likhet i storlek inget fynd.

Det entydiga i "med n = 4 567 är det entydigt" gällde alltså den statistiska säkerheten inom ett
dataset, inte fyndets generalitet. **Stor n skyddar mot slump, inte mot dataset-specifik
artefakt.** Den troligaste förklaringen är nu toppanrop, djup eller sortering i GSE150010 — samma
svaghet `sjalvgranskning.md` redan listar: facit är andras toppanrop utan IDR.

### Men avsnittets rubrik står kvar, och det är viktigt att se varför

Vad som föll är påståendet att klass 2-lika toppar tappar **mindre** än bakgrunden, med storleken
−0,262. Vad som **inte** föll är rubriken: *nedstängningen vid klass 2 är inte specifik.*

| dataset | klass 2 mot matchad bakgrund | tolkning |
|---|---|---|
| GSE150010 | −0,262 (tappar mindre) | ingen snabbare nedstängning |
| GSE224563 | −0,041 (i praktiken ingen skillnad) | ingen snabbare nedstängning |

**Båda dataseten säger samma sak om premissens prediktion.** Premissen förutsäger att klass
2-enhancers stängs ned *snabbare* än omgivningen under mognaden. Varken GSE150010 eller
GSE224563 visar det — det ena pekar svagt åt motsatt håll, det andra visar ingenting.

Det är det enda som är konsistent över båda dataseten, och det är därför avsnitt 3.1 står kvar
medan avsnitt 5 är återtaget. Det negativa utfallet om premissen håller; den positiva
tolkningen av *varför* gör det inte.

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

~~Mognadsaxeln kan alltså bara mätas i **H3K4me1**.~~ Och H3K4me1 är priming, inte aktivitet.

> **Rättat 2026-11-24** (`docs/granskning_flotoswitch_v050.md` avsnitt 3). Påståendet var fel,
> och det motsägs av vår egen inventering i `docs/externa_data_mognadsaxeln.md`, som noterar
> WGBS vid P6. Korrekt är:
>
> | märke vid P6 | finns | mätt av oss |
> |---|---|---|
> | H3K4me1 | ja | ja |
> | **DNA-metylering (WGBS)** | **ja** | **nej** |
> | **H3K27me3** (P8, P21) | **ja** | **nej** |
> | ATAC | nej | – |
> | H3K27ac | nej | – |
>
> Det som inte finns vid P6 är **tillgänglighet och acetylering**. Jag generaliserade det
> felaktigt till "bara H3K4me1". Metylering är dessutom det märke Nguyen et al. utpekar som
> mekanismen.
>
> **Metyleringsaxeln är nu prövad** (`docs/dmr_anrikning_resultat.md`), och på det starkaste
> sättet som är möjligt: mot författarnas **egna** DMR-anrop, alltså en extern regionmängd
> oberoende av våra metoder. Klass 2-lika toppar är **utarmade** i de novo SC-specifika DMR:er
> — **0,48×** mot matchad bakgrund, p = 0,999. E1 faller. Premissens mekanismhypotes får inget
> stöd.
>
> *DAPT-kontrasterna kunde inte användas: GSM7026040/42 har titel och filnamn omkastade på TDT
> mot TDT_GFP, och GSM7026044 har titeln P6 men `developmental stage: P0` plus explant-kultur.*

**Revidering 2026-11-24.** Vi letade efter data utanför GSE150010 och hittade **GSE224563**
(Nguyen et al., *PNAS* 2023, mm10): sorterade stödjeceller vid P1, P8 och P21 med H3K4me1,
H3K27me3, WGBS och **CUTAC** (en tillgänglighetsmätning) — allt som bigWig. Nedladdat, 16 filer,
16/16 sha256 OK, mm10 verifierat mot kromosomlängd.

Det ändrar tabellen ovan på två sätt, ett bra och ett dåligt:

| arm i GSE224563 | replikatkonkordans | användbar |
|---|---|---|
| H3K4me1 P1SC / P8SC / P21SC / P1HC | 0,633 / 0,673 / 0,684 / 0,677 | **ja** |
| CUTAC, alla fyra armar | 0,125–0,169, **negativ** i de starkaste binsen | **nej** |

H3K4me1-armarna gav replikeringen i avsnitt 3.1 — och den föll. **CUTAC-armen, som var hela
skälet att leta efter datan, visade sig oanvändbar**: negativ korrelation mellan replikat i de
starkaste binsen betyder att topparna ligger på olika ställen, alltså ingen delad signal.
Kontrollerat vid både 200 bp och 1 kb, så det är inte en binningsartefakt.

**Revidering 2, samma dag: den tredje vägen är också stängd.** GSE224563 har scMultiome
(RNA + toppar i samma celler) vid P1, P8, P70 wildtype och P70 dövad. De fyra h5-filerna hämtades
som en avsiktlig grind före fragmentfilerna (199 MB mot 5 GB), och grinden föll:

| stadium | celler | Sox2+ | Pou4f3+ | Atoh1+ | Mpz+ | icke-sensorisk epitel |
|---|---|---|---|---|---|---|
| P8 | 9 673 | 7,5 % | 1,2 % | 0,6 % | **51,9 %** | 24 % |
| P70 wildtype | **396** | 15,7 % | 0,3 % | **0,0 %** | 3,3 % | **41 %** |
| P70 dövad | **754** | 30,6 % | 0,0 % | **0,0 %** | 2,9 % | **48 %** |

Multiome-proven är **hel koklea, inte sorterad sensorisk epitel**. Över halva P8-provet är
Schwannceller. Vid P70 finns inga hårceller alls, och proven är 396 respektive 754 celler.
Fragmentfilerna hämtades inte: begränsningen sitter i cellpreparationen, inte i filformatet.

### Sammanställt: alla tre vägar till tillgänglighet vid mogna åldrar

| väg | status | varför |
|---|---|---|
| ATAC vid P6 i GSE150010 | **finns inte** | aldrig deponerat; 81 prover + 3 delserier genomgångna |
| CUTAC vid P1/P8/P21, GSE224563 | **oanvändbar** | replikatkonkordans 0,13–0,17, negativ i de starkaste binsen |
| scMultiome vid P1/P8/P70, GSE224563 | **bär inte frågan** | hel koklea, 396–754 celler vid P70, noll hårceller |

**Tillgänglighetsaxeln är inte omätt av brist på letande.** Den är omätbar med publicerad data.
Det är en starkare och mer användbar slutsats än "vi har inte hittat den".

*Källor: `docs/externa_data_mognadsaxeln.md` avsnitt 7–8, `results/qc_gse224563_*.json`,
`results/gate_multiome_*.json`.*

---

## 5. Den hypotes resultatet pekade mot — ÅTERTAGEN 2026-11-24

> **Återtagen.** Hypotesen nedan vilade helt på fyndet −0,262, som inte replikerade (avsnitt
> 3.1). Utan det finns inget observerat mönster som pekar mot tvåstegsmodellen, och resonemanget
> har ingen grund kvar. Det står här oförändrat, eftersom en återtagen hypotes ska gå att läsa
> och granska — inte raderas.
>
> Det jag gjorde rätt: jag skrev uttryckligen att det var en hypotes och inte ett fynd, och att
> den inte kunde prövas med den data vi hade. Det jag gjorde fel: jag lät den stå som "vad
> resultatet pekar mot" när resultatet vilade på ett enda dataset byggt på andras toppanrop utan
> IDR. En hypotes som bara kan falsifieras av data som inte finns borde ha formulerats svagare än
> så.

### Ursprunglig text (2026-11-23)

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
| **Modellen: öppet mot stängt kromatin** | **VERKTYGET HÅLLER** (2026-11-25) | AUROC **0,9594** [0,9562; 0,9627] mot GC-haltens 0,7910 | `bakgrundstest_...011834.json` |
| **Modellen: SOX-beroende selektivitet** | **DESIGNREGELN HÅLLER** (2026-11-25) | ΔSOX −0,2572 [−0,2892; −0,2247] mot slumpnollans −0,007; **3,8×** över bakgrund | `motivberoende_v2_...013009.json` |
| **Modellen: CNS-kanal** | **NO-GO** (2026-11-25) | kanalen fungerar (ρ = 0,5111, 11,6× separation) men placerar Eh5/Eh7 på 65,8:e och 75,9:e percentilen trots uppmätt noll | `hjarnkanal_...020647.json` |
| **Vävnadsexklusivitet ur sekvens** | **FÖRUTSÄGBAR** (2026-11-25) | AUROC **0,8614** [0,8482; 0,8747] mot GC:s 0,7832 och styrkans 0,6193; hittar Eh5/Eh7 på 89,7:e och 98,3:e percentilen | `exklusivitet_...022238.json` |
| **— GC-kontroll av samma signal** | **MER ÄN GC** (2026-11-25) | vid GC-matchning (GC-AUROC 0,4993) behålls **0,7723** [0,7462; 0,7972] | `gc_kontroll_...023640.json` |
| **— vad signalen består av** | **FÖRKLARLIG** (2026-11-30) | exklusiva är distala (**29 kb** mot 1,7 kb) och CpG-fattiga (0,21 mot 0,35); SOX2 anrikat men M1 mättes med fel statistik | `exklusivitet_motiv_...120235.json` |
| Extern validering, annat labb | **Godkänd** | ρ = 0,4709 / 0,4527 / 0,4532; Null A max 0,2232, Null B max 0,4599, p = 0,005 | `permutation_test_...230602.json` |
| AlphaGenome 2 zero-shot, mus-koklea | **NO-GO** | ρ = 0,2393 [0,2133; 0,2642] mot naiv 0,1751 | `ap1_test1_...203552.json` |
| **Mognadsaxeln** | **NO-GO i H3K4me1** | klass 2-lika +0,443 mot bakgrund +0,705 | `klass2_genomtackande_...232520.json` |
| **Replikering av mognadsfyndet** | **DELVIS REPLIKERAT** (rev. 2 2026-11-24) | riktningen håller (−0,048, p = 0,0030), storleken inte (R2 2,7× under fönstret) | `replikering_h3k4me1_...104338.json` |
| **Klass 2-mängdens celltypsselektivitet** | **Belagd i två dataset** (rev. 2026-11-24) | SOX2 35,3 % mot 26,3 %; P1SC/P1HC **+0,669** i GSE224563 | samma två filer |
| Tillgänglighetsaxeln (CUTAC) | **Omätbar** (rev. 2026-11-24) | replikatkonkordans 0,13–0,17, negativ i toppen | `qc_gse224563_*.json` |
| Tillgänglighetsaxeln (scMultiome) | **Bär inte frågan** (rev. 2 2026-11-24) | 396/754 celler vid P70, 0,0 % Atoh1+, 51,9 % Mpz+ vid P8 | `gate_multiome_*.json` |
| **Metyleringsaxeln** (extern DMR-mängd) | **NO-GO** (2026-11-24) | klass 2 **utarmade** 0,48× i de novo SC-specifika DMR:er | `dmr_anrikning_...200904.json` |
| Egen scATAC-klustring | Förkastad, 2 försök | hårcellsidentitet fastställd: Ocm **47,3×** | `cluster_eval_v2.json` |

Celltypsaxeln står. Mognadsaxeln gör det inte — och efter replikeringsförsöket står inte heller
det negativa fyndet om den.

**Revidering 2026-11-24: skilj på de två sakerna som mängden kan vara bra för.**

- **Som SC-selektiv, SOX-anrikad regionmängd är den ovanligt väl belagd**: fyra oberoende test
  över två dataset och tre märken (ATAC, H3K4me1, motivinnehåll).
- **Som prediktor för dekommissionering har den ingen visad giltighet.** Det var det
  replikeringen prövade, och den föll.

Den skillnaden avgör vad mängden får användas till i framtida analyser, och den ska inte suddas.

**Kvarstående svagheter på celltypsaxeln** (oförändrade, ur `sjalvgranskning.md`): marginalen mot
naiv baslinje är internt bara +0,073, Null B:s högsta värde låg 0,011 under observerat ρ, facit
är andras toppanrop utan IDR, och ingen omräkning från rå-FASTQ har gjorts.

---

## 7. Vad som faktiskt skulle flytta frågan

Inte en ny analys av samma filer.

**Reviderad lista 2026-11-24.** Punkt 1 i den ursprungliga listan — "H3K27ac eller ATAC vid P6
och P21, finns inte publicerad" — är delvis avklarad: vi letade, och **H3K27ac efter P1 finns
verkligen inte** (samtliga mus-serier i GEO genomgångna på provnivå; enda vuxna är hel koklea i
ett replikat). En tillgänglighetsmätning vid mogna åldrar *finns* (CUTAC i GSE224563) men bär
ingen reproducerbar signal.

Kvar, i ordning efter hur mycket de avgör:

1. ~~**scMultiome ATAC-fragmenten i GSE224563**~~ — **struken 2026-11-24.** Jag skrev att det var
   "den enda kvarvarande vägen till tillgänglighet vid mogna åldrar" och att P70-dövad var
   "OtoSwitch:s faktiska målcell, mätt". Grinden visade att proven är hel koklea med 396–754
   celler vid P70 och noll hårceller. **Datan finns men bär inte frågan.** Jag skrev påståendet
   efter att ha läst provlistan och artikelns sammanfattning, före mätning i filerna.
2. **Rå-FASTQ från SRA, omjusterad.** Löser DiffBind-problemet och en punkt på
   `sjalvgranskning.md`, och är nu mer motiverat än igår: replikeringens troligaste förklaring är
   att vårt fynd var en artefakt av GSE150010:s toppanrop. En omräkning från läsningar skulle
   avgöra det. **Men** den löser inte P6-luckan — läsningarna finns inte — och kräver verktyg som
   inte är installerade (`bowtie2`, `macs2`, `samtools`, `sra-toolkit`).
3. **scRNA i stället för kromatin.** Uttryck diskriminerar stödjeceller där tillgänglighet inte
   gör det — lärdomen från klustringen. GSM4764088/89 ligger i samma GEO-serie, onedladdade.
   Egen förregistrering krävs.

Ärligt om läget efter revidering 2: av de ursprungliga tre vägarna är en struken och de andra två
är dyra och osäkra. Det mest ärliga svaret på "vad skulle flytta frågan" är **nytt labbarbete** —
H3K27ac eller ATAC i **sorterade** stödjeceller vid P6, vilket ingen har publicerat.

Det är inte ett nederlag för analysen, utan dess resultat. Vi vet nu exakt vilket experiment som
saknas och varför de tre publicerade alternativen inte räcker. Det är mer än projektet visste
för två dagar sedan, och det är en sak man kan planera efter.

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

### Tillagt 2026-11-24

**Stor n skyddar mot slump, inte mot dataset-specifik artefakt.** Mognadsfyndet hade n = 4 567
och p = 0,001 inom GSE150010, och replikerade inte. Jag skrev "med n = 4 567 är det entydigt".
Det var entydigt om slumpen, inte om generaliteten — och den distinktionen gick jag förbi.
Ett p-värde mäter bara en av de två sakerna.

**Mät replikatkonkordans innan du förregistrerar, inte efter.** CUTAC-armen var hela skälet att
hämta GSE224563. Den föll på reproducerbarhet (0,13–0,17, negativ i de starkaste binsen). Hade
jag förregistrerat först och mätt sedan skulle en förregistrerad analys ha dött på data som
aldrig kunde bära den.

**Ett QC-kriterium får justeras efter att siffrorna setts; ett hypoteskriterium får inte.** Min
första användbarhetsregel krävde att konkordansen skulle *stiga* mot de starkaste binsen. Den
förkastade H3K4me1-armar med konkordans 0,63–0,68, och var fel — områdesbegränsning sänker
korrelationen i toppen även för äkta signal. Jag ändrade regeln och skrev att jag gjort det.
Skillnaden mot efterhandsräddning är att en QC-regel handlar om datans användbarhet, inte om
utfallet av hypotesen.

**En replikering med förutsagd riktning är värd mer än ännu en analys av samma data.** Den
kostade en förregistrering och en körning, och den avgjorde en fråga som fyra analyser på
GSE150010 inte kunde avgöra. Att den positiva kontrollen passerade (+0,669) är det som gör
utfallet tolkbart snarare än ett tekniskt haveri.

**Dokumentera talet du inte lyfte fram.** Vid P21 låg replikeringens skillnad på −0,291, nära
originalets −0,262. Det står i `decisions.md` med skälen till att det inte är en replikering —
så att det inte kan plockas upp senare som om det vore ett fynd.

### Tillagt vid revidering 2

**Lägg grinden före kostnaden, inte efter.** Multiome-h5 (199 MB) hämtades före fragmentfilerna
(5 GB) just för att h5 bär båda modaliteterna och därmed kan avgöra om fragmenten är värda något.
Grinden föll, och 5 GB plus en celltypningspipeline sparades. Den ordningen var ett val, inte en
tillfällighet, och den är generell: **hämta det som kan falsifiera förutsättningen först.**

**Ett grindkriterium kan ge rätt svar av fel skäl.** Mitt krav var "≥ 3× anrikning mot övriga
celler". Vid P70 annoterades alla sex kluster som stödjecell, vilket gör kvoten meningslös per
konstruktion. Kontrollen mot absoluta markörnivåer bekräftade nejet men bytte orsak — från "ingen
anrikning" till "fel vävnad och för få celler". Hade jag nöjt mig med kvoten hade jag haft rätt
slutsats och fel förklaring, och den felaktiga förklaringen hade styrt nästa beslut.

**Påstå inget om data förrän du räknat i den.** Två gånger på två dagar har jag skrivit något
som lät säkert efter att ha läst en provlista eller en sammanfattning, och tvingats rätta det
efter mätning: Flotoswitch-siffrorna, och att P70-dövad "finns mätt". Mönstret är tydligare än
de enskilda felen. En provlista säger vad som samlades in, inte vad som går att mäta.

---

## 9. Ärlig sammanfattning

*Omskriven 2026-11-24, uppdaterad samma dag efter multiome-grinden. Tidigare versioner står i
git-historiken.*

Mognadsaxeln är mätt så långt publicerad data tillåter, i två dataset från två labb.

**Vad som håller.** Nedstängningen av H3K4me1 vid klass 2-enhancerna finns i GSE150010, den är
inte brus (över alla 20 permutationer), och för Eh7 sker den tidigt som litteraturen anger.
Klass 1/2-uppdelningen har fysiskt stöd i mus via ATOH1 CUT&RUN. Klass 2-mängden är SC-selektiv
och SOX-anrikad, belagt i två dataset och tre märken.

**Vad som inte håller.** **Storleken** på skillnaden mellan klass 2-lika toppar och matchad
bakgrund. Vårt mått var −0,248 inom GSE150010 (n = 4 378, statistiskt starkt) men −0,048 i ett
annat labbs data — samma tecken, 2,7× under det förregistrerade fönstret. Riktningen replikerar
alltså, magnituden inte.

**Tillagt 2026-11-24:** varför magnituden inte replikerar är nu mätt, inte gissat
(`docs/representationstest_resultat.md`). Att mäta på toppanrop i stället för kontinuerlig
täckning förklarar **16 %** av gapet. Projektets tidigare formulering — att skillnaden var
"specifik för GSE150010:s toppanrop" — var alltså mestadels fel. De återstående 84 % ligger i
labb, protokoll eller P6 mot P8, och de två dataseten är genuint oense om storleken.

**Vad som ändå är konsistent över båda dataseten.** Premissen förutsäger att klass 2-enhancers
stängs ned *snabbare* än omgivningen. Varken GSE150010 (−0,262) eller GSE224563 (−0,041) visar
det. Det ena pekar svagt åt motsatt håll, det andra visar ingenting — men **inget av dem stöder
premissens prediktion.** Det negativa utfallet om premissen håller alltså i två dataset; det är
tolkningen av *varför* som föll.

**Vad som därmed gäller.** Vi har ingen stabil *förklaring* till mognadsaxeln, och ingen
mätning som stöder premissen. Det är en svagare position än igår, när jag trodde vi hade både ett
robust negativt resultat och en mekanistisk tolkning av det. Den här positionen är mer korrekt.

**Och premissen är inte prövad — men nu vet vi varför.** Den kräver tillgänglighet eller
acetylering i *sorterade* stödjeceller vid P6. Tre publicerade vägar till **tillgänglighet** prövades och alla
tre är stängda: ATAC vid P6 deponerades aldrig, CUTAC vid P1/P8/P21 bär ingen reproducerbar
signal (konkordans 0,13–0,17, negativ i toppen), och scMultiome vid P1/P8/P70 är hel koklea med
396–754 celler vid P70 och noll hårceller. H3K27ac efter P1 existerar inte i GEO över huvud taget.

**Rättelse 2026-11-24:** det gäller tillgänglighet och acetylering. **DNA-metylering vid P6 och
H3K27me3 vid P8/P21 finns** (GSE224563, bigWig, mm10) och är omätta av oss. Metylering är det
märke Nguyen et al. utpekar som mekanismen. Premissen är alltså oprövad i det märke som mest
sannolikt bär den — inte för att datan saknas, utan för att vi inte mätt den.

Det är skillnaden mellan "vi hittade den inte" och "den finns inte". Den andra formuleringen är
den vi nu kan stå för, och den pekar på ett konkret experiment i stället för på fortsatt letande.

**Räkningen på två dagar:** tre förregistrerade NO-GO, ett misslyckat replikeringsförsök, en
fallen grind, två förkastade klustringar, en återtagen hypotes, fyra förregistrerade kriterier
som visade sig mäta fel sak, två egna påståenden rättade efter mätning, och en handfull fel som
hittades innan de hann bli slutsatser.

Ingen tröskel flyttades i efterhand. Det är vad disciplinen är till för.

Och behållningen är inte noll. Vi har: klass 1/2-uppdelningen fysiskt belagd i mus, en
SC-selektiv SOX-anrikad regionmängd validerad i två dataset, hårcellsidentitet fastställd med
47,3× separation, en celltypsmodell som slår AlphaGenome 2 med +0,198 och generaliserar till ett
annat labb — och ett exakt besked om vilket experiment som saknas för att pröva premissen.

Det är fortfarande billigare att veta detta nu än efter att ha designat enhancers mot en premiss
ingen har mätt.
