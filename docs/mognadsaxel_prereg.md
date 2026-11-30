# Förregistrering: mognadsaxeln P1 → P6 → P21 i stödjeceller

**Skriven:** 2026-11-23. **Committas före första körningen.** Git-tidsstämpeln är beviset
(regel 4).

---

## 1. Frågan

Projektets premiss är att klass 2-enhancers vid *Atoh1* är öppna i den neonatala stödjecellen
och **stängs av när cellen mognar** — det är själva fönstret som OtoSwitch vill återöppna.
Hittills har allt vi mätt legat på celltypsaxeln (SC mot HC vid P1). Mognadsaxeln har varit
outvärderad eftersom vi bara hade ATAC vid P1 och P21.

Vi har nu H3K4me1 för **P1SC, P6SC, P21cSC och P21uSC** (GSE150010, mm10). Tao et al. (2021)
beskriver nedstängningen som tvåstegs: borttagning av H3K4me1-priming plus H3K27-deacetylering
mellan P1 och P6. H3K4me1 är därför rätt märke, och **P6-ledet är det avgörande** — litteraturen
placerar klass 2-stängningen mellan P1 och P6, inte P1 och P21.

Två frågor, i ordning. Faller den första är den andra meningslös.

- **Del 1 (facit):** Stänger klass 2-enhancers ned sin H3K4me1 mellan P1SC och P6SC/P21cSC,
  mätt mot regioner som *inte* ska stänga?
- **Del 2 (modell):** Predikterar vår befintliga SmallCNN — tränad på ATAC, aldrig på H3K4me1
  och aldrig på P6 — den nedstängningen på undanhållna kromosomer?

---

## 2. Vad jag redan har sett (full redovisning)

Jag är **inte blind** på delar av detta, och förregistreringen är värdelös om jag låtsas vara det.

Sett, under arbetet med att avgöra om datan alls räcker:

| mätning | värde |
|---|---|
| H3K4me1 replikatkonkordans (chr6+chr18, 1 kb-bins, Spearman) | P1SC 0,629 · P6SC 0,560 · P21cSC 0,563 · P21uSC 0,407 |
| genomnormaliserad H3K4me1, log2(P1SC/P6SC) | Eh5 +0,44 · Eh7 +2,48 · Eh1 +4,22 · Eh3 +6,62 |
| genomnormaliserad H3K4me1, log2(P1SC/P21cSC) | Eh5 +1,93 · Eh7 +3,03 · Eh1 +4,21 · Eh3 +6,62 |
| fönstermedel över Atoh1-lokuset (524 kb) | P1SC 0,234 → P6SC 0,090 → P21cSC 0,034 |
| ATOH1 CUT&RUN (E17HC) vid enhancerna | Eh1 43,2 · Eh2 33,6 · Eh3 67,4 · Eh4 0,0 · Eh5 0,0 · Eh6 0,0 · Eh7 0,0 |

**Inte** sett, och det är dessa som avgör utfallet:

- H3K4me1 vid de persisterande SC-identitetsregionerna (kontrastgruppen, se 4.2) — inget värde
  beräknat för någon av dem, vid något stadium.
- Fördelningen över matchade bakgrundsregioner.
- Varje modellprediktion på denna axel.
- Varje siffra för P21uSC utöver replikatkonkordansen.

Trösklarna nedan är satta utifrån replikatkonkordansen (ett mått på hur mycket precision som
finns att ha) och utifrån biologin — inte utifrån kontrastgruppens värden, som är oberäknade.

---

## 3. Normaliseringen: det val som avgör tecknet

Detta är den viktigaste metodfrågan, och jag höll på att få den fel.

`src/otoswitch/measured.py::population_signal` normaliserar varje replikat till medelvärde 1
**inom fönstret**. För celltypsaxeln är det rätt: P1SC och P1HC delar lokusets aktivitetsnivå,
så fönstermedlet är ren djupskillnad och ska divideras bort.

För mognadsaxeln är det förödande. Hela Atoh1-lokuset tystas **6,8×** från P1SC till P21cSC
(0,234 → 0,034). Per-fönster-normalisering dividerar bort just det, och då mäter man inte "stängs
elementet?" utan "stängs elementet mer än sina grannar?". Samma data, båda normaliseringarna:

| element | per fönster, log2(P1SC/P21cSC) | genomnormaliserat, log2(P1SC/P21cSC) |
|---|---|---|
| Eh5 | **−1,00** (stiger 2×) | **+1,93** (faller 3,8×) |
| Eh7 | +0,15 | +3,03 |

**Motsatt tecken på projektets centrala påstående.** Per-fönster-normalisering hade gett
slutsatsen att Eh5 *öppnas* under mognad.

**Beslut:** mognadsaxeln använder **genomtäckande normalisering** — varje replikat skalas med sitt
eget medelvärde av `signalValue` över alla toppar i filen, inte över fönstret. Lokusets globala
nedstängning är en del av biologin (Tao et al.), inte en störning att dividera bort.

`population_signal` ändras **inte**. Den används av redan rapporterade celltypsresultat, och att
ändra den i efterhand hade tyst flyttat äldre siffror. Mognadsaxeln får en egen väg,
`maturity_signal`, med normaliseringsläget i signaturen och i rapportens JSON.

Förbehåll som ska stå i rapporten: skalning på medelvärdet av `signalValue` korrigerar för
peak-callerns signalskala, inte för biblioteksdjup. Det är mindre fel för denna fråga, inte
rätt i absolut mening.

---

## 4. Regioner (låsta nu)

### 4.1 Målgrupp — ska stänga

Klass 2-enhancers vid *Atoh1*, mm10, ur `data/enhancers.json` (PNAS 2024, Dataset S1+S5):

- `Eh5` chr6:64,910,151–64,911,247
- `Eh7` chr6:64,917,064–64,917,690

Bara två element. Det är få, och därför är gruppnivå-statistik på dem svag — de rapporteras
individuellt, och det breda utfallet avgörs av Dataset S4D-regionerna (4.3).

### 4.2 Kontrastgrupp — ska INTE stänga

Stödjeceller förblir stödjeceller vid P21. Regioner som bär stödjecellens *identitet* ska
behålla sin H3K4me1-priming genom mognaden. TSS ±5 kb för `Sox2`, `Hes5`, `Lfng`, `Prox1`,
`Fgfr3` (koordinater ur `data/regions.json`, verifierade mot `ncbiRefSeqCurated` med exakt
`name2`-matchning och strand).

Detta är den rätta kontrasten. **Klass 1 används inte som kontrast**, och det är ett byte mot
vad jag först tänkte: klass 1 (`Eh1`–`Eh3`) är hårcellsenhancers som aldrig var SC-aktiva, så
att de faller säger inget om mognad. ATOH1 CUT&RUN visar dessutom att `Eh4` — märkt klass 1 i
våra data — **inte binder ATOH1 alls** (0,0 i båda replikaten, mot 33–67 vid Eh1–Eh3). Klass 1
är alltså inte en homogen grupp i mus, och tre av våra sex klass 1-element är `Eh4`-delar. En
kontrastgrupp byggd på den etiketten hade varit halvt sammansatt av element som inte hör dit.

### 4.3 Bred målgrupp

Dataset S4D (PNAS 2024, `data/raw/pnas2024/pnas.2418098121.sd04.xlsx`): de tidiga
hårcellsgener kring vilka artikeln rapporterar att 82,5 % av klass 2-liknande toppar tappar
tillgänglighet mellan P1 och P6. Regionerna hämtas ur arket, TSS ±200 kb, begränsat till
chr6 och chr18 (undanhållna kromosomer, så del 2 kan köras på samma mängd).

Den siffran, 82,5 %, verifieras ur arket innan den citeras — den är hittills andrahandsuppgift
från systerprojektet och ska inte föras vidare på tro.

### 4.4 Matchad bakgrund

För varje målregion dras 100 bakgrundsregioner på samma kromosom, matchade på (a) samma
längdklass ±20 %, (b) avstånd till närmaste TSS inom samma decil, (c) P1SC-H3K4me1-nivå inom
samma decil. Fröet är `RANDOM_SEED = 20261122`. Matchningen på P1SC-nivå är nödvändig: utan den
jämförs starka element mot svaga, och ett starkt element har mer att tappa.

---

## 5. Mått

**Primärmått del 1:** per region, genomnormaliserat
$\Delta = \log_2(\text{P1SC} / \text{P6SC})$ och $\log_2(\text{P1SC} / \text{P21cSC})$,
pseudocount 0,01. Rapporteras som skillnad mellan målgrupp och kontrastgrupp, och som
målregionens percentil i sin egen matchade bakgrundsfördelning.

**Primärmått del 2:** Spearman ρ mellan modellens predikterade $\log_2(\text{P1SC}/\text{P21cSC})$
och det uppmätta, över Dataset S4D-regionerna på chr6/chr18. Delta-mot-delta, aldrig nivå
(regel 3).

**Sekundärt:** P21uSC separat (skadade/obehandlade kokleor skiljer sig, och replikatkonkordansen
är där bara 0,407 — svagast i hela materialet).

Kontrollarmar, alla fem obligatoriska (regel 2):

| arm | vad den testar |
|---|---|
| huvudsignal | P1SC → P6SC/P21cSC |
| permuterade stadieetiketter | hur mycket är ren bakgrund |
| ortogonal kontrast P21cSC vs P21uSC | **koklea mot utriculus vid samma ålder** — fångar modellen "mognad" eller bara "skillnad"? |
| naiv baslinje: medel-H3K4me1 över alla stadier | slår vi "gissa genomsnittet"? |
| sekvensbaslinje: GC-halt och avstånd till TSS | slår vi trivial sekvensstatistik? |

---

## 6. Kriterier, var och en med sitt misslyckandescenario (regel 13)

Reproducerbarhetstaket är uppmätt, inte antaget: H3K4me1-replikaten korrelerar 0,56–0,63 vid de
stadier vi behöver. Ett krav på delta-mot-delta nära 0,5 hade varit ett krav på mer precision än
facit självt har.

### K1 — klass 2 stänger, kontrastgruppen gör det inte

Både `Eh5` och `Eh7` ska ha $\log_2(\text{P1SC}/\text{P21cSC}) > 0$, och medianen för
kontrastgruppen (4.2) ska vara **minst 1,0 log2-enhet lägre** än medelvärdet för Eh5/Eh7.

*Detta kriterium misslyckas om* stödjecellens identitetsregioner (Sox2, Hes5, Lfng, Prox1,
Fgfr3) tappar H3K4me1 lika mycket som klass 2-enhancerna. Då mäter vi en generell postnatal
kromatinkondensering i hela cellen — inte en riktad avstängning av ett regenerationsprogram — och
det finns inget specifikt fönster att återöppna. Det är ett fullt möjligt utfall: H3K4me1 sjunker
globalt i lokuset, och om det sjunker lika överallt är hela premissen fel.

### K2 — effekten är större än matchad bakgrund

Eh5 och Eh7 ska båda ligga över **95:e percentilen** i sin egen matchade bakgrundsfördelning
(4.4), och Dataset S4D-regionernas median ska ligga över 75:e percentilen i sin.

*Detta kriterium misslyckas om* en slumpmässig region med samma längd, samma TSS-avstånd och
samma P1SC-nivå stänger ned lika mycket. Då är nedstängningen ingen egenskap hos klass
2-enhancers utan hos postnatalt kromatin med den profilen, och Eh5/Eh7 är bara två regioner
bland tusentals likadana.

### K3 — P6-ledet bär effekten

Minst ett av Eh5/Eh7 ska nå **halva** sin totala P1→P21c-nedgång redan vid P6SC.

*Detta kriterium misslyckas om* nedgången sker jämnt eller sent. Litteraturen (PNAS 2024,
Dataset S4D) placerar klass 2-stängningen mellan P1 och P6. Sker den i stället mellan P6 och P21
beskriver vi en annan process än den artikeln beskriver, och P6-ledet — hela skälet att hämta
denna data — tillför inget. Noterat i förväg: Eh5 och Eh7 beter sig redan olika i det jag sett
(Eh7 faller tidigt, Eh5 sent), så "minst ett av två" är satt medvetet, inte som en bakdörr.

### K4 — modellen slår alla fyra kontroller

Spearman ρ för huvudsignalen ska vara **≥ 0,25** över Dataset S4D-regionerna på chr6/chr18, med
95 %-CI (1 000 bootstrap) som **inte överlappar** någon av de fyra kontrollarmarnas CI.

*Detta kriterium misslyckas om* den naiva baslinjen kommer inom CI. Det har hänt förut i det här
projektet: marginalen mot naiv var bara +0,073 på celltypsaxeln. En modell som bara lärt sig
"starka toppar förblir starka" får hög korrelation på en axel där nästan allt sjunker, utan att
veta något om mognad.

### K5 — den ortogonala kontrasten ska vara svag

ρ för P21cSC vs P21uSC ska vara **under hälften** av huvudsignalens ρ.

*Detta kriterium misslyckas om* modellen predikterar skillnaden mellan två mogna stadier lika bra
som mognadsövergången. Då har den lärt sig en generell "dessa regioner skiljer sig"-signal, inte
en mognadsriktning, och tecknet på vår prediktion är inte tolkbart.

### Go / No-Go

- **Go:** K1, K2 och K3 passerar (facit håller) **och** K4 och K5 passerar (modellen fångar det).
- **Delvis:** K1–K3 passerar men K4 eller K5 faller → nedstängningen är verklig men vår modell
  ser den inte. Rapporteras som ett negativt resultat **om modellen**, inte om biologin.
- **No-Go:** K1 eller K2 faller → facit stöder inte premissen vid dessa regioner. Del 2 körs
  **inte**. Ett negativt AP1-resultat är ett giltigt fynd (regel 1).

Inga trösklar justeras efter körning. Faller ett kriterium rapporteras det som fallet.

---

## 7. Dataläckage

Indata till modellen: enbart DNA-sekvens. Facit (H3K4me1, P6SC, P21cSC, P21uSC) rörs aldrig i
prediktionssteget. Modellen är tränad på ATAC vid P1SC/P1HC/P21cSC/P21uSC med chr6 och chr18
strikt undanhållna — den har aldrig sett H3K4me1, aldrig sett P6, och aldrig sett dessa
kromosomer.

Kvarstående läckagerisk: modellen *har* tränats på P21cSC/P21uSC-**ATAC**. Mognadsaxeln i
H3K4me1 är ett annat märke, men inte en oberoende observation av samma celler. Det ska stå i
rapporten, och ρ för del 2 får inte beskrivas som zero-shot.

---

## 8. Vad som rapporteras

En JSON till `results/` med: dataset-ID och sha256 per fil, normaliseringsläge, genombygge
(mm10), alla regioner med koordinater, alla fem kontrollarmar, alla fem kriterier med utfall,
replikatkonkordans per stadium, tidsstämpel, git-commit. Plus `docs/mognadsaxel_resultat.md`
med utfallet mot denna förregistrering — inklusive de kriterier som faller.
