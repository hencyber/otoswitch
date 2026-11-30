# Förregistrering: modell med CNS-kanal

**Skriven:** 2026-11-25, före mätning. **Committas före första körningen.**

---

## 1. Varför detta, och varför det är AP3:s grind

Projektets mål är att få hårceller att växa tillbaka. Regel 11 anger AP3:s designlogik:

> hög aktivitet i skadad vuxen stödjecell, aktiv nedstängning i hårcell via GFI1-repressormotiv,
> **noll aktivitet i CNS och *stria vascularis***

**Vår modell kan inte förutsäga CNS.** Den har fyra utgångar — P1SC, P1HC, P21cSC, P21uSC. Att
öppna AP3-gaten nu vore att generera kandidater vi inte kan screena för det farligaste felläget:
en enhancer som är aktiv i hjärnan. En AAV som levereras intrakokleärt når CNS, och
CNS-aktivitet är inte en svaghet i designen utan det som stoppar en genterapi.

Verktyget är i övrigt klart. Tre förutsättningar är prövade och håller:

| förutsättning | mått |
|---|---|
| slår bästa publika modellen på rätt celltyper | +0,198 mot AlphaGenome 2 |
| bedömer sekvenser utanför kända toppar | AUROC 0,9594 |
| följer en förklarlig regel | SOX-beroende +0,2572, 3,8× över bakgrund |

Den fjärde — **kan den säga nej till hjärnan?** — saknas, och det är den som gör AP3 försvarbart.

---

## 2. Kontrollvärdet, egenmätt

ENCODE P0 mushjärna (`ENCSR310MLB` ATAC, `ENCSR094TTT` H3K27ac, mm10, sha256-verifierade),
genomnormaliserat, egen mätning:

| region | klass | hjärna ATAC | hjärna H3K27ac |
|---|---|---|---|
| **Eh5** | 2 | **0,0000** | **0,0000** |
| **Eh7** | 2 | **0,0000** | **0,0000** |
| Eh3 | 1 | 0,0000 | 0,0000 |
| Eh1 | 1 | 1,1332 | 0,0000 |
| *Sox2 TSS (positiv kontroll)* | — | *1,8321* | *2,0611* |

Klass 2-enhancerna är **helt stängda i P0-hjärna**. Den positiva kontrollen bekräftar att
nollorna är verkliga nollor och inte ett inläsningsfel — utan den hade "allt är noll" kunnat
betyda att jag misslyckats parsa filerna.

Det är kontrollvärdet en hjärnkanal måste kunna återskapa.

---

## 3. Vad som ändras i träningen

**Inte bara en extra etikett.** Konsensusmängden måste också innehålla **hjärnöppna regioner**,
annars ser modellen aldrig ett fönster som är öppet i hjärna och stängt i koklea — och kan inte
lära sig skillnaden. Att bara lägga på en hjärnkolumn på de befintliga 505 637 kokleära fönstren
vore att lära modellen hjärnsignal *betingat på att regionen redan är en kokleatopp*.

Ändringar:

1. `config.MEASURED` utökas med `BRAIN_P0_ATAC` (ENCFF198WWJ, ENCFF552XOK) och
   `BRAIN_P0_H3K27ac` (ENCFF676TSV, ENCFF792TCD).
2. Konsensus byggs om med hjärntopparnas summits inkluderade, samma `PEAK_WIDTH = 1000` och
   `MIN_SIGNAL = 2.0`.
3. Modellen får **sex** utgångar i stället för fyra.
4. **Kromosomuppdelningen är oförändrad:** chr6 och chr18 hålls undan, som i `008ab04`. De bär
   *Atoh1* och *Pou4f3* och får aldrig ses under träning. Samma frö, `20261122`.

Den gamla modellen (`results/planb/model_best.pt`) **rörs inte**. Den nya sparas separat, så att
alla tidigare rapporterade tal förblir reproducerbara.

---

## 4. Kriterier

### C1 — hjärnkanalen fungerar

På undanhållna chr6/chr18 ska modellens predikterade `BRAIN_P0_ATAC` korrelera med uppmätt
(Spearman ρ) och **slå alla tre kontrollarmar** med icke-överlappande 95 %-CI: naiv
medelaktivitet, GC-halt och permuterade etiketter.

*Detta kriterium misslyckas om* hjärnkanalen inte är bättre än att gissa genomsnittet. Då är
CNS-prediktionen värdelös, och AP3 kan inte screena för off-target. Det vore ett fullt möjligt
utfall: hjärntopparna kommer från ett annat labb, en annan plattform och hel vävnad i stället
för sorterade celler.

### C2 — ingen degradering av det som fungerar

Den befintliga SC-mot-HC-korrelationen på referensmängden ska ligga **inom** det tidigare
bootstrap-intervallet [0,3839; 0,4664] (ur `planb_headtohead`).

*Detta kriterium misslyckas om* sex utgångar och en bredare konsensusmängd försämrar
celltypsaxeln. Då har vi köpt CNS-prediktion med projektets enda stående resultat, och priset är
för högt. Modellen ska i så fall inte ersätta den gamla.

### C3 — kontrollvärdet återskapas

Både `Eh5` och `Eh7` ska predikteras **hjärnstängda**: predikterad `BRAIN_P0_ATAC` under
**25:e percentilen** av alla fönster i testmängden, och predikterad `log2(P1SC / BRAIN_P0_ATAC)`
**> 0** vid båda.

*Detta kriterium misslyckas om* modellen predikterar hjärnaktivitet vid element som uppmätt är
exakt noll. Då kan den inte utesluta CNS-aktivitet för en kandidat, vilket är hela syftet.
25:e percentilen är satt lågt med avsikt — kravet är att modellen placerar dem bland de minst
hjärntillgängliga, inte att den träffar exakt noll, eftersom en regressionsmodell på log1p-skala
sällan gör det.

### Utfall

- **CNS-grinden passerad:** C1, C2 och C3 passerar. Modellen kan screena kandidater för
  CNS-off-target, och AP3:s designlogik går att utföra i sin helhet. Då — och först då — är
  stage-gaten för AP3 genuint passerbar.
- **Delvis:** C1 och C3 passerar men C2 faller → CNS-prediktion fungerar men kostar
  celltypsaxeln. Två modeller används då sida vid sida, den gamla för selektivitet och den nya
  för off-target, och det måste stå i varje rapport.
- **No-Go:** C1 eller C3 faller → CNS kan inte förutsägas med denna data. Då får AP3 inte
  öppnas, och nästa steg är att hitta kokleanära negativ vävnad i stället för hel framhjärna.

Inga trösklar justeras efter körning.

---

## 5. Vad jag redan vet

Flotoswitch tränade en 8-kanals `v2` och 12-kanals `v3` med hjärnkanal och rapporterar
`P1SC_ATAC vs BRAIN_P0_ATAC` ensemble ρ = +0,5603 på chr6/chr18. **Det är ingen referens**:
annan arkitektur, andra kanaler, förregistrering och resultat i samma commit, och deras kod
bygger numera delvis på vår (`docs/granskning_flotoswitch_v050.md`).

Men det betyder att **förväntningen är att C1 passerar**, och det ska stå. Jag har inte tränat
någon modell med hjärnkanal och inte beräknat någon korrelation.

---

## 6. Vad detta inte löser

1. ***Stria vascularis* saknas.** Regel 11 kräver noll aktivitet även där. Vi har ingen
   stria-data, och den finns så vitt vi vet inte publicerad som sorterad ATAC. CNS är den halva
   som går att göra nu.
2. **Hel framhjärna är inte alla CNS.** ENCODE P0 forebrain är en vävnad, inte hjärnan.
3. **Skadad vuxen stödjecell saknas fortfarande.** Regel 11:s första led. Vi har P21cSC/P21uSC,
   inte en skademodell.
4. **Ingen MPRA.** Modellen kan screena, inte validera.

## 7. Rapportering

JSON till `results/`: ρ med CI för alla sex kanaler och tre kontrollarmar, C1–C3 med utfall,
C2:s jämförelse mot [0,3839; 0,4664], predikterade värden vid Eh1/Eh3/Eh5/Eh7, antal fönster per
split, sha256 för matris och modellvikter, genombygge, git-commit, tidsstämpel. Plus
`docs/hjarnkanal_resultat.md`.
