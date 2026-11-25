# Förregistrering: kan modellen skilja öppet kromatin från stängt?

**Skriven:** 2026-11-25, före mätning. **Committas före första körningen.**

---

## 1. Luckan

Plan B tränades på `data/processed/peak_matrix.parquet` — **enbart toppar**. Modellen har aldrig
sett en stängd region, och vi har aldrig utvärderat den på någon.

Det gör vårt stående resultat smalare än det låter. Påståendet

> Plan B ρ = 0,4255 mot AlphaGenome 2:s 0,2279, parad skillnad +0,1976 [+0,1418; +0,2513]

handlar om **relativ signal bland toppar**. Det är betingat på att man redan vet var topparna
är. Om modellen inte kan skilja en öppen region från en stängd är den inte en
tillgänglighetsprediktor utan en rangordnare av redan kända element.

Det är den första frågan en granskare ställer, och den är obesvarad. `sjalvgranskning.md`
punkt 6 och 7 ligger intill men täcker den inte.

**Och frågan har praktisk betydelse för projektets mål.** Ska modellen användas för att designa
en syntetisk enhancer måste den kunna säga att en *konstruerad* sekvens är aktiv — en sekvens som
inte finns i någon toppmängd. Kan den bara rangordna bland verkliga toppar duger den inte till
design. Det här testet avgör om verktyget håller för det den ska användas till.

---

## 2. Mängderna

Allt på **chr6 och chr18**, projektets strikt undanhållna testkromosomer. Modellen har aldrig
tränat på dem.

**Öppna (positiva):** reproducerbara P1SC-ATAC-konsensustoppar enligt
`consensus_reproducible`, med genomnormaliserad signal ≥ medianen — samma definition som i
`ef05308`. Centrerade till 1 000 bp, modellens indatabredd.

**Stängda (negativa):** 1 000 bp-fönster på samma kromosomer som **inte överlappar någon topp i
någon av våra GSE150010-filer** — varken ATAC (P1SC, P1HC, P21cSC, P21uSC), histoner
(H3K4me1, H3K27ac, H3K27me3, H3K4me3) eller ATOH1 CUT&RUN. Alltså fönster där ingen av tolv
mätningar sett något.

Det är en strängare definition än "inte en P1SC-topp": ett fönster som är öppet i hårceller
men stängt i stödjeceller är inte stängt kromatin, det är celltypsspecifikt kromatin, och att
kalla det negativt skulle göra testet lättare än det ska vara.

Fönster som överlappar `chrN_random`/`chrUn` eller som innehåller > 10 % `N` i mm10 utesluts.
Lika många stängda som öppna, dragna med frö `RANDOM_SEED = 20261122`.

---

## 3. Mått och kontroller

Modellens predikterade **P1SC**-nivå används som poäng. AUROC över öppna mot stängda, med
95 %-CI från 1 000 bootstrapomdragningar av regioner.

| arm | vad den testar |
|---|---|
| **modellen** (predikterad P1SC) | huvudsignalen |
| **GC-halt** | slår vi trivial sekvensstatistik? |
| **permuterade etiketter** | ren bakgrund, ska ge AUROC ≈ 0,5 |

GC-armen är den som betyder något. GC-halt förutsäger öppet kromatin förvånansvärt väl, och en
modell som inte slår den har inte lärt sig något utöver bassammansättning.

---

## 4. Kriterier

### B1 — modellen slår GC-halt

Modellens AUROC ska vara högre än GC-haltens, med **icke-överlappande 95 %-CI**.

*Detta kriterium misslyckas om* GC-halt är lika bra. Då har modellen inte lärt sig
sekvensgrammatik utöver bassammansättning, och dess prediktioner på konstruerade sekvenser är
inte mer informativa än att räkna G och C. Det vore ett allvarligt besked för AP3, eftersom
designen vilar på att modellen kan bedöma nya sekvenser.

### B2 — AUROC minst 0,70

Absolut tröskel på modellens AUROC.

*Detta kriterium misslyckas om* modellen ligger nära slumpen (0,5) trots att den slår GC. Då är
skillnaden mot GC verklig men för liten för att modellen ska kunna användas som orakel.
Gränsen 0,70 är satt lågt med avsikt: det är den nivå där en klassificerare börjar vara
praktiskt användbar, och vi vill veta om modellen är *användbar*, inte om den är utmärkt.
Att sätta den högre vore att kräva något vi inte tränat för — modellen tränades på
regressionsmål bland toppar, inte på klassificering öppet/stängt.

### B3 — det befintliga resultatet står kvar

På den öppna mängden ensam ska den differentiella SC-mot-HC-korrelationen vara **oförändrad**
inom bootstrap-CI jämfört med `planb_eval`-körningarna.

*Detta kriterium misslyckas om* den nya regionmängden ger ett annat ρ än tidigare rapporterat.
Då mäter vi inte samma sak som förut, och B1/B2 går inte att relatera till det stående
resultatet. Det är en kontroll av att mängderna är jämförbara, inte en hypotes.

### Utfall

- **Verktyget håller:** B1, B2 och B3 passerar. Modellen skiljer öppet från stängt bättre än
  sekvensstatistik, och det stående resultatet står. Den kan användas för att bedöma
  konstruerade sekvenser, med den precision AUROC anger.
- **Smalare än vi trott:** B1 passerar men B2 faller → modellen vet något men för lite.
  Påståendet måste kvalificeras till "rangordnar bland öppna regioner".
- **No-Go för design:** B1 faller → modellen slår inte GC-halt på öppet mot stängt. Då kan den
  inte användas som orakel för syntetiska sekvenser, och AP3:s förutsättning saknas.

Inga trösklar justeras efter körning.

---

## 5. Vad jag redan vet

Flotoswitchs Test C1/C2 rapporterar att deras `SmallCNN v1` nådde AUROC 0,7614 på oselegerade
rutor vid *Atoh1* och *Pou4f3*, mot AlphaGenome 2:s 0,8581 — alltså att AG2 var bättre där. Det
är en annan modellversion, andra regioner och ett annat urval, och deras siffror används inte
som referens. **Men förväntningen är därmed att vår modell kan ligga runt 0,7–0,8**, och det
ska stå här i stället för att låtsas om något annat.

Jag har inte beräknat någon AUROC, i någon variant, för vår modell.

---

## 6. Vad testet inte avgör

1. **Det jämför inte med AlphaGenome 2.** AG2-anrop på tusentals stängda fönster kostar kvot
   och kräver egen förregistrering. Frågan här är om *vår* modell duger till design, inte vem
   som är bäst.
2. **AUROC öppet/stängt är inte aktivitet.** Att modellen kan säga "detta ser ut som öppet
   kromatin" är nödvändigt men inte tillräckligt för att bedöma en syntetisk enhancer.
3. **Modellen tränades inte för detta.** Den optimerades på regression bland toppar. Ett svagt
   utfall betyder att den inte duger som klassificerare — inte nödvändigtvis att arkitekturen
   eller datan är fel.

## 7. Rapportering

JSON till `results/`: AUROC med CI för alla tre armar, antal öppna och stängda fönster,
definitionen av stängd, B1–B3 med utfall, ρ-jämförelsen för B3, sha256 för modellvikter,
genombygge, git-commit, tidsstämpel. Plus `docs/bakgrundstest_resultat.md`.
