# Förregistrering: är klass 2-enhancers anrikade i författarnas egna DMR-anrop?

**Skriven:** 2026-11-24, före mätning. **Committas före första körningen.**

---

## 1. Varför detta test, och varför just nu

Mognadsaxeln har fallit i H3K4me1 två gånger. Granskningen av Flotoswitch v0.5.0 avslöjade att
**DNA-metylering finns vid P6** — det märke Nguyen et al. (*PNAS* 2023) utpekar som mekanismen —
och att vår syntes felaktigt påstod att bara H3K4me1 var mätbart.

Men att köra ytterligare ett kontinuerligt signaltest med kalibermatchning vore det fjärde av
samma slag. Och Flotoswitchs fas 5 har redan gjort precis det, **med vår egen kod**, vilket gör
deras utfall oanvändbart som oberoende besked (se `docs/granskning_flotoswitch_v050.md`).

Istället finns något bättre: **författarna har deponerat sina egna DMR-anrop.**

| mängd | regioner | total bp | andel av genomet |
|---|---|---|---|
| `DMR_de_novo_SC-specific` | 3 058 | 1,24 Mb | 0,046 % |
| `DMR_de_novo_HC-specific` | 6 746 | 3,32 Mb | 0,122 % |
| `DMR_de_novo_common` | 9 683 | 4,51 Mb | 0,165 % |
| `DMR_pre-established` | 2 850 | 1,28 Mb | 0,047 % |

Alla mm10, sha256 i `data/raw/GSE224563_dmr/MANIFEST.json`.

**Detta är ett annat slags test än allt vi kört.** Alla tidigare mått var kontinuerliga
signaljämförelser. Detta är ett mängdöverlappningstest mot en **externt definierad** regionmängd
— beräknad av artikelns författare, med deras metoder, på deras data. Oberoende av våra
kriterier, vår toppmängd och Flotoswitch.

---

## 2. Frågan

> Överlappar våra klass 2-lika toppar författarnas **de novo SC-specifika** DMR:er oftare än
> matchad bakgrund gör?

Premissen förutsäger ja: om klass 2-enhancers låses av de novo-metylering under
stödjecellsmognad ska de vara anrikade i just den mängden.

### Tolkningsberoende som måste stå

Vi antar att "de novo SC-specific" betyder *regioner som får metylering under
stödjecellsmognad, specifikt i stödjeceller*. Det är den rimliga läsningen av namnet och av
artikelns tes, och `!Sample_description` listar mängderna på samtliga WGBS-prover, alltså är de
en serienivåprodukt av metyleringsanalysen.

**Men vi har inte artikeln.** Betyder "de novo" något annat — exempelvis regioner som skiljer
HC från SC oavsett ålder — ändras testets innebörd. Det ska stå i resultatet, och det är en
begränsning vi inte kan lösa utan artikeln.

---

## 3. Metod

**Regioner:** de 4 378 klass 2-lika topparna i `data/processed/klass2_lika_toppar.bed`
(sha256 `d2d0036444b77568…`), oförändrade.

**Bakgrund:** reproducerbara P1SC konsensus-ATAC-toppar som **inte** är klass 2-lika,
kalibermatchade ±25 % på P1SC-ATAC-signal — samma konstruktion som i `ef05308` och `a982bb0`.
Matchningen sker på ATAC-nivå, inte metylering, eftersom metyleringen är det som mäts.

**Mått:** andelen regioner som överlappar minst en DMR i mängden, för klass 2 respektive
bakgrund. Anrikning = kvoten mellan andelarna. Permutationstest på andelsskillnaden,
1 000 omdragningar.

---

## 4. Kriterier

### E1 — anrikning i de novo SC-specifika DMR:er

Andelen klass 2-lika toppar som överlappar en de novo SC-specifik DMR ska vara **minst 2×**
bakgrundens andel, med permutationstest **p < 0,01**.

*Detta kriterium misslyckas om* klass 2-lika toppar överlappar SC-specifika DMR:er lika ofta som
matchade SC-öppna toppar gör. Då är de novo-metylering inte riktad mot klass 2 utan mot
stödjecellens öppna kromatin i allmänhet — och metylering är då inte mekanismen som låser just
regenerationsprogrammet. Gränsen 2× är densamma storleksordning som projektet krävt på andra
anrikningar (klustringens 2×/3×), och är den minsta anrikning som gör metylering till en
rimlig **primär** mekanism snarare än en marginell korrelat.

### E2 — polaritet: SC-specifikt mer än HC-specifikt

Anrikningen i `de_novo_SC-specific` ska **överstiga** anrikningen i `de_novo_HC-specific`.

*Detta kriterium misslyckas om* klass 2-topparna är lika eller mer anrikade i HC-specifika
DMR:er. Klass 2 är per definition SC-selektivt (verifierat: H3K27ac log2(SC/HC) = +3,55 och
+4,14 vid Eh5/Eh7). Att de i stället låg i HC-specifika DMR:er skulle betyda att vår
klass 2-mängd inte är det vi tror, eller att DMR-etiketterna betyder något annat än vi antagit
(avsnitt 2). Det är ett kontrollkriterium, inte en hypotes.

### E3 — de novo, inte förbefintligt

Anrikningen i `de_novo_SC-specific` ska **överstiga** anrikningen i `pre-established`.

*Detta kriterium misslyckas om* klass 2-topparna är lika anrikade i förbefintligt metylerade
regioner. Då handlar signalen om var metylering redan fanns före mognaden, inte om låsning under
den — och premissen handlar om låsning. De två mängderna är nästan lika stora (3 058 mot 2 850
regioner, 1,24 mot 1,28 Mb), så jämförelsen är inte skev i storlek.

### Utfall

- **Go:** E1, E2 och E3 passerar. De novo SC-specifik metylering är riktad mot klass
  2-enhancers, och premissens mekanism har stöd i en extern, oberoende regionmängd.
- **Delvis:** E1 passerar men E2 eller E3 faller → anrikning finns men är inte specifik för
  rätt DMR-klass. Rapporteras som sådant, och tolkningen av DMR-etiketterna måste då granskas.
- **No-Go:** E1 faller → metylering är inte riktad mot klass 2 mer än mot SC-öppen kromatin i
  allmänhet.

Inga trösklar justeras efter körning.

---

## 5. Full redovisning av vad jag redan vet

Förregistrering är värdelös om jag låtsas vara blind på något jag sett.

1. **Flotoswitchs fas 5 ger FAIL** på sitt motsvarande R2-kriterium: klass 2 slår inte alla fyra
   kontroller i varken WGBS eller H3K27me3, mätt som kontinuerlig signal. **Jag förväntar mig
   därför att E1 kan falla.** Men deras test använder vår kod och ett annat mått; detta test är
   en mängdöverlappning mot externa DMR-anrop och kan ge ett annat svar.
2. Jag har **inte** beräknat någon överlappning, i någon riktning, för någon av de fyra
   mängderna.
3. Trösklarna (2×, p < 0,01, och de två ordningsvillkoren) är satta av samma skäl som projektets
   tidigare anrikningströsklar, inte mot något observerat tal.

Att ett utfall är förväntat gör inte testet meningslöst — men att kalla det "blint" vore
felaktigt, och därför står detta här.

---

## 6. Vad testet inte kan avgöra

1. **Riktningen på metyleringen mäts inte.** Vi testar överlappning med DMR-anrop, inte
   metyleringsnivå. Om en region är anrikad i de novo SC-specifika DMR:er vet vi att författarna
   kallade den differentiellt metylerad, inte hur mycket eller åt vilket håll.
2. **DAPT-kontrasterna används inte**, och det är ett medvetet val: GSM7026040/42 har **titel
   och filnamn omkastade** på `TDT` mot `TDT_GFP`, och GSM7026044 har titeln `P6_SC_DAPT` men
   `developmental stage: P0` plus explant-kultur och annan muslinje än P6_SC in vivo. Ingen av
   de kontrasterna är säker från det publika materialet. Det är en hazard värd att dokumentera,
   inte en analys värd att köra.
3. **Ingen kausalitet.** Anrikning säger inte att metyleringen orsakar låsningen.

## 7. Rapportering

JSON till `results/`: andelar och anrikningar för alla fyra DMR-mängder, permutations-p,
regionantal, sha256 för både toppmängd och DMR-filer, genombygge, git-commit, tidsstämpel.
Plus `docs/dmr_anrikning_resultat.md`.
