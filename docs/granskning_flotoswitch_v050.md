# Granskning av Flotoswitch v0.5.0 (2026-11-24, andra genomgången)

Flotoswitch har gått från v0.4.1 till v0.5.0 sedan gårdagens granskning: tre nya commits,
**19 233 nya rader**. Mappen och repot är oförändrade av oss — enbart läsningar.

Den här granskningen gav ett fynd som ändrar hur hela jämförelsen ska läsas, och en **rättelse
av ett faktafel i vår egen syntes**.

---

## 1. Kodflödet går OtoSwitch → Flotoswitch, inte omvänt

Detta måste stå först, eftersom allt annat beror på det.

Flotoswitch v0.5.0 innehåller `src/otoswitch/criteria.py` med identifierare **jag myntade i det
här projektet i dag**:

| identifierare | OtoSwitch | Flotoswitch |
|---|---|---|
| `K0_celltypskontroll` | 3 förekomster | **3** |
| `K1_tappar_h3k27ac` | 3 | **3** |
| `K2_specifik_mot_bakgrund` | 3 | **3** |
| `failure_scenario` | 7 | **7** |
| `consensus_reproducible` | i `maturity.py` | **1** |
| `REQUIRED`-tupeln | identisk | identisk |

Plus `json_safe` / `dumps_strict_json` (vår NaN-rättning), `caliper_match_indices` (vår
kalibermatchning) och `docs/EXPERIMENT_SOM_SAKNAS_K0_K4.md` (vår experimentspecifikation).

**Tidsordningen är entydig:**

| | skapad |
|---|---|
| `OtoSwitch/src/otoswitch/criteria.py` | 2026-11-24 **10:08** (`07e0f10`) |
| `Flotoswitch/src/otoswitch/criteria.py` | 2026-11-24 **18:02** (`9ad6b8c`) |

Åtta timmar senare. Flotoswitchs README anger dessutom att projektet läser `../OtoSwitch` via
`OTOSWITCH_REF`.

### Varför det spelar roll, och varför det inte är en anklagelse

Att samma person kopierar sitt eget arbete mellan sina egna repon är helt legitimt. Men den
**epistemiska** konsekvensen är avgörande:

> **Flotoswitchs fas 5 kan inte tjäna som oberoende bekräftelse av något i OtoSwitch.**

Deras analyser använder våra kriteriefunktioner, våra trösklar, vår konsensuskonstruktion och vår
kalibermatchning. Att ta deras utfall som stöd för våra slutsatser vore att räkna vår egen analys
två gånger — genom ett repo där förregistrering och resultat ligger i samma commit.

**Och jag var nära att göra just det.** Under granskningen skrev jag först att deras fas 5-FAIL
på metylering var "oberoende konvergens" med våra H3K4me1-resultat. Det är det inte. Det är vår
egen metod, körd på ett annat märke, i ett annat repo. Precis den cirkularitet regel 2 och hela
kontrollarmsdisciplinen finns för att hindra.

---

## 2. Det som ÄR värt att ta: pekaren till metyleringsaxeln

Flotoswitchs `scripts/download_phase5_primary_data.py` pekar på prover i GSE224563 som vi inte
har hämtat. **Verifierat direkt mot GEO, inte mot deras påstående:**

| märke | prover | filformat |
|---|---|---|
| **WGBS** | P1_HC, P1_SC, **P6_SC**, P21_SC, **P6_SC_DAPT** (2 replikat var, 10 filer) | bigWig, mm10 |
| **H3K27me3** CUT&Tag | P1_HC, P1_SC, P8_SC, P21_SC (2 replikat var, 8 filer) | bigWig, mm10 |

Bekräftade GSM-nummer och filnamn: `GSM7026008/9_WGBS_P6_SC_rep1/2.bw`,
`GSM7026010_WGBS_P21_SC_rep1.bw`, `GSM7026024_P8_SC_H3K27me3_CutnTag_rep1.bw`,
`GSM7026044_P6_DAPT-cSC-WGBS-73-rep1.bw` m.fl.

### Varför detta betyder något för oss

**DNA-metylering finns vid P6.** Det är exakt den ålder litteraturen pekar på, och det är det
märke Nguyen et al. (*PNAS* 2023) identifierar som **mekanismen** — metylering ersätter
H3K27me3-repression i mogna stödjeceller, och TET-medierad demetylering är nödvändig för att
neonatala stödjeceller ska kunna transdifferentiera.

Dessutom finns **P6_SC_DAPT**: Notch-inhiberade stödjeceller vid P6, alltså celler som drivits
mot transdifferentiering. Det är en funktionell perturbation, inte bara en tidsserie.

---

## 3. Rättelse: vår syntes innehåller ett faktafel

`docs/mognadsaxel_syntes.md` avsnitt 4 säger:

> "Mognadsaxeln kan alltså bara mätas i **H3K4me1**."

**Det är fel.** Mognadsaxeln kan mätas i:

- **H3K4me1** vid P1, P6/P8, P21 — gjort
- **DNA-metylering (WGBS)** vid P1, **P6**, P21 — finns, inte gjort
- **H3K27me3** vid P1, P8, P21 — finns, inte gjort

Vad som **inte** finns vid P6 är tillgänglighet (ATAC) och acetylering (H3K27ac). Det var den
korrekta slutsatsen, och jag generaliserade den felaktigt till "bara H3K4me1".

Värre: **vår egen inventering motsäger påståendet.** `docs/externa_data_mognadsaxeln.md`
avsnitt 2 har tabellen `| **WGBS** (metylering) | ✓✓ | – (P6 ✓✓) | ✓✓ |` — alltså noterade vi
redan 2026-11-24 att WGBS finns vid P6, och skrev sedan en slutsats som bortsåg från det.

Det är ett eget fel, inte något Flotoswitch orsakade. Men det var genomgången av deras fas 5 som
avslöjade det, och det är den konkreta behållningen av den här granskningen.

---

## 4. Vad som fortfarande inte går att ta

| sak | skäl |
|---|---|
| Fas 5-resultaten (WGBS/H3K27me3-barriären) | Bygger på vår kod → inte oberoende. Dessutom ligger `PREREGISTRERING_FAS5…md` och `phase5_epigenetic_barrier.json` i **samma commit** (`9ad6b8c`, 18:02) |
| `Lfng_RE1`–`RE3`-koordinater | Fortfarande hårdkodade med PNAS 2025 som källa. Vi har inte artikeln; koordinater vi inte kan spåra till primärkälla används inte |
| `SmallCNN v2/v3`-resultat | Oförändrat skäl: annan arkitektur, same-commit-förregistrering |
| dCas9-TET1-sgRNA-panelen (26 guider, Tmc1/Ocm/Cabp2/Otof) | Mekanistiskt motiverad i Nguyen, men designartefakt bakom vår AP3-stage-gate (regel 1). Inte data |
| MPRA v5, AAV-konstruktioner, CRO-brief | Samma: AP3 |
| Human scRNA (GSE213796 W9.2) | AP2, gated |

En notering om deras egna siffror, utan att ta dem: deras fas 5 ger R1 **FAIL** (replikat-QC under
0,50) och R2 **FAIL** (klass 2 slår inte alla fyra kontroller i varken WGBS eller H3K27me3).
Det är förenligt med vårt mönster — men som avsnitt 1 visar får det inte räknas som stöd.

---

## 5. Vad som följer

Två saker, i ordning:

1. **Rättelsen i avsnitt 3 görs nu.** Syntesen får inte stå med ett påstående som motsägs av vår
   egen datainventering.
2. **Metyleringsaxeln är värd en egen förregistrerad analys.** Argumenten för: det är märket
   litteraturen utpekar som mekanismen, P6 finns, det finns en funktionell DAPT-perturbation, och
   våra K0–K4-kriterier är redan byggda och testade. Argumentet emot: specificitetstestet har nu
   fallit i två märken, så utfallet är sannolikt detsamma.

   **Att jag känner Flotoswitchs utfall i förväg ändrar inte förregistreringens värde**, så länge
   inga trösklar justeras mot det. Men det ska stå i förregistreringen att utfallet var känt i
   förväg — annars är "blind" en felaktig beskrivning.

## Metodlärdom

**Kodåteranvändning mellan egna projekt gör dem beroende, och beroendet är osynligt i
resultatfilerna.** Ingen av Flotoswitchs JSON-rapporter säger att kriterierna kommer från
OtoSwitch. Hade jag inte känt igen mina egna identifierarnamn hade jag räknat deras fas 5 som
oberoende bekräftelse.

Det är ett argument för att varje resultatfil ska bära härkomsten för sin **metod**, inte bara
för sin data — på samma sätt som vår CI redan kräver `git_commit` och `genome_build` i varje
rapport.
