# Förregistrering: utvärdering av moget kromatinorakel (`P21cSC`, Plan B)

**Skriven:** 2026-12-02, före implementation och körning. **Committas separat innan skript och tester skrivs (Regel 4).**
**Genombygge:** `mm10` (GRCm38).
**Dataläckagespärr:** `contains_alphagenome_output = false`. Testkromosomerna `chr6` och `chr18` (som bär *Atoh1* respektive *Pou4f3*) sågs aldrig under träning eller modellval av `results/planb/model_best.pt`.

---

## 1. Vetenskaplig fråga (Stage-Gate inför vuxen/mogen enhancerdesign)

Den befintliga fyrakanalsmodellen `results/planb/model_best.pt` (`SmallCNN` i `scripts/train_planb.py`, utkanaler `POPS = ['P1SC', 'P1HC', 'P21cSC', 'P21uSC']`) är tränad på ATAC-seq ur `GSE150010` och har tidigare enbart utvärderats på den neonatala celltypskontrasten `log2(P1SC / P1HC)` (`ρ = +0,4084` på toppankrade fönster, `+0,2991` i Plan B v2 på slumpfönster med signal).

Inför eventuell enhancerdesign riktad mot mogna kokleära stödjeceller uppstår en avgörande stage-gate-fråga:

> Kan `results/planb/model_best.pt`, på helt undanhållna `chr6` och `chr18`, förutsäga kromatinselektivitet för **mogna kokleära stödjeceller (`P21cSC`)** mot både hårceller (`P1HC`) och mogna utrikulära stödjeceller (`P21uSC`) — och bär `P21cSC`-kanalen genuin mogen information utöver den neonatala `P1SC/P1HC`-axeln?

Ett negativt utfall (`NO-GO`) är ett fullt giltigt vetenskapligt fynd som stoppar vidare design baserad på denna modell utan efterhandsjustering av trösklar.

---

## 2. Modell, skalan, kontraster och mått

- **Modell:** `SmallCNN` laddad från `results/planb/model_best.pt` (tränad med `RANDOM_SEED = 20261122`, `val_loss = 0.2377` på `chr9`/`chr13`).
- **Kodning och prediktionsskala:** 1 000 bp DNA-sekvens ur `data/raw/genome/mm10.fa` one-hot-kodas med `otoswitch.encoding.one_hot_batch` (bit-identisk med `train_planb.one_hot` / `eval_planb.one_hot`). Modellens utdata i `log1p`-rymd återtransformeras exakt som `eval_planb.predict` via:
  $$\hat{y} = \exp(\max(\text{out}, 0)) - 1 = \text{expm1}(\text{clip}(\text{out}, 0, \text{None}))$$
  Körs på `cuda` (kanonisk GPU-enhet) med batchstorlek 256.
- **Kontrastmått:** `otoswitch.metrics.log_ratio(a, b)`:
  $$\text{log\_ratio}(a, b) = \log_2\!\left(\frac{\text{norm}(a) + 10^{-3}}{\text{norm}(b) + 10^{-3}}\right), \quad \text{norm}(x) = \frac{x}{\bar{x}} \text{ om } \bar{x} > 0$$
- **Korrelationsmått:** Spearman `ρ` (`otoswitch.metrics.spearman`), predikterad log-kvot mot uppmätt log-kvot (delta-mot-delta, Regel 3).
- **Parad bootstrap:** `N = 2000` bootstrap-omdragningar med `RANDOM_SEED = 20261122`. För varje fönstermängd dras samma 2 000 indexvektorer för huvudmodellen och samtliga kontrollarmar, så att skillnaden $\Delta\rho = \rho(\text{modell}) - \rho(\text{kontroll})$ beräknas parat per bootstrapreplikat med 95 %-konfidensintervall (2,5- och 97,5-percentil).

### Två förhandsdefinierade kontraster på `chr6`/`chr18`

1. **`K_HC` = `log2(P21cSC / P1HC)`** — mogen kokleär stödjecell mot hårcell. Prövar om modellen skiljer moget stödjecellskromatin från hårcellskromatin.
2. **`K_UTR` = `log2(P21cSC / P21uSC)`** — mogen kokleär stödjecell mot mogen utrikulär stödjecell (samma ålder P21, samma *Lfng-GFP*-sortering, annat organ). Prövar kokleaspecificitet oberoende av ålder och generell stödjecellsidentitet.

---

## 3. Utvärderingsarmar (Arm A och Arm B)

Enligt den bindande regeln i `docs/slumpregioner_resultat.md` ska varje `ρ` rapporteras med både toppankrad arm (A) och slumpad arm (B) vid sin sida:

- **Arm A (toppankrade testfönster):** Samtliga fönster i `data/processed/peak_matrix.parquet` med `split == "test"` och `chrom in {"chr6", "chr18"}` där minst en av kontrastens två populationer har uppmätt signal `> 0`.
- **Arm B (slumpade fönster med signal):** `20 000` slumpade, inbördes icke-överlappande 1 000 bp-fönster på `chr6`/`chr18` (`RANDOM_SEED = 20261122`, minst 3 Mb från kromosomändar, högst 10 % N-baser dvs. `N ≤ 100`), beräknade mot `GSE150010` narrowPeak och filtrerade till fönster där minst en av kontrastens två populationer har signal `> 0`.
  - **Kritisk normaliseringsregel (se `scripts/slumpregioner.py` rad 10–15):** Varje narrowPeak-replikat delas med sin normaliseringskonstant (medelvärdet av fönstermaximal `signalValue`) beräknad över **samtliga konsensusfönster i `peak_matrix.parquet`**, **aldrig** över slumpfönstren själva. Därefter bildas replikatmedelvärdet per population.
- **Reproduktionsankare `T0`:** Testfönster i `peak_matrix.parquet` (`split == "test"`, `chr6`/`chr18`) med `(P1SC > 0) | (P1HC > 0)` för kontrasten `log2(P1SC / P1HC)`.

---

## 4. Obligatoriska kontrollarmar (Regel 2)

Varje arm och kontrast körs och rapporteras med minst dessa fem jämförelsearmar (parad bootstrap mot huvudprediktionen):

| # | Kontrollarm | Definition för `K_HC` | Definition för `K_UTR` | Vad den testar |
|---|---|---|---|---|
| 1 | **Naiv öppenhetsbaslinje** | `norm(pred_P21cSC + pred_P1HC)` | `norm(pred_P21cSC + pred_P21uSC)` | Slår modellen ren "var är kromatinet öppet"? |
| 2 | **Neonatal surrogatkontroll** | `log_ratio(pred_P1SC, pred_P1HC)` | `log_ratio(pred_P1SC, pred_P1HC)` | Bär `P21cSC` egen mogen signal utöver neonatal SC-vs-HC? |
| 3 | **Fel kontrast** | `log_ratio(pred_P21uSC, pred_P1HC)` | `log_ratio(pred_P21uSC, pred_P21cSC)` | För `K_HC`: organbytt mogen SC mot HC. För `K_UTR`: omvänd polaritet (förväntas `≈ −ρ(modell)`). |
| 4 | **GC-halt** | `(G + C) / (A + C + G + T)` | `(G + C) / (A + C + G + T)` | Slår modellen trivial sekvenssammansättning? |
| 5 | **Permuterade etiketter** | Slumpad permutation av uppmätt `K_HC` | Slumpad permutation av uppmätt `K_UTR` | Pipelinebrus / nollreferens. |

---

## 5. Extern rådatavalidering (`M_EXT`) på `GSE224563`

För att pröva om modellens `log2(P21cSC / P1HC)` håller mot oberoende labb, annan epigenomisk markör (H3K4me1 CUT&Tag) och **rå kontinuerlig täckning** utan andras peak-calls utvärderas Nguyen et al. (`data/raw/GSE224563/`):

- **Jämförda populationer:**
  - `P21_SC` H3K4me1: `GSM7026030_P21_SC_H3K4me1_CutnTag_rep1.bw` + `GSM7026031_P21_SC_H3K4me1_CutnTag_rep2.bw`
  - `P1_HC` H3K4me1: `GSM7026016_P1_HC_H3K4me1_CutnTag_rep1.bw` + `GSM7026017_P1_HC_H3K4me1_CutnTag_rep2.bw`
- **Täckning och genomnormalisering:** Medelvärde per 1 000 bp-fönster via `pyBigWig` (`stats(..., type="mean")`), dividerat per replikat med dess genomtäckande medelvärde `sumData / max(nBasesCovered, 1)` ur bigWig-headern (identiskt med `scripts/replikering_h3k4me1.py`), varefter de två replikaten medelvärdesbildas per population.
- **Fönstermängd och bakgrundsmedianfilter:** Utgår från samtliga konsensusfönster på `chr6`/`chr18` i `peak_matrix.parquet` (`split == "test"`). För respektive bigWig-population beräknas en genomisk bakgrundsmedian (`bg_med`) över de `20 000` slumpade 1 000 bp-fönstren på `chr6`/`chr18` (samma slumpfönster som genererats för Arm B före ATAC-filtrering). Konsensusfönster behålls där `bw_P21_SC > bg_med_P21_SC` **eller** `bw_P1_HC > bg_med_P1_HC`.
- **Kontrast och kontroller:** Uppmätt `log_ratio(bw_P21_SC[keep], bw_P1_HC[keep])` jämförs mot modellens `log_ratio(pred_P21cSC, pred_P1HC)` samt samtliga fem kontrollarmar (inklusive parad bootstrap mot `naiv` och `GC`).

---

## 6. Förregistrerade Go/No-Go-kriterier

Varje kriterium har ett explicit biologiskt skäl och ett konkret misslyckandescenario (Regel 13).

### `M0` — Reproduktionsspärr på `T0`
- **Krav:** På `T0` i `peak_matrix.parquet` (`split == "test"`, `chr6`/`chr18`, `(P1SC > 0) | (P1HC > 0)`) ska modellens `log_ratio(pred_P1SC, pred_P1HC)` ge `ρ = +0,4084 ± 0,002`.
- **Biologisk/metodisk motivering:** Bekräftar att rätt modellvikter, sekvenskodning, `expm1`-skala och kontrastberäkning används innan nya mogna kontraster tolkas.
- **Misslyckandescenario:** *Detta kriterium misslyckas om* vår utvärderingspipeline avviker från den fastställda `eval_planb.py`-beräkningen (t.ex. genom felaktig normalisering, fel kanaler eller trasig kodning) så att `T0`-korrelationen avviker med mer än `0,002` från `+0,4084`, varvid ingen senare slutsats är giltig.

### `M1_HC` — Mogen kokleär SC mot hårcell (`K_HC`) i Arm A och Arm B
- **Krav:** På `K_HC`:
  1. I Arm A: `ρ ≥ 0,30` **och** parad bootstrap `ρ(modell) - ρ(naiv) > 0` (nedre 95 %-KI-gräns `> 0`).
  2. I Arm B: parad bootstrap `ρ(modell) - ρ(naiv) > 0` (nedre 95 %-KI-gräns `> 0`).
- **Biologisk motivering:** För syntetisk enhancerdesign som ska vara aktiv i vuxen/mogen stödjecell men tyst i hårcell måste oraklet skilja `P21cSC` från `P1HC` både vid kända öppna element (Arm A) och i slumpade fönster med signal utanför konsensustoppar (Arm B), bättre än en ren öppenhetsdetektor.
- **Misslyckandescenario:** *Detta kriterium misslyckas om* modellen utanför träningskromosomerna inte uppnår minst måttlig korrelation (`ρ < 0,30`) på `K_HC` i Arm A eller faller ned till den naiva öppenhetsbaslinjens nivå i Arm A eller Arm B — vilket visar att modellen antingen saknar kraft i `P21cSC`-kanalen eller bara detekterar generellt öppet kromatin när `P21cSC` jämförs med `P1HC`.

### `M2_NEONATAL_SEP` — Egen mogen information utöver neonatal `P1SC/P1HC`
- **Krav:** I Arm A för **minst en** av `K_HC` eller `K_UTR` ska parad bootstrap `ρ(mogen prediktion) - ρ(neonatal log2(P1SC / P1HC)) > 0` (nedre 95 %-KI-gräns `> 0`).
- **Biologisk motivering:** Kokleära stödjeceller vid P1 och P21 delar grundläggande celltypsidentitet men genomgår omfattande epigenomisk omkoppling (t.ex. nedstängning av klass 2-enhancers och aktivering av mogna enhancers). Om `P21cSC`-kanalen inte slår den redan kända neonatala `P1SC/P1HC`-prediktionen saknar modellen unik mogen information.
- **Misslyckandescenario:** *Detta kriterium misslyckas om* den neonatala surrogatkontrollen `log2(P1SC / P1HC)` predikterar både `K_HC` och `K_UTR` lika bra som eller bättre än modellens mogna kontraster i Arm A, vilket skulle bevisa att `P21cSC`-kanalen inte fångat mognadsspecifik sekvensgrammatik utan bara återger generell SC-mot-HC-skillnad.

### `M3_UTR` — Kokleär organspecificitet vid P21 (`K_UTR`)
- **Krav:** På `K_UTR` i Arm A:
  1. `ρ ≥ 0,20` **och**
  2. parad bootstrap `ρ(modell) - ρ(naiv) > 0` (nedre 95 %-KI-gräns `> 0`) **och**
  3. parad bootstrap `ρ(modell) - ρ(neonatal log2(P1SC / P1HC)) > 0` (nedre 95 %-KI-gräns `> 0`).
- **Biologisk motivering:** `P21cSC` (koklea) och `P21uSC` (utrikulus) är samma celltyp (*Lfng-GFP*+ stödjeceller) vid exakt samma ålder (P21) i två olika organ. Denna kontrast mäter ren koklea-specifik mogen kromatinselektivitet utan påverkan av åldersskillnader eller generell stödjecellsidentitet.
- **Misslyckandescenario:** *Detta kriterium misslyckas om* modellen inte kan skilja mogna kokleära stödjeceller från utrikulära stödjeceller (`ρ < 0,20`), eller om dess prediktion inte slår öppenhetsbaslinjen och den neonatala SC/HC-surrogaten — vilket visar att modellen lärt sig organövergripande stödjecellskromatin men inte kokleaspecifika mogna element.

### `M4_EXT` — Sekundärt tvärlabbskriterium på rå H3K4me1 bigWig (`M_EXT`)
- **Krav:** På `M_EXT` (`chr6`/`chr18` konsensusfönster över bakgrundsmedian mot `GSE224563` H3K4me1 `log2(P21_SC / P1_HC)`):
  1. `ρ > 0,15` **och**
  2. parad bootstrap `ρ(modell) - ρ(naiv) > 0` (nedre 95 %-KI-gräns `> 0`) **och**
  3. parad bootstrap `ρ(modell) - ρ(GC) > 0` (nedre 95 %-KI-gräns `> 0`).
- **Biologisk motivering:** Prövar om ATAC-modellens mogna `P21cSC/P1HC`-skillnad reproducerar en oberoende enhancer-associerad histonmarkör (H3K4me1 CUT&Tag) från ett annat laboratorium med kontinuerlig bigWig-signal utan externa peak-calls.
- **Misslyckandescenario:** *Detta kriterium misslyckas om* korrelationen mot `GSE224563` H3K4me1 faller under `0,15` eller inte signifikant överstiger både naiv öppenhet och GC-halt, vilket tyder på att modellens mogna kontrast antingen är begränsad till ATAC-specifika/GSE150010-specifika egenskaper eller saknar stöd i oberoende enhancertäckning.

### Samlat Go/No-Go-beslut
- **`GO`:** Kräver att samtliga fyra primärkriterier **`M0`**, **`M1_HC`**, **`M2_NEONATAL_SEP`** och **`M3_UTR`** passerar.
- **`NO-GO`:** Om något av `M0`, `M1_HC`, `M2_NEONATAL_SEP` eller `M3_UTR` faller.
- `M4_EXT` är ett sekundärt tvärlabbskriterium som rapporteras explicit vid sidan av `GO`/`NO-GO` för att bedöma extern generaliserbarhet.

---

## 7. Vad som inte får ändras efter förregistrering

- Inga trösklar, populationer, kontrastdefinitioner eller fönsterfiltreringsregler justeras efter att skriptet körts på `chr6`/`chr18`.
- `docs/decisions.md` och `docs/sjalvgranskning.md` rörs inte.
- Resultat sparas i `results/mogen_orakel_<stamp>.json` med `"genome_build": "mm10"`, `"contains_alphagenome_output": false`, git-commit, tidsstämpel och samtliga kontrollarmar.
