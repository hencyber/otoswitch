# Fas 2-syntes: replikatsstabilitet, AP3 v3-audit och mogen kokleär enhancergrammatik

**Datum:** 2026-12-02  
**Gren:** `develop` (efter merge av `swarm/replikat`, `swarm/mogen-orakel` och `swarm/motiv-audit`)  
**Genombygge:** `mm10` (`contains_alphagenome_output: false` i samtliga rapporter)  
**Sammanfattande status:** Facitet är stabilt (**`GO`**), AP3 v3:s kandidater uppvisar kraftig `P21cSC`-nedgång och sub-threshold SOX2-smuggling, naturliga persistenta mogna kokleära stödjecellsenhancers (`M_PERSIST`) bär en distinkt kärnreceptors-/AP-1-grammatik (`AGGTCA`/`GACTCA`) med utarmat `SOX2`, och nuvarande `SmallCNN`-orakel faller på det förregistrerade mogna orakelkriteriet **`M1_HC` (`NO-GO`)**. Ingen `ap3-mogen`-generator har därför körts.

---

## 1. Replikatkontrollen (`GO` — facitet är stabilt, `idr 2.0.3` otillämpligt)

**Källor:** [`docs/idr_prereg.md`](idr_prereg.md) (`21fe3f7`), [`docs/idr_resultat.md`](idr_resultat.md) (`73d229c`), [`results/replikat_idr_20261202-022408.json`](../results/replikat_idr_20261202-022408.json).

Självgranskningens punkt 2 prövade om de stora toppantalskillnaderna mellan replikat i `GSE150010` (`P1SC`: `174 997` vs `141 370`; `P1HC`: `112 658` vs `419 011`) gjort Plan B:s facit instabilt.

- **Verktygsvalidering och tie-gitter (`V1`/`V2` FAIL):** `idr` 2.0.3 föll i `V1` (kontinuerlig, `gap = 1,0`: `recall = 0,5296`, `precision = 0,9481`) och i `V2` (58 kvantiler, `min(recall, precision) = 0,5564 < 0,70`). Diagnosstegen visade att verktyget fungerar på kontinuerliga data (`recall = 0,9224` vid `gap = 2,0`, `0,9898` vid `gap = 3,0`), men kollapsar till `recall = 0,4932–0,5120` när data läggs på `GSM4519350`:s verkliga kvantiserade gitter där `48,6 %` av topparna delar exakt samma `signalValue`. Enligt förregistreringen är `idr` 2.0.3 därför otillämpligt på `GSE150010`, och prövningen gick via intervall- och konsensusmåtten `I0–I4`.
- **Replikatöverlapp (`I1` PASS):** Samtliga fyra populationer överlappar mellan replikat `11,78×–26,86×` oftare än inom-kromosomal slump med bevarad längdfördelning (`P1SC: 13,80×` [`0,6544` vs `0,0481` max], `P1HC: 11,78×` [`0,6800` vs `0,0591`], `P21cSC: 26,86×` [`0,4454` vs `0,0174`], `P21uSC: 13,31×` [`0,5464` vs `0,0418`]).
- **Enreplikatsstöd och testutfall (`I2`, `I0`, `I3a`, `I3b` PASS):** Över `505 637` konsensusfönster (`samstämmighet = 1,000000`) saknar `54,95 %–78,04 %` av stödda fönster toppanrop i det andra replikatet. Trots detta förbättras modellens korrelation när enreplikatsfönstren rensas bort:

| Mängd (`log2(P1SC / P1HC)`, `chr6`/`chr18`) | n | `modell` `ρ` | `naiv` `ρ` | `GC` `ρ` | Parad skillnad (`modell − naiv`) `[95 %-CI]` |
|---|---:|---:|---:|---:|---|
| `T0_publicerat` (`I0` PASS) | 37 210 | **+0,4084** | +0,3345 | +0,0696 | +0,0739 `[+0,0648; +0,0824]` |
| `T1_reproducerbar` (`I3a`/`I3b` PASS) | 11 118 | **+0,5137** | −0,1348 | −0,2803 | **+0,6485** `[+0,6284; +0,6685]` |
| `T2_strikt` (`I3a`/`I3b` PASS) | 7 086 | **+0,5449** | −0,1947 | −0,3161 | **+0,7396** `[+0,7152; +0,7637]` |
| `I4_komplement` *(diagnos)* | 30 124 | +0,3143 | +0,2788 | +0,0649 | +0,0355 `[+0,0263; +0,0447]` |

**Slutsats:** Enreplikatsfönstren i `T0` späder ut celltypssignalen snarare än att bära den; den höga naiva baslinjen (`+0,3345`) kommer från komplementet, medan den naiva baslinjen kollapsar (`−0,1348` / `−0,1947`) på reproducerbara toppar. Samma mönster syns i den icke-trösklade diagnosen `I5_diagnos_p21` för `log2(P21cSC / P1HC)` (`T0 +0,2182` → `T2_strikt +0,4885`) och `log2(P21cSC / P21uSC)` (`T0 +0,2141` → `T2_strikt +0,4509`). Punkt 2 stängs som **`GO`**, medan punkt 1 (peak-calls i stället för rå-bigWig/FASTQ) och punkt 6 (slumpregionsarmens degradering) kvarstår.

---

## 2. Audit av AP3 v3: `P21cSC`-kollaps och sub-threshold SOX2-smuggling

**Källor:** [`docs/ap3_v3_audit_prereg.md`](ap3_v3_audit_prereg.md) (`4114308`), [`docs/ap3_v3_audit_resultat.md`](ap3_v3_audit_resultat.md) (`4952ee4`), [`results/ap3_v3_audit_20261202-022735.json`](../results/ap3_v3_audit_20261202-022735.json).

Auditen utvärderade de `285` godkända AP3 v3-kandidaterna och våtlabbsurvalet `urval_30` inbäddade i den låsta `chr19`-flanken (`cuda`, `batch = 512`):

1. **`P21cSC`-kollaps (`A1_P21_KOLLAPS` FAIL):**
   - I `urval_30` har **100,0 %** (`30/30`, binomial `p = 9,31e-10`) lägre `P21cSC` (`median 0,111`) än `P21uSC` (`median 0,265`, `log2(P21cSC/P21uSC) = −1,125`), en 26-faldig nedgång från `P1SC` (`2,896`). I `godkanda_285` gäller `P21cSC < P21uSC` för **97,2 %** (`277/285`, `P21cSC` median `0,083` mot `P21uSC` `0,223`).
   - Mot naturlig mogen median (`M_PERSIST_300bp`, centrala 300 bp av `591` distala `M_PERSIST`-fönster på `train`, `P21cSC = 0,1203`) faller dock det förregistrerade `A1`-kriteriet formellt på `urval_30`: **56,7 %** (`17/30`, `p = 0,292`) ligger under `0,1203` (medan `godkanda_285` ligger signifikant under: **66,0 %**, `188/285`, `p = 3,82e-08`).
   - **Kritisk orakeliakttagelse:** Även naturliga `M_PERSIST_300bp`-kärnor når bara `P21cSC = 0,120`, vilket är *lägre* än GC-matchade slumpsekvenser `K_slump_300` (`0,378`, där även `P1HC` är hög: `0,947`).
2. **Sub-threshold SOX2-smuggling (`A2_SOX_SMUGGLING` PASS):**
   - När D9a begränsade antalet `SOX2_MA0143.5`-träffar vid `≥ 0,80 × max` (`h80 ∈ {1, 2, 3}`) ackumulerade optimeraren i stället extra träffar i intervallet `[0,65; 0,80) × max`: i `godkanda_285` mot naturliga `klass2` över `h80`-strata gav Cochran-Mantel-Haenszel-testet **`OR = 2,43`** (`χ² = 9,16`, `p = 2,47e-03`; `urval_30` CMH `OR = 3,60`, `p = 3,07e-03`; i stratum `h80 = 1` bär `75,0 %` av kandidaterna sub-träffar mot `34,7 %` i `klass2`, `OR = 5,64`).
   - Kausal ablation av `[0,65; 0,80) × max` ovanpå `≥ 0,80`-ablation visar att dessa insmugglade säten driver huvuddelen av den kvarvarande selektiviteten: bland de `110` kandidater i `godkanda_285` som har sub-träffar faller **`78,3 %`** av kvarvarande `A1` (medianfall `d_rest_A1 = +1,1175` mot längdmatchad slumpkontroll `+0,2588`; parad skillnad `+1,0101` `[+0,8402; +1,1901]`, Wilcoxon `p = 1,54e-16`; i `urval_30`, `n = 16`, faller `70,5 %`, `p = 1,10e-03`).

**Konsekvens:** Varje framtida motivtak (motsvarande D9a) måste kontrollera eller inkludera träffar ned till minst `0,65 × max` (eller direkt begränsa `dSOX_65`), och AP3 v3-kandidaterna kan inte antas ha aktivitet i mogna kokleära stödjeceller.

---

## 3. Cis-grammatik och epigenetik för persistenta mogna kokleära enhancers

**Källor:** [`docs/ap3_v3_audit_resultat.md`](ap3_v3_audit_resultat.md), [`results/ap3_v3_audit_20261202-022735.json`](../results/ap3_v3_audit_20261202-022735.json).

För att kartlägga vad som faktiskt kännetecknar enhancers som förblir öppna eller etableras i mogen `P21cSC` analyserades enbart `train`-split i `data/processed/peak_matrix_v2.parquet` (`430 607` fönster över 16 kromosomer; `0` fönster från `chr6`, `chr18`, `chr9`, `chr13`). Efter distalfiltrering (`> 2 kb` från alla RefSeq-TSS) jämfördes `M_PERSIST` (`n = 591`, `GC_full = 0,459`) mot 1:1 GC-matchad neonatal `M_TRANSIENT_GC` (`n = 590`, `GC_full = 0,459`; hela `M_TRANSIENT` på `10 703` fönster är betydligt AT-rikare med `GC = 0,428`) och distal `RANDOM_GC` (`n = 591`).

- **Motivskifte från SOX2 till nukleära receptorer och AP-1 (`B1_MOTIV_SIGNATUR` PASS):**
  - Bland `2 080` kanoniska 6-merer i 300 bp-kärnan når **`9`** BH-FDR `< 0,05` (och `7` i 1 000 bp), samtliga riktningskonsistenta mot `RANDOM_GC`. Toppmotivet är **`AGGTCA`** (`27,2 %` vs `13,6 %`, **`OR = 2,39`**, `Fisher p = 5,92e-09`, `FDR = 1,23e-05`, `perm_p = 0,001`; nukleärt receptor-halvsäte för ESRRB/NR2F/ROR/THRB), följt av AP-1-motiven **`GACTCA`** (`23,0 %` vs `12,5 %`, `OR = 2,08`, `FDR = 3,15e-03`) och **`AGTCAC`** (`24,5 %` vs `14,9 %`, `OR = 1,85`, `FDR = 1,37e-02`).
  - Omvänt är **`SOX2_MA0143.5`** signifikant **utarmat** i `M_PERSIST` relativt `M_TRANSIENT_GC` (`32,5 %` vs `43,4 %`, **`OR = 0,63`**, `FDR = 1,11e-03` vid `0,65 × max`; `15,1 %` vs `21,4 %`, `OR = 0,65`, `FDR = 4,75e-02` vid `0,80 × max`), liksom SOX-flank/polypyrimidin-6-mererna `CCTTTC` (`OR = 0,55`) och `CTTTCA` (`OR = 0,56`).
- **De novo-uppbyggnad och stark H3K4me1-retention i oberoende studie (`B2_NGUYEN_RETENTION` FAIL på DMR-delkriteriet):**
  - I `GSE150010_histones` växer `H3K4me1` i `M_PERSIST` från P1 (`0,000`) → P6 (`0,227`) → P21cSC (`0,776`), mot fallande signal i `M_TRANSIENT_GC` (`0,661 → 0,414 → 0,125`; `P21cSC` `p = 8,20e-27`), och är tyst i `P1SC_H3K27ac` (`0,000` vs `0,122`, `p = 1,59e-17`).
  - I oberoende CUT&Tag (`GSE224563`, Nguyen et al., genomnormaliserade `bigWig`) replikerar `M_PERSIST` med starkt ökande `H3K4me1` (`P1SC 2,541 → P8SC 5,654 → P21SC 7,659`) medan `M_TRANSIENT_GC` tappar signal (`6,930 → 6,143 → 3,780`). Kontrasten `log2(P21SC / P1SC)` är **`+1,0262`** mot **`−0,6423`** (**`p = 3,19e-52`**, 95 %-CI för skillnad `[+1,447; +1,906]`).
  - Trots denna starka kontinuerliga replikering faller det förregistrerade `B2`-kriteriet eftersom det krävde `p < 0,01` även i författarnas diskreta DMR-listor: `DMR_de_novo_SC-specific` ger `7/591` (`1,18 %`) mot `2/590` (`0,34 %`), `OR = 3,52`, `p = 0,0894 > 0,01` (och `DMR_pre-established` `1/591` vs `3/590`, `p = 0,938`).
- **Närmaste gener:** `M_PERSIST` (`539` unika närmaste gener, median TSS-avstånd `23 028 bp` mot `49 848 bp` i `M_TRANSIENT_GC`) toppas av bl.a. `Cldn14` (4 träffar, tight-junction-protein i Cortis organs stödjeceller) och `Erbb2` (2).

---

## 4. Stage-gate-utfall på `mogen-orakel`: **`NO-GO`** och väg framåt

**Källor:** [`docs/mogen_orakel_prereg.md`](mogen_orakel_prereg.md) (`fc7884d`), [`docs/mogen_orakel_resultat.md`](mogen_orakel_resultat.md) (`e7c6c36`), [`results/mogen_orakel_20261202-022712.json`](../results/mogen_orakel_20261202-022712.json), [`docs/experiment_som_saknas.md`](experiment_som_saknas.md).

Utvärderingen av det frysta `SmallCNN`-oraklet (`results/planb/model_best.pt`) på undanhållna `chr6` och `chr18` (`N = 2000` parad bootstrap, slumpfönster normaliserade mot `505 637` konsensusfönster) gav:

| Kriterium | Mätmängd | Uppmätt utfall | Krav | Status |
|---|---|---|---|---|
| `M0` | `T0` (`log2(P1SC/P1HC)`, `n = 37 210`) | `ρ = +0,4084` | `+0,4084 ± 0,002` | **PASS** |
| **`M1_HC`** | `K_HC` (`log2(P21cSC/P1HC)`) | **Arm A `ρ = +0,2182`** (`n = 33 211`), **Arm B `ρ = +0,1576`** (`n = 3 690`); slår naiv (`+0,2205` / `+0,1353`) | Arm A `ρ ≥ 0,30` & `> naiv` i A och B | **FAIL** |
| `M2_NEONATAL_SEP` | Parad `> neonatal` (`P1SC/P1HC`) | `K_HC +0,1799`, `K_UTR +0,3125` | Utesluter 0 (+) | **PASS** |
| `M3_UTR` | `K_UTR` (`log2(P21cSC/P21uSC)`) | Arm A `ρ = +0,2141` (`n = 21 558`), Arm B `+0,1478`; slår naiv (`+0,1995`) & neonatal (`+0,3125`) | Arm A `ρ ≥ 0,20` & `> naiv, neonatal` | **PASS** |
| `M4_EXT` *(sek.)* | `M_EXT` (`GSE224563` H3K4me1, `n = 39 054`) | `ρ = +0,1766`; `> naiv` (`+0,3134`) & `> GC` (`+0,3209`), men bara `+0,0155` över neonatal & `+0,0082` över `P21uSC` | `ρ > 0,15` & `> naiv, GC` | **PASS** |

**Varför ingen `ap3-mogen`-generator kördes:** Enligt Regel 1 (`AGENTS.md` / `CLAUDE.md`) styr strikt stage-gate: utan ett godkänt orakel på `M1_HC` saknas en tillräckligt stark och specifik prediktor för mogen kokleär stödjecellstillgänglighet. Auditen bekräftar dessutom att nuvarande orakel i `300 bp + fast neutral flank` värderar naturliga `M_PERSIST_300bp`-kärnor (`P21cSC = 0,120`) lägre än GC-matchade slumpsekvenser (`0,378`), medan `M_EXT` visar att dess `GSE224563`-korrelation knappt skiljer `P21cSC` från `P1SC` (`+0,0155`) eller `P21uSC` (`+0,0082`).

**Vetenskaplig väg vidare:**
1. **Primär experimentell lucka ([`docs/experiment_som_saknas.md`](experiment_som_saknas.md)):** `H3K27ac` (och om möjligt ATAC) som kontinuerlig `bigWig`/BAM på sorterade kokleära stödjeceller vid P1, P6 och P21 med `≥ 3` replikat för att skilja aktiv enhancer-remodellering från den bredare H3K4me1-retentionen och ge ett kvantitativt facit utan peak-caller-artefakter.
2. **Dedikerad träning och 300 bp-inbäddning för `P21cSC`:** `P21cSC` har lägst konsensussignal i `GSE150010` (`0,65–0,76` mot `1,58–3,01` i `P1SC`) och kräver viktad/balanserad träning eller en 300 bp-anpassad arkitektur som inte kollapsar `P21cSC` under slumpsekvenser, kalibrerad direkt mot `M_PERSIST`-motiven (`AGGTCA`, AP-1) på `train`.
3. **Skärpt motivkontroll vid framtida design:** Kombinera `AGGTCA`/AP-1-positiv styrning med ett sub-threshold-säkrat SOX2-tak ned till `0,65 × max` så att inte `78 %` av effekten åter smusslas in via degenererade motivträffar.
