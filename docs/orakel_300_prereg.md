# Förregistrering: Inhemskt 300 bp replikatrent ensemble-orakel (`orakel_300`) och Stage-Gate `O1–O4`

**Skriven:** 2026-12-02, före kodimplementation, matrisbyggnad, träning och testutvärdering (**Regel 4**, committas separat som Commit 1 innan skript skrivs).  
**Genombygge:** `mm10` (GRCm38; samtliga koordinater i kod och artefakter avser explicit `mm10`).  
**Dataläckagespärr:** `contains_alphagenome_output = false`. Testkromosomerna **`chr6`** och **`chr18`** (`split == "test"`, bär *Atoh1* respektive *Pou4f3*) och valideringskromosomerna **`chr9`** och **`chr13`** (`split == "val"`) hålls strikt skilda från `train` (övriga kromosomer `chr1–chr19, chrX` exklusive `chr6, chr18, chr9, chr13`). Samtliga normaliseringskonstanter och förlustvikter beräknas **enbart på `split == "train"`**.

---

## 1. Bakgrund och vetenskapliga rotorsaker att åtgärda

Fas 2-syntesen (`docs/fas2_mogen_syntes.md`) visade att det tidigare `1 000 bp`-oraklet (`SmallCNN` på `peak_matrix.parquet` / `peak_matrix_v2.parquet`) föll på det mogna kriteriet `M1_HC` (`NO-GO`) till följd av fyra sammankopplade brister:

1. **700 bp flankutspädning:** AP3-designkärnor är `300 bp`, men oraklet tränades på `1 000 bp`-fönster där 70 % utgjordes av omgivande flank.
2. **Blindhet för stängt och dinukleotidblandat DNA:** Träningsmatrisen innehöll nästan enbart öppna konsensustoppar, varför modellen gav höga poäng åt GC-matchade slumpsekvenser (`K_slump_300` `P21cSC = 0,378` mot `0,120` för naturliga `M_PERSIST_300bp`-kärnor).
3. **Enreplikatsbrus:** `55 %–78 %` av stödda fönster saknade toppanrop i ena replikatet (`T0`), vilket spädde ut celltyps- och mognadssignalen (`T0 +0,4084` mot `T2_strikt +0,5449`).
4. **`P21cSC`-kanalsvält:** `P21cSC` har lägst konsensussignal och lägst andel positiva toppar i `GSE150010`, vilket gjorde att oviktad MSE dominerades av `P1SC` och hjärnkanaler.

Denna förregistrering låser designen av ett inhemskt **`300 bp` replikatrent ensemble-orakel** (`SmallCNN300`, 3 frön) samt en strikt stage-gate **`O1–O4`** på helt undanhållna `chr6` och `chr18`. Ett `NO-GO`-utfall är ett fullt giltigt vetenskapligt fynd; inga trösklar justeras i efterhand.

---

## 2. Antaganden

- **Reproducerbarhet i `GSE150010` & `ENCODE_brain_mm10`:** Äkta öppna regulatoriska element har toppanrop (`signalValue ≥ 2,0`) med `≥ 1 bp` överlapp mellan båda biologiska replikaten, medan enreplikatstoppar huvudsakligen representerar tekniskt gränsbrus och maskas från träningsförlusten.
- **Stängda genomiska negativ:** Genomiska 300 bp-regioner med `0 bp` överlapp mot samtliga 34 tillgängliga narrowPeak/bed-filer i `GSE150010`, `GSE150010_histones` och `ENCODE_brain_mm10` saknar mätbar kromatinaktivitet i alla sex träningspopulationerna (`pop = 0,0`, `pop_valid = True`).
- **Sekvenskodning vid 300 bp:** Centrala TF-motiv och deras lokala samverkansgrammatik (inklusive kärnreceptorer/`AGGTCA`, AP-1/`GACTCA` och `SOX2`) ryms inom 300 bp kring toppen (`summit ± 150 bp`).
- **Oberoende extern markör:** `GSE224563` H3K4me1 CUT&Tag (`P21_SC` vs `P1_SC`) speglar verklig mognadsomkoppling vid kokleära SC-enhancers över `± 500 bp` kring fönstermitten.

---

## 3. Matrisdesign (`data/processed/matrix_300_repro.parquet`, `PEAK_WIDTH = 300` bp)

- **Populationer (`POPS_6`):**
  1. `P1SC`: `GSM4519366_P1SC_ATACseq_1.narrowPeak.gz`, `GSM4519367_P1SC_ATACseq_2.narrowPeak.gz` (`GSE150010`)
  2. `P1HC`: `GSM4519349_P1HC_ATACseq_1.narrowPeak.gz`, `GSM4519350_P1HC_ATACseq_2.narrowPeak.gz` (`GSE150010`)
  3. `P21cSC`: `GSM4519384_P21cSC_ATACseq_1.narrowPeak.gz`, `GSM4519385_P21cSC_ATACseq_2.narrowPeak.gz` (`GSE150010`)
  4. `P21uSC`: `GSM4519388_P21uSC_ATACseq_1.narrowPeak.gz`, `GSM4519389_P21uSC_ATACseq_2.narrowPeak.gz` (`GSE150010`)
  5. `BRAIN_P0_ATAC`: `ENCFF198WWJ.bed.gz`, `ENCFF552XOK.bed.gz` (`ENCODE_brain_mm10`)
  6. `BRAIN_P0_H3K27ac`: `ENCFF676TSV.bed.gz`, `ENCFF792TCD.bed.gz` (`ENCODE_brain_mm10`)
- **Kromosomfilter och uppdelning:** Endast kanoniska kromosomer `^chr([0-9]+|X)$` (`mm10`).
  - `test`: `chr6`, `chr18`
  - `val`: `chr9`, `chr13`
  - `train`: övriga `chr1–chr19, chrX`
- **Reproducerbara summits och 300 bp konsensusfönster:**
  - Varje toppfil filtreras till `signalValue ≥ 2,0`.
  - En topp i replikat 1 är reproducerbar omm den överlappar `≥ 1 bp` (`r2.start < r1.end` och `r2.end > r1.start`) med minst en topp (`signalValue ≥ 2,0`) i replikat 2 av samma population (symmetriskt för replikat 2 mot replikat 1).
  - Summitberäkning: `start + peak` om `peak ≥ 0` (narrowPeak), annars `start + (end - start) // 2` (ENCODE bed).
  - Samtliga reproducerbara summits över alla 6 populationer sorteras på `(chrom, summit)` och väljs girigt till **icke-överlappande `300 bp`-fönster** (`[summit - 150, summit + 150)` med `start ≥ 0`, `end ≤ chrom_size`, `start ≥ last_end`).
- **Läckagesäker normalisering:**
  - För varje population och replikat beräknas den råa fönstermaximala `signalValue` över konsensusfönstren.
  - Per-replikat-normaliseringskonstanten `m_rep` beräknas **ENBART över `train`-kromosomernas konsensusfönster (`split == "train"`)** som medelvärdet av fönstermaximal signal (exklusive eventuella stängda negativ). Konstanten sparas i `matrix_300_repro.meta.json` och appliceras på `train`, `val` och `test`: `s_rep = raw_sig / m_rep`.
- **Replikatmaskning per kanal (`pop`):**
  - `has1 = (raw_sig_r1 > 0)`, `has2 = (raw_sig_r2 > 0)`.
  - `pop_raw = 0,5 * (s_r1 + s_r2)` (ofiltrerat replikatmedelvärde, för `T0_300`-diagnos).
  - `pop = 0,5 * (s_r1 + s_r2)` då *båda* replikaten har topp (`has1 & has2`), annars `0,0`.
  - `pop_valid = True` då *båda* replikaten har topp (`has1 & has2`) ELLER *inget* replikat har topp (`~has1 & ~has2`); `False` då exakt *ett* replikat har topp (`has1 ^ has2`). Kolumnen `pop_valid` används för att maska bort tvetydiga enreplikatstoppar ur träningsförlusten.
- **Äkta stängda 300 bp genomiska negativ (`is_closed_neg = True`):**
  - Slumpas med fast frö (`20261122`) till **`30 000` (`train`)**, **`5 000` (`val`)** och **`5 000` (`test`)** inbördes icke-överlappande 300 bp-fönster utan `N` (`0` st `N`-baser), inom `[100 000, chrom_size - 100 000 - 300)` och med **`0 bp` överlapp mot samtliga 34** narrowPeak/bed-filer i `GSE150010` (8 st), `GSE150010_histones` (22 st) och `ENCODE_brain_mm10` (4 st), oavsett `signalValue`.
  - Alla 6 kanaler har `pop = 0,0`, `pop_raw = 0,0` och `pop_valid = True`.
- **Orörda befintliga matriser:** `peak_matrix.parquet` och `peak_matrix_v2.parquet` rörs aldrig.

---

## 4. Modellarkitektur, augmentering, förlustfunktion och träning

- **Arkitektur (`SmallCNN300`, 6 utkanaler `POPS_6`, indata `(B, 4, 300)`):**
  - **3 poolningssteg (`300 → 150 → 75 → 37`):**
    1. `Conv1d(4 → 128, k=15, padding=7) + BatchNorm1d + GELU + MaxPool1d(2)` (`→ 150`)
    2. `Conv1d(128 → 128, k=5, padding=2) + BatchNorm1d + GELU + MaxPool1d(2)` (`→ 75`)
    3. `Conv1d(128 → 128, k=5, padding=2) + BatchNorm1d + GELU + MaxPool1d(2)` (`→ 37`)
  - **3 dilaterade konvolutionsblock (`pool = 0`, kanalbredd `128 → 192 → 256`):**
    4. `Conv1d(128 → 192, k=5, d=1, padding=2) + BatchNorm1d + GELU`
    5. `Conv1d(192 → 256, k=5, d=2, padding=4) + BatchNorm1d + GELU`
    6. `Conv1d(256 → 256, k=5, d=4, padding=8) + BatchNorm1d + GELU`
  - **Huvud:** konkatenerad `AdaptiveAvgPool1d(1) + AdaptiveMaxPool1d(1)` (`256 + 256 = 512`) → `Dropout(0.2)` → `Linear(512, 6)`.
- **Målskala:** `y = log1p(pop)` (enhetslöst efter `train`-normalisering).
- **Online-augmentering (endast `train`):**
  - 50 % omvänd komplement (`x[:, ::-1, ::-1]` i one-hot-rymd).
  - Med `p = 0,15` per öppet fönster (fönster med minst en positiv kanal i `y > 0`) ersätts sekvensen online med en **dinukleotidblandad kopia** (vektoriserad dinukleotidbevarande omsampling utifrån fönstrets egen 4×4-övergångsmatris) och målet sätts till **`y = 0,0`**, **`valid = True`** i samtliga 6 kanaler.
- **Förlustfunktion (vikter beräknade enbart på `train`):**
  1. **Maskerad invers-prevalensbalanserad MSE i `log1p`-rymd:**  
     För varje kanal $c \in \{0,\dots,5\}$ beräknas över giltiga (`valid_train[:, c] == True`) träningsfönster:  
     $N_{\text{pos},c} = \sum \mathbb{I}(y_{\text{train},c} > 0 \land v_c)$, $N_{\text{neg},c} = \sum \mathbb{I}(y_{\text{train},c} = 0 \land v_c)$, $N_{\text{train}} = |\text{train}|$.  
     Vikterna $w_{\text{pos},c} = \frac{N_{\text{train}}}{2\,N_{\text{pos},c}}$ och $w_{\text{neg},c} = \frac{N_{\text{train}}}{2\,N_{\text{neg},c}}$ gör att (a) positiva och nollor bidrar 50/50 inom varje kanal och (b) varje kanal har samma förväntade totalvikt över `train` (åtgärdar `P21cSC`-kanalsvält). Förlust:  
     $$\mathcal{L}_{\text{bal}} = \frac{\sum_{i,c} v_{i,c}\,w_{i,c}\,(\hat{y}_{i,c} - y_{i,c})^2}{\sum_{i,c} v_{i,c}\,w_{i,c} + 10^{-8}}$$
  2. **Parvis kontrast-MSE (`+ 0,25 × L_kontrast`):**  
     Över de fyra paren $\mathcal{P} = \{(\text{P21cSC}, \text{P1HC}), (\text{P21cSC}, \text{P21uSC}), (\text{P1SC}, \text{P1HC}), (\text{P21cSC}, \text{BRAIN\_P0\_ATAC})\}$ beräknas på giltiga par ($v_{i,a} \land v_{i,b}$):  
     $$\mathcal{L}_{\text{kontrast}} = \frac{1}{|\mathcal{P}|}\sum_{(a,b)\in\mathcal{P}} \frac{\sum_i (v_{i,a}\land v_{i,b})\,\big[(\hat{y}_{i,a}-\hat{y}_{i,b}) - (y_{i,a}-y_{i,b})\big]^2}{\sum_i (v_{i,a}\land v_{i,b}) + 10^{-8}}$$
  - Total förlust: $\mathcal{L} = \mathcal{L}_{\text{bal}} + 0,25\,\mathcal{L}_{\text{kontrast}}$ (samma `train`-vikter används på `val` för läckagefri `val_loss`).
- **Optimering och prestanda (Regel 14):**
  - 3 oberoende frön: **`20261122`**, **`20261123`**, **`20261124`**.
  - `15` epoker `AdamW(lr=1e-3, weight_decay=1e-2)` + `CosineAnnealingLR(T_max=15)`, batchstorlek `256`, gradientklippning `1.0` på `cuda` (RTX 4070).
  - `train` och `val` pre-kodas en gång i RAM med `otoswitch.encoding.one_hot_batch(..., seq_len=300)` (`uint8` → `float32` på GPU) för att eliminera FASTA-I/O under träning; varje epoks väggtid mäts och loggas i `training_history.json`. Bästa epok sparas utifrån `val_loss` (`chr9`, `chr13`).

---

## 5. Ensemble-prediktion och utvärderingsprotokoll på `chr6`/`chr18`

- **3-frö-ensemble:** För varje sekvens beräknas de tre modellernas utdata i `log1p`-rymd $\hat{y}^{(s)} \in \mathbb{R}^6$, medelvärdesbildas: $\bar{y} = \frac{1}{3}\sum_s \hat{y}^{(s)}$, och återtransformeras: $\hat{p} = \text{expm1}(\text{clip}(\bar{y}, 0, \infty))$. Dessutom körs samtliga enskilda frön med $\hat{p}^{(s)} = \text{expm1}(\text{clip}(\hat{y}^{(s)}, 0, \infty))$.
- **Bootstrap:** `N_boot = 2000`, `seed = 20261122`. Parad bootstrap på korrelationer (`O1`, `O2`, `O4`) med samma omdragningsindex för modell och alla kontrollarmar; stratifierad bootstrap (omdragning separat inom positiv och negativ klass) för AUROC (`O3`).
- **Obligatoriska kontrollarmar (Regel 2):**
  1. `modell` (huvudsignal)
  2. `kontroll_naiv` (`norm(pred_a + pred_b)`)
  3. `kontroll_gc` (`(G + C)/(A + C + G + T)` i 300 bp-fönstret)
  4. `kontroll_fel_kontrast` (`P21uSC/P1HC` för `O1`; `P21uSC/P21cSC` för `O2`; `P21uSC/P1SC` för `O4`)
  5. `kontroll_neonatal` (`log_ratio(pred_P1SC, pred_P1HC)`)
  6. `kontroll_permuterad` (slumpad permutation av facit)

---

## 6. Förregistrerade Stage-Gate-kriterier (`O1–O4`) och misslyckandescenarier (Regel 13)

### `O1_K_HC_REPRO` — Mogen kokleär SC mot hårcell (`log2(P21cSC / P1HC)`)
- **Krav (ensemble):**
  1. På reproducerbara 300 bp-testfönster på `chr6`/`chr18` (`((P21cSC > 0) | (P1HC > 0)) & P21cSC_valid & P1HC_valid`): Spearman **`ρ ≥ 0,35`** OCH parad bootstrap (`N = 2000`) utesluter `0` positivt (95 %-CI nedre gräns `> 0`) mot **naiv**, **GC**, **fel kontrast (`P21uSC/P1HC`)** och **neonatal surrogat (`P1SC/P1HC`)**.
  2. På `Arm B_300` (`20 000` slumpade icke-överlappande 300 bp-fönster utan `N` på `chr6`/`chr18`, normaliserade enbart med `train`-konsensuskonstanterna och filtrerade till reproducerbara fönster med signal `((P21cSC > 0) | (P1HC > 0)) & P21cSC_valid & P1HC_valid`): parad bootstrap-marginal över **naiv** och **neonatal** har 95 %-CI nedre gräns `> 0`.
  3. *(Diagnos, ej trösklad)*: Rapportera rått `T0_300` (`log2(P1SC_raw / P1HC_raw)` där `(P1SC_raw > 0) | (P1HC_raw > 0)`) samt `Arm B_300_raw`.
- **Biologisk motivering:** En självavstängande vuxen SC-enhancer måste särskilja `P21cSC` från `P1HC` direkt i 300 bp-kärnan bättre än generell kromatinöppenhet, GC-halt, utrikulära stödjeceller och det neonatala P1-programmet, både vid kända element och slumpade genomiska positioner.
- **Misslyckandescenario:** *Detta kriterium misslyckas om* modellen utanför träningskromosomerna stannar under `ρ = 0,35`, eller om den inte signifikant slår naiv öppenhet, GC, utrikuluskontrasten eller neonatal `P1SC/P1HC` — vilket skulle visa att 300 bp-fokusering och replikatmaskning inte räckte för att ge `P21cSC`-kanalen stark och specifik mogen stödjecellssignal.

### `O2_K_UTR` — Kokleär organspecificitet vid P21 (`log2(P21cSC / P21uSC)`)
- **Krav (ensemble):** På reproducerbara 300 bp-testfönster på `chr6`/`chr18` (`((P21cSC > 0) | (P21uSC > 0)) & P21cSC_valid & P21uSC_valid`): Spearman **`ρ ≥ 0,25`** OCH parad bootstrap utesluter `0` positivt (95 %-CI nedre gräns `> 0`) mot **naiv**, **GC**, **fel kontrast (`P21uSC/P21cSC`)** och **neonatal (`P1SC/P1HC`)**.
- **Biologisk motivering:** `P21cSC` (koklea) och `P21uSC` (utrikulus) är samma celltyp (*Lfng-GFP*+) vid samma ålder (P21) i olika organ. Kriteriet prövar om 300 bp-oraklet lärt sig ren kokleär cis-grammatik oberoende av ålder och generell stödjecellsidentitet.
- **Misslyckandescenario:** *Detta kriterium misslyckas om* modellen inte når `ρ ≥ 0,25` på `K_UTR` eller faller tillbaka till naiv, GC eller neonatal surrogatkontroll — vilket skulle visa att `P21cSC`-kanalen saknar koklea-unik grammatik relativt utrikulus.

### `O3_SLUMP_OCH_PERSIST` — Distal `M_PERSIST_TEST`-diskriminering mot slump, blandat DNA, transient P1SC och hjärna
- **Urval av `M_PERSIST_TEST` på `chr6`/`chr18` (`edge_dist_to_tss > 2000` bp mot `ncbiRefSeqCurated.txt.gz`, zero `N`):**
  - Primärt urval: `P21cSC > 2,0`, `P21cSC_valid == True`, `P1HC_raw == 0,0`, `P21uSC_raw < 0,5`, `BRAIN_P0_ATAC_raw == 0,0`, `BRAIN_P0_H3K27ac_raw == 0,0`.
  - Förregistrerad fallback om `n < 25`: bland distala reproducerbara `P21cSC`-exklusiva testfönster (`P21cSC > 0 & P21cSC_valid & P1HC_raw == 0 & P21uSC_raw < 0,5 & BRAIN_P0_ATAC_raw == 0 & BRAIN_P0_H3K27ac_raw == 0`), välj topp-50 sorterade fallande på `P21cSC` (om `< 25` även där, relaxera `P21uSC_raw < 0,5` till `P21uSC_raw < P21cSC` och ta topp-50 på `P21cSC`; exakt urvalsnivå loggas i JSON).
- **Fyra obligatoriska delkriterier (samtliga måste passera för ensemblen):**
  1. **Mot GC-matchade `K_slump_300`** (`5:1` GC-matchade distala `> 2 kb` stängda testfönster på `chr6`/`chr18` inom `±0,02` GC, faller tillbaka till `1:1` om poolen kräver det) på `pred_P21cSC`: **`AUROC ≥ 0,85`** OCH **`median(M_PERSIST_TEST) > 2,0 × median(K_slump_300)`**.
  2. **Mot dinukleotidblandade kopior `K_blandad_300`** (`5` exakta Altschul-Erickson-dinukleotidblandade kopior per `M_PERSIST_TEST`-sekvens) på `pred_P21cSC`: **`AUROC ≥ 0,80`**.
  3. **Mot GC-matchade distala `M_TRANSIENT_TEST`** på `chr6`/`chr18` (`P1SC > 2,0`, `P1SC_valid == True`, `P1HC_raw == 0,0`, `P21cSC_raw < 0,2`, `1:1` GC-matchade inom `±0,02`; fallback om `< 25`: `P1SC > 1,0 & P21cSC_raw < 0,5` topp-50 GC-matchade) på `log2((pred_P21cSC + 0,01) / (pred_P1SC + 0,01))`: **`AUROC ≥ 0,65`** och **95 %-CI nedre gräns `> 0,55`**.
  4. **Mot hjärnöppna testfönster** (`BRAIN_P0_ATAC > 2,0`, `BRAIN_P0_ATAC_valid == True` på `chr6`/`chr18`) på `log2((pred_P21cSC + 0,01) / (pred_BRAIN_P0_ATAC + 0,01))`: **`AUROC ≥ 0,70`**.
- **Biologisk motivering:** Löser direkt den kritiska bristen från `docs/fas2_mogen_syntes.md` där gamla `SmallCNN` skattade `M_PERSIST_300bp` lägre än slumpsekvenser. En användbar generatorfunktion måste (1) poängsätta äkta mogna kokleära enhancers klart högre än slump-DNA med samma GC-halt, (2) kräva ordnad TF-motivgrammatik framför dinukleotidsammansättning, (3) skilja persistenta mogna enhancers från övergående neonatala `P1SC`-enhancers vid lika GC-halt, och (4) separera `P21cSC` från CNS-aktiva element (Regel 11: noll CNS-läckage).
- **Misslyckandescenario:** *Detta kriterium misslyckas om* `pred_P21cSC` fortfarande kollapsar mot GC-matchade slumpsekvenser (`AUROC < 0,85` eller mediankvot `≤ 2,0`) eller mot dinukleotidblandade kopior (`AUROC < 0,80`), eller om oraklets kontraster inte kan skilja `M_PERSIST_TEST` från GC-matchade `M_TRANSIENT_TEST` (`AUROC < 0,65` eller nedre CI `≤ 0,55`) respektive hjärnöppna regioner (`AUROC < 0,70`) — vilket skulle innebära att oraklet fortfarande drivs av GC-baslinjer eller neonatal/CNS-delad öppenhet och är oanvändbart för AP3-design.

### `O4_EXT_MOGNAD` — Oberoende mognadskontrast på `GSE224563` H3K4me1 `bigWig`
- **Krav (ensemble):** På `chr6`/`chr18` över samtliga reproducerbara SC-konsensusfönster (`((P21cSC > 0) | (P1SC > 0)) & P21cSC_valid & P1SC_valid`) där rå genomnormaliserad `GSE224563` H3K4me1 `bigWig`-täckning (`GSM7026030/31` `P21_SC` vs `GSM7026018/19` `P1_SC`) mäts över `± 500 bp` kring fönstrets mitt:
  - Spearman **`ρ ≥ 0,15`** mellan `log2((pred_P21cSC + 0,01) / (pred_P1SC + 0,01))` och `log2((bw_P21_SC + 0,05) / (bw_P1_SC + 0,05))`
  - **OCH** parad bootstrap utesluter `0` positivt (95 %-CI nedre gräns `> 0`) mot **naiv (`norm(pred_P21cSC + pred_P1SC)`)**, **GC** och **neonatal (`log_ratio(pred_P1SC, pred_P1HC)`)**.
- **Biologisk motivering:** I den gamla modellen gav `M_EXT` bara `+0,0155` över neonatal surrogat på H3K4me1 bigWig, vilket avslöjade att korrelationen drevs av SC-vs-HC snarare än mognad. Här prövas själva mognadsaxeln (`P21SC / P1SC`) direkt mot oberoende labbs kontinuerliga CUT&Tag-täckning utan peak-caller-artefakter.
- **Misslyckandescenario:** *Detta kriterium misslyckas om* modellens predikterade `P21cSC/P1SC`-skifte ger `ρ < 0,15` mot `GSE224563` H3K4me1 `P21_SC/P1_SC`, eller inte signifikant slår naiv öppenhet, GC och den neonatala `P1SC/P1HC`-kontrollen — vilket skulle visa att den predikterade mognadsskillnaden inte generaliserar utanför `GSE150010`:s peak-calls.

### Samlat Go/No-Go-beslut
- **`GO`:** Kräver att **samtliga fyra kriterier (`O1_K_HC_REPRO`, `O2_K_UTR`, `O3_SLUMP_OCH_PERSIST`, `O4_EXT_MOGNAD`) passerar** för 3-frö-ensemblen **och** att varje enskilt frö (`20261122`, `20261123`, `20261124`) uppvisar **samma positiva tecken** (dvs. `ρ > 0` samt positiv punktmarginal `modell − kontroll > 0` för de erforderliga kontrollerna i `O1`, `O2`, `O4`, och `AUROC > 0,50` samt `mediankvot > 1,0` på alla fyra deltester i `O3`).
- **`NO-GO`:** Om något av `O1–O4` faller för ensemblen eller om enskilda frön byter tecken.
