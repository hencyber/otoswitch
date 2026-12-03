# Förregistrering: vad öppnar faktiskt i konverterande stödjeceller (`tDC_CompE`)?

Skriven 2026-12-03, **före** all beräkning av öppnande regioner i `GSE310785`. Genombygge **mm10**.
`chr6` och `chr18` utesluts helt ur samtliga beräkningar (testmängdens budget, T6).

---

## 1. Bakgrund och tunga förbehåll

I `GSE310785` (`data/raw/gEAR_notch/annoterad_delmangd.h5ad` + fyra 10x multiome `.h5`-filer i `data/raw/GSE310785/`) stängde projektets klass 2-kärnor i de `139` konverterande Deiters-cellerna (`tDC_CompE`, författarnas `rDC` under Notch-hämning med CompE). Den öppna designfrågan är nu om det i stället finns **andra** kromatinregioner som *öppnar* i `tDC_CompE` — och i synnerhet om det finns en **transient, självavstängande konverteringsklass (`tDC_UNIK`)** som är öppen i `tDC_CompE` men stängd både i vilande stödjeceller (`SC_CompE`) och i färdiga hårceller (`HC_CompE`), kontra rena tidiga hårcellsaktiverare (`tDC_TILL_HC`) som förblir öppna i hårceller.

Fyra tunga förbehåll gäller oavsett utfall och får inte tonas ned i tolkningen:

1. **P0-explantat, inte vuxna stödjeceller.** `GSE310785` är neonatala P0-kokleaexplantat. Ingenting i denna analys bevisar att en region som öppnar här går att öppna i vuxna (P21+) stödjeceller.
2. **Litet cellantal (`n = 139` `tDC_CompE`).** `CompE_rep1` bidrar med `57` och `CompE_rep2` med `82` konverterande celler. Det ger begränsat scATAC-djup och hög samplingsvarians per enskilt 1 000 bp-fönster. Alla upptäcktsantal måste därför ställas mot celletikettpermutationer med exakt samma cellantal.
3. **Toppankrade `1 000 bp` konsensusfönster (`peak_matrix.parquet`, `mm10`).** Vi aggregerar `GSE310785`:s toppar till projektets befintliga `505 637` konsensusfönster. Eventuella helt nya *de novo*-toppar som saknar överlapp med konsensusfönstren fångas inte av denna karta.
4. **Hypotesgenererande kartläggning, inte våtlabbsbevis.** Analysen ger en designkonsekvens och en eventuell framtida kandidatpool; den är inte en validering av syntetiska konstrukt. `orakel_300` står kvar som `NO-GO`, och ingen AP3-generering startas här.

---

## 2. Indata, kromosombudget och normalisering

### 2.1 Indata (samtliga i `mm10`)
- Cellannotering: `data/raw/gEAR_notch/annoterad_delmangd.h5ad` (författarnas celltyper mappade som i `scripts/notch_p1p2.py`: `DC`, `PC`, `IPhC/BC` → `SC`; `IHC`, `OHC` → `HC`; `rDC` → `tDC`).
- 10x multiome (Peaks + Gene Expression): fyra `.h5`-filer i `data/raw/GSE310785/` (`DMSO_rep1`, `DMSO_rep2`, `CompE_rep1`, `CompE_rep2`).
- Konsensusfönster: `data/processed/peak_matrix.parquet` (`1 000 bp`, `mm10`).
- Genomsekvens för GC-halt: `data/raw/genome/mm10.fa`.
- Korskopplingsdata (rörs aldrig i klassificeringen, regel 5):
  - `data/processed/klass2_lika_toppar.bed`
  - `data/raw/GSE150010_histones/GSM4519392_E17HC_ATOH1_CutnRun_1.narrowPeak.gz` och `GSM4519393_E17HC_ATOH1_CutnRun_2.narrowPeak.gz`
  - `data/processed/peak_matrix_v2.parquet` (`BRAIN_P0_ATAC`, `P21cSC`, `P21uSC`)
  - `data/processed/radata_matrix.parquet` (`P21cSC`, `P21uSC` kontinuerligt `bedcov`-djup)
  - `data/raw/ucsc_mm10/ncbiRefSeqCurated.txt.gz` (RefSeq-transkript för TSS-koppling)

### 2.2 Strikt kromosombudget (T6) och aggregeringslägen
- `chr6` och `chr18` utesluts **helt** (`~chrom.isin(["chr6", "chr18"])`) innan normalisering, filtrering, klassificering och permutation.
- Aggregering av CellRanger-toppar till 1 000 bp-fönster sker via `otoswitch.aggregera.aggregera` i båda lägena:
  - **Primärt läge:** `max` (varje topp går till det fönster den överlappar mest; totalsumman bevaras).
  - **Sekundärt läge (känslighetskontroll):** `alla` (varje topp går till alla överlappande fönster).
- Samtliga kriterier (`K1–K4`) utvärderas primärt på `max`; `alla` rapporteras fullständigt bredvid för att visa om tilldelningsregeln påverkar utfallet.

### 2.3 Normalisering och täckningskrav
- **Populationer:** `SC_DMSO`, `SC_CompE`, `HC_DMSO`, `HC_CompE`, `tDC_CompE` (poolade över respektive två replikat; `tDC_DMSO` med 5 celler används inte).
- **CPM-normalisering:** För varje population `P` beräknas `CPM(P) = 1e6 * count(P) / sum(count(P))` över **alla** icke-uteslutna fönster (`~chrom.isin(["chr6", "chr18"])`), så att täckningsfiltret inte ändrar skalan. Samma CPM-normalisering görs separat inom `CompE_rep1` och `CompE_rep2` för replikatkontrollen.
- **Pseudoräknare:** `p = 1,0` CPM (fast före beräkning). Med `~4,6 × 10^5` giltiga fönster är medel-CPM `≈ 2,2`; `p = 1,0` CPM förhindrar att enskilda 0→1-räkningar i 139 celler skapar extrema log2-kvoter utan att dämpa verkliga ≥2-faldiga förändringar vid täckta fönster.
- **Täckningskrav (inklusionsregel):** Ett fönster ingår i analysen om och endast om den poolade råa toppräkningen `tDC_CompE + SC_CompE ≥ 20` (samma tröskel som T3 i `notch_p1p2.py`).

---

## 3. Tre disjunkta regionklasser

Bland alla giltiga fönster (`~chrom.isin(["chr6", "chr18"])` och rå räkning `tDC_CompE + SC_CompE ≥ 20`) definieras tre strikt disjunkta klasser. Låt:
- `d_SC = log2((CPM(tDC_CompE) + p) / (CPM(SC_CompE) + p))`
- `d_HC = log2((CPM(tDC_CompE) + p) / (CPM(HC_CompE) + p))`
- `rep_upp = (CPM(tDC_rep1) > CPM(SC_rep1)) och (CPM(tDC_rep2) > CPM(SC_rep2))`
- `rep_ner = (CPM(tDC_rep1) < CPM(SC_rep1)) och (CPM(tDC_rep2) < CPM(SC_rep2))`

| Klass | Biologisk tolkning | Exakt regel |
|---|---|---|
| **`tDC_UNIK`** | Transient, självavstängande konverteringselement | `d_SC ≥ +1,0` OCH `d_HC ≥ +0,5` OCH `rep_upp` |
| **`tDC_TILL_HC`** | Tidig hårcellsaktiverare (förblir öppen i HC) | `d_SC ≥ +1,0` OCH `d_HC < +0,5` OCH `rep_upp` |
| **`tDC_STANG`** | Stödjecellsidentitet som stänger vid konvertering | `d_SC ≤ −1,0` OCH `rep_ner` |

Övriga giltiga fönster märks `OVRIG` (varav de med `|d_SC| < 0,25` utgör kontrollpoolen `tDC_OFORANDRAD`).

---

## 4. Obligatoriska kontrollarmar (Regel 2)

Ingen siffra rapporteras utan dessa tre kontrollarmar:

1. **Celletikettpermutation (`N = 200` inom `CompE_rep1` och `CompE_rep2`, frö `20261122`):**
   - Inom varje CompE-replikat blandas cellernas etiketter mellan `tDC_CompE` (`57` resp. `82` celler) och `SC_CompE` utan återläggning; `HC_CompE` hålls fast.
   - För varje permutation `b = 1..200` körs identisk CPM-normalisering, replikatkontroll och klassificering. Vi loggar nollfördelningen (median, 95:e och 99:e percentil, max) för antalet fönster med `d_SC ≥ +1,0` (`rep_upp`), `d_SC ≥ +2,0` (`rep_upp`), `tDC_UNIK`, `tDC_TILL_HC`, `tDC_STANG`, samt replikatkorrelationen `rho(d_SC_rep1, d_SC_rep2)`.
   - Empiriskt p-värde: `p_emp = (1 + #{perm ≥ obs}) / (N + 1)`.
2. **Läkemedelskontroll (`SC_CompE` vs `SC_DMSO`):**
   - För varje klass och kontrollgrupp beräknas `d_drug = log2((CPM(SC_CompE) + p) / (CPM(SC_DMSO) + p))`.
   - Syfte: pröva om öppningen i `tDC_UNIK` och `tDC_TILL_HC` är specifik för den konverterande cellen eller bara en generell Notch-hämmareffekt som sker i alla stödjeceller.
3. **GC- och baslinjematchad oförändrad kontroll (`tDC_OFORANDRAD`):**
   - Ur poolen av giltiga fönster med `|d_SC| < 0,25` matchas 1:1 utan återläggning (i slumpad ordning, frö `20261122`) närmaste granne på standardiserat euklidiskt avstånd i `(GC-halt, log2(CPM(SC_CompE) + p))` — separat för `tDC_UNIK`, `tDC_TILL_HC` och `tDC_STANG` (samt för den sammanslagna öppnande gruppen `tDC_UNIK ∪ tDC_TILL_HC`).

---

## 5. Biologisk korskoppling

Samtliga klasser (`tDC_UNIK`, `tDC_TILL_HC`, `tDC_STANG`) jämförs mot sina respektive matchade `tDC_OFORANDRAD`-kontroller över:

1. **Klass 2-kärnor (`klass2_lika_toppar.bed`):** andel överlappande fönster (Fishers exakta test).
2. **ATOH1-bindning (`E17HC_ATOH1_CutnRun`):** andel överlappande med minst ett replikat (union) samt båda replikaten (snitt) i `GSM4519392` och `GSM4519393` (Fishers exakta test).
3. **Hjärnbakgrund (`BRAIN_P0_ATAC` i `peak_matrix_v2.parquet`):** andel med signal `> 0` samt median-signal, beräknat både via exakt koordinatmatchning och via maximalt överlappande fönster i `peak_matrix_v2`.
4. **Moget stödjecellstillstånd (`P21cSC`, `P21uSC`):** både toppanropad signal ur `peak_matrix_v2.parquet` och kontinuerligt `bedcov`-basdjup ur `radata_matrix.parquet` (median och andel `> 0`).
5. **Närmaste RefSeq-gen (`± 50 kb`) och scRNA-uttryck i exakt samma celler (`GSE310785` Gene Expression):**
   - Varje fönsters mittpunkt kopplas till närmaste RefSeq-TSS inom `± 50 kb` på samma kromosom (`ncbiRefSeqCurated.txt.gz`).
   - scRNA UMI-räkningar summeras per population (`tDC_CompE`, `SC_CompE`, `HC_CompE`, `SC_DMSO`) över exakt samma streckkoder, normaliseras till CPM (`1e6 * UMI / sum(UMI)`), och uttrycksförändringen definieras som `rna_log2_tDC_SC = log2((RNA_CPM(tDC_CompE) + 1,0) / (RNA_CPM(SC_CompE) + 1,0))` och `rna_log2_tDC_HC = log2((RNA_CPM(tDC_CompE) + 1,0) / (RNA_CPM(HC_CompE) + 1,0))`.

---

## 6. Förregistrerade kriterier (Regel 13)

Samtliga kriterier utvärderas primärt i tilldelningsläget **`max`** efter uteslutning av `chr6` och `chr18`.

### `K1_OVER_SLUMP` — slår kromatinöppningen i `tDC_CompE` samplingsbrus och läkemedelseffekt? *(primärt)*

- **Vad definitionen redan säger:** Med `139` `tDC_CompE`-celler ger ren binomial-/Poissonsampling alltid ett antal fönster med `d_SC ≥ +1,0`. Ett högt råantal är därför meningslöst utan permutationsnollan.
- **Utgångsnivå:** Mätt i samma `CompE`-prover mot `SC_CompE` (samma kemiska behandling), kompletterat med `SC_CompE` vs `SC_DMSO`.
- **Krav:** För `n_oppnar = |tDC_UNIK| + |tDC_TILL_HC|` ska alla tre delkrav uppfyllas:
  1. Empiriskt permutations-p `< 0,01` (`≤ 1` av `N = 200` permutationer når `≥ n_oppnar`).
  2. `n_oppnar ≥ 2,0 × p95_perm(n_oppnar)` (minst dubbelt så många öppnande fönster som 95:e percentilen av slumpen).
  3. Bland öppnande fönster ska `median(d_SC) − median(d_drug) ≥ +0,5` (öppningen i `tDC_CompE` överstiger tydligt generell CompE-påverkan i icke-konverterande `SC_CompE`).
- **Detta kriterium misslyckas om** de 139 `tDC_CompE`-cellerna inte ger en starkare öppningssignal än slumpade delurval av `SC_CompE`, eller om öppningen bara är en ospecifik CompE-effekt i vanliga stödjeceller. Då bär datan ingen tillförlitlig karta över öppnande konverteringselement.

### `K2_REPLIKAT` — är öppningssignalen reproducerbar mellan `CompE_rep1` och `CompE_rep2`? *(primärt)*

- **Vad definitionen redan säger:** Klassreglerna kräver redan `rep_upp` (samma tecken i båda replikaten). Att mäta teckenöverensstämmelse *inom* klasserna vore därför cirkulärt. Replikatkontrollen mäts därför **före** klassfiltreringen, över alla giltiga fönster (`≥ 20` räkningar).
- **Krav:**
  1. Spearman-korrelationen `rho_rep` mellan `d_SC_rep1` och `d_SC_rep2` över alla giltiga fönster har 95 %-bootstrap-CI (`1 000` omsamplingar) helt `> 0` OCH överstiger 99:e percentilen av `rho_rep` under celletikettpermutationen (`N = 200`).
  2. Överlappet mellan fönster som oberoende passerar `d_SC_rep1 ≥ +1,0` och `d_SC_rep2 ≥ +1,0` har Fishers odds-kvot `OR ≥ 2,0` och `p < 0,01`.
- **Detta kriterium misslyckas om** ett enskilt replikat (t.ex. `CompE_rep2` med `82` celler) driver hela den poolade log2-kvoten medan det andra replikatet visar brus eller motsatt riktning. Då är regionlistan en replikatartefakt, inte en reproducerbar konverteringssignatur.

### `K3_TRANSIENT_KLASS` — finns en äkta transient, självavstängande `tDC_UNIK`-klass? *(primärt)*

- **Vad definitionen redan säger:** `tDC_UNIK` kräver att `tDC_CompE` är högre än *både* `SC_CompE` (`≥ +1,0`) och `HC_CompE` (`≥ +0,5`). Ett fönster som av ren slump får högt djup i de 139 `tDC_CompE`-cellerna blir automatiskt högre än båda jämförelsegrupperna samtidigt (regression mot medelvärdet). Permutationen (där `tDC` och `SC` blandas medan `HC` hålls fast) kvantifierar exakt denna falska `tDC_UNIK`-kvot.
- **Krav:**
  1. `|tDC_UNIK| ≥ 50` (minsta meningsfulla storlek för en separat regulatorisk klass).
  2. Empiriskt permutations-p `< 0,01` mot `N = 200` celletikettpermutationer.
  3. `|tDC_UNIK| ≥ 2,0 × p95_perm(tDC_UNIK)`.
- **Detta kriterium misslyckas om** de öppnande elementen i `tDC_CompE` i praktiken bara är tidiga hårcellsaktiverare (`tDC_TILL_HC`) som förblir öppna i `HC_CompE`, medan de fönster som passerar `tDC_UNIK` ligger inom permutationsbruset. Ett negativt utfall här är ett värdefullt designbesked: då saknas naturliga självavstängande konverteringselement i detta system, och självavstängning måste i så fall konstrueras syntetiskt (t.ex. via hårcellsspecifik repression).

### `K4_RNA_KOPPLING` — motsvaras kromatinöppningen av högre genuttryck i exakt samma celler? *(sekundärt)*

- **Vad definitionen redan säger:** Klassificeringen använder enbart scATAC; scRNA-modaliteten är helt skild från urvalet (regel 5). Samtidigt kan distala enhancers verka bortom `± 50 kb` eller vara transkriptionellt tysta (*poised*), vilket gör kriteriet sekundärt men biologiskt avgörande för tolkningen.
- **Krav:** För samtliga öppnande fönster (`tDC_UNIK ∪ tDC_TILL_HC`) med en kopplad RefSeq-gen inom `± 50 kb` som finns i GEX-matrisen ska `rna_log2_tDC_SC` vara signifikant högre än i den matchade `tDC_OFORANDRAD`-kontrollen (ensidigt Mann–Whitney U-test `p < 0,01` OCH `median(öppnande) > median(kontroll)`). Samma jämförelse rapporteras deskriptivt separat för `tDC_UNIK`, `tDC_TILL_HC` och `tDC_STANG`.
- **Detta kriterium misslyckas om** de öppnande ATAC-fönstren inte har någon transkriptionell motsvarighet i närliggande gener i samma celler — antingen pga. teknisk ATAC-artefakt i `tDC_CompE` eller för att kromatinöppningen vid P0 inte driver mRNA-nivåerna vid närmaste gen.

---

## 7. Utdata som produceras

- `data/processed/konvertering_regioner.parquet` (+ `.meta.json`): tabell över alla giltiga fönster (ej `chr6`/`chr18`, `tDC_CompE + SC_CompE ≥ 20` i primärläge `max`) med koordinater (`mm10`), CPM per population, replikatvärden, log2-kvoter, klasstilldelning (`tDC_UNIK`, `tDC_TILL_HC`, `tDC_STANG`, `OVRIG`), GC-halt, korskopplingskolumner (`ar_klass2`, `ar_atoh1_union`, `ar_atoh1_snitt`, `brain_p0_atac`, `p21csc_v2`, `p21usc_v2`, `p21csc_radata`, `p21usc_radata`) samt närmaste gen och scRNA-förändring.
- `results/konvertering_oppnar_<stamp>.json`: fullständig maskinläsbar rapport med `genome_build: "mm10"`, `contains_alphagenome_output: false`, `chr6_chr18_excluded: true`, alla kontrollarmar, korskopplingar och utfall för `K1–K4` i både `max` och `alla`.
- `docs/konvertering_oppnar_resultat.md`: skriftlig redovisning med samtliga tal synkade mot JSON och `## Beslutslogg`.
