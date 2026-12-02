# Resultat: Audit av AP3 v3 (P21cSC och sub-threshold SOX2) samt biologisk kartläggning av persistenta mogna kokleära stödjecells-enhancers

**Förregistrering:** [`docs/ap3_v3_audit_prereg.md`](ap3_v3_audit_prereg.md) (commit `4114308`, committad före skript/tester `0076465` / `4952ee4` och före körning).
**Resultat-JSON:** `results/ap3_v3_audit_20261202-022735.json` (`timestamp_utc`: `2026-12-02T01:27:35+00:00`, `genome_build`: `mm10`, `contains_alphagenome_output`: `false`).
**Kanonisk konfiguration:** `device = cuda`, `batch = 512`, låst `chr19`-flank `ea015a80b613ee7b...` (verifierad mot `reference_lock.json`).
**Dataläckagespärr (Del 2):** `split == "train"` i `data/processed/peak_matrix_v2.parquet` (`430 607` fönster över `16` kromosomer; `0` fönster på `chr6`, `chr18`, `chr9`, `chr13`).

---

## Sammanfattning av förregistrerade kriterier

| Kriterium | Krav | Uppmätt utfall | Status |
|---|---|---|---|
| **`A1_P21_KOLLAPS`** | > 50 % `P21cSC < P21uSC` (`p < 0,05`) **och** > 50 % under naturlig mogen median (`p < 0,05`) i `urval_30` + samma riktning i `godkanda_285` | `urval_30`: **100,0 %** (`30/30`, `p = 9,31e-10`) < `P21uSC`, men **56,7 %** (`17/30`, `p = 0,292`) < `M_PERSIST`-median `0,120`; `godkanda_285`: **97,2 %** (`277/285`) < `P21uSC`, **66,0 %** (`188/285`, `p = 3,82e-08`) < `M_PERSIST`-median | **FAIL** |
| **`A2_SOX_SMUGGLING`** | Högre andel extra `[0,65, 0,80)`-SOX2-träffar än naturliga `klass2` vid samma `h80`-kopietal **och** ablation av `≥ 0,65` fäller rest-`A1` mer än längdmatchad slumpablation (`p < 0,01`) | `godkanda_285` vs `klass2`: CMH `OR = 2,43` (`p = 2,47e-03`); hos 110 med sub-träffar faller rest-`A1` median **`+1,1175`** vs slump **`+0,2588`** (parad diff `+1,0101` `[+0,8402; +1,1901]`, Wilcoxon `p = 1,54e-16`) | **PASS** |
| **`B1_MOTIV_SIGNATUR`** | Minst ett JASPAR-motiv eller en kanonisk 6-mer med BH-FDR `< 0,05` i `M_PERSIST` vs GC-matchad `M_TRANSIENT` (och riktningskonsistens mot `RANDOM_GC`) | **9 kanoniska 6-merer** (300 bp) och **7** (1 000 bp) med FDR `< 0,05`, samtliga riktningskonsistenta mot `RANDOM_GC`; topp: **`AGGTCA`** (`27,2 %` vs `13,6 %`, `OR = 2,39`, `FDR = 1,23e-05`) | **PASS** |
| **`B2_NGUYEN_RETENTION`** | Högre `log2(P21SC/P1SC)` H3K4me1 i `GSE224563` (`p < 0,01`) **och** högre överlapp med `DMR_de_novo_SC-specific` eller `DMR_pre-established` (`p < 0,01`) | `log2(P21SC/P1SC)`: **`+1,026`** vs **`−0,642`** (`p = 3,19e-52`), men `DMR_de_novo_SC-specific`: `7/591` (`1,18 %`) vs `2/590` (`0,34 %`), `OR = 3,52`, `p = 0,0894` (`DMR_pre-established`: `1/591` vs `3/590`, `p = 0,938`) | **FAIL** |

---

## 1. Del 1 — Kvantitativ audit av AP3 v3

### 1.1 Fyrkanalig utvärdering (`P1SC`, `P1HC`, `P21cSC`, `P21uSC` i `expm1`-skala)

Alla 300 bp-kärnor bäddades in i den låsta `chr19`-flanken och poängsattes på `cuda` (`batch = 512`) med `results/planb/model_best.pt`. Naturlig mogen median (`M_PERSIST_300bp`, centrala 300 bp av de `591` distala `M_PERSIST`-fönstren på `train`) uppmättes till **`P21cSC = 0,1203`**; motsvarande median för de `4 378` naturliga klass 2-kärnorna är **`0,1297`**.

| Kohort | n | P1SC med | P1HC med | **P21cSC med** | P21uSC med | `log2(P21c/P21u)` | `P21c < P21u` | `< M_PERSIST med` | `< klass2 med` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`urval_30`** | 30 | 2,896 | 0,080 | **0,111** | 0,265 | −1,125 | **100,0 %** (30/30) | 56,7 % (17/30) | 60,0 % (18/30) |
| **`godkanda_285`** | 285 | 2,446 | 0,066 | **0,083** | 0,223 | −1,210 | **97,2 %** (277/285) | **66,0 %** (188/285) | 68,4 % (195/285) |
| **`klass2_4378`** | 4 378 | 1,181 | 0,300 | **0,130** | 0,348 | −1,243 | 96,6 % | 46,7 % | 50,0 % |
| **`M_PERSIST_300bp`** | 591 | 0,372 | 0,339 | **0,120** | 0,215 | −0,861 | 95,1 % | 49,9 % | 58,9 % |
| **`M_TRANSIENT_GC`** | 590 | 0,755 | 0,283 | **0,103** | 0,234 | −1,254 | 96,8 % | 62,0 % | 67,5 % |
| **`K_blandad_300`** | 300 | 0,234 | 0,333 | **0,102** | 0,183 | −0,790 | 93,7 % | 66,7 % | 75,3 % |
| **`K_slump_300`** | 300 | 0,725 | 0,947 | **0,378** | 0,502 | −0,317 | 95,3 % | 23,0 % | 25,0 % |

Per stratum (`n_sox` vid `0,80 × max`):

| Stratum | `urval_30` (n) | P21cSC med | P21uSC med | `P21c < P21u` | `godkanda_285` (n) | P21cSC med | P21uSC med | `P21c < P21u` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **1 säte** | 8 | 0,102 | 0,333 | 100,0 % (8/8) | 8 | 0,102 | 0,333 | 100,0 % (8/8) |
| **2 säten** | 10 | 0,092 | 0,199 | 100,0 % (10/10) | 46 | 0,073 | 0,208 | 100,0 % (46/46) |
| **3 säten** | 12 | 0,159 | 0,295 | 100,0 % (12/12) | 231 | 0,084 | 0,229 | 96,5 % (223/231) |

**Tolkning av `A1_P21_KOLLAPS` (FAIL):**
1. Samtliga `30/30` våtlabbskandidater (`100,0 %`, binomial `p = 9,31e-10`) och `277/285` godkända (`97,2 %`, `p = 1,62e-71`) har lägre predikterad `P21cSC` än `P21uSC`, med en 26-faldig nedgång från `P1SC` (`2,896`) till `P21cSC` (`0,111`) i `urval_30`.
2. Trots detta **faller** `A1_P21_KOLLAPS` formellt på `urval_30`: `17/30` (`56,7 %`, binomial `p = 0,292`) ligger under `M_PERSIST`-medianen `0,1203` (medianskillnad `−0,0097`, 95 %-CI `[−0,0529; +0,0418]`, Mann-Whitney `p = 0,338`), medan `godkanda_285` ligger signifikant lägre (`0,0831`, `66,0 %` under `0,1203`, `p = 3,82e-08`; medianskillnad `−0,0372`, 95 %-CI `[−0,0492; −0,0236]`).
3. **Orakeldiagnos:** Lägg märke till att även de äkta `M_PERSIST_300bp`-kärnorna bara får `P21cSC = 0,120` i detta `SmallCNN`-orakel — lägre än GC-matchade slumpsekvenser `K_slump_300` (`0,378`, där även `P1HC` är högre: `0,947` mot `0,339`)! Att det nuvarande `SmallCNN`-oraklet underpredikterar `P21cSC` i `300 bp + fast neutral flank` innebär både att AP3 v3-kandidaterna saknar mogen kokleär signal (`0,083–0,111`) **och** att `P1SC/P1HC`-optimeringsoraklet i nuvarande form inte klarar att skilja mogna persistenta kärnor från bakgrund på `P21cSC`-kanalen (`0,120` vs `M_TRANSIENT_GC` `0,103`).

---

### 1.2 Sub-threshold SOX2-smuggling (`SOX2_MA0143.5`, maxpoäng = `12,680`)

Medelantal SOX2-träffar per sekvens över tröskelsvepet (`0,85` ned till `0,60 × max`), stratifierat efter kopietalet vid `0,80 × max` (`h80 ∈ {1, 2, 3}`):

| Kohort & stratum | n | `0,85` | `0,80` | `0,75` | `0,70` | `0,65` | `0,60` | Andel med extra `[0,65, 0,80)` | Fisher vs `klass2` (`OR`, `p`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **`godkanda_285`, h80=1** | 8 | 1,000 | 1,000 | 1,875 | 1,875 | 2,000 | 2,000 | **75,0 %** (6/8) | `OR = 5,64`, `p = 2,51e-02` |
| `klass2`, h80=1 | 927 | 0,771 | 1,000 | 1,173 | 1,173 | 1,409 | 1,468 | 34,7 % (322/927) | ref |
| **`godkanda_285`, h80=2** | 46 | 2,000 | 2,000 | 2,326 | 2,326 | 2,674 | 2,761 | **47,8 %** (22/46) | `OR = 2,07`, `p = 4,64e-02` |
| `klass2`, h80=2 | 114 | 1,649 | 2,000 | 2,167 | 2,167 | 2,342 | 2,395 | 30,7 % (35/114) | ref |
| **`godkanda_285`, h80=3** | 231 | 2,961 | 3,000 | 3,260 | 3,260 | 3,463 | 3,489 | **35,5 %** (82/231) | `OR = 2,20`, `p = 5,01e-01` |
| `klass2`, h80=3 | 10 | 2,200 | 3,000 | 3,000 | 3,000 | 3,200 | 3,200 | 20,0 % (2/10) | ref |
| **`urval_30`, h80=1/2/3`** | 8/10/12 | 1,0/2,0/3,0 | 1/2/3 | 1,88/2,40/3,17 | 1,88/2,40/3,17 | 2,00/2,90/3,33 | 2,00/2,90/3,33 | **75,0 / 60,0 / 33,3 %** (16/30) | CMH **`OR = 3,60`**, `p = 3,07e-03` |
| `K_blandad`, h80=1/2 | 50/4 | 0,72/2,00 | 1,0/2,0 | 1,08/2,00 | 1,08/2,00 | 1,20/2,00 | 1,24/2,00 | 18,0 % / 0,0 % | lägre än `klass2` |

Poolat Cochran-Mantel-Haenszel-test över strata `h80 ∈ {1, 2, 3}` för `godkanda_285` mot `klass2`: **`OR = 2,43`**, `χ² = 9,16`, **`p = 2,47e-03`** (`< 0,01`). Ju hårdare D9a stryper `0,80`-kopietalet (särskilt stratum 1 och 2), desto kraftigare ackumuleras sub-threshold-säten i `[0,65, 0,80)`.

**Kausal ablation av `[0,65, 0,80) × max` (5 deterministiska dragningar per sekvens):**

| Kohort | n (med sub) | `A1` efter `≥0,80`-abl (med) | `A1` efter `≥0,65`-abl (med) | **Fall i rest-`A1` (`d_rest_A1`)** | **Slumpkontroll (`d_rest_slump`)** | Andel av rest-`A1` som faller | Parad diff mean `[95 %-CI]` | Wilcoxon `p` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`urval_30` (med sub)** | 16 | +1,900 | +0,719 | **+1,055** | +0,338 | **70,5 %** | +0,991 `[+0,489; +1,434]` | `1,10e-03` |
| **`godkanda_285` (med sub)** | 110 | +1,707 | +0,379 | **+1,118** | +0,259 | **78,3 %** | **+1,010** `[+0,840; +1,190]` | **`1,54e-16`** |
| `klass2` (h80∈{1,2,3}, med sub) | 359 | +2,112 | +0,981 | +0,985 | +0,143 | 51,1 % | +0,950 `[+0,860; +1,046]` | `< 1e-30` |

**Tolkning av `A2_SOX_SMUGGLING` (PASS):** Modellen använder kausalt de insmugglade `[0,65, 0,80)`-SOX2-sätena: när de ableras ovanpå `0,80`-ablationen faller **`78,3 %`** av kvarvarande `A1` i `godkanda_285` (median `+1,1175`), `4,3×` mer än lika många slumpade baser utanför SOX2-säten (`+0,2588`). En kandidat i stratum 1 (`1` säte vid `0,80`) har i genomsnitt `2,0` kausalt aktiva SOX2-säten vid `0,65`.

---

## 2. Del 2 — Biologisk kartläggning av persistenta mogna kokleära SC-enhancers (`train`-kromosomer enbart)

Ur `430 607` `train`-fönster gav distalfiltrering (`> 2 kb` från alla RefSeq-TSS) `385 794` fönster:
- **`M_PERSIST`:** `591` fönster (`GC_full` median `0,459`, `GC_core` `0,477`).
- **`M_TRANSIENT` (alla):** `10 703` fönster (`GC_full` median `0,428` — markant AT-rikare än `M_PERSIST`, vilket visar att GC-matchning är nödvändig).
- **`M_TRANSIENT_GC`:** `590` unika fönster GC-matchade 1:1 inom `±0,02` (`GC_full` median `0,459`, `GC_core` `0,477`).
- **`RANDOM_GC`:** `591` distala icke-topp-fönster på samma `train`-kromosomer (`GC_full` median `0,459`).

### 2.1 De 9 JASPAR-motiven och ovinklad 6-mer-anrikning

**JASPAR-motiv (300 bp-kärna, `M_PERSIST` vs `M_TRANSIENT_GC`):**

| Motiv | Skala | `M_PERSIST` | `M_TRANSIENT_GC` | `M_TRANSIENT_ALL` | `RANDOM_GC` | OR vs `TG` | Fisher `p` | BH-FDR |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| **`SOX2_MA0143.5`** | 300 bp, `0,65` | **32,5 %** | **43,4 %** | 48,5 % | 25,5 % | **0,63** | `1,23e-04` | **`1,11e-03`** |
| **`SOX2_MA0143.5`** | 300 bp, `0,80` | **15,1 %** | **21,4 %** | 25,4 % | 12,7 % | **0,65** | `5,28e-03` | **`4,75e-02`** |
| `HES1_MA1099.3` | 300 bp, `0,65` | **9,3 %** | 5,8 % | 5,6 % | 7,3 % | 1,68 | `2,70e-02` | `1,21e-01` |
| `HES1_MA1099.3` | 1 000 bp, `0,65` | **23,5 %** | 17,3 % | 16,4 % | 20,3 % | 1,47 | `9,26e-03` | `8,33e-02` |
| `HEY1_MA0823.1` | 300 bp, `0,80` | 1,2 % | 0,2 % | 0,4 % | 0,7 % | 7,06 | `6,94e-02` | `2,27e-01` |
| `ATOH1_MA1467.3` | 300 bp, `0,80` | 6,8 % | 5,9 % | 6,2 % | 7,6 % | 1,15 | `6,33e-01` | `9,50e-01` |
| `GFI1_MA0038.3` | 300 bp, `0,80` | 1,2 % | 1,0 % | 0,6 % | 0,3 % | 1,17 | `1,00` | `1,00` |

Observera: `SOX2` är signifikant **utarmat** i `M_PERSIST` jämfört med neonatal `M_TRANSIENT_GC`, men ligger över `RANDOM_GC` (`32,5 %` vs `25,5 %`).

**Ovinklad 6-mer-anrikning (`2 080` kanoniska RC-sammanslagna 6-merer, topp i 300 bp-kärna):**

`9` kanoniska 6-merer når BH-FDR `< 0,05` i 300 bp-kärnan (och `7` i 1 000 bp-fönstret); **samtliga 9** är riktningskonsistenta mot `RANDOM_GC`:

| Kanonisk 6-mer | `M_PERSIST` | `M_TRANSIENT_GC` | `RANDOM_GC` | OR vs `TG` | Fisher `p` | BH-FDR | Perm `p` | Biologisk motsvarighet |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| **`AGGTCA`** | **27,2 %** | 13,6 % | 18,4 % | **2,39** | `5,92e-09` | **`1,23e-05`** | `0,001` | Nukleär receptor-halvsäte (ESRRB/NR2F/ROR/THRB) |
| **`GACTCA`** | **23,0 %** | 12,5 % | 13,7 % | **2,08** | `3,03e-06` | **`3,15e-03`** | `0,001` | AP-1-halvsäte (`TGA(C/G)TCA`) |
| **`CCTTTC`** | 23,0 % | **35,1 %** | 23,7 % | **0,55** | `5,16e-06` | **`3,58e-03`** | `0,001` | Polypyrimidin/SOX-flank (utarmad i `M_PERSIST`) |
| **`AAAGGA`** | 25,7 % | **37,5 %** | 31,5 % | **0,58** | `1,53e-05` | **`7,96e-03`** | `0,001` | Utarmad i `M_PERSIST` |
| **`CTTTCA`** | 19,5 % | **30,2 %** | 20,3 % | **0,56** | `2,13e-05` | **`8,85e-03`** | `0,001` | SOX-liknande (`TGAAAG`, utarmad i `M_PERSIST`) |
| **`AGTCAC`** | **24,5 %** | 14,9 % | 16,4 % | **1,85** | `3,96e-05` | **`1,37e-02`** | `0,001` | AP-1/bZIP-variant |
| **`CCCCCA`** | 13,7 % | **22,5 %** | 24,4 % | **0,55** | `8,29e-05` | **`2,46e-02`** | `0,002` | Poly-C (utarmad i `M_PERSIST`) |
| **`CCAAAA`** | **19,5 %** | 11,4 % | 19,1 % | **1,89** | `1,42e-04` | **`3,69e-02`** | `0,001` | Anrikad mot `TG` (nära `RANDOM_GC`) |
| **`GGATAC`** | 5,2 % | **11,2 %** | 7,6 % | **0,44** | `1,94e-04` | **`4,48e-02`** | `0,001` | Utarmad i `M_PERSIST` |

I 1 000 bp toppar **`AGGTCA`** återigen (`58,0 %` vs `45,4 %`, `OR = 1,66`, `FDR = 1,90e-02`, `perm_p = 0,001`). **Tolkning:** Skiftet från neonatala transienta SC-enhancers till mogna persistenta SC-enhancers markeras av **minskat SOX-innehåll** och stark anrikning av **nukleära receptorer (`AGGTCA`)** och **AP-1-motiv (`GACTCA` / `AGTCAC`)**. `B1_MOTIV_SIGNATUR` = **PASS**.

---

### 2.2 Histonmärken i `GSE150010_histones` (genomnormaliserad signal)

| Histonmärke | `M_PERSIST` med (medel) | `M_TRANSIENT_GC` med (medel) | `RANDOM_GC` med (medel) | Medianskillnad `P − TG` `[95 %-CI]` | Mann-Whitney `p` (`P` vs `TG`) |
|---|---:|---:|---:|---|---|
| `P1SC_H3K4me1` | 0,000 (0,370) | **0,661** (0,797) | 0,000 (0,091) | **−0,661** `[−0,743; −0,559]` | `1,16e-41` |
| `P6SC_H3K4me1` | 0,227 (0,496) | 0,414 (0,575) | 0,000 (0,064) | −0,187 `[−0,289; −0,107]` | `1,40e-05` |
| **`P21cSC_H3K4me1`** | **0,776** (0,799) | 0,125 (0,361) | 0,000 (0,086) | **+0,650** `[+0,580; +0,795]` | **`8,20e-27`** |
| `P21uSC_H3K4me1` | 0,000 (0,195) | 0,141 (0,360) | 0,000 (0,067) | −0,141 `[−0,203; −0,104]` | `2,29e-10` |
| `P1SC_H3K27ac` | 0,000 (0,110) | **0,122** (0,203) | 0,000 (0,029) | −0,122 `[−0,143; −0,063]` | `1,59e-17` |
| `P1HC_H3K27ac` | 0,000 (0,122) | 0,013 (0,117) | 0,000 (0,128) | −0,013 `[−0,049; +0,046]` | `9,04e-01` |
| `P1HC_H3K27me3` | 0,000 (0,107) | 0,000 (0,107) | 0,000 (0,071) | 0,000 `[0,000; 0,000]` | `1,39e-02` |
| `P1SC_H3K27me3` | 0,000 (0,026) | 0,000 (0,011) | 0,000 (0,036) | 0,000 `[0,000; 0,000]` | `1,16e-02` |

Kontrastkvoter:
- `log2((P21cSC_H3K4me1 + 0,01) / (P21uSC_H3K4me1 + 0,01))`: `M_PERSIST` median **`+1,824`** (medel `+2,562`) mot `M_TRANSIENT_GC` **`0,000`** (medel `−0,054`), `p = 2,17e-52`.
- `M_PERSIST` byggs alltså upp *de novo* från P1→P6→P21 (`0,000 → 0,227 → 0,776`) snarare än att bara vara kvarvarande neonatala toppar, och är vid P1 fortfarande H3K27ac-tyst i SC (`0,000` vs `0,122`).

---

### 2.3 Oberoende P1→P8→P21 H3K4me1 (`GSE224563` bigWig & DMR)

**Genomnormaliserad H3K4me1 CUT&Tag (`bigWig`):**

| Stadium / mått | `M_PERSIST` med | `M_TRANSIENT_GC` med | `M_TRANSIENT_ALL` med | `RANDOM_GC` med | `p` (`P` vs `TG`) |
|---|---:|---:|---:|---:|---:|
| `P1SC` | 2,541 | 6,930 | 5,247 | 0,579 | `2,00e-45` |
| `P8SC` | 5,654 | 6,143 | 4,839 | 0,572 | `7,65e-04` |
| **`P21SC`** | **7,659** | 3,780 | 2,859 | 0,298 | **`5,28e-07`** |
| `P1HC` | 0,748 | 1,328 | 0,832 | 0,155 | `4,25e-08` |
| **`log2(P21SC / P1SC)`** | **`+1,0262`** | **−0,6423** | −0,7137 | −0,6833 | **`3,19e-52`** (95 %-CI diff `[+1,447; +1,906]`) |
| `log2(P8SC / P1SC)` | **+0,6209** | −0,1689 | — | — | `9,97e-41` |

**Överlapp med Nguyen et al. DMR (`GSE224563_dmr`):**

| DMR-mängd | `M_PERSIST` (n=591) | `M_TRANSIENT_GC` (n=590) | `RANDOM_GC` (n=591) | `OR` vs `TG` (`p`) | `OR` vs `RANDOM_GC` (`p`) |
|---|---:|---:|---:|---|---|
| **`DMR_de_novo_SC-specific`** | **1,18 % (7)** | 0,34 % (2) | 0,17 % (1) | **3,52** (`8,94e-02`) | **7,07** (`3,47e-02`) |
| `DMR_de_novo_HC-specific` | 0,34 % (2) | 0,00 % (0) | 0,68 % (4) | `inf` (`2,50e-01`) | 0,50 (`8,91e-01`) |
| `DMR_de_novo_common` | 2,03 % (12) | 1,69 % (10) | 1,02 % (6) | 1,20 (`4,17e-01`) | 2,02 (`1,17e-01`) |
| `DMR_pre-established` | 0,17 % (1) | 0,51 % (3) | 0,00 % (0) | 0,33 (`9,38e-01`) | `inf` (`5,00e-01`) |

**Tolkning av `B2_NGUYEN_RETENTION` (FAIL):** Den kontinuerliga `bigWig`-valideringen i en helt oberoende studie replikerar `M_PERSIST` starkt (`P1SC 2,54 → P8SC 5,65 → P21SC 7,66`, `log2(P21SC/P1SC) = +1,026` mot `−0,642`, `p = 3,19e-52`), vilket bekräftar att `M_PERSIST` inte är en GSE150010-artefakt. Däremot faller DMR-delkriteriet (`p = 0,0894 > 0,01` vid `7` mot `2` träffar), varför `B2_NGUYEN_RETENTION` står kvar som **FAIL** enligt förregistreringen.

---

### 2.4 Närmaste gener (`M_PERSIST` vs `M_TRANSIENT_GC`)

- **`M_PERSIST`** (`591` fönster, `539` unika närmaste gener): medianavstånd från fönstrets mittpunkt till närmaste RefSeq-TSS **`23 028 bp`** (`tss_mid_dist`, IQR `9 576 – 53 564 bp`; kantavstånd `tss_edge_dist` median `22 528 bp`). Vanligaste gener: `Cldn14` (4), `Il1b` (4), `Sipa1l1` (3), `Kalrn` (3), `Mxi1` (3), `Rell1` (3), `Gm19345` (3), `Mtus1` (3), följt av bl.a. `Erbb2` (2), `Ebf1` (2), `Btg1` (2), `Enah` (2), `Adcy10` (2). (`Cldn14` kodar ett tight-junction-protein i Cortis organs stödjeceller och `Erbb2` är en klassisk stödjecellsreceptor.)
- **`M_TRANSIENT_GC`** (`590` fönster, `398` unika gener): medianavstånd till mittpunkt **`49 848 bp`** (`tss_mid_dist`, IQR `17 787 – 114 704 bp`; `tss_edge_dist` median `49 348 bp`), toppgener `Tram2` (9), `Kcnq5` (8), `Rp1` (7), `Xkr4` (6), `Sox17` (5), `St18` (5), `Myo1b` (5), `Col9a1` (5), `Prex2` (5), `Eya1` (5).
- **`M_TRANSIENT_ALL`** (`10 703` fönster, `4 795` unika gener): medianavstånd till mittpunkt **`62 463 bp`** (`tss_mid_dist`; `tss_edge_dist` median `61 963 bp`), toppgener `Tenm3` (19), `Robo2` (16), `Map3k7` (16), `Nrxn1` (15), `Ptprd` (15), `Jag1` (14).

---

## Beslutslogg

1. **Git-ordning och noll läckage följdes strikt:** `docs/ap3_v3_audit_prereg.md` committades i `4114308` före kod/tester (`0076465`), följt av en engångs-buggfix för saknad `gc_core`-kolumn i slumpkontrollens DataFrame (`4952ee4`) före den skarpa körningen (`2026-12-02T01:27:35+00:00`). Inga kriterier eller trösklar ändrades efter körning.
2. **Konsekvens för AP3-generering:**
   - **SOX2-taket D9a (`0,80 × max`) måste kompletteras med sub-threshold-kontroll ned till `0,65 × max`** (eller direkt mätning av `dSOX_65`), eftersom optimeraren annars smugglar in degenererade `[0,65, 0,80)`-SOX2-säten som står för **`78 %`** av kvarvarande `A1`.
   - **AP3 v3:s kandidater kan inte antas vara aktiva i mogna kokleära stödjeceller (`P21cSC`)**: `100 %` av våtlabbskandidaterna har `P21cSC < P21uSC`, men dessutom underpredikterar det nuvarande `SmallCNN`-oraklet `P21cSC` även på genuina `M_PERSIST`-enhancers (`0,120` vs `0,378` för `K_slump_300`). En ny modell/träning eller förbättrad representation för `P21cSC` behövs innan `P21cSC`-selektiv design kan drivas.
   - **Biologisk ledtråd för mogen kokleär stödjecellsdesign:** Naturliga `M_PERSIST`-enhancers (`591` fönster på `train`, bekräftade genom ökande `H3K4me1` P1→P8→P21 i Nguyen et al. `p = 3,19e-52`) har **lägre** SOX2-täthet än transienta neonatalelement och är i stället kraftigt anrikade på **`AGGTCA`** (nukleära receptorer, `OR = 2,39`) och **AP-1 (`GACTCA`/`AGTCAC`)**.
