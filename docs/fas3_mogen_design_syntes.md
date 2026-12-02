# Fas 3-syntes: TF-triangulering, 300 bp replikatrent orakel och Stage-Gate-stopp inför AP3 v4

**Datum:** 2026-12-02  
**Gren:** `develop` (efter merge av `swarm/tf-mogen` [`aee66b5`] och `swarm/orakel-300` [`4bb48c2`])  
**Genombygge:** `mm10` (`contains_alphagenome_output: false` i samtliga rapporter)  
**Sammanfattande status:** Båda Våg 1-spåren ger ett stort metodologiskt och biologiskt lyft — TF-trianguleringen identifierar fyra specifika `AGGTCA`/TRE-faktorer (`ATF3`, `RORB`, `NR2F2`, `ESRRA`, samt gränsfallet `RORA`) med både 300 bp PWM-anrikning och P7-stödjecellsuttryck, och `300 bp`-ensemblesprånget dubblar i praktiken `K_HC` (`+0,4500`) och `K_UTR` (`+0,4755`) samt vänder slumpkollapsen till en `3,11×` medianfördel över `K_slump_300`. Trots detta faller båda de förregistrerade stage-gatesen (`MOGEN_TF_TRIANGULERING = FAIL` pga `P21SC_CUTAC` replikat-QC `r = 0,4167` och `TF2_PROMOTOR`-regeln; `orakel-300` **`NO-GO`** pga `O1` `Arm B_300` `n = 263` samt `O3` `vs_K_slump_300` `AUROC = 0,7474 < 0,85` och `vs_BRAIN_open` `AUROC = 0,6343 < 0,70`). Enligt **Regel 1** startas **ingen** `ap3-v4`-generator på ett `NO-GO`-orakel.

---

## 1. TF-triangulering i `M_PERSIST` (`train`, `GSE137299` & `data/motifs_mogen/`)

**Källor:** [`docs/tf_mogen_prereg.md`](tf_mogen_prereg.md) (`9e2086b`), [`docs/tf_mogen_resultat.md`](tf_mogen_resultat.md) (`aee66b5`), [`results/tf_mogen_20261202-143529.json`](../results/tf_mogen_20261202-143529.json).

För att avgöra vilka specifika TF-paraler/isoformer som motsvarar `AGGTCA`- och `GACTCA`-anrikningen i mogna kokleära `M_PERSIST`-enhancers (`n = 591` distala fönster på `train`, `0` fönster från `chr6`, `chr18`, `chr9`, `chr13`) hämtades 27 JASPAR CORE-matriser till `data/motifs_mogen/` och prövades i tre skikt: PWM-anrikning i 300 bp (`TF1_PWM`), promotoraktivitet i sorterade SC (`TF2_PROMOTOR`) och mRNA-uttryck i P7-SC i `GSE137299` (`TF3_UTTRYCK`, Kolla et al. 2020).

| Kriterium | Krav | Utfall | Status |
|---|---|---|---|
| `T0_TSS_QC` | Spearman `r ≥ 0,50` i 6 promotoranalyser + 4 ref-promotorer `>` genommedian | 5/6 analyser klarar (`0,8335–0,9731`), men `P21SC_CUTAC` ger **`r = 0,4167 < 0,50`** (`GSM7026038 = 2,45 MB`) | **FAIL** |
| `T0_SCRNA_QC` | `n_P7_SC ≥ 50` och SC/HC-kvoter `≥ 3,0×` vid P1 och P7 | P1: `n_SC = 883`, `n_HC = 875` (`12,6×` / `142,8×`); P7: `n_SC = 81`, `n_HC = 235` (`8,9×` / `249,2×`) | **PASS** |
| `MOGEN_TF_TRIANGULERING` | `≥ 1` NR/AP-1-faktor `VALIDERAD_MOGEN_AKTIVATOR` (3/3), `GFI1` ej validerad, båda QC `PASS` | `0` `VALIDERAD_MOGEN_AKTIVATOR` (4 `DELVIS` 2/3 klarar `TF1_PWM` + `TF3_UTTRYCK`), `GFI1` = `EJ_STODD`, `T0_TSS_QC` = `FAIL` | **FAIL** |

### De fyra främsta 2/3-kandidaterna (`TF1_PWM = 1` + `TF3_UTTRYCK = 1`) samt avfärdade faktorer

| TF (JASPAR) | Familj / Motiv | `TF1_PWM` `OR` `0,80` (`FDR`) / `0,70` (`FDR`) | `TF3_UTTRYCK` P7-SC `%` (`mean`, `log2FC` P1→P7) | `TF2_PROMOTOR` (`P21SC_H3K4me1` vs `P1HC`; `P6SC_K4me3`) |
|---|---|---|---|---|
| **`ATF3`** (`MA1988.2`, 7 bp) | AP-1 (`TGACTCA`) | **`3,58`** (`3,67e-06`) / **`2,12`** (`1,84e-04`) | **`37,0 %`** (`0,66`, `+0,41`, `SC/HC = 1,68`) | `0` (`5,53` vs `7,66`; `0,88`) |
| **`RORB`** (`MA1150.2`, 10 bp) | NR (`AATTAGGTCA`) | **`2,13`** (`1,88e-02`) / **`2,17`** (`5,67e-04`) | **`34,6 %`** (`0,33`, **`+2,00`**) | `0` (`5,46` vs `3,49`; `1,95`; föll på `CUTAC` `6,27 < 6,48`) |
| **`NR2F2`** (`MA1111.2`, 7 bp) | NR (`AAGGTCA`) | **`3,32`** (`2,69e-04`) / **`2,60`** (`1,55e-08`) | **`17,3 %`** (`0,13`, `0,00`) | `0` (`2,99` vs `4,97`; `2,18`) |
| **`ESRRA`** (`MA0592.4`, 9 bp) | NR (`TCAAGGTCA`) | **`4,30`** (`5,09e-03`) / **`2,46`** (`3,20e-02`) | **`6,2 %`** (`0,08`, `+0,29`, `19,6 %` HC) | `0` (`2,27` vs `10,03`) |
| `RORA` (`MA0072.2`, 11 bp) *(gränsfall)* | NR (`AGGTCA`) | `3,41` (`3,32e-02`) / `2,19` (`5,52e-02`; `1 000 bp`: `1,04e-03`) | **`87,7 %`** (`1,46`, `+0,87`, `SC/HC = 1,28`) | `0` (`1,59` vs `2,94`; `1,63`) |

- **Metodologisk lärdom om JASPAR-matriser:** `FOS::JUN` (`MA1126.2`) och `FOSL2::JUNB` (`MA1139.2`) kodar palindromisk CRE (`ATGACGTCAT`, `OR = 0,40–0,50`) snarare än TRE (`TGACTCA`, `ATF3_MA1988.2`, `OR = 3,58`), trots att `JUNB` (`81,5 %`), `JUN` (`84,0 %`) och `FOS` (`48,1 %`) uttrycks starkt i P7-SC. På samma sätt fångar korta halvsätesmatriser för `AGGTCA` (`RORB`, `NR2F2`, `ESRRA`, `RORA`) signalen medan `15–18 bp` DR-dimermatriser (`THRB`, `THRA`, `NR2F1`, `RARA`) ger `0–0,2 %` träffar.
- **Varför `TF2_PROMOTOR` fällde alla fyra:** Regeln `P21SC_H3K4me1 >= P1HC_H3K4me1` vid `± 2 kb` runt TSS fäller `23/27` TF-promotorer i `GSE224563`, inklusive kanoniska SC-markörer som `SOX2` (`4,57` vs `6,50`), `PROX1` (`2,77` vs `6,64`) och `SOX9` (`1,23` vs `5,58`), kombinerat med den undermåliga replikatreproducerbarheten i `P21SC_CUTAC` (`r = 0,4167`). Däremot visar `GSE137299` entydigt vilka faktorer som saknar stöd i P7-SC och kan avfärdas: `ESRRB` (`0,0 %`), `RFX1` (`0,0 %`), `RFX3` (`1,2 %`), `RARB` (`1,2 %`), `BACH2` (`1,2 %`), `RXRA` (`2,5 %`) och negativa kontrollen `GFI1` (`0,0 %` SC vs `60,0 %` HC), samt att `SOX2` (`OR = 0,65`, `FDR = 2,37e-02`) och `SOX9` (`OR = 0,49`, `FDR = 1,10e-03`) är signifikant **utarmade** i `M_PERSIST` vs `M_TRANSIENT_GC`.

---

## 2. 300 bp-ensemblesprånget (`orakel_300`) och varför `NO-GO` ändå står fast

**Källor:** [`docs/orakel_300_prereg.md`](orakel_300_prereg.md) (`b1a71a1`), [`docs/orakel_300_resultat.md`](orakel_300_resultat.md) (`4bb48c2`), [`results/orakel_300_eval_20261202-150245.json`](../results/orakel_300_eval_20261202-150245.json).

Genom att åtgärda Fas 2:s fyra rotorsaker — `300 bp` konsensusfönster utan `700 bp` flank (`data/processed/matrix_300_repro.parquet`, `249 537` fönster), replikatmaskning av enreplikatstoppar, `40 000` äkta stängda genomiska negativ + online dinukleotidblandning (`p = 0,15`), samt invers-prevalensbalanserad MSE + parvis kontrast-MSE i 3-frö-ensemblen `SmallCNN300` (`874 182` parametrar, RTX 4070) — erhölls följande prestanda på strikt undanhållna `chr6` och `chr18` (`N_boot = 2000`, `same_sign = True` över alla 3 frön):

| Kriterium / Diagnos | Tidigare `SmallCNN` (`1 000 bp`, Fas 2) | **`orakel_300` Ensemble (`300 bp`)** | Förregistrerat krav (`b1a71a1`) | Status |
|---|---|---|---|---|
| `T0_300_repro` (`P1SC/P1HC`, `n = 9 384`) | — *(1 kb `T2_strikt`: `+0,5449`)* | **`+0,6089`** (`T0_300_raw`: `+0,5208`) | *(diagnos)* | — |
| `O1` Arm A (`K_HC`, `n = 6 513`) | `+0,2182` | **`+0,4500`** (`Δnaiv = +0,1915`, alla 4 `> 0`) | `ρ ≥ 0,35` & `> 4` kontroller | **PASS** (del 1) |
| **`O1` Arm B_300** (`n = 263` av `20 000`) | `+0,1576` *(1 kb, `n = 3 690`)* | **`+0,2849`** (`Δnaiv = +0,0810 [−0,0798; +0,2470]`) | `Δnaiv, Δneonatal > 0` (`CI_lo > 0`) | **FAIL** (del 2) |
| **`O2_K_UTR`** (`P21cSC/P21uSC`, `n = 6 555`) | `+0,2141` | **`+0,4755`** (alla 4 kontroller `> 0`) | `ρ ≥ 0,25` & `> 4` kontroller | **PASS** |
| **`O4_EXT_MOGNAD`** (`GSE224563`, `n = 9 722`) | `+0,1766` (`+0,0155` `>` neonatal) | **`+0,1733`** (**`+0,2516`** `>` neonatal) | `ρ ≥ 0,15` & `> naiv, GC, neonatal` | **PASS** |
| `O3.1a` `vs_K_slump_300` (`n = 46` vs `230`) | — *(kollaps)* | **`0,7474`** `[0,6822; 0,8107]` | `AUROC ≥ 0,85` | **FAIL** |
| `O3.1b` Mediankvot `vs_K_slump_300` | `0,120 / 0,378` (`0,32×`) | **`3,1068×`** (`3,11×`, `0,4447` vs `0,1432`) | `> 2,0×` | **PASS** |
| `O3.2` `vs_K_blandad_300` (`n = 230`) | — | **`0,8250`** `[0,7554; 0,8831]` | `AUROC ≥ 0,80` | **PASS** |
| `O3.3` `vs_M_TRANSIENT_TEST` (`n = 44`) | — | **`0,7347`** `[0,6294; 0,8384]` | `AUROC ≥ 0,65` & `CI_lo > 0,55` | **PASS** |
| `O3.4` `vs_BRAIN_open` (`n = 3 769`) | — | **`0,6343`** `[0,5442; 0,7232]` | `AUROC ≥ 0,70` | **FAIL** |

### Varför `NO-GO`-utfallet ändå står fast (Regel 1 och Regel 4)

1. **Ingen `ap3-v4`-generator körd:** Trots det stora lyftet på `K_HC` (`+0,4500`), `K_UTR` (`+0,4755`), `O4` (`+0,2516` över neonatal) och vändningen mot slump- och dinukleotidblandat DNA (`3,11×` mediankvot, `AUROC = 0,8250`) föll två av fyra förregistrerade gate-kriterier (`O1` och `O3`). Att lätta på trösklarna i efterhand vore brott mot **Regel 4**, och att starta designgenerering ovanpå ett `NO-GO`-orakel vore brott mot **Regel 1**.
2. **Vad de två felen konkret betyder för eventuell AP3-design:**
   - Att `vs_K_slump_300` stannar på `AUROC = 0,7474 < 0,85` innebär att även om *medianen* av `M_PERSIST_TEST` ligger `3,11×` över `K_slump_300`, har fördelningen fortfarande en överlappande svans där stängda GC-matchade bakgrundsregioner kan få konkurrenskraftiga `P21cSC`-poäng — en farlig felmodell för en sekvensoptimerare.
   - Att `vs_BRAIN_open` stannar på `AUROC = 0,6343 < 0,70` speglar samma strukturella svårighet som upptäcktes redan i Fas 1 (`docs/decisions.md` 2026-11-25): en regressionsmodell tränad på bred aktivitet kan inte ensam garantera CNS-tystnad (`Regel 11`: noll aktivitet i CNS) via enkel kanalkvot på 300 bp-nivå.
   - Att `O1` `Arm B_300` bara fick `n = 263` reproducerbara träffar bland `20 000` slumpade 300 bp-fönster (mot `n = 1 738` i `Arm B_300_raw`, där `Δnaiv = +0,1403` `[+0,0700; +0,2065]` klart utesluter noll) visar dessutom att en slumpregionsarm i 300 bp med strikt tvåreplikatfilter kräver större bakgrundssampling än `20 000` fönster för att ha tillräcklig statistisk styrka.

---

## 3. Nästa vetenskapligt korrekta steg

1. **Primär biologisk prövning i våtlabb ([`docs/experiment_som_saknas.md`](experiment_som_saknas.md)):** Inget beräkningsmässigt orakel kan lösa att det saknas publika `H3K27ac`-data (och reproducerbar ATAC-täckning som `bigWig`/BAM) i sorterade kokleära stödjeceller vid P1, P6 och P21. Det experimentet (`K0–K4` i `src/otoswitch/criteria.py`) är fortfarande projektets avgörande förutsättning för hela klass 2-premissen.
2. **Om `orakel_300` ska drivas vidare mot `GO` för eventuell mogen 300 bp-screening (kräver ny förregistrering):**
   - **Dedikerad 300 bp hjärnexklusivitetsklassificerare:** I Fas 1 löstes CNS-screeningproblemet (där regressionsmodellen föll i `C3`) först när exklusivitet modellerades med en separat binär klassificerare (`AUROC = 0,8614` på 1 kb, `0,7827` på 300 bp-kärnor med GC-kontroll). Samma separata arkitektur på `300 bp` mellan koklea-exklusiva och hjärnaktiva/promiskuosa toppar är den direkta vägen att lyfta `vs_BRAIN_open` över `0,70`.
   - **Starkare diskriminering mot stängt GC-matchat DNA (`O3.1 ≥ 0,85`):** Öka andelen eller kontrastvikten för GC-matchade och CpG-matchade stängda genomiska negativ i träning/hård-negativ-mining på `train` så att svansöverlappet mot `K_slump_300` försvinner utan att skada `O2`/`O4`.
   - **Tillräckligt stor slumpad `Arm B_300`-pool:** Förregistrera antalet slumpade 300 bp-fönster efter minsta reproducerbara `n` (t.ex. sampla tills `n ≥ 1 000` reproducerbara öppna fönster uppnåtts på `chr6`/`chr18`) så att `Arm B_300` inte faller på ren urvalspower.
   - **Biologisk motivstyrning för mogna SC-enhancers:** Vid eventuell framtida generator skall motivstyrningen utgå från de i `tf-mogen` och `ap3_v3_audit` belagda mogna signalerna (**`ATF3_MA1988.2` TRE `TGACTCA`** samt **`AGGTCA`-halvsäten: `RORB_MA1150.2`, `NR2F2_MA1111.2`, `RORA_MA0072.2`**, med sub-threshold-säkrat `SOX2`-tak ned till `0,65 × max`), inte från `FOS::JUN` CRE-dimerer eller oprövad `P21SC_CUTAC`-promotorfiltrering.
