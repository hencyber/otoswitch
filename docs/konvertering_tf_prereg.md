# Förregistrering: transkriptionsfaktorer under stödje- till hårcellskonvertering i GSE310785

Skriven 2026-12-03, **före** all beräkning på scRNA-seq-uttrycksmatrisen i `GSE310785`.
Genombygge: **`mm10`**. `contains_alphagenome_output: false`.
`chr6`/`chr18` berörs inte (ingen orakel- eller testmängdsbudget förbrukas).

---

## 1. Syfte och förbehåll

Detta steg analyserar den parade **scRNA-seq-modaliteten** (`feature_types == "Gene Expression"`) i
10x Multiome-datasetet `GSE310785` över exakt de `3 566` författarannoterade cellerna i
`data/raw/gEAR_notch/annoterad_delmangd.h5ad`. Frågan är konkret:

> Vilka transkriptionsfaktorer (TF:er) slås på (transient respektive permanent) eller stängs av
> när en CompE-behandlad stödjecell går in i konvertering (`tDC_CompE`), särskilt bland
> projektets `35` JASPAR CORE-motivposter (`8` i `data/motifs/` + `27` i `data/motifs_mogen/`)?

### Obligatoriska förbehåll (gäller oavsett utfall)

1. **Neonatala explantat, inte vuxen vävnad.** `GSE310785` består av **P0-kokleaexplantat**
   behandlade med Notch-hämmaren CompE eller vehikel (DMSO). Ingenting i denna analys visar hur
   mogna (P21+) stödjeceller reagerar. Frånvaro av förändring hos en mognadsfaktor kan helt
   enkelt bero på att faktorn inte uttrycks ännu vid P0.
2. **Litet stickprov i övergångspopulationen.** `tDC_CompE` omfattar **`n = 139` celler**
   (`CompE_rep1`: `57`, `CompE_rep2`: `82`). Statistisk styrka för svaga eller glesuttryckta
   TF:er är begränsad; negativa resultat ska alltid läsas tillsammans med detektionsandel (`pct`)
   och replikatstorlek.
3. **Genombygge `mm10`.** Samtliga fyra `.h5`-filer kontrolleras programmatiskt mot
   `genome == "mm10"`.
4. **`tDC_DMSO` (`n = 5`) utesluts från statistiska tester.** De fem cellerna i `DMSO_rep1`
   ingår i kontrollen av 100 % streckkodsmappning över alla `3 566` celler men är för få för
   statistiska jämförelser (samma regel som `T2` i `docs/notch_subpop_prereg.md`).
5. **Ett negativt utfall är ett giltigt fynd (projektregel 1).** Inga trösklar flyttas efter
   beräkning.

---

## 2. Indata, streckkodsmappning och normalisering

### Cellpopulationer (verifierade ur `annoterad_delmangd.h5ad` metadata)

Rollmappningen följer `scripts/notch_p1p2.py` exakt (`DC`/`PC`/`IPhC/BC` → `SC`;
`IHC`/`OHC` → `HC`; `rDC` → `tDC`), kombinerat med `treatment`:

| Population | `CompE_rep1` | `CompE_rep2` | `DMSO_rep1` | `DMSO_rep2` | Totalt | Användning |
|---|---:|---:|---:|---:|---:|---|
| `SC_DMSO` | 0 | 0 | 686 | 195 | 881 | Läkemedelskontroll |
| `SC_CompE` | 729 | 903 | 0 | 0 | 1 632 | Primär referens + läkemedelskontroll |
| `tDC_CompE` | 57 | 82 | 0 | 0 | 139 | Konverterande målpopulation |
| `HC_CompE` | 226 | 445 | 0 | 0 | 671 | Transiens-/hårcellsreferens |
| `HC_DMSO` | 0 | 0 | 211 | 27 | 238 | Deskriptiv referens |
| `tDC_DMSO` | 0 | 0 | 5 | 0 | 5 | Endast streckkodskontroll (ej testad) |
| **Totalt** | **1 012** | **1 430** | **902** | **222** | **3 566** | **100 % träff krävs** |

### Streckkodsmappning

- `obs_names` i `annoterad_delmangd.h5ad` delas vid sista `_` i ren streckkod + suffix.
- Korstabellen mellan `orig.ident` och suffix måste vara strikt 1-till-1 (assertion).
- Samtliga `3 566` streckkoder måste återfinnas i respektive `.h5`-fil i `data/raw/GSE310785/`
  (assertion på **100 % träff**, noll bortfall tillåts).
- Endast rader med `feature_types == "Gene Expression"` (`32 285` gener, identisk genlista och
  ordning över alla fyra `.h5`-filer, `genome == "mm10"`) extraheras. `var_names_make_unique()`
  tillämpas (ingen av de `33` projekt-TF-generna har dubbletter).

### Normalisering

Per cell på hela `Gene Expression`-modaliteten (`32 285` gener) före allt genurval:

1. Total-count-normalisering till `10 000` (CP10k, motsvarande `scanpy.pp.normalize_total(..., target_sum=1e4)`).
2. Naturlig logaritmering `log1p(x)` (motsvarande `scanpy.pp.log1p`).

Normalisering sker på samtliga `32 285` gener så att skalan aldrig påverkas av vilka gener som
studeras.

---

## 3. Projektets 35 JASPAR CORE-faktorer och dimerparsning

De två motivindexen ger `8 + 27 = 35` motivposter:

- **`data/motifs/index.json` (8 poster):** `ATOH1`, `POU4F3`, `GFI1`, `SOX2`, `HES1`, `HEY1`,
  `IKZF2`, `TBX2`.
- **`data/motifs_mogen/index.json` (27 poster):**
  - Nukleära receptorer (13): `THRB`, `THRA`, `RORA`, `RORB`, `ESRRB`, `ESRRA`, `NR2F1`,
    `NR2F2`, `RXRA`, `RARA`, `RARB`, `NR1D1`, `NR4A1`.
  - AP-1 / bZIP (6): `FOS::JUN`, `FOSL2::JUNB`, `JUNB`, `FOS`, `ATF3`, `BACH2`.
  - Mogen SC / Ref (8): `RFX1`, `RFX3`, `NFIB`, `NFIX`, `SOX9`, `PROX1`, `SOX2`, `GFI1`.

Regler för koppling till musgener:

1. Dimerer med `::` delas i sina delgener (`FOS::JUN` → `Fos`, `Jun`; `FOSL2::JUNB` → `Fosl2`,
   `Junb`).
2. Varje delnamn mappas till musgensymbol via standard-kapitalisering (`part.capitalize()`).
3. `SOX2` och `GFI1` förekommer i båda indexen; `FOS` och `JUNB` förekommer både som monomerer
   och i dimerer. Totalt ger de `35` motivposterna **`33` unika musgener**, varav samtliga `33`
   har verifierats finnas exakt och unikt i `GSE310785` `Gene Expression` (utan att inspektera
   uttrycksvärden).
4. Utöver de `33` projekt-TF-generna görs en **ovinklad genomvid analys** över samtliga gener
   som uttrycks i `≥ 1 %` av cellerna i minst en av de två jämförda grupperna, med rapportering
   av **topp 30** upp, **topp 30** ned samt **topp 30** transienta (`TF_UNIK`-liknande) gener.

---

## 4. Statistiska kontraster, replikatkrav och permutation

### Tre kontraster

| Kontrast | Jämförelse | Biologisk fråga |
|---|---|---|
| **Konvertering (primär)** | `tDC_CompE` vs `SC_CompE` | Vilka gener slås på eller av i celler som faktiskt konverterar under CompE? |
| **Transiens / hårcell** | `tDC_CompE` vs `HC_CompE` | Vilka gener har en transient topp i `tDC_CompE` jämfört med färdiga hårceller? |
| **Läkemedelskontroll** | `SC_CompE` vs `SC_DMSO` | Vilka gener ändras redan av CompE i icke-konverterande stödjeceller? |

### Test och effektstorlek

- **Hypotestest:** Tvåsidigt Wilcoxon rank-sum-test (Mann–Whitney U) per gen på `log1p(CP10k)`.
- **Multipeltestning:** Benjamini–Hochberg (BH-FDR). Beräknas separat för (a) de `33` unika
  projekt-TF-generna (`fdr_panel`) och (b) samtliga genomvida testade gener (`fdr_genom`).
  Klassificering av projekt-TF:erna använder `fdr_panel < 0,05`; ovinklad topp-30 använder
  `fdr_genom < 0,05`.
- **Effektstorlek:**
  - `log2FC = log2((mean_CP10k_A + eps) / (mean_CP10k_B + eps))` med fast pseudocount
    `eps = 0,01` (CP10k-enhet).
  - `delta_log1p = mean(log1p_A) - mean(log1p_B)` som kompletterande mått.
  - `pct_A`, `pct_B`: andel celler (`%`) med uttryck `> 0`.

### Replikatkonsistens

För `tDC_CompE` vs `SC_CompE` och `tDC_CompE` vs `HC_CompE` beräknas `log2FC` separat inom
`CompE_rep1` och `CompE_rep2`. En förändring räknas som **replikatkonsistent** endast om
`log2FC` har **strikt samma tecken** i båda replikaten (`> 0` i båda för upp, `< 0` i båda för
ned).

### Celletikettpermutation (`N = 500`, negativ kontroll)

Inom varje `CompE`-replikat (`CompE_rep1` och `CompE_rep2` var för sig, för att bevara
replikatstruktur och gruppstorlekar) permuteras celletiketterna mellan `tDC_CompE` och
`SC_CompE` **`N = 500` gånger** (fast frö `RANDOM_SEED = 20261122`). För varje permutation
beräknas exakt samma tvåsidiga rank-sum-test, BH-FDR över de `33` projekt-TF-generna och
replikatkonsistens. Detta ger:

1. Empiriskt permutations-p-värde per projekt-TF: `p_perm = (1 + antal(|z_perm| >= |z_obs|)) / (N + 1)`.
2. Nollfördelning för antalet falskt signifikanta projekt-TF:er per permutation (medel, median,
   99:e percentil).

---

## 5. Klassificering av varje TF

Varje av de `33` projekt-TF-generna tilldelas exakt en klass baserat på `fdr_panel < 0,05` och
replikatkonsistens:

| Klass | Definition |
|---|---|
| **`TF_UNIK`** | Signifikant högre i `tDC_CompE` än i **både** `SC_CompE` (`fdr_panel < 0,05`, `log2FC > 0`, replikatkonsistent) **och** `HC_CompE` (`fdr_panel < 0,05`, `log2FC > 0`, replikatkonsistent). |
| **`TF_TILL_HC`** | Signifikant högre i `tDC_CompE` än i `SC_CompE` (`fdr_panel < 0,05`, `log2FC > 0`, replikatkonsistent), men **inte** signifikant högre än i `HC_CompE` (stannar kvar eller fortsätter upp i hårceller). |
| **`TF_STANG`** | Signifikant lägre i `tDC_CompE` än i `SC_CompE` (`fdr_panel < 0,05`, `log2FC < 0`, replikatkonsistent). |
| **`OFORANDRAD`** | Uppfyller inget av ovanstående kriterier. |

Utöver klassen rapporteras läkemedelskontrollen `SC_CompE` vs `SC_DMSO` (`fdr_panel`, `log2FC`)
för varje TF, samt en tydlig flagga (`compe_specifik_forandring`) som anger om förändringen i
`tDC_CompE` vs `SC_CompE` inte bara speglar en lika stark eller starkare generell CompE-effekt i
samma riktning i `SC_CompE` vs `SC_DMSO`.

---

## 6. Förregistrerade kriterier (`T1–T4`)

Samtliga kriterier följer projektregel 13 med biologisk motivering och konkret
misslyckandescenario.

### `T1_KANONISK_SANITY` — Fångar pipelinen känd konverteringsbiologi utan permutationsinflation?

- **Krav:**
  1. Både `Atoh1` och `Pou4f3` är signifikant uppreglerade i `tDC_CompE` vs `SC_CompE`
     (`fdr_panel < 0,05`, `log2FC > 0`, replikatkonsistent) och klassificeras som `TF_UNIK`
     eller `TF_TILL_HC`.
  2. Minst en av Notch-effektorerna `Hes1` eller `Hey1` är signifikant nedreglerad i
     läkemedelskontrollen `SC_CompE` vs `SC_DMSO` (`fdr_panel < 0,05`, `log2FC < 0`).
  3. Celletikettpermutationen (`N = 500`) ger i medeltal `< 1,0` falskt signifikant projekt-TF
     och observerat antal signifikanta projekt-TF:er i `tDC_CompE` vs `SC_CompE` överstiger
     permutationsfördelningens 99:e percentil (`p_perm_antal < 0,01`).
- **Biologisk motivering och definitionsnotering (regel 13):** `Atoh1` och `Pou4f3` är
  hårcellsprogrammets drivande faktorer (och delvis del av hur författarna identifierat
  övergångscellerna `rDC`), medan CompE per mekanism hämmar Notch-målgener (`Hes1`/`Hey1`).
  `T1` är därför en nödvändig teknisk och biologisk rimlighetskontroll — inte en ny upptäckt.
- > *Detta kriterium misslyckas om* streckkodsmappningen mellan `annoterad_delmangd.h5ad` och
  > `GSE310785` är förskjuten, normaliseringen förvanskar signalen, eller om permutationsnollan
  > producerar lika många signifikanta TF:er som de riktiga celletiketterna. Om `T1` faller
  > stoppas all biologisk tolkning av `T2–T4`.

### `T2_REPLIKAT` — Är konverteringsprofilen reproducerbar mellan `CompE_rep1` och `CompE_rep2`?

- **Krav:**
  1. Spearman-korrelationen mellan `log2FC(tDC_CompE / SC_CompE)` i `CompE_rep1` (`n = 57` vs
     `729`) och `CompE_rep2` (`n = 82` vs `903`) över de `33` projekt-TF-generna är `ρ > 0,50`
     (`p < 0,01`).
  2. Över samtliga genomvida signifikanta gener i `tDC_CompE` vs `SC_CompE` (`fdr_genom < 0,05`
     i poolad analys) är Spearman `ρ > 0,60` och minst `80 %` av generna har samma tecken i båda
     replikaten.
- **Biologisk motivering:** Med `57` respektive `82` övergångsceller per replikat kan en
  dissektions- eller batchskillnad lätt skapa falska träffar i en poolad analys. Replikatkravet
  säkerställer att TF-rankingen återspeglar ett reproducerbart celltillstånd.
- > *Detta kriterium misslyckas om* konverteringssignalen i `tDC_CompE` drivs av ett enda
  > replikat eller drunknar i teknisk variation mellan `CompE_rep1` och `CompE_rep2`. Då får
  > enskilda TF-klassificeringar inte användas för motivdesign.

### `T3_TRANSIENT_TF` — Har någon av projektets 33 TF-gener en verkligt transient topp (`TF_UNIK`)?

- **Krav:** Minst **1** av de `33` projekt-TF-generna klassificeras som `TF_UNIK` (signifikant
  högre i `tDC_CompE` än både `SC_CompE` och `HC_CompE`, `fdr_panel < 0,05` och
  replikatkonsistent i båda kontrasterna) **och** har `p_perm < 0,01` i celletikettpermutationen.
- **Biologisk motivering:** En självavstängande enhancer kan utnyttja antingen en transient
  konverteringsaktivator (`TF_UNIK`) eller en kombination av SC-aktivator och HC-repressor
  (`Gfi1`). `T3` prövar om projektets nuvarande 35-motivpanel över huvud taget innehåller en
  transient konverteringsfaktor. Ett negativt utfall är informativt och pekar mot att antingen
  förlita sig på SC-aktivator + `Gfi1`-repression eller söka nya transienta TF:er i den
  ovinklade topp-30-listan.
- > *Detta kriterium misslyckas om* samtliga aktiverade projekt-TF:er ligger lika högt eller
  > högre i `HC_CompE` (så att de hamnar i `TF_TILL_HC`), eller om ingen projekt-TF når en
  > replikatkonsistent signifikant topp i `tDC_CompE`.

### `T4_MOGNA_FAKTORER` — Förändras de mogna SC-faktorerna (`data/motifs_mogen/`) under konvertering?

- **Krav:** Bland de `25` unika delgenerna i `data/motifs_mogen/` exklusive referenserna `Sox2`
  och `Gfi1` (`Thrb`, `Thra`, `Rora`, `Rorb`, `Esrrb`, `Esrra`, `Nr2f1`, `Nr2f2`, `Rxra`,
  `Rara`, `Rarb`, `Nr1d1`, `Nr4a1`, `Fos`, `Jun`, `Fosl2`, `Junb`, `Atf3`, `Bach2`, `Rfx1`,
  `Rfx3`, `Nfib`, `Nfix`, `Sox9`, `Prox1`):
  1. Minst **3** gener har en replikatkonsistent signifikant förändring i `tDC_CompE` vs
     `SC_CompE` (`fdr_panel < 0,05`, `p_perm < 0,01`, valfri riktning: `TF_UNIK`, `TF_TILL_HC`
     eller `TF_STANG`).
  2. Minst **1** av dessa förändringar är konverteringsspecifik (inte enbart förklarad av en
     signifikant läkemedelseffekt i samma riktning med `|log2FC_CompE_vs_DMSO| >= |log2FC_tDC_vs_SC|`).
- **Biologisk motivering:** Dessa `25` faktorer valdes som kandidater för mogna stödjeceller.
  Vid P0 kan vissa redan vara aktiva stödjecellsregulatorer (t.ex. `Sox9`, `Prox1`, `Nr2f1`,
  AP-1) och stängas av eller slås på under ödesbytet, medan sena mognadsfaktorer kan ligga nära
  noll. Båda riktningarna tillåts därför, och utgångsnivån (`pct` i `SC_DMSO` och `SC_CompE`)
  rapporteras alltid bredvid utfallet.
- > *Detta kriterium misslyckas om* de `25` mognadsfaktorerna antingen inte uttrycks nämnvärt i
  > P0-explantat eller inte skiljer sig specifikt mellan konverterande (`tDC_CompE`) och
  > icke-konverterande (`SC_CompE`) stödjeceller.

---

## 7. Vad som inte får påstås oavsett utfall

- Inget om **vuxna** (P21+) stödjeceller baserat på `GSE310785`.
- Inget om kromatintillgänglighet eller faktisk TF-bindning: denna analys mäter enbart
  **mRNA-uttryck** (transkriptom), inte ChIP-seq eller fotavtryck.
- Inga nya AP3-kandidater genereras här (projektregel 1).
