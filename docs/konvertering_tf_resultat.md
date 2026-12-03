# Resultat: transkriptionsfaktorer under stödje- till hårcellskonvertering i GSE310785 (scRNA-seq)

- **Förregistrering:** [docs/konvertering_tf_prereg.md](docs/konvertering_tf_prereg.md) (commit `0a24bec`)
- **Analyskod:** [scripts/konvertering_tf.py](scripts/konvertering_tf.py) (commit `4ff40b0`)
- **Råresultat (JSON):** [results/konvertering_tf_20261203-172329.json](results/konvertering_tf_20261203-172329.json)
- **Körning (UTC):** `2026-12-03T16:23:29+00:00`
- **Genombygge:** `mm10` (verifierat mot samtliga fyra `.h5`-filer)
- **`contains_alphagenome_output`:** `false`

> **Förbehåll (fastlagda före beräkning):** Datasetet `GSE310785` består av **neonatala
> P0-kokleaexplantat**, inte vuxna stödjeceller. `tDC_CompE` omfattar **`n = 139` celler**
> (`CompE_rep1`: `57`, `CompE_rep2`: `82`). Analysen mäter enbart **mRNA-uttryck** (scRNA-seq),
> inte kromatintillgänglighet eller TF-bindning.

---

## 1. Sammanfattning och utfall för förregistrerade kriterier (`T1–T4`)

Samtliga `3 566` författarannoterade celler i `gEAR_notch/annoterad_delmangd.h5ad` mappades med
**100,0 % streckkodsträff** till `Gene Expression`-modaliteten (`32 285` gener, `mm10`) i de
fyra 10x Multiome-filerna (`SC_DMSO = 881`, `SC_CompE = 1 632`, `tDC_CompE = 139`,
`HC_CompE = 671`, `HC_DMSO = 238`, `tDC_DMSO = 5` ej testad).

| Kriterium | Utfall | Nyckeltal |
|---|---|---|
| **`T1_KANONISK_SANITY`** | **PASS** | `Pou4f3` (`+3,96`, `FDR 7,03e-59`) och `Atoh1` (`+2,72`, `FDR 1,49e-30`) i `TF_TILL_HC`; `Hes1` (`-3,36`, `FDR 1,50e-101`) & `Hey1` (`-2,36`, `FDR 2,06e-90`) ned i `SC_CompE vs SC_DMSO`; permutation (`N = 500`): `0,064` falskt signifikanta i snitt (p99 `1,0`, max `2`) mot `18` observerade (`p_perm_antal = 0,0020`). |
| **`T2_REPLIKAT`** | **PASS** | `CompE_rep1` vs `CompE_rep2`: projekt-TF (`n = 33`) Spearman `ρ = 0,7483` (`p = 5,53e-07`); genomvidt signifikanta gener (`n = 1 547`) Spearman `ρ = 0,8817` (`p ≈ 0`), `97,22 %` teckenkonsistens. |
| **`T3_TRANSIENT_TF`** | **PASS** | `2` projekt-TF:er godkända (`TF_UNIK` + `p_perm < 0,01`): **`Nfib`** (`+0,53` mot SC, `+2,36` mot HC, konverteringsspecifik) och **`Nr2f2`** (`+0,44` mot SC, `+0,77` mot HC, men starkare generell CompE-effekt `+0,72`). (`Esrrb` också `TF_UNIK` men `p_perm = 0,0259` och endast `2,2 %` celler.) |
| **`T4_MOGNA_FAKTORER`** | **PASS** | `12` av `25` mognadskandidater signifikanta med `p_perm < 0,01`, varav `10` konverteringsspecifika (`Thra`, `Rora`, `Rorb`, `Nr4a1`, `Jun`, `Junb`, `Atf3`, `Bach2`, `Nfib`, `Sox9`). |

### Huvudfynd i klartext

1. **Hårcellsprogrammets drivare stiger monotont (`TF_TILL_HC`), inte transient:** `Pou4f3`
   (`+3,96`), `Atoh1` (`+2,72`), `Gfi1` (`+2,14`) och bZIP-repressorn `Bach2` (`+1,35`) slås
   på i `tDC_CompE` och ligger lika högt eller högre i `HC_CompE`. Särskilt `Gfi1` visar en
   tydlig fördröjning (`1,2 %` i `SC_CompE` → `7,2 %` i `tDC_CompE` → `41,3 %` i `HC_CompE`,
   `tDC/HC = -2,20`), vilket stämmer väl med OtoSwitch-logiken för sen avstängning i mogna HC.
2. **Stödjecells- och mognads-TF:er stängs av aktivt i `tDC_CompE` (`TF_STANG`):** Elva av 33
   projekt-TF:er sjunker signifikant och replikatkonsistent i `tDC_CompE` jämfört med
   `SC_CompE`: nukleära receptorer (`Rora -2,30`, `Nr4a1 -1,75`, `Rorb -1,58`, `Thra -0,81`,
   `Thrb -0,21`), AP-1-komponenter (`Atf3 -1,82`, `Junb -0,68`, `Jun -0,50`), samt
   `Ikzf2 (-1,70)`, `Sox9 (-1,52)` och `Sox2 (-0,48)`.
3. **Skarp AP-1/bZIP-omkoppling:** Samtidigt som `Jun`, `Junb` och `Atf3` stängs av i
   `tDC_CompE` (trots att `Jun` går *upp* i `SC_CompE vs SC_DMSO`, `+0,44`), slås
   bZIP-repressorn `Bach2` på kraftigt (`+1,35`, `54,0 %` i `tDC_CompE`, `71,1 %` i `HC_CompE`).
4. **Projektpanelen saknar starka *de novo*-transienta TF:er (`TF_UNIK`):** `T3` klaras formellt
   via `Nfib` (`+0,53`) och `Nr2f2` (`+0,44`, ej konverteringsspecifik), men båda uttrycks redan
   i en stor andel stödjeceller (`85,0 %` resp. `44,4 %`). Den ovinklade genomvida analysen
   hittar däremot `251` replikatkonsistenta transienta gener (`FDR_genom < 0,05`), bl.a.
   `Eya2` (`+3,14` mot SC, `+2,66` mot HC), `Zfp503` (`+3,35` / `+1,44`), `Dll1` (`+3,11` / `+1,44`),
   `Dlk2` (`+4,94` / `+0,85`) och `E2f8` (`+3,13` / `+2,70`).
5. **Läkemedelskontrollen skiljer CompE-effekt från konvertering:** `Hes1` (`-3,36`) och `Hey1`
   (`-2,36`) är redan nedtryckta i `SC_CompE vs SC_DMSO` och syns därför som `OFORANDRAD` i
   `tDC_CompE vs SC_CompE`. Även `Sox2` (`-0,61`), `Thrb` (`-0,35`) och `Nr2f2` (`+0,72`)
   har större eller lika stor förändring i läkemedelskontrollen än i konverteringskontrasten.

---

## 2. Alla 33 projekt-TF-gener (från de 35 JASPAR CORE-motivposterna)

Sorterade efter `log2FC(tDC_CompE / SC_CompE)`. `Konv.spec` anger om förändringen inte förklaras
av en minst lika stark signifikant effekt i samma riktning i `SC_CompE vs SC_DMSO`.

| Gen | Klass | Konv.spec | Mogen | `tDC/SC log2FC` (r1 / r2) | `% tDC / % SC` | `FDR_panel` (tDC/SC) | `p_perm` | `tDC/HC log2FC` (`% HC`) | `FDR_panel` (tDC/HC) | `CompE/DMSO log2FC` (`FDR`) |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `Pou4f3` | `TF_TILL_HC` | Ja | Nej | `+3,96` (`+4,53` / `+3,53`) | `36,7 / 3,2` | `7,03e-59` | `0,0020` | `-0,57` (`65,9`) | `1,19e-05` | `+0,68` (`1,89e-01`) |
| `Atoh1` | `TF_TILL_HC` | Ja | Nej | `+2,72` (`+3,24` / `+2,12`) | `38,9 / 8,3` | `1,49e-30` | `0,0020` | `-0,27` (`60,1`) | `1,60e-02` | `+1,81` (`4,77e-07`) |
| `Gfi1` | `TF_TILL_HC` | Ja | Nej | `+2,14` (`+3,09` / `+1,63`) | `7,2 / 1,2` | `6,76e-07` | `0,0020` | `-2,20` (`41,3`) | `6,93e-12` | `+0,67` (`3,86e-01`) |
| `Esrrb` | `TF_UNIK` | Ja | Ja | `+1,43` (`+2,36` / `+0,96`) | `2,2 / 0,4` | `1,87e-02` | `0,0259` | `+2,60` (`0,0`) | `3,82e-04` | `+0,73` (`4,93e-01`) |
| `Bach2` | `TF_TILL_HC` | Ja | Ja | `+1,35` (`+1,67` / `+1,10`) | `54,0 / 27,0` | `1,71e-13` | `0,0020` | `-0,21` (`71,1`) | `5,89e-02` | `+0,57` (`6,10e-03`) |
| `Nfib` | `TF_UNIK` | Ja | Ja | `+0,53` (`+0,66` / `+0,43`) | `84,9 / 85,0` | `3,47e-05` | `0,0020` | `+2,36` (`50,7`) | `9,97e-37` | `+0,21` (`6,68e-04`) |
| `Nr2f2` | `TF_UNIK` | Nej | Ja | `+0,44` (`+0,55` / `+0,35`) | `56,8 / 44,4` | `2,03e-03` | `0,0020` | `+0,77` (`48,3`) | `2,18e-04` | `+0,72` (`1,59e-09`) |
| `Rxra` | `OFORANDRAD` | Ja | Ja | `+0,40` (`-0,85` / `+0,75`) | `5,8 / 4,7` | `7,25e-01` | `0,5988` | `-0,56` (`12,8`) | `4,75e-02` | `+0,13` (`6,05e-01`) |
| `Hes1` | `OFORANDRAD` | Ja | Nej | `+0,30` (`-0,03` / `+0,67`) | `4,3 / 5,1` | `7,92e-01` | `0,8064` | `+1,40` (`2,8`) | `4,62e-01` | `-3,36` (`1,50e-101`) |
| `Rara` | `OFORANDRAD` | Ja | Ja | `+0,27` (`-0,26` / `+0,54`) | `12,2 / 10,4` | `6,62e-01` | `0,5110` | `-0,70` (`26,1`) | `3,73e-03` | `+0,15` (`8,01e-01`) |
| `Nr2f1` | `OFORANDRAD` | Ja | Ja | `+0,22` (`+0,32` / `+0,14`) | `88,5 / 86,1` | `1,79e-01` | `0,1038` | `+0,39` (`94,3`) | `3,22e-02` | `-0,23` (`7,62e-07`) |
| `Prox1` | `OFORANDRAD` | Ja | Ja | `+0,03` (`+0,13` / `-0,03`) | `56,8 / 58,1` | `7,92e-01` | `0,7345` | `+3,60` (`15,8`) | `1,58e-33` | `-0,24` (`2,30e-02`) |
| `Rfx3` | `OFORANDRAD` | Ja | Ja | `-0,13` (`-0,23` / `-0,00`) | `72,7 / 73,4` | `7,38e-01` | `0,5988` | `-0,58` (`92,4`) | `2,67e-07` | `-0,07` (`1,37e-01`) |
| `Nfix` | `OFORANDRAD` | Ja | Ja | `-0,17` (`-0,85` / `+0,05`) | `12,9 / 15,2` | `6,63e-01` | `0,4990` | `+0,25` (`16,4`) | `6,13e-01` | `+0,27` (`8,81e-01`) |
| `Thrb` | `TF_STANG` | Nej | Ja | `-0,21` (`-0,40` / `-0,04`) | `93,5 / 93,0` | `3,02e-02` | `0,0100` | `+1,02` (`86,1`) | `5,23e-16` | `-0,35` (`2,93e-07`) |
| `Fos` | `OFORANDRAD` | Ja | Ja | `-0,22` (`-0,40` / `-0,17`) | `77,0 / 82,8` | `8,32e-02` | `0,0679` | `+0,43` (`74,5`) | `4,36e-03` | `+0,28` (`6,51e-07`) |
| `Fosl2` | `OFORANDRAD` | Ja | Ja | `-0,30` (`-0,13` / `-0,41`) | `5,8 / 6,3` | `8,29e-01` | `0,7824` | `+0,83` (`4,5`) | `6,13e-01` | `-0,07` (`2,79e-01`) |
| `Rfx1` | `OFORANDRAD` | Ja | Ja | `-0,30` (`+0,51` / `-1,17`) | `2,9 / 2,9` | `9,53e-01` | `0,8523` | `-0,77` (`6,1`) | `2,16e-01` | `-0,36` (`7,74e-02`) |
| `Esrra` | `OFORANDRAD` | Ja | Ja | `-0,47` (`-0,76` / `-0,33`) | `4,3 / 5,0` | `7,92e-01` | `0,6687` | `-0,86` (`10,3`) | `5,58e-02` | `+0,44` (`2,79e-01`) |
| `Sox2` | `TF_STANG` | Nej | Nej | `-0,48` (`-0,59` / `-0,28`) | `40,3 / 48,4` | `4,82e-02` | `0,0220` | `+1,46` (`22,2`) | `1,29e-07` | `-0,61` (`7,85e-23`) |
| `Jun` | `TF_STANG` | Ja | Ja | `-0,50` (`-0,82` / `-0,38`) | `59,7 / 76,4` | `1,20e-04` | `0,0020` | `+1,00` (`51,1`) | `7,20e-06` | `+0,44` (`1,12e-14`) |
| `Hey1` | `OFORANDRAD` | Nej | Nej | `-0,61` (`-0,13` / `-1,24`) | `5,0 / 9,4` | `1,46e-01` | `0,0998` | `+1,71` (`2,2`) | `9,38e-02` | `-2,36` (`2,06e-90`) |
| `Nr1d1` | `OFORANDRAD` | Ja | Ja | `-0,65` (`+0,01` / `-1,47`) | `0,7 / 0,9` | `8,85e-01` | `0,6447` | `-0,30` (`0,8`) | `9,73e-01` | `-0,12` (`5,67e-01`) |
| `Junb` | `TF_STANG` | Ja | Ja | `-0,68` (`-0,97` / `-0,51`) | `51,1 / 65,0` | `1,81e-04` | `0,0020` | `+0,17` (`61,2`) | `7,55e-01` | `+0,18` (`8,43e-02`) |
| `Tbx2` | `OFORANDRAD` | Ja | Nej | `-0,70` (`-1,52` / `-0,15`) | `16,6 / 24,0` | `7,28e-02` | `0,0419` | `+0,49` (`18,5`) | `9,70e-01` | `-0,17` (`1,37e-01`) |
| `Thra` | `TF_STANG` | Ja | Ja | `-0,81` (`-1,46` / `-0,51`) | `12,9 / 27,0` | `1,92e-03` | `0,0040` | `-0,71` (`33,4`) | `1,12e-04` | `+0,23` (`2,79e-01`) |
| `Rarb` | `OFORANDRAD` | Ja | Ja | `-0,82` (`-0,95` / `-0,83`) | `10,8 / 15,8` | `1,46e-01` | `0,1078` | `+0,09` (`11,2`) | `9,72e-01` | `-0,71` (`1,59e-09`) |
| `Sox9` | `TF_STANG` | Ja | Ja | `-1,52` (`-1,38` / `-1,62`) | `28,8 / 63,5` | `6,15e-14` | `0,0020` | `+0,46` (`29,4`) | `6,93e-01` | `-0,20` (`4,76e-04`) |
| `Rorb` | `TF_STANG` | Ja | Ja | `-1,58` (`-1,70` / `-1,48`) | `27,3 / 55,1` | `5,04e-10` | `0,0020` | `+2,37` (`8,8`) | `6,44e-10` | `+0,08` (`7,97e-01`) |
| `Ikzf2` | `TF_STANG` | Ja | Nej | `-1,70` (`-1,86` / `-1,52`) | `13,7 / 29,7` | `5,56e-05` | `0,0020` | `+0,43` (`12,7`) | `7,37e-01` | `-0,42` (`8,47e-07`) |
| `Nr4a1` | `TF_STANG` | Ja | Ja | `-1,75` (`-1,50` / `-1,92`) | `20,1 / 49,9` | `2,89e-11` | `0,0020` | `-0,02` (`26,4`) | `3,73e-01` | `-0,19` (`3,03e-04`) |
| `Atf3` | `TF_STANG` | Ja | Ja | `-1,82` (`-2,38` / `-1,73`) | `6,5 / 18,2` | `9,12e-04` | `0,0020` | `-0,06` (`8,1`) | `6,93e-01` | `-0,24` (`1,10e-01`) |
| `Rora` | `TF_STANG` | Ja | Ja | `-2,30` (`-2,74` / `-1,97`) | `33,1 / 82,2` | `2,44e-34` | `0,0020` | `-0,08` (`43,8`) | `2,35e-01` | `-0,32` (`1,46e-11`) |

### Koppling till de 35 motivposterna (dimerer och överlapp)

- `FOS::JUN` (`data/motifs_mogen/`): `Fos` (`OFORANDRAD`, `-0,22`), `Jun` (`TF_STANG`, `-0,50`).
- `FOSL2::JUNB` (`data/motifs_mogen/`): `Fosl2` (`OFORANDRAD`, `-0,30`), `Junb` (`TF_STANG`, `-0,68`).
- `SOX2` och `GFI1` förekommer i både `data/motifs/` och `data/motifs_mogen/` (`35` motivposter → `33` unika musgener).
- Flera mognadsfaktorer har mycket låg basal detektion i P0-explantaten (`Nr1d1` `0,9 %`, `Esrrb` `0,4 %`, `Rfx1` `2,9 %`, `Rxra` `4,7 %`, `Esrra` `5,0 %`, `Fosl2` `6,3 %`). Negativa utfall för dessa vid P0 får inte tolkas som frånvaro av funktion i vuxna stödjeceller.

---

## 3. Ovinklad genomvid topp-ranking (utdrag ur topp 30)

Totalt testades `14 564` uttryckta gener (`≥ 1 %` celler) i `tDC_CompE vs SC_CompE` och
`15 436` gener i `tDC_CompE vs HC_CompE`. Vid `FDR_genom < 0,05` och replikatkonsistens
hittades **`680` uppreglerade**, **`824` nedreglerade** och **`251` transienta (`TF_UNIK`-liknande)**
gener. Fullständiga topp-30-listor finns i JSON-rapporten.

### Topp 10 uppreglerade i `tDC_CompE vs SC_CompE`

| Gen | `tDC/SC log2FC` (r1 / r2) | `% tDC / % SC` | `FDR_genom` | `tDC/HC log2FC` |
|---|---:|---:|---:|---:|
| `Tmem255b` | `+5,63` (`+6,58` / `+5,05`) | `55,4 / 2,3` | `7,36e-133` | `-0,70` |
| `Fstl4` | `+5,57` (`+5,74` / `+5,47`) | `30,2 / 0,7` | `4,37e-83` | `-1,92` |
| `Srrm4` | `+5,39` (`+5,94` / `+5,05`) | `70,5 / 3,2` | `6,59e-165` | `-0,02` |
| `Fam78b` | `+5,14` (`+5,70` / `+4,62`) | `56,8 / 2,8` | `3,34e-127` | `-0,11` |
| `Dll3` | `+5,11` (`+5,40` / `+4,94`) | `21,6 / 0,6` | `1,30e-56` | `+0,21` |
| `Gas6` | `+5,07` (`+5,78` / `+4,72`) | `44,6 / 1,9` | `6,50e-103` | `-0,56` |
| `Gm30094` | `+5,05` (`+5,21` / `+4,94`) | `33,1 / 0,9` | `4,87e-86` | `-0,93` |
| `Dpp6` | `+5,04` (`+6,22` / `+4,66`) | `18,0 / 0,9` | `1,60e-37` | `-2,34` |
| `Dlk2` | `+4,94` (`+5,79` / `+4,38`) | `70,5 / 4,8` | `2,85e-140` | `+0,85` |
| `Ush2a` | `+4,92` (`+5,93` / `+4,47`) | `61,9 / 5,2` | `8,36e-108` | `-2,72` |

### Topp 10 transienta (`TF_UNIK`-liknande: upp i `tDC_CompE` mot både `SC_CompE` och `HC_CompE`)

| Gen | `tDC/SC log2FC` | `tDC/HC log2FC` | `% tDC / % SC / % HC` | `FDR_genom` (SC / HC) |
|---|---:|---:|---:|---:|
| `Dlk2` | `+4,94` | `+0,85` | `70,5 / 4,8 / 72,0` | `2,85e-140 / 2,49e-04` |
| `Heg1` | `+4,10` | `+0,94` | `45,3 / 7,1 / 40,2` | `1,45e-49 / 3,38e-02` |
| `Tph1` | `+3,87` | `+3,55` | `7,2 / 0,2 / 0,6` | `5,61e-17 / 6,88e-07` |
| `Thsd7b` | `+3,79` | `+0,25` | `99,3 / 20,3 / 100,0` | `1,87e-120 / 3,81e-03` |
| `Miat` | `+3,69` | `+0,73` | `89,2 / 16,6 / 92,2` | `1,11e-104 / 1,18e-07` |
| `Pdlim1` | `+3,55` | `+2,12` | `8,6 / 0,6 / 2,8` | `2,68e-15 / 5,47e-03` |
| `Nwd2` | `+3,50` | `+2,34` | `5,8 / 0,3 / 1,9` | `3,00e-11 / 3,65e-02` |
| `Vwa5b2` | `+3,35` | `+0,78` | `46,0 / 4,9 / 34,9` | `1,66e-63 / 1,28e-03` |
| `Zfp503` | `+3,35` | `+1,44` | `44,6 / 5,7 / 29,2` | `7,01e-54 / 8,75e-06` |
| `Flrt3` | `+3,23` | `+3,30` | `39,6 / 8,1 / 9,5` | `3,24e-31 / 4,08e-21` |

*(Notera även `Eya2`: `+3,14` mot SC, `+2,66` mot HC, `pct = 55,4 / 10,1 / 19,1 %`, `FDR 1,18e-52 / 2,85e-24`; `E2f8`: `+3,13` / `+2,70`; `Dll1`: `+3,11` / `+1,44` på plats 11–13 i den transienta topp-30-listan.)*

### Topp 10 nedreglerade i `tDC_CompE vs SC_CompE`

| Gen | `tDC/SC log2FC` (r1 / r2) | `% tDC / % SC` | `FDR_genom` |
|---|---:|---:|---:|
| `Inhba` | `-5,81` (`-6,32` / `-5,22`) | `0,0 / 16,6` | `6,55e-06` |
| `Ace` | `-5,05` (`-5,37` / `-4,74`) | `0,0 / 12,3` | `2,55e-04` |
| `Lgr6` | `-5,01` (`-5,43` / `-4,55`) | `0,0 / 11,0` | `7,59e-04` |
| `Adamts15` | `-4,94` (`-5,54` / `-4,16`) | `0,0 / 10,4` | `1,18e-03` |
| `Ramp3` | `-4,81` (`-4,78` / `-4,84`) | `0,0 / 11,2` | `6,59e-04` |
| `Nrip3` | `-4,80` (`-4,67` / `-4,91`) | `0,0 / 8,9` | `3,66e-03` |
| `Cep41` | `-4,80` (`-4,51` / `-5,07`) | `3,6 / 43,6` | `1,61e-17` |
| `Gm16178` | `-4,62` (`-4,34` / `-4,82`) | `0,0 / 8,5` | `5,12e-03` |
| `Lama2` | `-4,52` (`-4,71` / `-4,24`) | `5,8 / 34,9` | `3,86e-11` |
| `P2ry2` | `-4,44` (`-4,58` / `-4,32`) | `0,0 / 8,1` | `7,06e-03` |

---

## 4. Teknisk verifiering

- **Regel 4 (förregistrering):** `docs/konvertering_tf_prereg.md` committad separat (`0a24bec`) före kod (`4ff40b0`) och skarp körning.
- **Regel 14 (vektorisering & bitidentitet):** `wilcoxon_vektoriserad` verifierad mot `scipy.stats.mannwhitneyu(..., method="asymptotic", use_continuity=False)` till maskinprecision (`atol=1e-12`).
- **Regel 15 (CI-säkerhet):** `tests/test_konvertering_tf.py` (`9/9` tester) verifierad både i arbetskatalogen och i en helt datafri kopia byggd med `git ls-files | tar`.

---

## Beslutslogg

- **2026-12-03 — Förregistrering låst (`0a24bec`):** Låste `T1–T4`, CP10k+log1p-normalisering, 100 % streckkodskrav över `3 566` celler, dimerparsning av de `35` JASPAR CORE-motivposterna (`33` unika musgener) och replikatstratifierad celletikettpermutation (`N = 500`) före all beräkning på uttrycksmatrisen.
- **2026-12-03 — Samtliga kriterier `T1–T4` PASS (`results/konvertering_tf_20261203-172329.json`):** Konverteringstranskriptomet i `tDC_CompE` är starkt reproducerbart mellan replikat (`ρ = 0,8817` genomvidt, `97,22 %` teckenkonsistens) och fritt från permutationsinflation (`0,064` falskt signifikanta i snitt mot `18` observerade).
- **2026-12-03 — Biologisk konsekvens för motivval (med P0-förbehåll):** Projektets nuvarande mognadsfaktorer i `data/motifs_mogen/` stängs övervägande av under konvertering (`Rora`, `Nr4a1`, `Rorb`, `Thra`, `Jun`, `Junb`, `Atf3`, `Sox9`), medan `Bach2` stiger parallellt med `Atoh1`/`Pou4f3`/`Gfi1`. Det stödjer en **SC-aktivator + HC-repressor (`Gfi1`/`Bach2`)**-arkitektur snarare än att förlita sig på en stark transient topp bland projektets 35 befintliga motiv. Om en verklig transient konverteringsfaktor ska läggas till i motivpanelen pekar den ovinklade analysen mot `Eya2` / `Zfp503` (samt Notch-liganden `Dll1`), inte de befintliga 35 motiven — men varje sådan extrapolering till vuxna stödjeceller kräver verifiering i vuxen vävnad.
