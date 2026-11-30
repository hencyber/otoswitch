# Resultat: sexkanalsmodell med CNS

**Förregistrering:** `docs/hjarnkanal_prereg.md`, commit `2b4901f`.
**Körd:** 2026-11-25. **Utfall: NO-GO.** C3 faller. **AP3 öppnas inte.**

---

## Kort

| kriterium | krav | uppmätt | utfall |
|---|---|---|---|
| **C1** hjärnkanalen fungerar | slår alla kontroller | ρ = **+0,5111** mot naiv 0,2371, GC 0,1814 | **PASS** |
| **C2** ingen degradering | inom [0,3839; 0,4664] | **+0,4311** på exakt samma 1 809 fönster | **PASS** |
| **C3** kontrollvärdet återskapas | Eh5, Eh7 under p25 | **65,8:e och 75,9:e percentilen** | **FAIL** |

Hjärnkanalen fungerar bra i stort — och misslyckas precis där den måste gå att lita på.

---

## C1 och C2: kanalen fungerar och kostade ingenting

| arm | ρ | 95 %-CI |
|---|---|---|
| **hjärnkanalen** | **+0,5111** | [+0,5026; +0,5188] |
| kontroll naiv | +0,2371 | [+0,2270; +0,2472] |
| kontroll GC | +0,1814 | [+0,1721; +0,1910] |
| kontroll permutation | +0,0030 | — |

48 945 undanhållna fönster på chr6/chr18. Alla intervall icke-överlappande.

Och celltypsaxeln är oskadd: **ρ = +0,4311** [+0,3931; +0,4744] på exakt de 1 809 fönster
referensen använde. Sex utgångar och 26 000 extra träningsfönster kostade ingenting.

Modellen har 975 238 parametrar, tränades 12 epoker på **GPU** (RTX 4070 Laptop), bästa
valideringsförlust 0,25516 vid epok 8.

---

## C3: modellen kan inte intyga CNS-tystnad

| element | klass | uppmätt hjärna | predikterad hjärna | percentil | log2(SC/hjärna) |
|---|---|---|---|---|---|
| **Eh5** | 2 | **0,0000** | 0,2393 | **65,8** | +3,918 |
| **Eh7** | 2 | **0,0000** | 0,4163 | **75,9** | +3,394 |
| Eh1 | 1 | 1,1332 | 3,7942 | 96,7 | −0,688 |
| Eh3 | 1 | 0,0000 | 0,8141 | 85,6 | −0,352 |

Klass 2-enhancerna mäter **exakt noll** i P0-hjärna. Modellen placerar dem i den **övre
hälften** av predikterad hjärntillgänglighet.

### Det är inte en tröskelartefakt

Jag kontrollerade innan utfallet fick stå:

- Modellen **kan** predicera lågt: 14,5 % av testfönstren får exakt 0, och p25 ligger på 0,0257.
- Kanalen **separerar verkligt**: fönster där uppmätt hjärna är noll får predikterad median
  0,0754; fönster med signal får 0,8749. En **11,6× separation**.
- Men bara **30,5 %** av de uppmätt stängda hamnar under p25 — kriteriet är strängt.
- **Och det spelar ingen roll:** Eh5 och Eh7 ligger på 65,8:e och 75,9:e percentilen. Även ett
  krav på "under medianen" hade fallit.

Felet är alltså inte att tröskeln var för hård, utan att modellen placerar just dessa element
högt.

### Varför, och varför det är allvarligt för AP3

Den troliga förklaringen: Eh5 och Eh7 är starka, öppna, SOX-rika regulatoriska element. Modellen
har lärt sig att *sådant ser ut som en enhancer* — och enhancer-lik sekvens ger utslag i **varje**
vävnadskanal. Den har inte lärt sig vävnadsspecifik uteslutning för dem.

Att Eh1 får högst värde av alla fyra (96,7:e percentilen) och faktiskt **är** det enda elementet
med uppmätt hjärnsignal (1,1332) visar att kanalen inte är blind. Den har lärt sig något riktigt.
Men den kan inte säga *nej*.

**Det är exakt det felläge som gör AP3 oförsvarbart.** En designad enhancer kommer att vara
maximalt enhancer-lik — det är hela poängen med den. Om modellen ger starka element höga
hjärnvärden även när de mäter noll, kan den inte intyga att en kandidat är CNS-tyst. Och en
screening som inte kan säga nej är ingen screening.

---

## Vad som följer, enligt förregistreringen

> **No-Go:** C1 eller C3 faller → CNS kan inte förutsägas med denna data. Då får AP3 inte öppnas,
> och nästa steg är att hitta kokleanära negativ vävnad i stället för hel framhjärna.

**AP3 öppnas inte.** Stage-gaten står, nu av ett mätt skäl i stället för ett formellt.

Nästa steg som faktiskt skulle flytta frågan: negativ vävnad som liknar koklean mer än hel
framhjärna gör. ENCODE P0 forebrain är hel vävnad, dominerad av neuroner och glia, och skiljer
sig från kokleärt epitel i mer än bara "inte målcellen". En modell som ska lära sig *inte aktiv i
CNS men aktiv i stödjecell* behöver negativ som delar epitelial kontext — annars lär den sig
skilja hjärna från epitel i stället för CNS från målcell.

---

## Vad som ändå vanns

1. **Hjärnkanalen fungerar i stort** (ρ = 0,51, 11,6× separation). Den duger till att rangordna,
   inte till att intyga.
2. **Celltypsaxeln är oförändrad** (0,4311 mot referensens 0,4255). Sexkanalsmodellen kostade
   inget, så den kan ersätta fyrkanalsmodellen utan förlust.
3. **Vi vet nu varför AP3 inte får öppnas**, och det är ett konkret, åtgärdbart skäl — inte en
   försiktighetsprincip.

---

## Begränsningar

1. **Ett frö.** `model_best.pt` från frö 20261122. Spridningen är omätt.
2. **Fyra element.** C3 vilar på Eh5/Eh7 plus två kontroller. Ett aggregerat test över många
   uppmätt-stängda starka element vore starkare — men siffran 30,5 % ovan pekar åt samma håll.
3. ***Stria vascularis* saknas fortfarande.** Regel 11 kräver det också.
4. **Skadad vuxen stödjecell saknas.** Regel 11:s första led är fortfarande omätt.

## Filer

- `results/hjarnkanal_20261125-020647.json`
- `results/planb_v2/model_best.pt`, `training_history.json`
- `data/processed/peak_matrix_v2.parquet` (531 985 fönster, sha256 i `.meta.json`)
- `scripts/build_peak_matrix_v2.py`, `scripts/train_planb_v2.py`, `scripts/eval_hjarnkanal.py`
