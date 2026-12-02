# Avgörbarhet: bar `orakel_300`:s NO-GO information?

Skrivet 2026-12-02. **Ingen ny körning, ingen modell, ingen GPU** — ren aritmetik på tal som
redan står i `results/orakel_300_eval_20261202-150245.json`. Skript: `scripts/avgorbarhet.py`,
formeln validerad mot simulering i `tests/test_avgorbarhet.py`.

Frågan är inte om `O1 Arm B` och `O3` föll. Det gjorde de. Frågan är om utfallet bar
information, eller om kriterierna hade en upplösning grövre än den effekt de skulle upptäcka.
Ett kriterium av det senare slaget faller oavsett hur bra modellen är, och att åtgärda
modellen efter ett sådant utfall är att åtgärda fel sak.

**Utfallet ändras inte.** `NO-GO` står. Förregistreringen kräver att samtliga fyra kriterier
passerar, och ett av dem föll på ett sätt som är avgjort. Det som ändras är **vad som är värt
att göra härnäst**.

---

## 1. `O1 Arm B`: kriteriet kunde inte avgöras

| arm | n | effekt (modell − naiv) | halvbredd 95 %-CI | utesluter noll |
|---|---:|---:|---:|---|
| `arm_A` toppankrad | 6 513 | **+0,1915** | 0,0273 | ja |
| **`arm_B_300`** | **263** | +0,0810 | **0,1634** | **nej** |
| `arm_B_300_raw_diag` | 1 738 | +0,1403 | 0,0682 | ja |

Precisionen skalar som `1/√n`, och det är **prövat, inte antaget**: extrapolerat från
`n = 1 738` till `n = 263` ger förutsagd halvbredd `0,1754` mot uppmätt `0,1634` (kvot
`0,931`).

Vid `n = 263` krävdes alltså en effekt på minst **`+0,1634`** för att utesluta noll.

Vilken effekt skulle armen leta efter? Projektet har redan mätt det. Slumpregionsarmen
(punkt 6, `docs/slumpregioner_resultat.md`) visade att marginalen mot den naiva armen
**halveras** utanför toppankrade fönster: `+0,0884` toppankrat mot `+0,0461` slumpat, en
faktor `0,521`. Tillämpad på Arm A:s uppmätta `+0,1915` ger det en väntad effekt i Arm B på
**`+0,0999`**.

> **Kriteriet krävde 1,64 gånger den effekt det var konstruerat för att upptäcka.**

Det kunde alltså inte ha passerat ens om modellen presterat exakt så bra utanför toppar som
projektets egen mätning förutsäger. `FAIL` säger ingenting om oraklet.

För `80 %` styrka vid effekt `+0,0999` krävs **`n = 1 659`** reproducerbara fönster. Körningen
fick `263` av `20 000` slumpfönster (`1,31 %`), vilket motsvarar ungefär **`126 000`**
slumpfönster att dra — `6,3×` det som användes.

## 2. `O3`: ett äkta misslyckande, ett oavgörbart, och en marginal inom sitt eget brus

Standardfel enligt Hanley & McNeil (1982) vid de faktiska mängdstorlekarna. `M_PERSIST_TEST`
har **`46`** sekvenser — hela `O3` vilar på dem.

| deltest | AUROC | krav | n pos/neg | SE | 95 %-CI | tolkning |
|---|---:|---:|---:|---:|---|---|
| **`vs_K_slump_300`** | 0,7474 | ≥ 0,85 | 46/230 | 0,0439 | [0,661; **0,833**] | **äkta FAIL** — CI utesluter kravet |
| `vs_K_blandad_300` | 0,8250 | ≥ 0,80 | 46/230 | 0,0390 | [0,749; 0,901] | PASS, men `0,64 SE` — inte upplöst |
| `vs_M_TRANSIENT_TEST` | 0,7347 | ≥ 0,65 | 46/44 | 0,0525 | [0,632; 0,838] | PASS, `1,61 SE` |
| **`vs_BRAIN_open`** | 0,6343 | ≥ 0,70 | 46/3769 | 0,0444 | [0,547; **0,721**] | **oavgörbart** — CI innehåller kravet |

## 3. Vad `NO-GO` faktiskt vilar på

Av de fem delkrav som avgjorde utfallet är **ett** informativt:

> Oraklet kan inte skilja mogna persistenta kokleära stödjecellsenhancers från GC-matchade
> stängda sekvenser. `AUROC = 0,7474`, och `95 %-CI` når inte kravet `0,85`.

Det är samma hinder som auditen av AP3 v3 pekade på från andra hållet: äkta
`M_PERSIST`-kärnor får `P21cSC = 0,120` i fyrkanalsoraklet, *lägre* än GC-matchade
slumpsekvenser (`0,378`). Två oberoende mätningar, samma vägg.

De övriga fyra delkraven bidrar inte: två kunde inte avgöras vid sin `n`, ett passerade inom
sitt eget standardfel, och `O1 Arm B` krävde mer än den effekt som finns att hitta.

**Praktisk följd.** Att utöka `Arm B` till `126 000` slumpfönster eller att förstora
hjärnmängden är bortkastat arbete så länge `K_slump`-separationen står kvar. Det enda
delkravet som bär information är också det enda som pekar på en verklig egenskap hos
modellen, och det är där en nästa insats ska läggas. Att först fixa de oavgörbara armarna
vore att optimera mot mätbrus.

**Vad detta inte är.** Det är inte ett skäl att köra om `O1` eller `O3` med större `n` och
kalla utfallet godkänt. `NO-GO` står. En framtida prövning av ett förbättrat orakel är en ny
förregistrering med `n` satt i förväg av räkningen ovan — inte en omkörning av ett fallet
kriterium tills det vänder. Självgranskningens punkt 9 (optional stopping) finns för att den
frestelsen är verklig.

## 4. Lärdom: regel 13 ska räknas framifrån

Projektregel 13 kräver ett konkret misslyckandescenario per kriterium. `O1` och `O3` hade
sådana, välskrivna och i god tro. Det som saknades var en siffra på vilken effekt kriteriet
kunde **upplösa** vid den `n` det faktiskt skulle få.

Den räkningen tar några minuter, kräver ingen data, och kan göras **innan** tröskeln låses:
uppskatta `n`, uppskatta effekten ur projektets tidigare mätningar, och kontrollera att
kravet ligger under den effekten med marginal. Går det inte, är kriteriet inte prövbart och
ska inte låsas.

Hittills har precisionen kontrollerats i efterhand varje gång den kontrollerats alls — `D11`,
`D11′`, `U3′`. Detta är samma räkning flyttad till rätt tidpunkt.
