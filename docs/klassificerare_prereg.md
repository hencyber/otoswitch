# Förregistrering: är `K_slump`-taket målvariabeln eller sekvensen?

Skriven 2026-12-02, **före** varje träningskörning. Git-tidsstämpeln är beviset för att
trösklarna nedan inte flyttades efteråt (projektregel 4).

Genombygge: **mm10**. `chr6` och `chr18` rörs inte i något led. `chr9` och `chr13` (`val`)
används endast som icke-avgörande bekräftelse, av skäl som räknas fram i avsnitt 3.

---

## 1. Frågan

`docs/diagnos_kslump_resultat.md` visade att sextaskansemblen `SmallCNN300` når
`AUROC = 0,7819` [0,758; 0,806] på `M_PERSIST` mot GC-matchad stängd sekvens **på fönster den
tränats på**. Kravet i `O3` är `0,85`. Taket gäller alltså redan på träningsdatan — det är
inte överanpassning.

Tre förklaringar stod kvar: arkitekturen, målvariabeln, eller att `300 bp` sekvens inte bär
distinktionen.

**Detta experiment skiljer målvariabeln från de två andra, inte alla tre från varandra.**
Arkitekturen hålls **identisk** (`SmallCNN300`), och endast utgången och förlusten byts: från
sexkanalig regression på `log1p`-signal till en enkanalig binär klassificerare med
`BCEWithLogitsLoss` på exakt den diskriminering `O3` mäter. Det är den enda skillnaden.

- Lyfter det taket → hindret var **målvariabeln**. `P21cSC` är öppen i bara `21,9 %` av
  giltiga träningsfönster men har median `3,163` bland de öppna mot `1,178` för `P1SC`
  (uppmätt 2026-12-02). En regressionsförlust över sex kanaler domineras då av nollor.
- Lyfter det inte taket → hindret ligger i **arkitekturen eller sekvensen**, och de två
  förblir hopslagna efter detta experiment. Det sägs här i förväg i stället för att upptäckas
  som en lucka efteråt.

## 2. Uppställning

**Mängder.** Exakt `O3`:s konstruktion (`select_m_persist_test` + `match_by_gc`, `5:1`,
GC-kaliper `±0,02`, distalt `> 2 kb` från TSS), speglad på `train`. Uppmätt 2026-12-02:
**530 positiva** och **2 646 GC-matchade negativa**, med positiva fördelade över `16`
kromosomer (min `5` på `chrX`, median `30`, max `82` på `chr2`).

**Kromosomhållna folds.** `4` folds. Kromosomerna sorteras fallande efter antal positiva och
tilldelas girigt den fold som för tillfället har minst positiva — deterministiskt, inget frö.
En sekvens poängsätts endast av den modell vars fold den **inte** ingick i. De
out-of-fold-prediktionerna täcker alla `530` positiva och `2 646` negativa.

**Jämförelsearm.** `SmallCNN300`-ensemblens `pred_P21cSC` på **samma** fönster. Den
jämförelsen är parad; marginal-CI för två AUROC på samma fönster är fel testredskap
(`R1`:s lärdom, tillämpad i förväg).

**Kontrollarmar**, alla på samma out-of-fold-mängd:
- **GC ensamt.** Mängderna är GC-matchade, så detta ska ligga vid `0,50`. Gör det inte det,
  är matchningen trasig och ingenting annat i körningen gäller.
- **Permuterade etiketter.** Ska ligga vid `0,50`.
- **Dinukleotidblandade sekvenser** med bevarad etikett. Faller AUROC inte dit, läser
  klassificeraren baskomposition snarare än ordning.

**Enhet.** `cuda`, samma som ensemblen tränades och utvärderades på (regel 14.4).

**En körning.** Inga trösklar ändras efter utfall. Arkitektur, inlärningstakt, antal epoker
och tidigt stopp låses i koden före körning och committas.

## 3. Upplösning — uträknad före trösklarna

Hanley-McNeils standardfel, validerat mot simulering i `tests/test_avgorbarhet.py`:

| mängd | n pos/neg | SE vid AUROC 0,78 | minsta upptäckbara skillnad (80 % styrka) |
|---|---:|---:|---:|
| **`train`, out-of-fold** | 530/2 646 | 0,0124 | **+0,0347** |
| `val` (chr9, chr13) | 64/320 | 0,0357 | **+0,1000** |

För den **parade** skillnaden mot ensemblen på samma fönster, konservativt räknat som om
prediktionerna vore *oberoende* (`r = 0`), blir `SE = 0,0175` och gränsen för 80 % styrka
**`+0,0491`**. Två modeller på samma sekvenser är i praktiken positivt korrelerade, så den
verkliga upplösningen är bättre: vid `r = 0,5` är gränsen `+0,0347`.

**Följd, beslutad här:** `val` kan **inte** bära ett kriterium. Minsta upptäckbara skillnad
där är `+0,100` — större än hela den effekt experimentet letar efter. `val` rapporteras som
bekräftelse, utan pass/fail. Att i efterhand åberopa `val` för att rädda eller fälla ett
utfall vore att använda ett mått som inte kan avgöra frågan.

## 4. Kriterier

### `K1` — parad förbättring mot ensemblen *(primärt)*

**Krav:** på out-of-fold-mängden ska `AUROC(klassificerare) − AUROC(ensemble)` ha ett
parat 95 %-konfidensintervall som utesluter noll **och** en punktskattning `≥ +0,05`.

> *Detta kriterium misslyckas om* en modell vars förlustfunktion **är** uppgiften, med samma
> arkitektur, samma sekvenser och samma mängder, inte presterar bättre än den sexkanaliga
> regressorn. Då var målvariabeln inte flaskhalsen.

Marginalen `+0,05` ligger strax över den konservativa 80 %-gränsen `+0,0491` (oberoende
prediktioner) och klart över `+0,0347` vid måttlig korrelation. Kriteriet är alltså prövbart
vid det `n` som faktiskt står till buds — vilket `O1 Arm B` och `O3 vs_BRAIN_open` inte var.

Varför `+0,05` och inte mindre: en förbättring under `0,05` lämnar AUROC under `0,83` och
därmed fortfarande under `O3`:s krav `0,85`. En skillnad som inte kan flytta grinden är inte
en väg framåt, hur signifikant den än är.

### `K2` — absolut nivå *(sekundärt)*

**Krav:** out-of-fold `AUROC ≥ 0,85` med undre 95 %-gräns `> 0,82`.

> *Detta kriterium misslyckas om* klassificeraren förbättrar mätbart men ändå stannar under
> `O3`:s krav. Då är målvariabeln **en** flaskhals men inte den enda, och en framtida
> orakelversion behöver mer än ett byte av förlustfunktion.

Vid `AUROC = 0,85` och `n = 530/2 646` är `SE = 0,0108`, så undre gränsen landar på `0,829`.
Kravet `> 0,82` är därmed uppfyllbart precis vid `0,85` och inte en omöjlighet av det slag
`U3` visade sig vara.

## 5. Tolkning, bestämd i förväg

| utfall | slutsats |
|---|---|
| `K1` och `K2` | Målvariabeln var hindret. En ny orakelversion med separat klassificeringshuvud för `P21cSC` är motiverad, och `O3` kan prövas om i en **ny** förregistrering. |
| `K1` men inte `K2` | Målvariabeln är en flaskhals men inte den enda. Arkitektur och sekvenslängd kvarstår som hopslagna förklaringar och kräver ett eget experiment. |
| varken `K1` eller `K2` | Med ett mål som **är** uppgiften, samma data och samma arkitektur, nås ingen förbättring. Då talar det för att `300 bp` sekvens inte bär distinktionen — men arkitekturen är inte utesluten (avsnitt 1). Nästa steg är då inte en ny modell utan nya data (`docs/experiment_som_saknas.md`). |

**Detta är inte en omprövning av `O3`.** `orakel_300` står kvar som `NO-GO` oavsett utfall
här. Ingen kandidatgenerering startas på något av utfallen (projektregel 1). Ett positivt
`K1` är ett besked om *var* felet sitter, inte ett godkänt orakel.

Negativt utfall är ett giltigt utfall (projektregel 1), och ett negativt `K1` är det mest
informativa av de tre — det skulle peka bort från modellering och mot våtlabbsdata.
