# Diagnos: är `K_slump`-separationen ett tak eller överanpassning?

Skrivet 2026-12-02. **Diagnos, inte kriterium.** Ingen tröskel prövas, inget utfall ändras,
ingen förregistrering krävs: `orakel_300` står kvar som `NO-GO`. Syftet är att veta *vad* som
ska åtgärdas innan något förregistreras. Att förregistrera en åtgärd utan att känna
mekanismen vore att gissa.

Skript: `scripts/diagnos_kslump.py`. chr6 och chr18 rörs inte — testsiffran läses ur den
redan sparade `results/orakel_300_eval_20261202-150245.json`.

## Uppställningen

Samma mängdkonstruktion som `O3` (`select_m_persist_test` + GC-matchad `match_by_gc`,
`5:1`, GC-kaliper `±0,02`, distalt `> 2 kb` från TSS), speglad på `train` och `val`. Samma
tre frön, samma `cuda`, samma `pred_P21cSC`-kanal.

Tre punkter ger svaret. Om modellen presterar långt bättre på fönster den **sett** är det
överanpassning, och åtgärden är regularisering eller mer data. Om alla tre ligger nära
varandra är det ett tak, och regularisering hjälper inte.

## Utfall

| mängd | n pos/neg | AUROC | 95 %-CI (Hanley-McNeil) |
|---|---:|---:|---|
| **`train`** — modellen har sett dessa | 530/2 646 | **0,7819** | [0,758; **0,806**] |
| `val` — osedda, ingick aldrig i grinden | 64/320 | 0,7519 | [0,679; 0,824] |
| `test` — chr6/chr18, det uppmätta utfallet | 46/230 | 0,7474 | [0,661; 0,833] |

Spann: **`0,0345`**. Per frö på `train`: `0,8015` / `0,7525` / `0,7515`.

Båda kontrollerna beter sig som de ska:

- **GC ensamt:** `0,5008` (train) och `0,5000` (val). GC-matchningen fungerar — separationen
  kan inte komma från baskompositionen.
- **Uppmätt `P21cSC`:** `1,0000` i båda. Mängderna är de avsedda, per konstruktion. Detta
  säger ingenting om modellen, bara att vi mäter rätt sak.

## Slutsats

> **Modellen når inte `0,85` ens på de sekvenser den tränats på.**

> **RÄTTELSE 2026-12-02** (`docs/mal_vs_komposition_resultat.md` avsnitt 3): formuleringen
> ovan är missvisande och slutsatsen "tak" var för vid. Modellen hade sett dessa fönster
> **med regressionsmål**, men aldrig tränats på *denna diskriminering*. När samma förtränade
> vikter finjusteras på uppgiften stiger AUROC till **`0,8548`** — över `0,85`. Taket var
> alltså en egenskap hos den **frysta** modellen, inte hos arkitekturen och inte hos
> sekvensen. Listan "vad detta utesluter" nedan gäller därför inte som den står: den uteslöt
> åtgärder på fel grund. Det som mätningen faktiskt visade står kvar — skillnaden mellan sett
> och osett är liten, alltså ingen överanpassning.

Trainarmens övre konfidensgräns är `0,806`, alltså under kravet. Med `n = 530` är den punkten
väl upplöst (`SE = 0,0124`); kravet `0,85` ligger `5,5` standardfel över det uppmätta värdet.
Skillnaden mellan sett och osett är `0,0345` — mindre än `val`-armens eget halva
konfidensintervall.

Det är **inte** överanpassning. Det är ett tak.

### Vad detta utesluter

Följande åtgärder kan inte lyfta ett tak som redan gäller på träningsdatan, och ska därför
inte göras:

- hårdare regularisering, tidigare stopp, mindre modell
- fler GC-matchade negativ av samma slag
- större slumpfönsterpool (`Arm B`:s `≈ 126 000` fönster enligt `avgorbarhet_resultat.md`)
- fler frön i ensemblen

### Vad som återstår, och hur de skiljs åt

Tre förklaringar är kvar, och de är **inte** utbytbara gissningar — de går att skilja åt med
mätning:

1. **Arkitekturen.** `SmallCNN300` saknar kapacitet att representera skillnaden.
2. **Målvariabeln.** `P21cSC` är den glesaste kanalen i 300 bp-matrisen: öppen i bara
   `21,9 %` av giltiga träningsfönster, men med median `3,163` bland de öppna mot `1,178`
   för `P1SC`. En regressionsförlust över sex kanaler domineras då av nollor, och kanalen
   lär sig nära-noll överallt.
3. **Sekvensen.** `300 bp` bär helt enkelt inte distinktionen.

**Nästa experiment som skiljer (1)+(2) från (3):** träna en dedikerad binär klassificerare
direkt på denna diskriminering (`M_PERSIST` mot GC-matchad stängd, enbart `train`), och mät
på `val`. Slår den `0,78` tydligt är hindret målvariabeln eller sextaskarkitekturen, inte
sekvensen — och då finns en väg framåt. Når den inte heller dit, med samma indata och ett mål
som är exakt uppgiften, är `300 bp`-sekvensen i sig otillräcklig, och ingen
oraklearkitektur räddar AP3 utan nya data (`docs/experiment_som_saknas.md`).

Det experimentet ska förregistreras innan det körs, med upplösningen uträknad i förväg enligt
`docs/avgorbarhet_resultat.md` avsnitt 4.
