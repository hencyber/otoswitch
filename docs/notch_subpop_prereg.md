# Förregistrering: den Notch-responsiva subpopulationen som testmiljö

Skriven 2026-12-02, **före** all analys av GSE310785. Genombygge **mm10**.
`chr6`/`chr18` berörs inte av något kriterium här.

---

## 1. Vad detta är, och vad det inte är

GSE310785 (delserie av GSE327017, GEO 2026-04-30) är 10x multiome av **P0-kokleaexplantat**
behandlade med Notch-hämmare (CompE) eller vehikel (DMSO), två replikat vardera. Studien
definierar en **Notch-responsiv regenerativ subpopulation** av stödjeceller.

**Detta löser inte mognadsmålet.** Explantaten är neonatala, och ingenting i denna plan får
användas som om de vore vuxna. `orakel_300` står kvar som `NO-GO`, och ingen
kandidatgenerering startas (projektregel 1).

**De 30 kandidaterna kan inte mätas här.** De är syntetiska och har ingen uppmätt
tillgänglighet någonstans. Att påstå annat vore att hitta på. Vad som däremot går att pröva
är de två led som gör kandidatpoäng tolkbara alls:

1. **Gäller oraklet i detta cellsystem?** Nytt labb, ny metod (scATAC i stället för bulk
   ATAC), nytt celltillstånd.
2. **Är de regioner designen efterliknar öppna i de celler som faktiskt konverterar?**
   Hela AP3-logiken bygger på att klass 2-element kan återöppnas. Här finns för första
   gången celler som bevisligen byter öde.

## 2. Celltypsgrinden — och varför markörvalet står först

Den förra multiome-grinden (`GSE224563`, 2026-11-24) föll på för få celler och fel
vävnadssammansättning, och dess första kriterium gav rätt svar av fel skäl. Två lärdomar
tillämpas här **före** analys.

**Markörer får inte vara Notch-mål.** Detta är ett Notch-hämningsexperiment. `Hes5`, `Hes1`,
`Hey1` och `Heyl` undertrycks av behandlingen per konstruktion, och att använda dem som
stödjecellsmarkörer skulle få CompE-armens stödjeceller att försvinna som artefakt. Projektet
har redan straffats för exakt det felslutet en gång (`decisions.md`, noteringen om `Hes5` vid
P70). Även `Lfng` undviks: det är både en Notch-modulator och reporterlinjens gen.

Markörer som används, inga av dem kanoniska Notch-mål:

| roll | gener |
|---|---|
| stödjecell | `Sox2`, `Sox9`, `Slc1a3` |
| hårcell | `Atoh1`, `Pou4f3`, `Myo7a`, `Myo6` |
| icke-sensorisk kontroll | `Mpz` (Schwann), `Col1a1` (mesenkym) |

**Absoluta nivåer, inte anrikningskvoter.** Förra gången blev kvoten meningslös när alla
kluster annoterades som samma typ. Annotering sker på absoluta uttrycksnivåer per kluster.

### `N1` — finns tillräckligt med stödjeceller?

**Krav:** `≥ 500` celler annoterade som stödjeceller per behandlingsarm (replikat poolade).

> *Detta kriterium misslyckas om* explantaten, liksom `P70`-proverna, domineras av
> icke-sensorisk vävnad eller helt enkelt är för små. Då bär datan inte frågan, och inga
> fragmentfiler ska hämtas.

`500` är inte godtyckligt: pseudobulk över `500` celler med 10x multiomets typiska
fragmentdjup ger en täckningsprofil som närmar sig bulk, medan den förra grindens
`396–754` celler **totalt, alla celltyper** inte gjorde det.

### `N2` — finns den konverterande subpopulationen?

**Krav:** celler med stödjecellsidentitet **och** påslaget hårcellsprogram
(`Atoh1 > 0` och `Pou4f3 > 0`) ska utgöra en större andel i CompE än i DMSO
(Fishers exakta test, `p < 0,01`), och uppgå till `≥ 100` celler i CompE-armen.

> *Detta kriterium misslyckas om* konverteringen inte syns i våra händer med vår
> annotering. Studiens författare rapporterar den, så ett fall säger i första hand något om
> vår panel och vår klustring — precis som vid `P70` — och ska skrivas ut så, inte tolkas
> som att fyndet inte finns.

## 3. Vad som mäts om grinden håller

Pseudobulk-tillgänglighet byggs per population: `SC_DMSO`, `SC_CompE`, `tDC_CompE`
(konverterande), `HC`. Toppmatrisen i h5 används som den är; inga egna toppanrop.

### `P1` — gäller oraklet här? *(primärt)*

**Krav:** Spearman mellan oraklets `log2(P1SC / P1HC)` och den uppmätta
`log2(SC_DMSO / HC)`-kontrasten över gemensamma regioner ska vara `> 0` med
95 %-bootstrap-CI som utesluter noll, **och** slå alla fyra kontrollarmar
(naiv medelaktivitet, GC, permuterade etiketter, fel kontrast) med parad bootstrap.

> *Detta kriterium misslyckas om* oraklet inte överför till scATAC-pseudobulk. Då är varje
> uttalande om kandidater i detta system meningslöst, och punkt 2 nedan rapporteras utan
> orakelkoppling.

Ingen absolut tröskel på ρ sätts. Den externa valideringen mot GSE157398 gav `0,459` och
slumpregionsarmen visade att ρ beror starkt på regionurval; ett tak draget på en siffra här
vore en gissning med auktoritet (regel 13).

### `P2` — är designens målregioner öppna i de celler som konverterar? *(primärt)*

**Krav:** de klass 2-kärnor som AP3:s referensfördelning bygger på ska ha högre
pseudobulk-tillgänglighet i `tDC_CompE` än i `SC_DMSO` (parad Wilcoxon över regioner,
`p < 0,01`), och skillnaden ska överstiga den för GC-matchade kontrollregioner.

> *Detta kriterium misslyckas om* klass 2-elementen förblir stängda även i celler som
> bevisligen byter öde. Då är AP3:s premiss — att dessa element är rätt mål att återöppna —
> inte stödd ens i det mest gynnsamma system som finns mätt, och det är ett tungt negativt
> besked om designstrategin.

## 4. Vad som inte får sägas oavsett utfall

- Ingenting om **vuxna** stödjeceller. Explantaten är P0.
- Ingenting om att kandidaterna fungerar. De är inte mätta.
- `orakel_300` förblir `NO-GO`.

Negativt utfall är ett giltigt utfall (projektregel 1). Ett fall på `P2` är det mest
informativa, eftersom det träffar designpremissen och inte bara ett modellval.
