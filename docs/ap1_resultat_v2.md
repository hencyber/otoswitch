# AP1 Test 1 — omkörning med korrigerat fönster

**Körning:** `results/ap1_test1_20261122-203552.json`
**Utfall mot de förregistrerade kriterierna: fortfarande NO-GO.**

## Vad som ändrades — och vad som inte gjorde det

Endast en sak: fönsterbredden gick från 131 072 bp (±65,5 kb) till 524 288 bp (±262 kb).

Det är **inte** en justering efter utfall. Analysplanen har hela tiden sagt "±500 kb runt
Atoh1"; koden körde ±65,5 kb. PNAS-bilagorna visade att åtta av nio kartlagda Atoh1-enhancers
låg utanför det fönster koden faktiskt använde, båda klass 2-enhancerna inräknade. Koden
rättades till planen. **Inga trösklar har rörts.**

Slumpfönstrens centrum hålls nu fasta via `RANDOM_MARGIN`, oberoende av fönsterbredd.

## Resultat, sida vid sida

| arm | ±65,5 kb | ±262 kb |
|---|---|---|
| **Huvudsignal SC vs HC** | +0,190 | **+0,239** |
| Kontroll: naiv medelaktivitet | +0,163 | +0,175 |
| Kontroll: fel celltyp | −0,066 | −0,116 |
| Kontroll: sekvens-GC | +0,104 | +0,064 |
| Kontroll: permuterade etiketter | +0,010 | +0,010 |

n = 5 899 bins (mot 2 052).

| kriterium | ±65,5 kb | ±262 kb |
|---|---|---|
| ρ ≥ 0,30 | FAIL (0,190) | **FAIL (0,239)** |
| CI utesluter noll | PASS | PASS |
| Slår alla kontrollarmar | FAIL | **PASS** |

**Utfall: NO-GO.** Huvudmåttet ligger under den förregistrerade tröskeln. Två av tre kriterier
räcker inte — det var hela poängen med att sätta tre.

## Det som faktiskt förbättrades

Per fönster, körning 1 mot körning 2:

| | ±65,5 kb | ±262 kb |
|---|---|---|
| median ρ | **+0,016** | **+0,192** |
| spann | −0,350 … +0,414 | **+0,023 … +0,454** |
| negativa fönster | 5 av 11 | **0 av 11** |

I den första körningen spred slumpfönstren symmetriskt kring noll, och den poolade signalen
kom mest från skillnader *mellan* fönster. Nu är **samtliga elva fönster positiva**. Det
tidigare mönstret var alltså till stor del ett artefakt av för smala fönster och för få bins
per fönster — inte enbart frånvaro av signal.

Modellen bär alltså en svag men konsekvent celltypsignal som nu går att skilja från den naiva
baslinjen (CI 0,213–0,264 mot 0,150–0,201, icke-överlappande). Den är fortfarande för svag för
att bygga AP2 på.

## Efterhandsfynd — hypotes, inte resultat

Vid de 70 bins som överlappar de kartlagda Atoh1-enhancerna är ρ = **+0,737** [0,607, 0,806].

Det är den starkaste signalen vi sett, och det är frestande att rubricera den. Den duger inte
som resultat, av tre skäl:

1. **Efterhandsanalys.** Armen fanns inte i den förregistrerade planen. Den lades till efter att
   enhancerkoordinaterna blivit kända.
2. **Ett enda lokus.** Endast Atoh1-fönstret innehåller kartlagda enhancers. Atoh1 var redan
   uteliggaren i körning 1 (+0,414 mot median +0,016).
3. **n = 70 bins.** Litet, och alla från samma region.

Den är däremot en bra **hypotes**: att modellen är avsevärt bättre vid verkliga regulatoriska
element än över genomet i stort. Det är testbart — men måste förregistreras och köras över
många loci innan det får kallas något.

## Beslut

Oförändrat: **No-Go för AP2 på AG2-spåret.** Plan B står fast.

Två körningar, samma kriterier, samma slutsats. Den andra körningen rättade ett verkligt
implementationsfel och gav ett tydligt bättre resultat — men inte tillräckligt bra. Att
0,239 < 0,30 är hela skillnaden mellan ett förregistrerat beslut och ett efterhandsnarrativ.
