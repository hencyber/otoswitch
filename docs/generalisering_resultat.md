# Resultat: finjusteringen är kontrastspecifik — och förstör den avgörande skillnaden

Förregistrering `7328a9a` (`docs/generalisering_prereg.md`), skript committat `176317f`
före körning, resultat `results/generalisering_20261202-164748.json`. Genombygge mm10.
**`chr6`/`chr18` rördes inte**, vilket var hela poängen.

## 1. Utfall

`A` = fryst förtränad ensemble. `A′` = samma vikter finjusterade på `M_PERSIST` mot
`K_slump`, och ingenting annat. Båda poängsätter `pred_P21cSC`, out-of-fold, på samma
`530` positiva.

| negativ klass | sedd i finjusteringen | `A` fryst | `A′` | **vinst** | 95 %-CI | r |
|---|---|---:|---:|---:|---|---:|
| `K_slump` GC-matchad stängd | **ja** | 0,7819 | 0,8548 | **+0,0728** | [+0,0543; +0,0921] | 0,586 |
| **`M_TRANSIENT`** neonatalt öppen, moget stängd | nej | 0,6856 | **0,5063** | **−0,1793** | [−0,2147; −0,1451] | 0,452 |
| `K_blandad` dinukleotidblandad | nej | 0,8084 | 0,8142 | +0,0058 | [−0,0139; +0,0248] | 0,619 |
| `BRAIN_open` CNS-öppna | nej | **0,2644** | 0,6683 | +0,4039 | [+0,3836; +0,4235] | 0,231 |

**Kontroll av återskapandet:** vinsten mot `K_slump` blev `+0,0728` mot väntat `+0,0729`
(tolerans `0,01`). Uppställningen återger alltså exakt den tidigare mätningen, så
jämförelserna nedan vilar på samma modell.

| kriterium | krav | utfall | status |
|---|---|---|---|
| `G1` håller mot `M_TRANSIENT` | `≥ +0,0365`, CI utesluter noll | **`−0,1793`** [−0,2147; −0,1451] | **FAIL** |
| `G2` CNS-exklusivitet inte sämre | CI utesluter noll positivt | `+0,4039` [+0,3836; +0,4235] | **PASS** |
| `G3` arrangemang mot sammansättning | deskriptivt | `+0,0058` [−0,0139; +0,0248] | — |

## 2. `G1` föll värre än misslyckandescenariot förutsåg

Förregistreringen räknade med att vinsten kunde **utebli** mot `M_TRANSIENT`. Den uteblev
inte — den **vändes**. Den frysta modellen skiljer mogna persistenta från neonatalt
transienta enhancers med `AUROC = 0,6856`. Efter finjustering är samma förmåga
`0,5063`, alltså slantsingling.

Det är den enda skillnad som betyder något för projektet. `M_TRANSIENT`-sekvenserna **är**
öppna — i neonatal stödjecell — men stängda vid mognad. Det är exakt den förväxling ett
designorakel måste klara, och finjusteringen raderade förmågan att göra den.

Samtidigt tillför finjusteringen ingenting mot dinukleotidblandade kopior (`+0,0058`, CI
innehåller noll). Vinsten mot `K_slump` är alltså varken arrangemangskänslighet eller
mognadsspecificitet. Den ligger på en grövre axel — "sekvens som liknar öppet kromatin" mot
"stängd genomisk bakgrund" — och den axeln dränkte mognadsaxeln.

**`0,8548` var inget framsteg mot ett designorakel.** Det var en bättre öppenhetsdetektor.

## 3. Ett nytt fynd om den frysta modellen: `AUROC = 0,2644` mot CNS

Den frysta sexkanalsmodellen rangordnar `BRAIN_open`-fönster **högre** på `pred_P21cSC` än
äkta mogna kokleära enhancers, i `73,6 %` av paren. Det är inte en svaghet — det är fel
riktning.

**Detta motsäger inte `O3`:s fjärde delkrav** (`AUROC = 0,6343` på test), och de två talen
får inte ställas mot varandra: `O3` mätte kontrasten
`log2((pred_P21cSC + 0,01) / (pred_BRAIN_P0_ATAC + 0,01))`, medan tabellen ovan mäter
`pred_P21cSC` ensamt. Olika statistikor på olika mängder. Att `BRAIN`-kanalen räddar
rangordningen betyder dock att `P21cSC`-kanalen **på egen hand** inte bär någon
CNS-exklusivitet alls — och en generator som optimerar en funktion av `pred_P21cSC` måste
därför bära en explicit CNS-spärr, inte förlita sig på kanalen.

Finjusteringen lyfte den siffran till `0,6683` (`G2` PASS), men från ett utgångsläge som var
sämre än slumpen.

## 4. Vad detta sparade

Förregistreringens avsnitt 5 sade i förväg: vid `G1` FAIL ska testmängden **inte** spenderas.
Det är nu den bindande följden.

Hade nästa steg i stället varit det uppenbara — att pröva den finjusterade modellen på
`chr6`/`chr18` — hade vi med stor sannolikhet fått en siffra nära eller över `0,85` på
`K_slump`-kontrasten, kallat det framsteg, och förbrukat tredje användningen av den
undanhållna mängden på en modell som är **sämre** på projektets egentliga fråga. Den
felslutsatsen kostade ingenting, därför att den billigare frågan ställdes först.

## 5. Vad som nu är känt

- Finjustering mot stängd DNA ger `+0,073` på den tränade kontrasten, `+0,006` mot
  blandade kopior, och `−0,179` på mognadsförväxlingen. Vinsten är kontrastspecifik.
- Den frysta modellens `pred_P21cSC` bär **negativ** CNS-exklusivitet (`0,2644`), vilket bara
  döljs av `BRAIN`-kanalen i `O3`:s kontrastmått.
- Den frysta modellen är, mot `M_TRANSIENT`, **bättre** (`0,6856`) än den finjusterade
  (`0,5063`). Det är första gången en mätning i projektet talar för att **mindre** träning på
  en närliggande uppgift är bättre.
- `orakel_300` står kvar som `NO-GO`. Ingen kandidatgenerering startas (projektregel 1).

**Vägen framåt går inte via mer finjustering av detta orakel.** Varje försök att lyfta
`K_slump`-separationen har hittills kostat mognadsspecificitet. Det som fattas är inte en
bättre förlustfunktion eller fler negativ, utan mätdata som skiljer mogna från neonatala
tillstånd i samma celltyp — vilket är precis vad `docs/experiment_som_saknas.md` specificerar.
