# Resultat: grinden N1/N2 — datan räcker, min definition gjorde det inte

Förregistrering `9eca0ee` (`docs/notch_subpop_prereg.md`), skript committat `9dca3f5` före
körning, resultat `results/grind_notch_subpop_20261202-172139.json`. Genombygge mm10,
verifierat i h5-filerna. `chr6`/`chr18` berörs inte.

## 1. Utfall

| kriterium | krav | utfall | status |
|---|---|---|---|
| `N1` tillräckligt med stödjeceller | `≥ 500` per arm | CompE `36 833`, DMSO `21 164` | **PASS** |
| `N2` konverterande subpopulation | `p < 0,01` och `≥ 100` celler i CompE | `68` mot `32`, `OR = 1,22`, `p = 0,204` | **FAIL** |

Datamängden är i en helt annan storleksordning än den som fällde den förra
multiome-grinden: `18 101`–`20 000` celler per prov mot `396`–`754` **totalt** vid P70.

## 2. `N2` föll på min egen definition — verifierat enligt regel 12

Två saker gjorde utfallet otolkbart, och båda är mina:

**Annoteringen var trasig.** `96,8 %` av alla celler annoterades som stödjecell. Orsaken är
att argmax över råa markörmedelvärden gynnar den bredast uttryckta uppsättningen:
`Sox2`/`Sox9`/`Slc1a3` ligger på `0,28`–`1,09` i *varje* kluster medan hårcellsmarkörerna
ligger på `0,13`–`0,59` utom i ett. Det är **exakt** samma fel som dokumenterades vid P70
2026-11-24, där alla sex kluster fick samma etikett.

Med baslinjekorrigerad poängsättning (`scanpy.tl.score_genes`, som jämför varje
marköruppsättning mot gener med liknande uttrycksnivå) ser det annorlunda ut:

| prov | stödjecell | hårcell | Schwann | mesenkym |
|---|---:|---:|---:|---:|
| CompE_rep1 | 13 261 | 1 007 | **3 695** | 138 |
| CompE_rep2 | 16 207 | 688 | 3 105 | 0 |
| DMSO_rep1 | 9 936 | 3 022 | 3 832 | 0 |
| DMSO_rep2 | 4 459 | 168 | 835 | 153 |

Min ursprungliga annotering gav **noll** Schwannceller i tre av fyra prov. Den dolde en
femtedel av cellerna.

**Kriteriet mätte fel sak.** `N2` krävde celler med *stödjecellsidentitet* **och** påslaget
hårcellsprogram. Men en cell som håller på att konvertera slutar per definition se ut som en
stödjecell — de dubbelpositiva cellerna annoteras som hårceller. Kriteriet valde därför ut en
tunn skiva mitt i övergången, och var helt beroende av var annoteringens gräns råkar hamna.
`9` sådana celler i CompE_rep1, `0` i DMSO_rep1.

Det är trettonde gången i projektet ett förregistrerat kriterium visar sig mäta en annan
storhet än den avsedda. Det skrevs samma dag.

## 3. Diagnosen räddar inte utfallet

Med den korrigerade annoteringen och en definition som inte kräver identitet mitt i
övergången — andelen celler med påslaget hårcellsprogram (`Atoh1 > 0` och `Pou4f3 > 0`),
oavsett annotering:

| arm | celler | HC-program | andel |
|---|---:|---:|---:|
| CompE | 38 101 | 499 | **1,310 %** |
| DMSO | 22 405 | 251 | 1,120 % |

`OR = 1,17`, `p = 0,0225` — i rätt riktning, men under den förregistrerade nivån `α = 0,01`
och en liten effekt.

**Och en motsägelse som måste stå utskriven:** med den korrigerade annoteringen har
DMSO_rep1 `3 022` hårceller mot CompE:s `1 007` och `688`. Fler hårceller i kontrollen är
motsatsen till vad Notch-hämning ska ge. Det talar för att vår klusterannotering fortfarande
inte är tillförlitlig i den här vävnaden — explantat innehåller sannolikt ett kontinuum
snarare än skarpa typer — och det är ett skäl att **inte** fortsätta justera definitioner.

> Projektets beslutslogg bär dessutom en notering om omkastade etiketter i `GSE224563`:s
> DAPT-prover. Jag har **inte** mätt något som visar att något liknande gäller här, och
> påstår det inte. Det nämns bara som skäl att hämta författarnas egen annotering i stället
> för att fortsätta gissa.

## 4. Vad som gäller nu

`N2` står som **FAIL**. Den förregistrerade läsningen gäller ordagrant: *"ett fall säger i
första hand något om vår panel och vår klustring"* — och den läsningen visade sig vara rätt.

**Men grindens formella utfall, "datan bär inte frågan", är inte stött.** `N1` passerade med
god marginal. Det är inte datan som brister utan vår förmåga att avgränsa subpopulationen med
en handskriven markörpanel.

**Nästa steg är inte fler definitioner.** Att fortsätta pröva avgränsningar tills en ger
`p < 0,01` är precis den statistikshopping förregistreringen finns för att hindra.
Författarna har gjort annoteringen i sin artikel; den finns inte i GEO-serien som
tilläggsfil. Rätt väg är att få tag på den — ur artikelns tilläggsmaterial eller från
författarna — och bygga vidare på deras cellindelning. Då prövar `P1` och `P2` det de ska
pröva: om oraklet gäller i deras subpopulation, inte om vi kan återskapa deras klustring.

`orakel_300` står kvar som `NO-GO`. Inget sägs om vuxna celler — explantaten är P0. Inget
sägs om kandidaterna; de är syntetiska och inte mätta här.
