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

---

# Körning 2026-12-02: `P1` och `P2` på författarnas cellindelning

Förregistrering `9eca0ee`, tillägg `343ac54`/`bcd6a85`, läckagespärren `T6` `3488327`.
Skript `054290f`, kört **efter** att allt ovanstående committats.
Rapport: `results/notch_p1p2_20261202-223458.json`. Genombygge **mm10**, läst ur h5-filernas
egen `genome`-kolumn och kontrollerat med en assertion, inte antaget.

## 1. Aggregeringen fungerade, och den kostade nästan ingenting

T5:s hinder — fyra prov utan ett enda gemensamt toppintervall — löstes genom aggregering
till projektets 1 000 bp-konsensusfönster. Andelen räkningar som landade i ett fönster:

| population | celler | toppräkningar | i fönster | andel |
|---|---:|---:|---:|---:|
| `SC_DMSO` | 881 | 7 519 024 | 7 323 540 | 97,4 % |
| `SC_CompE` | 1 632 | 10 851 733 | 10 511 418 | 96,9 % |
| `HC_DMSO` | 238 | 1 492 972 | 1 446 568 | 96,9 % |
| `HC_CompE` | 671 | 4 062 162 | 3 930 516 | 96,8 % |
| `tDC_CompE` | 139 | 889 796 | 865 377 | 97,3 % |

Att `97 %` av räkningarna faller inom fönster från en **annan** datamängd är i sig en
observation: GSE150010:s konsensusfönster täcker nästan all tillgänglighet som 10x ARC
anropar i P0-koklea. Den förväntade förlusten på toppankring (`T5`) gäller alltså var
signalen *mäts*, inte hur mycket av den som går förlorad.

Varje streckkod i annoteringen återfanns i rätt h5-fil (assertion i skriptet, inte en
stickprovskontroll). Suffixmappningen i `T1` bekräftades oberoende: `orig.ident` är
ett-till-ett mot suffixet. Kolumnen `replicate` i h5ad:en är **inte** ett replikatnummer
utan ett löpnummer (1–1217) och används inte.

## 2. `P1` — **PASS**. Oraklet överför, och memoreringen är försumbar

Läget `max` (en topp till det fönster den överlappar mest), valideringskromosomerna
`chr13`/`chr9`, `n = 7 882` fönster:

| arm | ρ mot uppmätt `log2(SC_DMSO/HC_DMSO)` | parad marginal mot huvudsignalen |
|---|---:|---|
| **huvudsignal** `log2(P1SC/P1HC)` | **+0,3462** [+0,3263; +0,3659] | — |
| naiv medelaktivitet | −0,1082 | +0,2382 [+0,2074; +0,2703] |
| fel kontrast (`P21cSC/P21uSC`) | −0,1393 | +0,2073 [+0,1820; +0,2352] |
| GC-halt | −0,1489 | +0,1973 [+0,1725; +0,2211] |
| permuterade etiketter | −0,0080 | — |

Alla fyra kontrollarmar slås med **parad** bootstrap, vars CI utesluter noll i samtliga
fall. Kriteriet är uppfyllt ordagrant.

**Den siffra `T6` fanns till för:**

| skikt | n | ρ |
|---|---:|---:|
| `val` (`chr13`/`chr9`, kriteriebärande) | 7 882 | +0,3462 |
| `train` (diagnostik, oraklets träningsfönster) | 64 267 | +0,3559 |

Skillnaden är `0,0097`. Memoreringen blåser alltså upp talet med under en hundradel, och
den läcka `T6` stängde fanns i uppställningen men inte i utfallet. Det är värt att ha mätt:
utan spärren hade `+0,3559` rapporterats utan att någon kunnat veta hur mycket av det som
var minne. Spärren kostade inget och gjorde talet tolkbart.

Tilldelningsregeln styr inte utfallet. Läget `alla` (varje topp till alla fönster den
överlappar) ger `ρ_val = +0,2982` [+0,2775; +0,3172] och slår samma fyra kontroller. Lägre,
som väntat av dubbelräkningen, men samma slutsats.

**Vad `P1` betyder.** Oraklet tränades på bulk-ATAC från ett labb (Segil, GSE150010, P1/P21)
och överför till 10x-multiome-scATAC från ett annat labb, i P0-explantat, med `ρ ≈ 0,35` på
kromosomer det inte tränats på. Jämför den tidigare externa valideringen mot GSE157398
(`ρ = 0,459`) — som dock beräknades över alla kromosomer, träningskromosomerna inbegripna,
och alltså bär exakt den memorering som mätts här till `0,0097`. De två talen är nu
jämförbara på ett sätt de inte var förut.

`chr6`/`chr18` är orörda. Testmängdens budget står kvar på två användningar.

## 3. `P2` — **FAIL**. Och kriteriet mätte fel sak

Pre-registrerat utfall, båda tilldelningslägena:

| läge | klass 2-fönster | median `log2(tDC_CompE/SC_DMSO)` | GC-matchad kontroll | skillnad |
|---|---:|---:|---:|---:|
| `max` | 2 607 | **−0,5815** | −0,2052 | −0,3763 [−0,4453; −0,2638] |
| `alla` | 3 045 | −0,5175 | −0,2155 | −0,3020 [−0,3768; −0,2312] |

Wilcoxon `p = 5,2 × 10⁻⁹¹` (`max`). Klass 2-kärnorna är alltså inte bara oförändrade i den
konverterande cellen — de är **mindre** tillgängliga där än i obehandlade stödjeceller, och
mer så än GC-matchade kontroller. `P2` faller.

Förregistreringen skrev i förväg att ett fall vore *"ett tungt negativt besked om
designstrategin"*. **Den tolkningen håller inte, och dras tillbaka.** Skälet står i
klass 2-definitionens fjärde villkor.

### Diagnos (post hoc, `scripts/notch_p2_diagnos.py`, commit `4c861c0`, resultat `results/notch_p2_diagnos_20261202-223902.json`)

Tre förklaringar prövades innan utfallet fick betyda något (projektregel 12).

**A. Urvalsartefakt? Nej.** `tDC`-armen är `8,4×` tunnare än `SC`-armen och klass 2-fönster
är högsignalfönster, så ett täckningskrav på summan kunde ge skendepletering i den tunna
armen. Kontrollerna matchades därför om på `SC_DMSO`-signal i stället för på GC — exakt
samma baslinje, `median 0,7702` i båda grupperna. Skillnaden blev `−0,3760`
[−0,4472; −0,2685], alltså oförändrad från `−0,3763`. Korrelationen mellan `SC`-signal och
log-kvoten i poolen är `−0,0540`. Artefakten finns, men är två tiopotenser för liten att
förklara fyndet.

**B. Var klass 2 redan öppet? Ja.** Median normaliserad `SC_DMSO`-signal i klass 2-fönster
är `0,7702` mot `0,5028` i poolen. `67,9 %` av klass 2-fönstren ligger över poolens median
och `36,2 %` över dess övre kvartil. Kriteriets felscenario — *"klass 2-elementen förblir stängda"* — förutsatte en
stängd utgångspunkt. Explantaten är P0, och klass 2 är per definition öppet då. Kriteriet
begärde alltså en ökning från en redan hög nivå, utan att något biologiskt argument sagt
varför den ökningen skulle komma.

**C. Vad klass 2 är.** Villkor 4 i definitionen
(`docs/klass2_genomtackande_prereg.md`, commit `ef05308`) är **SC-selektivitet**:
`log2((P1SC + golv)/(P1HC + golv)) ≥ 0,585`. Mängden är konstruerad som
stödjecellselement som är stängda i hårceller. Och den beter sig så även här:

| jämförelse | n | median `log2` i klass 2 | pool | skillnad |
|---|---:|---:|---:|---:|
| `SC_DMSO` / `HC_DMSO` | 2 625 | **+1,5856** | +0,0895 | +1,4962 |
| `SC_CompE` / `HC_CompE` | 2 779 | +1,1032 | +0,0184 | +1,0848 |
| `SC_DMSO` / `tDC_CompE` | 2 607 | +0,5815 | +0,1309 | +0,4506 |
| `tDC_CompE` / `HC_DMSO` | 724 | +0,7943 | −0,0385 | +0,8328 |

Alla `p < 10⁻⁴³`. `P2` bad alltså SC-identitetselement att **öppnas mer** i celler som
lämnar SC-identitet. Det är fel riktning, och det var fel riktning redan när kriteriet
skrevs — regel 13:s feltyp, den här gången ärvd från regionmängdens egen definition i
stället för från en tröskel.

## 4. Vad körningen faktiskt visade

Två fynd, inget av dem det `P2` frågade om.

**Klass 2-definitionen replikerar i oberoende data.** Den byggdes på bulk-ATAC från ett labb
vid P1 med en egen, deklarerad avvikelse från artikelns definition. Här håller den i ett
annat labbs 10x-multiome vid P0: `+1,5856` mot poolens `+0,0895` i `SC/HC`-kontrasten. Det
var inte givet, och det är första gången mängden prövats mot data den inte härletts ur.

**Den konverterande cellen ligger mellan stödjecell och hårcell på klass 2-axeln.**
`SC → tDC` är `+0,58` och `tDC → HC` är `+0,79`, båda specifika mot pool. `rDC` har alltså
stängt ned en del av sitt klass 2-program men inte hela. Det är vad en
transdifferentierande cell ska se ut som, uppmätt på just de element designen handlar om.

**Och den begränsning som följer:** vid P0 är klass 2 öppet i stödjeceller (`0,77` mot
poolens `0,50`), och de konverterar ändå inte utan Notch-hämning — `rDC` är `0,44 %` av
DMSO-cellerna mot `5,69 %` i CompE. **Öppet klass 2 är därmed inte tillräckligt för
konvertering.** Det motsäger inte AP3, som siktar på att öppna klass 2 i *mogna*
stödjeceller där de är stängda, men det säger att en enhancer som enbart återöppnar klass 2
inte kan förväntas räcka. Ett Notch-frisläppande steg behövdes här, i celler där elementen
redan var öppna.

## 5. Vad som inte får sägas, och inte sägs

- Ingenting om **vuxna** stödjeceller. Explantaten är P0, och `P1`:s `ρ = 0,3462` gäller
  P0-explantat mot ett orakel tränat på P1/P21.
- Ingenting om att de 30 kandidaterna fungerar. De är syntetiska och inte mätta här.
- `orakel_300` står kvar som **NO-GO**. Ingenting i den här körningen rör den frågan.
- `N2` står kvar som **FAIL**, och `P2` står kvar som **FAIL**. Ingen tröskel har ändrats.
  Det som dragits tillbaka är `P2`:s förregistrerade *tolkning*, inte dess utfall.
