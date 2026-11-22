# Egen klustring av scATAC-datan — resultat

**Förregistrering:** commit `61397a9`.
**Utfall: FÖRKASTAD** mot kriterierna. Tredjedelsdelningen står kvar som huvudanalys.

## Resultat

1 024 celler och 100 726 toppar efter filtrering. LSI-komponent 1 korrelerade med
sekvensdjup (r = 0,69) och uteslöts, som förregistrerat. Leiden med författarnas egen
upplösning (0,2) och frö (10) gav fyra kluster.

Markörpoäng per kluster, djupnormaliserat ×10⁻⁴:

| kluster | n | hårcell | stödjecell | mesenkym | Schwann | annotering |
|---|---|---|---|---|---|---|
| 0 | 439 | 0,879 | **6,000** | 0,215 | 0,267 | stödjecell |
| 1 | 57 | 0,788 | 3,629 | 1,204 | 0,521 | stödjecell |
| 2 | 143 | 0,240 | 5,042 | 0,279 | 0,187 | stödjecell |
| **3** | **385** | **4,456** | 4,043 | 0,243 | 0,203 | **hårcell** |

| riktning | separation | krav | utfall |
|---|---|---|---|
| hårcellsmarkörer, HC-kluster mot SC-kluster | **5,07×** | ≥ 2× | PASS |
| stödjecellsmarkörer, SC-kluster mot HC-kluster | **1,48×** | ≥ 2× | **FAIL** |

## Vad som faktiskt hände

**Klustringen fungerade bra.** Hårcellsseparationen är 5,07× — klart bättre än
tredjedelsdelningens 2–3,5×, och klustret innehåller 385 celler. Mesenkym och Schwannceller
avskiljs tydligt (kluster 1 har förhöjd mesenkympoäng).

**Kriteriet var fel sorts krav.** Jag krävde 2× separation i *båda* riktningarna. Men
stödjecellsmarkörerna är inte hårcellsexklusiva åt andra hållet: vid P2 härstammar hårceller
nyligen från stödjecellsliknande föregångare, Sox2 uttrycks i hårcellsprekursorer, och
kromatintillgänglighet släpar efter uttryck. Att kräva att hårceller ska ha låg
*stödjecells*-tillgänglighet är biologiskt naivt.

Symmetriskt krav på en asymmetrisk biologi.

## Konsekvensen gäller ändå

Förregistreringen säger: *"Ej uppfyllt → klustringen förkastas, tredjedelsdelningen står kvar
som huvudanalys."*

**Det gäller.** Jag kör inte om med ändrat kriterium idag. Den externa valideringen står på
tredjedelsdelningen med sitt befintliga förbehåll, och klustringen är ett dokumenterat
misslyckat försök att förbättra den.

## Mönstret, som är värt mer än resultatet

Detta är **tredje gången idag** ett kriterium jag skrivit visar sig mäta fel sak:

| nr | kriterium | felet |
|---|---|---|
| 1 | slumpdelning ska ge \|ρ\| < 0,10 | absolut tak på nollfördelningen i stället för jämförelse mot den |
| 2 | HC-gruppen ska vara anrikad på Myo6/Myo7a | markörer valda utan att kontrolleras |
| 3 | kluster ska separera 2× i båda riktningar | symmetriskt krav på asymmetrisk biologi |

Alla tre skrevs i god tro, före beräkning, och alla tre var **fel sorts krav** — inte för
hårda eller för milda, utan riktade mot fel storhet.

Förregistrering skyddar mot att flytta målstolpen efteråt. Den skyddar inte mot att rita den
på fel ställe från början. Det senare kräver något annat: att kriteriet motiveras biologiskt
innan det skrivs, inte bara matematiskt.

**Konkret åtgärd framåt:** varje förregistrerat kriterium ska ha en mening som börjar
*"Detta kriterium misslyckas om..."* och beskriver ett konkret, verkligt scenario. Går den
meningen inte att skriva är kriteriet inte genomtänkt.

## Om klustringen ska användas

Den behöver en **ny förregistrering** med ett biologiskt motiverat kriterium — rimligen
asymmetriskt: stark separation på hårcellsmarkörer, och för stödjecellssidan ett krav som tar
hänsyn till att markörerna delas med hårcellsprekursorer.

Klustertillhörigheten sparades inte, eftersom utfallet blev förkastat.
