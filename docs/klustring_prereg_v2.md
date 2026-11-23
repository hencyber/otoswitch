# Klustringens godkännandekriterier, version 2 — förregistrering

**Låses av commiten som inför denna fil.**

## Vad som ändras, och vad som inte gör det

**Klustringen själv ändras inte.** Samma kod, samma upplösning (0,2), samma frö (10), samma
filtrering. Endast godkännandekriterierna skrivs om.

Version 1 (`61397a9`) krävde 2× separation åt båda håll och föll på stödjecellssidan (1,48×).
Det kravet var biologiskt naivt: vid P2 härstammar hårceller nyligen från stödjecellsliknande
föregångare, och *Sox2* uttrycks i hårcellsprekursorer. Att kräva att hårceller ska sakna
stödjecellstillgänglighet är att kräva symmetri av en asymmetrisk biologi.

## Ärlighet om blindhet

**Jag har sett panelmedelvärdena per kluster från version 1.** Jag vet att hårcellspanelen
gav 5,07× och stödjecellspanelen 1,48×.

**Jag har inte sett enskilda markörers värden per kluster.** Kriterierna nedan bygger
uteslutande på enskilda markörer, vars per-klustervärden är oberäknade när detta skrivs.
Testet är därmed blint i den del som avgör.

Kriterierna är valda efter vad markörerna betyder biologiskt — inte efter vilka siffror som
skulle passera.

## Kriterier, var och en med sitt misslyckandescenario

Enligt regel 13 i CLAUDE.md följs varje kriterium av ett konkret scenario där det faller.

**1. *Ocm* i hårcellsklustret ≥ 3× stödjecellsklustret.**
Oncomodulin är ett terminalt yttre-hårcellsprotein som inte uttrycks i stödjeceller.
*Detta kriterium misslyckas om* hårcellsklustret i själva verket är en blandning av
stödjeceller och enstaka hårceller, eller består av omogna prekursorer som ännu inte öppnat
terminala hårcellsgener — då når Ocm inte 3×.

**2. *Slc26a5* i hårcellsklustret ≥ 3× stödjecellsklustret.**
Prestin, terminal markör för yttre hårceller. Oberoende av Ocm.
*Detta kriterium misslyckas om* hårcellsklustret domineras av inre hårceller eller av
odifferentierade celler — då uteblir prestinsignalen trots att Ocm kan finnas.

**3. *Hes5* i stödjecellsklustret ≥ 2× hårcellsklustret.**
Notch-målgen, aktiv i stödjeceller och aktivt nedtryckt i hårceller. Delas **inte** med
hårcellsprekursorer, till skillnad från Sox2.
*Detta kriterium misslyckas om* stödjecellsklustret i själva verket är progenitorer eller
omogna hårceller — då är Notch-signaleringen inte påslagen.

**4. *Prox1* i stödjecellsklustret ≥ 1,5× hårcellsklustret.**
Pelar- och Deiterceller, alltså de stödjeceller OtoSwitch riktar sig mot. Lägre tröskel än
Hes5 eftersom Prox1 uttrycks i en delmängd av stödjecellerna.
*Detta kriterium misslyckas om* stödjecellsklustret domineras av laterala eller mediala
stödjeceller utanför Cortis organ.

**5. Varken klustret har mesenkym eller Schwann som högsta panelpoäng.**
*Detta kriterium misslyckas om* FACS-sorteringen släppt igenom så mycket förorening att ett
kluster domineras av icke-sensoriska celler. (Känt utfall från version 1: båda klustren har
sensorisk panel högst. Redovisas som redan uppfyllt, inte som belägg.)

**6. Minst 150 celler i vartdera klustret.**
*Detta kriterium misslyckas om* klustringen splittrat celltyperna i många små kluster, vilket
skulle göra pseudobulk-signalen för brusig.

## Sox2 utesluts ur kriterierna

*Sox2* uttrycks både i stödjeceller och i hårcellsprekursorer och kan därför inte skilja dem
åt vid P2. Den ingår fortfarande i annoteringspanelen men inte i något godkännandekriterium.

## Därefter

Passerar klustringen görs den externa valideringen om på de två klustren, med **exakt samma
mått, kontrollarmar och tröskel** som tidigare (ρ ≥ 0,25, slår alla fyra kontrollarmar).

Faller klustringen står tredjedelsdelningen kvar, och detta blir ett andra dokumenterat
misslyckat försök. Ingen tredje omgång.
