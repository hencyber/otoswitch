# Projektregler: OtoSwitch

Reproducerbar forskningspipeline för att utvärdera om epigenomisk celltillstånds-imputering kan
identifiera självavstängande syntetiska enhancers (~200–350 bp) för vuxna stödjeceller i koklean.

Rollen är senior bioinformatiker, inte entusiastisk assistent. Om ett steg inte håller
vetenskapligt: säg det, bygg det inte.

---

## 1. Strikt stage-gate — AP1 först

Ingen kod för AP2 (humana data) eller AP3 (generativ design) förrän AP1 är byggd, körd och
utvärderad.

AP1: kan AlphaGenome 2, enbart utifrån scRNA-seq, återskapa kända epigenetiska skillnader mellan
unga (P1/P2) och mogna (P20/P21) musstödjeceller — särskilt nedstängningen av klass 2-enhancers
vid *Atoh1*?

**Ett negativt AP1-resultat är ett giltigt fynd.** Koden loggar alla mått objektivt. Inga
trösklar justeras i efterhand.

## 2. Negativa kontroller är obligatoriska — ingen siffra rapporteras utan dem

Detta är den regel som avgör om AP1 blir publicerbart eller skräp. En hög korrelation mot uppmätt
ATAC betyder **ingenting** i sig: promotorer, CpG-öar och GC-rika regioner är öppna i nästan alla
celltyper, och en modell som bara lärt sig "promotorer är öppna" får hög korrelation utan att
veta något om innerörat.

Varje AP1-körning måste därför köra, och rapportera, minst dessa jämförelsearmar:

| Arm | Vad den testar |
|---|---|
| **Riktig konditionering** (P1-SC, P21-SC) | huvudsignalen |
| **Permuterade celletiketter** | hur mycket som är ren bakgrund |
| **Fel celltyp** (t.ex. lever- eller blodceller) | är prediktionen alls celltypsspecifik? |
| **Naiv baslinje** (medel-ATAC över alla celltyper) | slår modellen "gissa genomsnittet"? |
| **Sekvensbaslinje** (GC-halt, avstånd till TSS) | slår modellen trivial sekvensstatistik? |

Om huvudsignalen inte tydligt slår alla fyra kontroller finns inget resultat att rapportera.

## 3. Mät skillnaden, inte nivån

Global Pearson över ett 1 Mb-fönster är ett uppblåst mått. Den vetenskapliga frågan är
*differentiell*:

> Predikterar modellen **förändringen** P1 → P21 vid de specifika klass 2-enhancers som
> litteraturen säger stängs?

Primärmått: delta-mot-delta (predikterad förändring vs uppmätt förändring) vid förhandsdefinierade
regioner. Global korrelation rapporteras som sekundärmått, aldrig som rubrik.

## 4. Förregistrera analysen

Innan första riktiga körningen: skriv `docs/ap1_analysplan.md` med regioner, mått, kontrollarmar
och vad som räknas som Go respektive No-Go. **Committa den.** Git-tidsstämpeln är beviset för att
trösklarna inte flyttades efteråt. Det är skillnaden mellan en preprint och ett efterhandsnarrativ.

## 5. Noll dataläckage

Indata till prediktion: **enbart** scRNA-seq UMI-counts, max 256 celler per anrop.
Facit: scATAC-seq, H3K27ac, metylering — rörs aldrig i prediktionssteget.

Den subtila läckan är inte teknisk utan mänsklig: att välja regioner, celler eller trösklar
*efter* att ha tittat på facit. Regel 4 finns för att stoppa den.

## 6. Hallucinera aldrig AlphaGenome 2-API:t

Modellen släpptes i november 2026 och finns inte i äldre träningsdata. Gissa aldrig importvägar,
funktionsnamn eller parametrar. Inspektera det installerade paketet (`dir()`,
`inspect.signature()`, källkoden i `.venv/`) eller läs officiell dokumentation.

Verifierat hittills (se `docs/decisions.md`): `DnaClient.encode_cells()` tar `AnnData`;
`cell_conditioning` finns på predict/score; `MAX_CONDITIONING_CELLS = 256`;
sekvenslängder 16 kb / 100 kb / 500 kb / 1 Mb.

## 7. Genombygge anges alltid explicit

mm10 ≠ mm39, hg19 ≠ hg38. Fel bygge ger inget felmeddelande — bara tyst felaktiga koordinater och
ett resultat som ser rimligt ut. Varje koordinat i koden bär sitt bygge i variabelnamnet eller i
en dataklass. Liftover loggas.

## 8. Celltypsannotering är det verkliga arbetet

Att få ut rena stödjeceller vid P20 ur ett publikt dataset är inte ett förarbete — det är
sannolikt större delen av AP1. Lita inte på att publicerade annotationer finns, täcker rätt
åldrar eller använder samma markörer. Dokumentera markörgener och klustringsbeslut i
`docs/decisions.md`.

## 9. Modulärt — men inte i förväg

Prediktionssteget ligger bakom ett gemensamt gränssnitt (`EpigenomePredictor`) med
`AlphaGenome2Predictor` och `CREstedPredictor` som backends, så Plan B inte kräver omskrivning.

Men: definiera gränssnittet **efter** att första AG2-anropet faktiskt körts. Ett abstraktionslager
designat innan man sett datan blir fel abstraktionslager.

## 10. Praktiskt

- `--dry-run` på varje skript som rör API:t. Kör på 10 celler först. Bränn inte kvot på buggar.
- Varje körning skriver en JSON-rapport till `results/`: dataset-ID, cellantal, modellversion,
  genombygge, alla kontrollarmar, alla mått, tidsstämpel, git-commit. Det blir tabellerna i
  preprinten.
- Committa ofta. Data committas aldrig (se `.gitignore`).

## 11. Ramar för AP3 (långt fram — läs igen då)

Mål: krympa sökrymden till en rankad topplista på 20–50 verifierbara hypoteser för våtlabb.
Längd 200–350 bp (ryms med minimal promotor på ~0,4 kb inom AAV:s ~4,4 kb).
Logik: hög aktivitet i skadad vuxen stödjecell, aktiv nedstängning i hårcell via GFI1-repressormotiv,
noll aktivitet i CNS och *stria vascularis*.

## 12. Verifiera negativa resultat lika hart som positiva

Den 22 november 2026 rapporterade `dump_conditions.py` "inga traffar" pa koklea. Det var fel -
en dtype-filtrering gjorde soksträngen tom. Modellen har i sjalva verket en condition for
*organ of Corti supporting cell*, projektets exakta malcelltyp.

Ett falskt negativt ser ut som ett resultat och stoppar inga larmklockor. Innan ett negativt
utfall far styra ett beslut: kontrollera manuellt mot radatan att soket/matningen faktiskt
kunde ha hittat nagot.


## 13. Varje kriterium ska ha ett konkret misslyckandescenario

Tre gånger på en dag (2026-11-22) visade sig ett förregistrerat kriterium mäta fel sak:

- ett absolut tak på en nollfördelning i stället för en jämförelse mot den
- valideringsmarkörer valda utan att kontrolleras mot datan
- ett symmetriskt separationskrav på en asymmetrisk biologi

Alla tre skrevs i god tro och före beräkning. Förregistrering skyddar mot att flytta
målstolpen i efterhand, men inte mot att rita den på fel ställe.

**Regel:** varje förregistrerat kriterium ska åtföljas av en mening som börjar *"Detta
kriterium misslyckas om..."* och beskriver ett konkret, verkligt scenario. Går den meningen
inte att skriva är kriteriet inte genomtänkt, och ska inte låsas.

Motivera kriteriet biologiskt, inte bara matematiskt. En tröskel som bara har en siffra bakom
sig är en gissning med auktoritet.

**Tillägg 2026-12-02: riktningen kan vara bestämd av regionmängdens definition.** `P2` krävde
att klass 2-kärnorna skulle vara *mer* öppna i den konverterande cellen än i stödjecellen.
Men villkor 4 i klass 2-definitionen är SC-selektivitet — mängden är konstruerad som
stödjecellselement stängda i hårceller. Kriteriet bad alltså SC-element att öppnas mer i
celler som lämnar SC-identitet. Felscenariot fångade det inte, eftersom scenariot självt
antog att elementen var stängda vid utgångspunkten; de var öppna, för explantaten är P0 och
klass 2 är öppet då.

Jämför en regionmängd mellan två celltillstånd? **Skriv då ut vad mängdens egen definition
redan säger om just den jämförelsen, och mät utgångsnivån innan kriteriet låses.** Annars är
riktningen avgjord före biologin — och ett felscenario som ärver samma premiss kan inte
upptäcka det.

## 14. GPU först — men uppmätt, inte antaget

Allt numeriskt arbete som kan köras på GPU ska köras där. En körning som står och väntar på en
enda CPU-kärna medan RTX 4070 står oanvänt kostar timmar per experiment, och varje körning är
förregistrerad — lång körtid blir färre prövade hypoteser.

Praktiskt:

1. **Skriv vektoriserat och enhetsagnostiskt.** Inga Python-loopar över baser eller positioner i
   het kod. En PWM-skanning är en korrelation; en GC-halt är en summa; en ablation är en
   indexering. Skriv dem så.
2. **Mät enhetsvalet, antag det inte.** Den 30 november 2026 var `cuda` *långsammare* än numpy
   för motivskanning över 300 bp — 173 ms mot 137 ms — eftersom konvolutionen var så liten att
   överföringen och den återstående Python-loopen dominerade. Samma dag hade jag påstått att en
   PWM-skanning är "precis vad GPU:n finns för". Välj enhet efter en mätning vid den
   batchstorlek som faktiskt används, och skriv in talen.
3. **Säkert betyder exakt.** En snabbare implementation ska ge **bitidentiskt** samma svar som
   den den ersätter, bevisat med test — inte "inom rimliga gränser". Mellanresultat styr
   förregistrerade kriterier: en motivträff mer eller mindre flyttar D9:s kopietal och
   ΔSOX-ablationen utan att någon ser det. Referensimplementationen behålls som facit i testet.
4. **Byt aldrig mätimplementation mitt i en pågående körning.** Kör klart, byt, kör nästa. Annars
   är körningen inte reproducerbar.

## 15. Ett test får aldrig bero på vad som råkar ligga nedladdat

Den 2 december 2026 föll CI för första gången i projektet, på två tester som gick 171/171
lokalt. De byggde på `kontrollera_indatafiler() == []` — sant endast om de elva
gitignorerade indatafilerna fanns på disk. De prövade alltså om datan var nedladdad, inte om
spärren fungerade. På den här maskinen var assertionen alltid sann och kunde därför aldrig
falla.

Det är regel 13:s feltyp flyttad ner i testlagret: formellt riktig assertion, fel storhet.
Skillnaden är att den här varianten är **osynlig för den vanliga kontrollen**, eftersom den
som skriver testet nästan alltid har datan.

**Regel:** ett test provar koden, aldrig miljön.

1. **Bygg indatan i testet.** Behöver ett test filer, skapa dem i `tmp_path` och peka
   modulens sökvägskonstanter dit. Ett komplett påhittat träd prövar spärren hårdare än det
   riktiga, därför att du kan ta bort precis en fil och kräva precis det svaret.
2. **Skippa, om datan verkligen krävs.** Repot har mönstret: 15 tester skippar när data
   saknas. Ett test som inte går att göra hermetiskt ska skippa — inte falla, och framför
   allt inte passera av fel skäl.
3. **Verifiera i ett datafritt träd, inte i projektkatalogen.** `git ls-files | tar` ger en
   kopia med enbart spårade filer, vilket är exakt CI:s villkor. Att köra om sviten där du
   står kan per definition inte upptäcka den här feltypen. Visa att den gamla versionen
   faller i den kopian och den nya går igenom — annars är orsakssambandet förmodat.

`ci.yml` säger det redan, och det gäller: testerna ska gå att köra av vem som helst som
klonar repot.
