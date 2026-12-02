# Förregistrering: replikatöverensstämmelse (självgranskningens punkt 2)

Skriven 2026-12-01, **före** varje körning mot GSE150010-replikaten. Git-tidsstämpeln är
beviset för att trösklarna nedan inte flyttades efteråt (projektregel 4).

Punkt 2 i `docs/sjalvgranskning.md`: *"Vi normaliserade och tog medelvärdet utan att
någonsin mäta om replikaten är överens om vilka regioner som är öppna."* Åtgärden som stod
där var IDR (Irreproducible Discovery Rate) mellan replikat. Denna plan prövar om IDR alls
är tillämpligt på det underlag vi har, och mäter sedan det som punkt 2 egentligen frågar
efter: **vilar modellens resultat på regioner som bara ett replikat sett?**

Genombygge: **mm10** genomgående. Alla åtta narrowPeak-filer, sha256 i
`data/raw/GSE150010/MANIFEST.json`.

---

## 1. Vad som redan är uppmätt om indatan, före denna plan

Detta är fakta om *indatan*, inte om utfallet, och de motiverar planens uppbyggnad. De
mättes 2026-12-01 innan något kriterium skrevs.

| prov | n toppar | unika signalValue | största tie-grupp |
|---|---|---|---|
| GSM4519349 P1HC rep1 | 112 658 | 58 | 28,9 % |
| GSM4519350 P1HC rep2 | 419 011 | 58 | **48,6 %** |
| GSM4519366 P1SC rep1 | 174 997 | 164 | 15,5 % |
| GSM4519367 P1SC rep2 | 141 370 | 165 | 21,9 % |
| GSM4519384 P21cSC rep1 | 78 738 | 62 | 35,4 % |
| GSM4519385 P21cSC rep2 | 83 001 | 84 | 25,7 % |
| GSM4519388 P21uSC rep1 | 130 838 | 196 | 18,0 % |
| GSM4519389 P21uSC rep2 | 211 151 | 120 | 27,4 % |

Två saker följer:

1. **Replikatskillnaden är större än punkt 2 påstod.** Punkt 2 skrev "19 % skillnad" med
   P1SC som exempel. P1HC skiljer **3,7×** (112 658 mot 419 011) och P21uSC 1,6×. Siffran
   19 % var det minst alarmerande av fyra fall.
2. **Rangordningskolumnen har nästan ingen upplösning.** `signalValue`, `pValue` och
   `qValue` har exakt lika många unika värden i varje fil — de är deterministiska
   funktioner av varandra. Värdena ligger på ett heltalsgitter (2,87204 · k/4 i P1HC), det
   vill säga signalen är ett heltalsantal läsningar gånger en konstant. I P1HC rep2 delar
   203 662 av 419 011 toppar **ett och samma** värde.

IDR:s modell är en bivariat rangfördelning. Upphovsmännens egen dokumentation kräver att
listorna *inte* är förtrösklade och att de täcker hela spektrumet från signal till brus.
Våra listor är både förtrösklade (författarnas peak-calls) och rangupplösta i 58–196 steg.
Det är ett skäl att misstänka att IDR inte kan tillämpas — men **misstanke är inte ett
resultat**, och projektregel 12 kräver att ett negativt utfall verifieras lika hårt som ett
positivt. Därför avsnitt 2.

## 2. Verktyget valideras mot känd sanning innan det tillämpas

Implementation: `idr` 2.0.3 (Li, Brown, Huang & Bickel 2011), nboley/idr, byggd i en
isolerad miljö utanför projektets `.venv`. En ändring var nödvändig för att den alls startar
på numpy ≥ 1.24: `dtype=numpy.int` → `dtype=int` på två rader (`idr/idr.py:293–294`).
`numpy.int` *var* den inbyggda `int`; ändringen är semantiskt identisk, och numpys eget
felmeddelande säger det. Att den ändå inte får antas ofarlig är hela poängen med V1.

**V1 — verktyget fungerar.** Syntetiska data: 5 000 reproducerbara regioner med korrelerad
signal i båda replikaten, 5 000 brusregioner per replikat med oberoende signal, kontinuerliga
poäng utan bindningar. Vid IDR ≤ 0,05 ska recall ≥ 0,90 och precision ≥ 0,90 mot den kända
sanningen.

> *Detta kriterium misslyckas om* numpy-ändringen eller bygget tystade EM-stegets
> konvergens, så att `idr` returnerar formellt giltiga men innehållslösa IDR-värden. Då
> finns ingen validerad IDR-implementation, och **ingen IDR-siffra får rapporteras alls** —
> varken för syntetiska eller riktiga data.

Marginal: precision 0,90 ska jämföras med 0,50, som är vad "kalla allt reproducerbart" ger i
en 50/50-blandning. Marginalen är 0,40 mot ett binomialt standardfel på ≈ 0,005 vid
n = 10 000, alltså åttio standardfel. Kriteriet kan inte falla på Monte Carlo-brus.

**V2 — gaffeln, avgjord före körning på riktiga data.** Samma syntetiska sanning, men
poängen kvantiseras till 58 nivåer — upplösningen i den sämsta GSE150010-filen. Om precision
eller recall då faller under 0,70 förklaras IDR **otillämpligt** på GSE150010, och
överlappsmåttet (I1) blir det primära reproducerbarhetsmåttet. IDR-värden för riktiga data
får i det fallet rapporteras som diagnos, aldrig som spärr.

> *Detta kriterium misslyckas om* kvantiseringen visar sig ofarlig, alltså ≥ 0,70. Då finns
> ingen ursäkt för ett ersättningsmått: IDR-körningen på riktiga data står som primär, och
> överlappsmåttet degraderas till diagnos.

Tröskeln 0,70 är inte matematisk: vid precision 0,70 är nära en tredjedel av alla
reproducerbarhetsutlåtanden fel, och ett facit filtrerat på ett sådant utlåtande är inte
renare än det ofiltrerade — det är bara annorlunda partiskt. Det finns inget nedströmssteg
som överlever det.

Gaffeln avgörs på syntetiska data, där vi känner sanningen, och **inte** på hur de riktiga
IDR-värdena råkar falla ut. Det är skillnaden mellan att välja metod och att välja resultat.

## 3. Replikatöverensstämmelse per population

**I1 — överlapp mot slumpnivå.** Per population: andelen toppar i det *mindre* replikatet som
överlappar minst 1 bp av en topp i det andra. Nollfördelning: 10 dragningar där det andra
replikatets toppar blandas om inom samma kromosom med bevarad längdfördelning. Rapporteras
som observerad andel, nollmedel, och kvot.

Kriterium: kvot ≥ 2,0 **och** observerad andel över maxvärdet av de 10 nolldragningarna, i
alla fyra populationerna.

> *Detta kriterium misslyckas om* topparna är så täta att slumpöverlappet redan ligger nära
> det observerade — P1HC rep2:s 419 011 toppar täcker en betydande del av genomet, och då
> kan måttet inte skilja överensstämmelse från täthet. Utfallet blir då att måttet är
> oanvändbart för den populationen, och det skrivs ut som sådant i stället för att
> rapporteras som en siffra.

**I2 — hur stor del av facit vilar på ett replikat.** Deskriptivt, ingen tröskel: andelen av
de 505 637 konsensusfönstren där en populations signal kommer från bara ett av dess två
replikat. Mekanismen som gör detta viktigt är konkret: `build_peak_matrix.py` normaliserar
varje replikat till medelvärde 1 och tar **medelvärdet**. Ett fönster med topp i bara ett
replikat får alltså halva värdet i stället för noll — det försvinner inte, det dämpas.

## 4. Huvudkriteriet: vilar resultatet på ett replikat?

Tre facitmängder på testkromosomerna chr6 och chr18, samma kontrast och samma kod som
`eval_planb.py` (projektregel 14.4: mätimplementationen byts inte):

| mängd | inklusionsregel |
|---|---|
| **T0** som publicerat | P1SC > 0 eller P1HC > 0 i replikatmedelvärdet |
| **T1** reproducerbar | båda replikaten har topp i minst en av P1SC, P1HC |
| **T2** strikt | inget enreplikatsanrop i någondera populationen |

Modellen **tränas inte om** i denna körning. Det är en mätning av facitets stabilitet med
befintlig modell (`results/planb/model_best.pt`), inte ett nytt modellpåstående.

**I0 — reproduktionsspärr.** ρ på T0 ska återge det redan rapporterade värdet för fröet
20261122 (+0,4084) inom 0,002. *Misslyckas om* min omskrivning av inklusionsregeln eller
fönsterurvalet inte är den som gav det publicerade talet; då mäter de tre armarna inte vad
de utger sig för och ingenting nedströms gäller.

**I3 — huvudkriteriet.**

(a) ρ(T1) ≥ ρ(T0) − 0,05 **och** ρ(T2) ≥ ρ(T0) − 0,05.

(b) På T1 och T2 ska den **parade** bootstrappen av ρ(modell) − ρ(naiv) utesluta noll.

> *Detta kriterium misslyckas om* modellens förmåga delvis kom från toppar som bara ett
> replikat sett: att städa facitet sänker då ρ med mer än 0,05. Det är fem gånger
> frövariationen (sd 0,009, `sjalvgranskning.md` punkt 3) och kan därför inte vara
> körningsbrus.

Biologisk motivering för 0,05 och för kriteriet alls: en topp som bara ett replikat ser är
ungefär lika sannolikt en PCR-dubblett, en mappningsartefakt eller en djupskillnad som ett
verkligt reglerområde. En modell som förutsäger sådana fönster förutsäger experimentet, inte
kromatinet — och ett orakel för konstruerade sekvenser måste förutsäga kromatinet.

Att (b) använder **parad** bootstrap och inte icke-överlappande marginal-CI är R1:s lärdom
(`slumpregioner_resultat.md`): för två korrelationer mätta på samma fönster är marginal-CI
fel testredskap, eftersom de delar brus. Den lärdomen tillämpas här **före** körningen, inte
efter.

**I4 — diagnos, ingen tröskel.** ρ på komplementet: fönster vars stöd är enreplikatsanrop.
Presteras där ungefär som på T2 är "irreproducerbara" toppar snarare underdetekterade
verkliga ställen än brus. Kollapsar det, var T0 utspädd. Detta är en tolkningshjälp och
rapporteras utan pass/fail.

## 5. Go / No-Go

- **I3 (a) och (b) klarade:** facitet är stabilt nog att de rapporterade talen står, och
  punkt 2 stängs med en mätning i stället för en invändning.
- **I3 (a) faller:** huvudtalen ska rapporteras om på det reproducerbara facitet, och
  modellen ska tränas om på det. Omträningen görs **inte** i denna körning — den förklaras
  här som den bindande följden, så att utfallet inte kan omtolkas till en mindre
  obekväm åtgärd i efterhand.
- **I3 (b) faller:** modellen slår inte den naiva armen på rent facit, och varje
  ρ-rapportering i projektet ska bära det.

## 6. Räckvidd och vad detta inte gör

- Allt mäts på **författarnas peak-calls**. ENCODE:s IDR-protokoll kräver pseudoreplikat och
  avslappnade trösklar ur råläsningar; utan rådata kan vi inte göra `rescue ratio` eller
  `self-consistency ratio`. Punkt 1 i självgranskningen (räkna om täckning från rådata) är
  det enda som botar detta, och den står kvar som öppen.
- I3 mäts på toppankrade fönster. Enligt den bindande följden av R1 (`slumpregioner_resultat.md`)
  ska varje ρ bära slumpregionsarmen vid sin sida; degraderingen utanför toppar (+0,1057)
  gäller **ovanpå** det som mäts här. En kombinerad mätning — reproducerbart facit *och*
  slumpade regioner — ligger utanför denna körning, därför att slumpregionsarmen inte har
  per-replikat-upplösning i sin nuvarande form, och det sägs här i stället för att upptäckas
  som en lucka efteråt.
- Negativt utfall är ett giltigt utfall (projektregel 1).
