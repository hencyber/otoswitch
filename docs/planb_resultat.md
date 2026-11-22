# Plan B — resultat

**Förregistrering:** commit `008ab04`, skriven före all träning.
**Utfall: EJ UPPFYLLD.** Två av tre kriterier passerar; det tredje går inte att avgöra
med nuvarande jämförelsedata.

## Modellen

Liten dilaterad CNN, 0,97 M parametrar, tränad enbart på uppmätt ATAC-seq ur GSE150010.
Ingen AlphaGenome-output i något led.

409 680 träningsfönster, 49 575 valideringsfönster. Valideringsförlusten bottnade vid epok 8
(0,2377) och steg därefter — modellen valdes där, på chr9/chr13, aldrig på testmängden.

## Utvärdering på chr6 och chr18 (37 210 fönster)

Testkromosomerna bär Atoh1 och Pou4f3 och sågs aldrig under träning.

| arm | ρ | 95 % CI |
|---|---|---|
| **Huvudsignal SC vs HC** | **+0,408** | [+0,400, +0,417] |
| Kontroll: naiv medelaktivitet | +0,335 | [+0,326, +0,344] |
| Kontroll: fel kontrast (P21c vs P21u) | −0,125 | [−0,134, −0,115] |
| Kontroll: sekvens-GC | +0,070 | [+0,060, +0,079] |
| Kontroll: permuterade etiketter | −0,009 | — |

| kriterium | utfall |
|---|---|
| 1. ρ ≥ 0,35 | **PASS** (0,408) |
| 2. Slår alla kontrollarmar | **PASS** |
| 3. Slår AG2 på samma regioner | **EJ AVGJORT → FAIL** |

## Kriterium 3: mitt eget skript gav först fel svar

`eval_planb.py` jämförde mot den hårdkodade siffran **0,2393** från Test 1 och rapporterade
PASS. Den jämförelsen är ogiltig: Test 1 mätte på 128 bp-bins inom tolv fönster, Plan B på
1000 bp-konsensusfönster över två hela kromosomer. Olika regionmängd, olika upplösning.
Förregistreringen sa uttryckligen **"på samma regioner"**.

Den korrekta jämförelsen (`compare_headtohead.py`, 216 gemensamma fönster, identiskt facit
och mått):

| modell | ρ | 95 % CI |
|---|---|---|
| **Plan B** | **+0,435** | [+0,320, +0,534] |
| AlphaGenome 2 | +0,310 | [+0,188, +0,430] |

Parad bootstrap: skillnad **+0,124**, CI **[−0,020, +0,289]** — intervallet innehåller noll.
**Kriterium 3 faller.**

Notera också att AG2 når 0,310 här mot 0,239 i Test 1. Skillnaden är aggregeringen:
1000 bp-fönster dämpar brus och lyfter båda modellerna. Referenssiffran 0,239 var alltså
inte bara från fel regioner utan också systematiskt för låg. Hade jag låtit det felaktiga
PASS stå kvar hade projektets huvudresultat vilat på en jämförelse som gynnade vår egen modell.

## Vad som faktiskt visades

**Modellen fungerar.** ρ = 0,408 på osedda kromosomer, med alla fyra kontrollarmar slagna med
god marginal. Fel-kontrast-armen är negativ (−0,125) och permutationsarmen noll — signalen är
celltypsspecifik, inte generell tillgänglighet.

Men den naiva armen ligger på **0,335**. Marginalen är 0,073. Med n = 37 210 är den
statistiskt entydig, men den är biologiskt blygsam: en stor del av vad modellen kan är
fortfarande "var är kromatinet öppet", inte "i vilken celltyp".

**Plan B är sannolikt bättre än AG2** (+0,124 på samma regioner, punktestimatet tydligt
högre). Men n = 216 ger för brett intervall för att avgöra saken. Det är ett
statistikproblem, inte ett modellproblem.

## Nästa steg — utan att flytta målstolpen

Kriteriet står kvar oförändrat. Det som saknas är AG2-prediktioner på fler fönster på
chr6/chr18, så att jämförelsen får tillräcklig styrka. Cachen har i dag bara två fönster
där (Atoh1 och Pou4f3), vilket ger 216 gemensamma regioner.

Att köra AG2 på ytterligare 10–20 fönster på testkromosomerna är några hundra API-anrop och
avgör frågan. Tröskeln ändras inte, måttet ändras inte, och utfallet kan fortfarande bli
att Plan B inte slår AG2.
