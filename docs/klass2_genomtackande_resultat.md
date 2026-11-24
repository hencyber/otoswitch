# Resultat: genomtäckande klass 2-definition

**Förregistrering:** `docs/klass2_genomtackande_prereg.md`, commit `ef05308`.
**Körd:** 2026-11-23, **omräknad 2026-11-24** efter kodgranskning.
**Utfall: NO-GO.** M1 faller — och i motsatt riktning mot hypotesen.

> **Omräkningen ändrade inga slutsatser.** Två buggar rättade (se
> `docs/granskning_20261124.md`): toppmängden går från 4 567 till **4 378**, M1-skillnaden
> från −0,262 till **−0,248**, SOX2-anrikningen från 35,3/26,3 % till **37,6/28,9 %**
> (p = 0,0010). V1, V2, V3 passerar; M1, M2 faller; M3 passerar. Siffrorna nedan är
> förstakörningens.

---

## Kort

Alla tre valideringsgrindar passerar. Toppmängden **är** rätt mängd: 4 567 klass 2-lika toppar,
Eh5 och Eh7 inne, Eh1 och Eh3 ute, och SOX2-motivet anrikat 35,3 % mot bakgrundens 26,3 %
(p = 0,001) — jämför artikelns 42,98 % för Sox2-konsensus.

Och på en mängd som är validerad mot den publicerade biologin faller mognadspåståendet. Klass
2-lika toppar tappar **mindre** H3K4me1 mellan P1 och P6 än matchad bakgrund: median **+0,443**
mot **+0,705**. Skillnaden går åt fel håll, −0,262 log2-enheter.

Med n = 4 567 i stället för del 1:s n = 2 är det inte längre en fråga om styrka.

---

## Utfall mot förregistrering

| kriterium | krav | uppmätt | utfall |
|---|---|---|---|
| **V1** Eh5, Eh7 ingår | båda | båda inne | PASS |
| **V2** Eh1, Eh3 uteslutna | båda | båda ute | PASS |
| **V3** SOX2 anrikat | p < 0,01 | 35,3 % mot 26,3 %, **+9,0 pe**, p = 0,0010 | PASS |
| **M1** över matchad bakgrund | skillnad > 0, p < 0,01 | **−0,262**, p = 1,0000 | **FAIL** |
| **M2** skillnad ≥ 0,5 | ≥ 0,5 | −0,262 | **FAIL** |
| **M3** genassociationen bär | skillnad > 0, p < 0,01 | +0,106, p = 0,0010 | PASS |

**Go/No-Go:** M1 faller → **NO-GO**.

---

## Mängden

| storhet | värde |
|---|---|
| klass 2-lika toppar | **4 567** (artikelns 6 208; kvot 0,74) |
| kontrollmängd > 500 kb från S4D-TSS | 21 085 |
| kalibermatchad bakgrund | 4 212 |
| S4D-gener | 1 142 |
| golv (median P1SC-toppsignal, n = 174 930) | 0,674 |

**Matchningen höll denna gång.** Klass 2-ladens P1SC-H3K4me1-median är 1,2215, bakgrundens
1,2601 — 3 % ifrån. I del 1 var motsvarande avstånd 5–6×, och det var det felet som gjorde K2
otolkbar. Kalibermatchningen gjordes rätt från början här, eftersom den lärdomen fanns.

---

## V3 är det som gör utfallet värt något

Utan V3 vore detta bara en mätning på en egendefinierad toppmängd, och ett negativt utfall
hade kunnat avfärdas med "fel mängd". V3 stänger den utgången.

SOX2-motivet (JASPAR `MA0143.5`, log-odds ≥ 80 % av max, båda strängar, mm10) finns i
**35,3 %** (1 610/4 567) av klass 2-lika toppar mot **26,3 %** (1 106/4 212) i matchad bakgrund.
Artikeln rapporterar Sox2-konsensus i 42,98 % och Sox3-konsensus i 65,08 % av sina 6 208 toppar,
och SOX som topprankat motiv.

Vår 35,3 % mot deras 42,98 % — med en annan toppdefinition, en annan motivscanner och en PWM i
stället för HOMER-konsensus — är nära. Mängden fångar samma trans-kod.

Tillsammans med V1 och V2 (de kanoniska klass 2-enhancerna inne, de ATOH1-bundna klass
1-enhancerna ute) är mängden så väl validerad som den kan bli utan DiffBind.

---

## M1: fel riktning, inte bara utebliven effekt

Detta är inte "ingen skillnad". Det är en skillnad åt motsatt håll.

| mängd | n | median log2(P1SC/P6SC) |
|---|---|---|
| klass 2-lika | 4 567 | **+0,443** |
| kalibermatchad bakgrund (ej SC-selektiva P1SC-toppar) | 4 212 | **+0,705** |
| avlägsna SC-selektiva (> 500 kb från S4D) | 21 085 | +0,338 |

Klass 2-lika toppar är alltså **stabilare** över P1 → P6 än matchade toppar som är öppna i både
stödjeceller och hårceller. Vid P21c försvinner skillnaden helt (−0,060, p = 0,979).

M3 passerar formellt — klass 2-lika faller mer än *avlägsna* SC-selektiva toppar — men
skillnaden är +0,106 log2-enheter. Med n = 4 567 blir sådant signifikant utan att vara stort.
Det är precis därför M2 skrevs in, och M2 faller.

---

## Vad detta betyder, och vad det inte betyder

**Det motsäger inte artikeln.** Artikelns 82,5 % gäller **ATAC-tillgänglighet** mellan P1 och P6.
Vi mäter **H3K4me1**, därför att P6 SC ATAC inte existerar — något vi verifierade genom samtliga
81 prover i GSE150010 och dess tre delserier. Det är två olika märken och två olika påståenden.

Vad resultatet gör är att stänga en specifik väg: **H3K4me1 vid klass 2-lika toppar är inte
måttet som visar dekommissionering.** Priming-märket faller brett i stödjecellen under mognaden
— del 1 visade 64 % av alla P1SC-toppar kring dessa gener — och klass 2-lika toppar faller
långsammare än genomsnittet, inte snabbare.

Det är förenligt med del 1, där Eh5 hamnade på 46:a–71:a percentilen i sin bakgrund. Två analyser
med helt olika n pekar på samma sak.

**Och det är förenligt med artikeln på ett sätt som är värt att notera:** om klass 2-enhancers
behåller sin H3K4me1-priming medan tillgängligheten stängs, så är det precis en tvåstegsmodell
— priming kvar, tillgänglighet och acetylering borta. Tao et al. beskriver nedstängningen som
tvåstegs. Vårt resultat är ett argument för att H3K4me1 inte är det steg som stänger.

Det är en hypotes, inte ett fynd. Den kan inte prövas med det vi har: **H3K27ac finns bara för
P1SC och P1HC i GSE150010, inte för P6 eller P21.**

---

## Begränsningar

1. **Fel märke för frågan.** Det är den tyngsta. ATAC vid P6 finns inte, H3K27ac vid P6 finns
   inte. Vi mäter det som finns.
2. **Inte DiffBind.** Mängden bygger på toppanrop och `signalValue`, inte läsningar. 4 567 mot
   6 208 är samma storleksordning och validerat på tre oberoende sätt, men det är inte artikelns
   mängd.
3. **Bakgrundens identitet.** Matchad bakgrund = reproducerbara P1SC-toppar som inte är
   SC-selektiva, alltså öppna i både SC och HC. Att de faller *mer* än klass 2-lika toppar är
   kontraintuitivt och oförklarat. Vi rapporterar det som uppmätt och spekulerar inte.
4. **Replikatbrus.** H3K4me1-replikaten korrelerar 0,56–0,63 vid de stadier som används.
5. **Ett enda motiv i V3.** SOX2 `MA0143.5`, inte HOMER de novo över hela familjen. Artikelns
   topprankade motiv är Sox3; vi har ingen Sox3-matris lokalt.

---

## Vad som inte görs

Ingen fjärde definition, ingen omviktning, inget byte av märke för att leta efter ett utfall.
Förregistreringen sa: faller detta står del 1:s NO-GO, och nästa steg kräver data som inte finns.

Det är läget. Mognadsaxeln är mätt så långt den går att mäta med GSE150010, och svaret är att
H3K4me1 inte bär den.

## Filer

- `results/klass2_genomtackande_20261123-232520.json`
- `scripts/klass2_genomtackande.py`
- `docs/klass2_genomtackande_prereg.md`
