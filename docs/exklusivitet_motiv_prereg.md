# Förregistrering: vad skiljer exklusiva från promiskuösa enhancers?

**Skriven:** 2026-11-30, före mätning. **Committas före första körningen.**

---

## 1. Luckan

Exklusivitetsklassificeraren når AUROC 0,8614, och **0,7723 när GC hålls konstant**
(`docs/gc_kontroll_resultat.md`). Vi vet alltså att något utöver bassammansättning skiljer
hjärnstängda från hjärnöppna starka kokleära enhancers.

**Vi vet inte vad.**

Det är samma lucka som SOX-testet (`fa292ec`) stängde för celltypsselektiviteten. Där gick vi
från "modellen är träffsäker" till "modellen följer en regel vi kan namnge" — och det var det som
gjorde design försvarbar. Exklusivitetspoängen står nu där selektiviteten stod före SOX-testet:
användbar men oförklarlig.

För projektets mål spelar det roll. En säkerhetsskärning man inte kan förklara kan man inte
felsöka, och en kandidat som får hög exklusivitetspoäng av okänt skäl är inte en kandidat man
kan försvara inför ett våtlabb.

---

## 2. Hypoteserna

Promiskuösa element är öppna i både koklea och hjärna. Den vanligaste orsaken till att en region
är öppen i nästan alla vävnader är att den är **promotornära och CpG-ö-liknande**. Exklusiva
element bör i stället se ut som **vävnadsspecifika distala enhancers**.

Tre förutsägelser följer, var och en mätbar med data vi har:

| förutsägelse | riktning | motivering |
|---|---|---|
| SOX2-motiv | **mer** i exklusiva | SOX dominerar klass 2 (PNAS 2024: Sox3 p = 1e-631), och modellens SC-selektivitet är SOX-beroende (+0,2572) |
| CpG observerat/förväntat | **mindre** i exklusiva | CpG-öar driver ubikvitär öppenhet; kvoten obs/förv är oberoende av GC per konstruktion |
| avstånd till närmaste TSS | **större** i exklusiva | promotornära regioner är öppna i fler vävnader än distala enhancers |

**Allt mäts på de GC-matchade paren** ur `47199c7` (680 par, GC:s egen AUROC 0,4993). GC kan
därmed inte driva något av utfallen — det är hela skälet att återanvända den mängden i stället
för hela testmängden.

---

## 3. Metod

**Mängd:** de 680 GC-matchade paren, exklusiv mot promiskuös, rekonstruerade deterministiskt med
samma frö (`RANDOM_SEED = 20261122`) och samma tolerans (±0,005).

**Parad analys.** Varje par bidrar med en skillnad, och varje par har per konstruktion samma
GC-halt och samma P1SC-styrkeklass. Testet är ett permutationstest på medianskillnaden med
1 000 omdragningar av vilken i paret som räknas som exklusiv.

**Mått per region:**

- **SOX2:** antal träffar för `MA0143.5`, log-odds ≥ 80 % av max, båda strängar — samma
  inställning som i SOX-testet
- **CpG obs/förv:** `(antal CpG × längd) / (antal C × antal G)`
- **TSS-avstånd:** till närmaste TSS i `ncbiRefSeqCurated` (mm10), strandmedvetet, log10

---

## 4. Kriterier

### M1 — SOX2 är anrikat i exklusiva

Medianskillnaden i SOX2-träffar (exklusiv minus promiskuös) ska vara **> 0**, permutationstest
**p < 0,01**.

*Detta kriterium misslyckas om* SOX2 är lika vanligt i båda klasserna. Då är exklusivitet inte
kopplad till den trans-kod som gör klass 2 till klass 2, och de två egenskaperna — att vara
stödjecellsselektiv och att vara hjärnstängd — är oberoende. Designen måste då optimera dem som
två separata mål i stället för ett.

### M2 — CpG-innehållet är lägre i exklusiva

Medianskillnaden i CpG obs/förv ska vara **< 0**, permutationstest **p < 0,01**.

*Detta kriterium misslyckas om* CpG-innehållet är lika. Då är promiskuiteten inte
promotorliknande, och hypotesen i avsnitt 2 är fel. Det vore informativt: det skulle betyda att
de hjärnöppna starka enhancerna är genuina enhancers i båda vävnaderna snarare än promotorer, och
att exklusivitet är något svårare än "undvik CpG-öar".

### M3 — exklusiva ligger längre från TSS

Medianskillnaden i log10(TSS-avstånd) ska vara **> 0**, permutationstest **p < 0,01**.

*Detta kriterium misslyckas om* avståndet är lika. Samma tolkning som M2: promiskuiteten är då
inte promotornärhet.

### Utfall

- **Signalen är förklarlig:** minst två av M1–M3 passerar. Exklusivitetspoängen kan beskrivas i
  biologiska termer, och designen får en regel att optimera mot.
- **Delvis:** ett kriterium passerar. Rapporteras som en partiell förklaring.
- **Oförklarad:** inget passerar. Då bär klassificeraren en signal vi inte kan namnge, och den
  ska användas som svart låda med det uttryckligen angivet — inte som en regel.

Inga trösklar justeras efter körning. **Riktningarna är låsta här**, så ett utfall i motsatt
riktning räknas som ett misslyckande och inte som ett fynd.

---

## 5. Vad jag redan vet

Att klassificeraren behåller AUROC 0,7723 vid GC-matchning, och att modellens SC-selektivitet är
SOX-beroende. Jag har **inte** mätt SOX2, CpG eller TSS-avstånd i någon av de två klasserna.

Hypoteserna i avsnitt 2 är litteraturdrivna, inte datadrivna: CpG-öars ubikvitära öppenhet är
etablerad kunskap, inte något jag läst ur den här datan.

## 6. Vad testet inte avgör

1. **Tre förutsägelser, inte en genomsökning.** Detta är hypotesdrivet. Ett negativt utfall
   betyder att *dessa tre* inte förklarar signalen, inte att den är oförklarlig — en bred
   motivgenomsökning vore nästa steg.
2. **Ett motiv för SOX.** `MA0143.5`. Artikelns topprankade är Sox3, som vi inte har lokalt.
3. **Korrelation, inte kausalitet.** Att exklusiva har mer SOX2 betyder inte att SOX2 orsakar
   exklusiviteten.
4. **En negativ vävnad.** Hel framhjärna, som genomgående.
