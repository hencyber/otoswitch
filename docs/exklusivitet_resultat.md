# Resultat: vävnadsexklusivitet går att förutsäga ur sekvens

**Förregistrering:** `docs/exklusivitet_prereg.md`, commit `afa5d9f`.
**Körd:** 2026-11-25. **Utfall: EXKLUSIVITET ÄR FÖRUTSÄGBAR.** Alla tre kriterier passerar.

---

## Kort

| arm | AUROC | 95 %-CI | informationsinnehåll |
|---|---|---|---|
| **sekvens** | **0,8614** | [0,8482; 0,8747] | **0,3614** |
| GC-halt | 0,2168 | [0,1993; 0,2340] | 0,2832 |
| P1SC-styrka | 0,3807 | [0,3553; 0,4039] | 0,1193 |
| permuterad | 0,5008 | [0,4772; 0,5258] | 0,0008 |

GC och styrka ligger **under** 0,5 — båda förutsäger promiskuitet, inte exklusivitet. Därför
jämförs informationsinnehåll, alltså avstånd från 0,5.

| kriterium | krav | uppmätt | utfall |
|---|---|---|---|
| **E1** sekvensen bär signalen | ≥ 0,65, CI skilt från GC och styrka | **0,8614**, undre 0,8482 | **PASS** |
| **E2** Eh5/Eh7 klassas rätt | över medianen | **89,7:e** och **98,3:e** percentilen | **PASS** |
| **E3** styrkan bortkontrollerad | \|ρ\| < 0,30 | **−0,2617** | **PASS** |

Jämförelsen håller även strängt: sekvensens undre CI-gräns 0,8482 överstiger GC:s **övre**
informationsgräns 0,8007 och styrkans 0,6447.

---

## Vad detta löser

C3 föll därför att regressionsmodellen gav Eh5/Eh7 höga hjärnvärden. Diagnosen visade varför:
styrka förutsäger promiskuitet, och modellen tillämpade den regeln korrekt.

**En klassificerare som får frågan direkt, med styrkan bortkontrollerad, hittar dem.** Eh5 på
89,7:e och Eh7 på 98,3:e percentilen — precis de element regressionsmodellen missade.

Praktiskt för screening: **precision 0,659 vid 50 % känslighet**, mot en basandel på 0,292. En
2,3× lyft. Det betyder att av de kandidater klassificeraren rankar högst är ungefär två av tre
verkligt hjärnstängda, mot en av tre om man gissar.

**AP3:s säkerhetsarm är därmed byggbar i princip** — inte genom att be regressionsmodellen säga
nej, utan genom en egen exklusivitetsklassificerare. Det var frågan som blockerade.

---

## Den viktigaste invändningen: hur mycket är bara GC?

**GC-halt ensam ger informationsinnehåll 0,2832** — alltså AUROC 0,7832 om man vänder tecknet.
GC-rikt förutsäger promiskuöst.

Sekvensmodellen ger 0,3614. Den **slår** GC med icke-överlappande intervall, och skillnaden är
verklig. Men en stor del av signalen är kompositionell: *"exklusiv"* är till betydande del
*"inte GC-rik, inte CpG-öliknande"*.

Det har en konkret och obehaglig följd för design. En optimerare som får poäng för exklusivitet
kan nå dit genom att sänka GC-halten — utan att sekvensen därför blir CNS-tyst i en cell.
**Modellen kan rankas mot, men den kan luras.**

Därför: en designpipeline måste hålla GC-halten fix (eller matcha den mot naturliga klass
2-enhancers) och kräva att exklusivitetspoängen stiger *inom* den begränsningen. Annars mäter
man bassammansättning och kallar det säkerhet.

> **Prövat 2026-11-25** (`docs/gc_kontroll_resultat.md`). Invändningen höll inte. Vid
> GC-matchad utvärdering (680 par, GC:s egen AUROC 0,4993 — slantsingling) behåller
> sekvensmodellen **AUROC 0,7723** [0,7462; 0,7972]. GC förklarar 0,089 av de 0,8614, inte
> huvuddelen. Eh5 och Eh7 ligger kvar på 85,0:e och 96,7:e percentilen bland 500-tals toppar
> med nära identisk GC-halt.
>
> Slutsatsen står alltså starkare än när den skrevs. Kravet på GC-matchad jämförelse i
> designpipelinen kvarstår — men nu som en motiverad försiktighetsåtgärd, inte som en räddning.

---

## Träningen var instabil, och resultatet är ändå robust

Valideringsförlusten över tolv epoker:

```
0,573  0,563  1,289  1,048  0,795  0,579  0,632  0,719  0,671  0,709  1,055  0,745
```

**Bästa epok är 2.** Därefter svänger den mellan 0,56 och 1,29 medan träningsförlusten faller
monotont 0,54 → 0,22 — klassisk överanpassning på 20 610 träningsfönster.

Att resultatet ändå är robust framgår av att ett rökprov med **en** epok gav AUROC 0,8707, mot
den fulla körningens 0,8614. **Signalen lärs nästan omedelbart, och mer träning tillför inget.**

Det är ett ärligt förbehåll: träningsreceptet är inte avstämt, och jag förregistrerade tolv
epoker med bästa-checkpoint, vilket är vad som kördes. Men slutsatsen vilar inte på ett lyckligt
val av checkpoint.

---

## Begränsningar

1. **En negativ vävnad.** Hel framhjärna. Exklusivitet mot hjärna är inte exklusivitet mot allt,
   och regel 11 kräver även *stria vascularis* — som inte finns publicerad som sorterad data.
2. **Mycket av signalen är GC.** Se ovan. Det är den invändning som väger tyngst.
3. **Klassificerare, inte certifierare.** 0,659 precision vid 50 % känslighet är användbart för
   att rangordna kandidater, inte för att intyga att en enskild sekvens är säker.
4. **Korrelation, inte mekanism.** Vi vet att signalen finns, inte vad den är. En motivanalys av
   vad som skiljer exklusiva från promiskuösa starka enhancers är nästa naturliga steg.
5. **Ett frö, en arkitektur.** Samma CNN som Plan B, frö 20261122.
6. **Ingen MPRA.** Som allt annat i projektet: modellen kan screena, inte validera.

## Filer

- `results/exklusivitet_20261125-022238.json`
- `results/exklusivitet/model_best.pt` (epok 2)
- `scripts/exklusivitet.py`
