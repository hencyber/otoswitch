# Förregistrering: går vävnadsexklusivitet att förutsäga ur sekvens?

**Skriven:** 2026-11-25, före mätning. **Committas före första körningen.**

---

## 1. Diagnosen som ändrade frågan

CNS-kanalen föll på C3: Eh5 och Eh7 mäter exakt noll i P0-hjärna men predikteras på 65,8:e och
75,9:e percentilen. Förregistreringen angav nästa steg som *"negativ vävnad som delar epitelial
kontext med koklean"*.

**Den diagnosen var fel, och det visade sig vid kontroll.** Uppmätt data på chr6/chr18:

| P1SC-styrka | n | andel med hjärna = 0 |
|---|---|---|
| p50–p75 | 7 545 | 85,1 % |
| p75–p90 | 7 509 | 75,0 % |
| p90–p95 | 2 467 | 53,6 % |
| p95–p99 | 1 966 | **32,3 %** |
| p99–p100 | 490 | **21,0 %** |

**Ju starkare en kokleär topp är, desto mer sannolikt är den öppen också i hjärnan.** Bland de
starkaste 5 % är bara 30,1 % hjärnstängda.

Modellen underanpassar alltså inte. Den har lärt sig ett **verkligt statistiskt samband**:
styrka förutsäger promiskuitet. Att den ger Eh5/Eh7 höga hjärnvärden är den regeln tillämpad —
och Eh5/Eh7 (P1SC-percentil 99,4 och 99,6, hjärna = 0) tillhör undantaget.

Mer negativ vävnad av samma slag fixar inte det. Problemet är inte att hjärnan är ett dåligt
negativ, utan att **vävnadsexklusivitet är det sällsynta fallet bland starka enhancers.**

---

## 2. Frågan, rätt ställd

> Bland **starka** kokleära enhancers — går det att ur sekvensen skilja dem som är
> hjärnstängda från dem som är hjärnöppna?

Det är CNS-certifieringsproblemet korrekt formulerat. Tidigare frågade vi modellen något den
aldrig tränats på: att säga nej för ett enskilt starkt element. Nu ställs frågan direkt, som en
klassificering.

**Varför det avgör AP3.** En designad enhancer optimeras för hög SC-aktivitet och kommer därmed
att likna den starka majoriteten — som alltså oftast är promiskuös. Går exklusivitet inte att
förutsäga ur sekvens kan säkerhetsarmen i regel 11 inte byggas från den här datan alls, oavsett
hur många negativa vävnader vi lägger till. Går den att förutsäga finns en konkret väg: designa
mot exklusivitet, inte bara mot aktivitet.

---

## 3. Mängderna

Alla fönster i `peak_matrix_v2.parquet` med **P1SC över 95:e percentilen** — de starka kokleära
topparna, där frågan är skarp.

- **Exklusiva (positiva):** uppmätt `BRAIN_P0_ATAC == 0` **och** `BRAIN_P0_H3K27ac == 0`
- **Promiskuösa (negativa):** uppmätt `BRAIN_P0_ATAC > 0`

Båda klasserna kräver samma P1SC-styrka, så styrkan är kontrollerad bort — det är exakt den
förväxling som fällde C3.

**Kromosomuppdelningen är oförändrad:** träning på `train`, utvärdering enbart på `test`
(chr6, chr18). Eh5 och Eh7 ligger i testmängden och ingår aldrig i träningen.

---

## 4. Metod

En klassificerare på enbart sekvens, samma arkitektur som Plan B (dilaterad CNN, 1 kb in) men
med en utgång och binär korsentropi. Samma frö `20261122`, högst 12 epoker, bästa
valideringsförlust sparas.

**Jämförelsearmar**, obligatoriska enligt regel 2:

| arm | vad den testar |
|---|---|
| sekvensklassificeraren | huvudsignalen |
| GC-halt | slår vi trivial sekvensstatistik? |
| P1SC-styrka | slår vi "starkare topp = mer promiskuös", alltså den regel som fällde C3? |
| permuterade etiketter | ren bakgrund |

**P1SC-armen är den viktiga.** Den är den regel modellen redan kan. Slår sekvensen inte den har
vi inget nytt.

---

## 5. Kriterier

### E1 — sekvensen bär signalen

AUROC på testmängden ska vara **≥ 0,65**, med 95 %-bootstrap-CI (1 000 omdragningar) som
**inte överlappar** GC-armens eller P1SC-armens.

*Detta kriterium misslyckas om* exklusivitet inte går att läsa ur sekvens bättre än ur
bassammansättning eller ur toppens styrka. Då är CNS-tystnad inte en sekvensegenskap i den här
datan, och AP3:s säkerhetsarm kan inte byggas från den — oavsett hur mycket negativ vävnad som
läggs till. Gränsen 0,65 är satt lågt med avsikt: frågan är om signalen **finns**, inte om den
är stark.

### E2 — Eh5 och Eh7 klassas rätt

Båda ska få en exklusivitetspoäng **över medianen** i testmängden.

*Detta kriterium misslyckas om* de två kanoniska elementen missas. De är verifierat
hjärnstängda (0,0000 i både ATAC och H3K27ac), extremt starka (percentil 99,4 och 99,6) och
därmed precis den sorts sekvens en design skulle sikta på. En klassificerare som inte hittar dem
duger inte till ändamålet, hur bra AUROC den än har i stort.

### E3 — styrkan är bortkontrollerad

Korrelationen mellan exklusivitetspoängen och P1SC-styrkan i testmängden ska vara **svagare än
0,30 i absolutbelopp**.

*Detta kriterium misslyckas om* klassificeraren bara lärt sig förutsäga styrka igen. Då är den
inte en exklusivitetsdetektor utan en omskrivning av det samband som orsakade C3-felet.

### Utfall

- **Exklusivitet är förutsägbar:** E1, E2 och E3 passerar. Det finns en sekvenssignal för
  vävnadsexklusivitet, den hittar de kanoniska elementen och den är inte styrka i förklädnad.
  Då finns en konkret väg till AP3:s säkerhetsarm.
- **Delvis:** E1 passerar men E2 eller E3 faller → signal finns men duger inte till ändamålet.
- **No-Go:** E1 faller → CNS-tystnad är inte en sekvensegenskap i denna data. **Då ska AP3:s
  säkerhetsarm inte byggas på sekvensprediktion**, och projektet måste antingen hitta data av
  annat slag eller acceptera att CNS-risk måste mätas experimentellt.

Inga trösklar justeras efter körning.

---

## 6. Vad jag redan vet

Diagnosen i avsnitt 1 är mätt och känd: styrka förutsäger promiskuitet, och exklusivitet är
minoriteten. Jag vet **inte** om sekvens bär någon exklusivitetssignal utöver styrka — ingen
klassificerare är tränad, ingen AUROC beräknad.

Flotoswitch har inget motsvarande test, så här finns ingen extern förväntan.

---

## 7. Vad testet inte avgör

1. **En negativ vävnad.** Hel framhjärna. Exklusivitet mot hjärna är inte exklusivitet mot allt,
   och regel 11 kräver även *stria vascularis*.
2. **Korrelation, inte mekanism.** Hittar klassificeraren en signal vet vi inte vilken.
3. **Det prövar inte en designad sekvens.** Som allt annat i projektet kräver det MPRA.
4. **Klassobalans.** Omkring 30 % positiva. AUROC är robust mot det, men precision vid hög
   känslighet rapporteras separat eftersom det är det som betyder något för screening.
