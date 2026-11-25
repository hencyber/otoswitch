# Förregistrering: hänger modellens SC-selektivitet på SOX-motiv?

**Skriven:** 2026-11-25, före mätning. **Committas före första körningen.**

---

## 1. Varför detta är nästa steg mot målet

Målet är att få hårceller att växa tillbaka, via en syntetisk enhancer som är aktiv i skadad
vuxen stödjecell och avstängd i hårcell.

Två förutsättningar är nu uppfyllda:

- **Modellen slår AlphaGenome 2** på kokleär celltypsspecificitet (+0,198, validerad i annat
  labb)
- **Modellen skiljer öppet från stängt** vid AUROC 0,9594 trots att den aldrig tränats på en
  stängd region (`docs/bakgrundstest_resultat.md`)

En tredje saknas, och den är avgörande: **vet vi vad modellens SC-selektivitet beror på?**

Litteraturen säger SOX. PNAS 2024 rapporterar SOX som topprankat motiv i mus klass 2-toppar
(Sox3 p = 1e-631) och SOX-motiv i över 60 % av dem. Vi har själva verifierat SOX2-anrikning i
vår klass 2-mängd: 37,6 % mot bakgrundens 28,9 %, p = 0,001.

**Men vi har aldrig frågat om vår modells prediktion hänger på de motiven.** Det är skillnaden
mellan att modellen är träffsäker och att den går att designa med. Hänger prediktionen på något
annat — GC-halt, repetitiv struktur, positionsartefakter — vore varje designrunda en gissning
mot en okänd regel, och kandidaterna oförklarliga.

Detta test måste därför komma före all design, inte efter.

---

## 2. Designen

**Regioner.** De fyra *Atoh1*-enhancers där vi har oberoende uppmätt polaritet:

| element | klass | ATOH1 CUT&RUN | log2(P1SC/P1HC) H3K27ac |
|---|---|---|---|
| Eh5 | 2 | 0,0 | **+3,55** |
| Eh7 | 2 | 0,0 | **+4,14** |
| Eh1 | 1 | 43,2 | −4,09 |
| Eh3 | 1 | 67,4 | −8,84 |

Klass 2 är SC-selektivt, klass 1 HC-selektivt. Det ger en inbyggd polaritetskontroll: ett
SOX-beroende ska finnas där SC-selektiviteten finns, inte där den är omvänd.

**Mått.** Modellens `log2(P1SC/P1HC)` på sekvensen, via `metrics.log_ratio` som i
referenskörningarna. Förändringen vid störning är det som mäts.

**Störningar.**

1. **ΔSOX** — varje träff för SOX2 `MA0143.5` (log-odds ≥ 80 % av max, båda strängar) ersätts
   med dinukleotidbevarande slumpsekvens.
2. **Δslump** — exakt lika många baser ersätts, på slumpmässiga positioner utanför
   SOX-träffarna, med samma metod. **Detta är nollan.**
3. **Dinukleotidblandning** — hela sekvensen blandas med bevarad dinukleotidfrekvens. Golv.

**Nollan är det som gör testet meningsfullt.** Att förstöra baser i en sekvens sänker nästan
alltid en modells poäng. Frågan är inte om ΔSOX sänker, utan om den sänker **mer än att förstöra
lika många baser någon annanstans**. Δslump körs därför 200 gånger per element, med olika
positioner, och ger en fördelning att jämföra mot.

---

## 3. Kriterier

### S1 — SOX-beroende vid klass 2

För både `Eh5` och `Eh7` ska ΔSOX sänka `log2(P1SC/P1HC)` mer än **95:e percentilen** av
Δslump-fördelningen (200 omdragningar, matchat antal baser).

*Detta kriterium misslyckas om* ΔSOX sänker ungefär som slumpmässig förstörelse av lika många
baser. Då är modellens SC-selektivitet inte SOX-driven, och den validerade motivanrikningen i
vår klass 2-mängd säger inget om vad modellen faktiskt läser. Designregler byggda på SOX skulle
då vara regler modellen inte följer — och kandidater som ser bra ut i modellen skulle vara bra
av fel skäl.

### S2 — polaritet: svagare beroende vid klass 1

Vid `Eh1` och `Eh3` ska ΔSOX-effekten vara **mindre** än vid Eh5/Eh7, mätt som percentil i
respektive elements egen Δslump-fördelning.

*Detta kriterium misslyckas om* SOX-ablation slår lika hårt vid de ATOH1-bundna
hårcellsenhancerna. Då är effekten inte kopplad till SC-selektivitet utan en generell
känslighet för SOX-liknande sekvens var den än sitter. Kontrollkriterium, inte hypotes.

### S3 — golvet fungerar

Dinukleotidblandning ska sänka `log2(P1SC/P1HC)` minst lika mycket som ΔSOX vid Eh5 och Eh7.

*Detta kriterium misslyckas om* en fullständigt omblandad sekvens behåller sin SC-selektivitet.
Då läser modellen inte sekvensordning utan bassammansättning, och inget motivbaserat resonemang
är meningsfullt. Det vore samma besked som om bakgrundstestet fallit på GC-armen.

### Utfall

- **Designregeln håller:** S1, S2 och S3 passerar. Modellens SC-selektivitet är SOX-driven och
  polariserad som biologin. Design kan utgå från SOX-grammatik, och kandidater blir förklarliga.
- **Delvis:** S1 passerar men S2 faller → beroendet finns men är inte selektivt. Design kan
  fortsätta men kan inte motiveras med klass 2-specificitet.
- **No-Go för motivbaserad design:** S1 faller → modellen läser något annat än SOX. Då måste
  det identifieras innan design, exempelvis med positionsvis mutagenes, och ingen SOX-baserad
  regel får användas.

Inga trösklar justeras efter körning.

---

## 4. Vad jag redan vet

Flotoswitch rapporterar att SOX2-ablation i deras kandidat sänkte predikterad P1SC från 3,4833
till 0,3891 — alltså ett starkt beroende. **Men det gäller deras `SmallCNN v2/v3`, deras
konstruerade sekvens, och deras kod bygger numera delvis på vår** (se
`docs/granskning_flotoswitch_v050.md`). Det är ingen referens, och det prövar inte vår modell
på verkliga enhancers.

Jag har inte kört någon ablation, på någon sekvens, med vår modell.

**Förväntningen är att S1 passerar.** Det ska stå, och det är skälet att S2 och S3 finns: ett
positivt S1 utan polaritet och utan golv skulle inte betyda något.

---

## 5. Vad testet inte avgör

1. **Det prövar modellen, inte biologin.** Ett SOX-beroende i modellen betyder att modellen
   lärt sig läsa SOX — inte att SOX är nödvändigt i cellen. Det senare är visat i zebrafisk för
   `eh7` (PNAS 2024, mutation av alla SOX-ställen slog ut GFP-uttryck), men inte av oss.
2. **Det prövar inte om en designad sekvens fungerar.** Det kräver MPRA eller reporter, som inte
   finns. Testet avgör om design kan utgå från en **förklarlig** regel, inte om regeln räcker.
3. **Ett motiv, en matris.** SOX2 `MA0143.5`. Artikelns topprankade motiv är Sox3, som vi inte
   har lokalt. SOX-familjen delar kärnmotiv (`CCWTTGT`), men en familjeomfattande ablation
   skulle vara starkare.
4. **En modell, ett frö.** `model_best.pt`. Spridningen mellan frön på detta mått är omätt.

## 6. Rapportering

JSON till `results/`: per element och störning — ändring i log2(P1SC/P1HC), antal utbytta baser,
percentil i Δslump-fördelningen, antal SOX-träffar; S1–S3 med utfall; sha256 för modellvikter och
motivmatris; genombygge; git-commit; tidsstämpel. Plus `docs/motivberoende_resultat.md`.

---

# Tillägg 2026-11-25: originaldesignen är inte utvärderingsbar

Den förregistrerade designen ovan — ablation på fyra enskilda enhancers — **kan inte avgöra
frågan**, och det upptäcktes vid första körningen.

## Varför

SOX2-träffar per element, 1 kb centrerat, `MA0143.5` vid 80 % av maxpoäng:

| element | SOX2-träffar |
|---|---|
| Eh5 | **1** |
| Eh7 | **0** |
| Eh1 | 0 |
| Eh3 | 1 |

**Man kan inte ablatera ett motiv som inte finns.** Vid Eh7 är ΔSOX identiskt med WT per
konstruktion, och percentilen 0 % är ett artefakt av det — inte ett besked om modellen.

Förstakörningen gav därför `NO-GO FOR MOTIVBASERAD DESIGN`. **Det utfallet är ogiltigt** och
rapporteras som *ej utvärderingsbart*, precis som skillnaden mellan saknat och fallet kriterium
är inbyggd i `criteria.verdict()` sedan i dag.

Orsaken är statistisk, inte biologisk: ett stickprov på 600 klass 2-toppar ger **0,64 SOX2-träffar
per topp** i snitt, och 46,2 % har minst en. Att då välja fyra element och förvänta sig
ablaterbara motiv i alla var ett designfel. Den tidigare SOX2-anrikningen (37,6 % mot 28,9 %,
p = 0,001) kunde mätas just för att den aggregerade över 4 378 toppar.

## Amenderad design

**Analysenheten ändras från enskilt element till hela mängden.** Trösklarna är oförändrade.

**Mängd A:** klass 2-lika toppar med ≥ 1 SOX2-träff (ca 2 021 av 4 378).
**Mängd B:** kalibermatchade icke-klass-2-toppar med ≥ 1 SOX2-träff — polaritetskontroll.

**Parad design.** För varje topp beräknas två sänkningar av `log2(P1SC/P1HC)`:

- `d_sox` — alla SOX2-träffar ersatta med dinukleotidbevarande slumpsekvens
- `d_rand` — lika många spann av samma längd ersatta, på positioner **utanför** träffarna

Varje topp är därmed sin egen kontroll, vilket är starkare än att jämföra två fördelningar.

### Amenderade kriterier

**S1′** — median av `d_sox − d_rand` över mängd A ska vara **> 0**, med 95 %-bootstrap-CI
(1 000 omdragningar) som **utesluter noll**.

*Misslyckas om* SOX-ablation sänker lika mycket som att förstöra lika många baser någon
annanstans. Då läser modellen inte SOX, och SOX-baserade designregler är regler modellen inte
följer.

**S2′** — medianen av `d_sox − d_rand` ska vara **större i mängd A än i mängd B**.

*Misslyckas om* effekten är lika stor i icke-SC-selektiva toppar. Då är känsligheten för
SOX-sekvens generell och inte kopplad till den selektivitet designen ska utnyttja.

**S3′** — oförändrat: dinukleotidblandning ska sänka minst lika mycket som ΔSOX i mängd A
(median).

*Misslyckas om* en helt omblandad sekvens behåller sin selektivitet — då läser modellen
bassammansättning, inte ordning.

### Utfall

Samma tre som ovan: designregeln håller / delvis / No-Go. **Ingen tröskel är ändrad** — bara
enheten, från fyra element till ~2 000 toppar, av dokumenterat skäl.

De fyra kanoniska elementen rapporteras fortfarande, men som **illustration**, inte som test.
