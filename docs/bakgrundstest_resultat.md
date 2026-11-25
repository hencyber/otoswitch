# Resultat: kan modellen skilja öppet kromatin från stängt?

**Förregistrering:** `docs/bakgrundstest_prereg.md`, commit `330b4d6`.
**Körd:** 2026-11-25. **Utfall: VERKTYGET HÅLLER.** Alla tre kriterier passerar.

---

## Kort

| arm | AUROC | 95 %-CI |
|---|---|---|
| **modellen** (predikterad P1SC) | **0,9594** | [0,9562; 0,9627] |
| GC-halt | 0,7910 | [0,7837; 0,7984] |
| permuterade etiketter | 0,4957 | — |

6 391 öppna mot 6 391 stängda 1 kb-fönster på chr6 och chr18, projektets strikt undanhållna
testkromosomer.

**Modellen skiljer öppet från stängt vid AUROC 0,96 — trots att den aldrig tränats på en enda
stängd region.** Den slår GC-halt med stor marginal och icke-överlappande intervall.

---

## Utfall mot förregistrering

| kriterium | krav | uppmätt | utfall |
|---|---|---|---|
| **B1** slår GC-halt | icke-överlappande CI | 0,9562 > 0,7984 | **PASS** |
| **B2** AUROC ≥ 0,70 | ≥ 0,70 | **0,9594** | **PASS** |
| **B3** befintligt ρ står | 0,25–0,65 | **+0,5736** | **PASS** |

---

## Vad det betyder för projektets mål

Målet är att få hårceller att växa tillbaka. Vägen dit går via en syntetisk enhancer, och den
förutsätter ett orakel som kan bedöma en **konstruerad** sekvens — en sekvens som inte finns i
någon toppmängd.

Innan detta test visste vi inte om modellen kunde det. Den var tränad enbart på toppar, och
påståendet ρ = 0,4255 handlade om relativ signal *bland* kända element. En rangordnare av redan
kända toppar duger inte till design.

**Nu vet vi att den gör mer än så.** Den har lärt sig sekvensgrammatik som generaliserar till
regioner den aldrig sett, av en klass den aldrig tränats på. Det är den första förutsättningen
för AP3, och den håller.

Det är också projektets första klart positiva förregistrerade utfall sedan mognadsaxeln började
prövas — och det gäller verktyget, inte premissen.

---

## Två saker som inte ska övertolkas

### Slumpmässigt genom är ett lätt negativ

De stängda fönstren är slumpdragna mm10-regioner utan överlapp mot någon av **trettio**
mätningsfiler (all ATAC, alla histonmärken, ATOH1 CUT&RUN; 164 466 sammanslagna intervall).
Det är en sträng definition av stängt — men slumpmässigt genom är mestadels repetitivt och
intergeniskt, med annan bassammansättning. Att GC-halt ensam når 0,79 visar precis det.

Den svåra uppgiften för design är en annan: att skilja en sekvens som **ser ut** som en enhancer
från en som fungerar. Det testas inte här, och det kräver MPRA-data.

**AUROC 0,96 på öppet mot stängt är nödvändigt, inte tillräckligt.**

### B3 blev högre än referensen, och det är inte en förbättring

ρ = +0,5736 mot tidigare rapporterade 0,4255. Skillnaden ligger i regionmängden: här
konsensus-P1SC-toppar på chr6/chr18 centrerade till 1 kb, i referenskörningen en annan mängd.
Det är en delvis lättare mängd, inte en bättre modell.

Kriteriet var satt som ett *intervall* (0,25–0,65) just för att fånga både sänkning och
orimlig höjning. +0,57 ligger inom det, vilket var poängen: mängderna är jämförbara.
Att citera +0,57 som projektets resultat vore fel — det tal som gäller är fortfarande 0,4255
på referensmängden.

---

## Vad detta stänger

`docs/sjalvgranskning.md` har haft en öppen lucka som aldrig numrerades: modellen hade aldrig
mötts av en negativ klass. Den är stängd.

Kvar öppet i samma dokument: punkt 1 (vi har aldrig sett rådata), punkt 2
(replikatöverensstämmelse — delvis åtgärdad genom mognadsaxelns konkordansmätningar),
punkt 6 (utvärderingsregioner valda med hjälp av facit) och punkt 7 (marginalen mot naiv arm).

---

## Begränsningar

1. **Ingen jämförelse med AlphaGenome 2.** AG2-anrop på 12 782 fönster kostar kvot och kräver
   egen förregistrering. Frågan här var om *vår* modell duger till design, inte vem som är bäst.
   Flotoswitch rapporterar 0,7614 för sin `v1` mot AG2:s 0,8581 på oselegerade rutor vid två
   gener — andra regioner, annan modellversion, och inte en referens vi använder.
2. **Öppet/stängt är inte aktivitet.** Se ovan.
3. **Modellen tränades inte för klassificering.** Den optimerades på regression bland toppar.
   Att den ändå når 0,96 är ett generaliseringsfynd, men AUROC är inte det mått den optimerades
   mot.
4. **En modell, ett frö.** Referenskörningarna använde tre frön; detta test använder
   `model_best.pt`. Spridningen mellan frön på detta mått är omätt.

## Filer

- `results/bakgrundstest_20261125-011834.json`
- `scripts/bakgrundstest.py`
- `docs/bakgrundstest_prereg.md`
