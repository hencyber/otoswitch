# Resultat: slumpregionsarmen — toppankringen flaterar

**Förregistrering:** `docs/slumpregioner_prereg.md`, commit `aacc427`. Skriptet committat före
resultatet.
**Körd:** 2026-11-30. **Utfall: R1 FALLER.** R2 och R3 passerar.

**Varje ρ i projektet ska härefter rapporteras med arm B vid sin sida.** Det är
förregistreringens egen följd av detta utfall, inte en tolkning i efterhand.

---

## 1. Talen

| arm | n | modell | naiv | GC | permuterad |
|---|---|---|---|---|---|
| **A** toppankrad | 37 204 | **+0,4048** [0,3961; 0,4135] | +0,3164 [0,3076; 0,3257] | +0,0694 | +0,0044 |
| **B** slumpad, med signal | 4 185 | **+0,2991** [0,2702; 0,3273] | +0,2530 [0,2255; 0,2815] | +0,0455 | +0,0063 |
| **C** slumpad, allt | 20 000 | +0,0641 [0,0485; 0,0781] | +0,0441 [0,0279; 0,0602] | −0,0333 | −0,0054 |

| kriterium | krav | utfall |
|---|---|---|
| **R1** modellen slår naiv i arm B, icke-överlappande CI | +0,2702 mot +0,2815 | **FAIL** |
| **R2** arm C tolkbar, nollandelen rapporterad | **79,1 %** noll i båda populationerna | **PASS** |
| **R3** degraderingen kvantifierad | **ρ(A) − ρ(B) = +0,1057** | **PASS** |

Arm A reproducerar de tidigare rapporterade talen (0,408 mot 0,335), vilket är en
reproducerbarhetskontroll jag inte planerade men tar emot.

## 2. Två fynd som ska stå tillsammans

### Toppankringen flaterar, och mätbart

**En fjärdedel av korrelationen försvinner** när fönstren inte längre väljs med hjälp av facit:
+0,4048 → +0,2991. Det var exakt vad armen fanns för att mäta, och svaret är inte litet.

Marginalen mot den naiva "var är kromatinet öppet"-armen **halveras** också: från +0,0884 till
+0,0461 (parad skillnad, se nedan).

### Men modellen är inte bara en öppenhetsdetektor

R1 är formulerat som icke-överlappande **marginal**-CI. Det är ett svagt test för två
korrelationer mätta på **samma** fönster, eftersom de delar brus. Den parade bootstrappen av
skillnaden — samma metod projektet använder för AG2-jämförelsen (+0,198 [+0,142; +0,251]) — ger:

| arm | parad skillnad modell − naiv | 95 %-CI | utesluter noll |
|---|---|---|---|
| A toppankrad | **+0,0884** | [+0,0803; +0,0963] | ja |
| **B slumpad** | **+0,0461** | **[+0,0219; +0,0706]** | **ja** |
| C slumpad, allt | +0,0200 | [+0,0092; +0,0310] | ja |

**Modellen slår den naiva armen även på fönster som inte valts från toppar.** Effekten är
halverad, men den är där, och den är entydig med det test som passar datan.

### R1 står kvar som MISSLYCKAT

Förregistreringen angav marginal-CI. Det testet föll. **Att i efterhand byta till parad bootstrap
och kalla kriteriet godkänt vore precis det regel 4 finns för att hindra**, och jag gör det inte.
Utfallet står på R1 = FAIL.

Diagnosen rapporteras därför som en diagnos, tydligt skild från utfallet — men den måste
rapporteras, för att skriva *"modellen slår inte naiv utanför toppar"* vore sakligt fel.

Detta är **elfte gången** i projektet ett förregistrerat kriterium visar sig ha valt fel
mätredskap, och den gång det spelar mest roll: resultatet är negativt, och frestelsen att
statistik-shoppa är som störst.

## 3. Arm C: 79,1 % av genomet är noll i båda populationerna

ρ = +0,0641 för modellen. Med fyra femtedelar nollor mäter arm C till stor del förmågan att
förutsäga **frånvaro** av signal, inte celltypsselektivitet. Det var det väntade utfallet, och
R2 fanns som tolkningsspärr snarare än prestandakrav: talet får inte rapporteras utan
nollandelen vid sin sida.

GC-kontrollen är **negativ** i arm C (−0,0333) men positiv i A och B. Alltså förutsäger GC-halt
celltypskontrasten i motsatt riktning när man lämnar de öppna regionerna — ännu ett skäl att
inte läsa arm C som ett prestandamått.

## 4. Vad detta betyder för AP3

**En kandidat är per definition inte toppankrad.** De trettio kandidaterna poängsätts i fast
neutral flank, alltså i en sekvenskontext som liknar arm B och C mer än arm A.

Det ändrar inte ett enda tal i `urval_v3_resultat.md` — kandidaterna rangordnas mot varandra,
och alla trösklar är percentiler av naturliga kärnor mätta på samma sätt. Men det ändrar hur
**oraklets** styrka ska beskrivas:

> Modellen förutsäger celltypskontrast med ρ ≈ 0,40 på toppankrade fönster och ρ ≈ 0,30 på
> slumpade fönster med signal, och slår en naiv öppenhetsbaslinje med +0,088 respektive +0,046
> (parad bootstrap). Marginalen är reell men halveras utanför toppar.

Den formuleringen ska ersätta varje ensamt "ρ = 0,43" i projektets sammanfattningar.

## 5. Begränsningar

1. **Det prövar regionvalet, inte facit.** Punkt 1 (aldrig sett rådata) och punkt 2 (ingen
   IDR mellan replikat) i `sjalvgranskning.md` står oberörda, och punkt 2 är nu den högst
   prioriterade öppna.
2. **Normaliseringen är den kritiska detaljen.** Slumpfönstren normaliseras med konstanter
   beräknade över **konsensusmängden**, inte över sig själva — annars vore armarna på olika
   skalor. Projektet har gått i den fällan en gång.
3. **4 185 fönster i arm B** mot 37 204 i arm A. CI:n är bredare, och det är en del av skälet
   att marginal-CI överlappar.
4. **Slumpade fönster är inte neutrala.** Genomet domineras av icke-regulatorisk sekvens.

## Filer

- `results/slumpregioner_20261130-201411.json`
- `results/slumpregioner_A_toppankrad.parquet`, `..._B_slump_med_signal.parquet`,
  `..._C_slump_allt.parquet` (per-fönster-värden, så att diagnoser inte kräver ny körning)
- `scripts/slumpregioner.py`
