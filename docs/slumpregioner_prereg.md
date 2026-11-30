# Förregistrering: slumpregionsarmen

**Skriven:** 2026-11-30, före mätning. **Committas före första körningen.**

Åtgärdar punkt 6 i `docs/sjalvgranskning.md`, öppen sedan 2026-11-22. Min egen
prioriteringstabell anger kostnad "timmar" och trovärdighetslyft "medel" — och den är den enda
öppna punkten som kan köras på en kväll.

---

## 1. Problemet, ordagrant ur självgranskningen

> Konsensusfönstren byggdes från toppar i *alla* prover, inklusive testkromosomerna, och vi
> utvärderar bara där det finns uppmätt signal. Modellen såg aldrig testsekvenser eller
> testetiketter under träning — det är rent. Men **var** vi mäter bestäms av facit.

Samtliga rapporterade korrelationer i projektet — ρ = +0,4311 internt, +0,459 externt, och den
tunna marginalen 0,408 mot naiv 0,335 — är mätta på **toppankrade** fönster. Ingen av dem säger
vad modellen gör på genomet som helhet.

Det kan vara flaterande av två skäl: toppankrade fönster är anrikade på regulatoriska element
där modellen är tränad att vara bra, och inklusionsregeln `MIN_MEASURED_SIGNAL` utesluter
fönster där båda jämförda populationerna är noll — alltså just de fönster där en modell lättast
har fel.

## 2. Frågan

> Hur mycket av modellens rapporterade celltypsförmåga beror på att utvärderingsfönstren valts
> med hjälp av facit?

## 3. Armarna

Samtliga mätningar på **chr6 och chr18**, projektets undanhållna testkromosomer, med samma
fönsterbredd (1 000 bp) och samma mått: Spearman ρ mellan predikterad och uppmätt
`log2(P1SC/P1HC)`.

| arm | fönsterval | uppmätt signal |
|---|---|---|
| **A toppankrad** *(nuvarande praxis)* | konsensusfönster ur peakmatrisen | minst en population > 0 |
| **B slumpad, med signal** | slumpade genomiska fönster | minst en population > 0 |
| **C slumpad, allt** | slumpade genomiska fönster | **ingen filtrering** |

Per arm körs dessutom de obligatoriska kontrollerna (regel 2):

| kontroll | konstruktion |
|---|---|
| naiv | medelvärde över populationerna, samma fönster |
| GC | sekvensens GC-halt |
| permuterad | uppmätta etiketter permuterade |

**Antal fönster:** 20 000 slumpade icke-överlappande fönster per arm, dragna med
`RANDOM_SEED = 20261122` ur chr6+chr18 exklusive N-block, utan hänsyn till toppar. Arm A tar
samtliga tillgängliga testfönster ur matrisen (48 945 totalt, varav chr6/chr18-delmängden).

## 4. Kriterier

### R1 — modellen slår naiv även utan toppankring

I arm **B** ska modellens ρ överstiga den naiva armens med icke-överlappande 95 %-bootstrap-CI.

*Detta kriterium misslyckas om* marginalen mot naiv försvinner när fönstren inte längre väljs
från toppar. Då är en betydande del av den rapporterade celltypsförmågan en effekt av
regionvalet, och **varje ρ i projektet måste rapporteras med arm B vid sin sida.** Biologiskt
skäl: ett orakel som ska poängsätta *designade* sekvenser måste fungera på sekvenser som inte
plockats ut för att de redan är öppna — AP3-kandidater är per definition inte toppankrade.

### R2 — arm C är tolkbar eller förklaras

I arm **C** ska andelen fönster där båda populationerna är noll rapporteras, och ρ anges med
den andelen vid sin sida.

*Detta kriterium misslyckas om* arm C domineras så av nollor att ρ blir ett mått på
nolldetektering i stället för celltypsselektivitet. Det är det väntade utfallet, och det ska
då sägas rakt ut i stället för att ρ rapporteras utan sammanhang. Kriteriet är en
tolkningsspärr, inte ett prestandakrav.

### R3 — degraderingen kvantifieras

Skillnaden ρ(A) − ρ(B) ska rapporteras med bootstrap-CI.

*Detta kriterium misslyckas om* skillnaden inte går att skatta, exempelvis för att armarna har
för få gemensamma fönster. Då är jämförelsen inte gjord och ingen slutsats får dras.

### Utfall

- **Står:** R1 passerar → modellens celltypsförmåga är inte en artefakt av regionvalet, och
  ρ(A) − ρ(B) anger hur mycket toppankringen flaterar.
- **Faller:** R1 faller → en betydande del av projektets rapporterade förmåga beror på var vi
  mätt. Det är **inte** ett No-Go för AP3 i sig, men det ska stå i varje sammanfattning och i
  varje rapport som listan ingår i.

Inga trösklar justeras efter körning.

## 5. Vad jag redan vet

De toppankrade talen: ρ = +0,4311 internt på 1 809 fönster, +0,5111 för hjärnkanalen på 48 945,
+0,459 externt, naiv 0,335 mot modellens 0,408 på hela testmängden. Jag har **inte** mätt
någonting på slumpade fönster, och jag vet inte hur stor andel av genomet som är noll i båda
populationerna.

## 6. Vad testet inte avgör

1. **Det prövar regionvalet, inte facit.** Punkt 1 och 2 i självgranskningen — att vi aldrig
   sett rådata och aldrig mätt replikatöverensstämmelse — står kvar oberörda.
2. **Det prövar inte AP3-kandidaterna.** De poängsätts i fast neutral flank, inte i genomiska
   fönster.
3. **Slumpade fönster är inte neutrala.** Genomet domineras av icke-regulatorisk sekvens, så
   arm C mäter till stor del förmågan att förutsäga frånvaro av signal.
