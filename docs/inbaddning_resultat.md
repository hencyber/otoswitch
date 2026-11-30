# Resultat: poängsättning av korta designade sekvenser

**Förregistrering:** `docs/inbaddning_prereg.md`, commit `c78f196`.
**Körd:** 2026-11-30. **Utfall: POÄNGSÄTTNING LÖST.** Alla tre kriterier passerar.

**Vald strategi: fast neutral flank.** Låst för all AP3-poängsättning.

---

## Kort

400 starka toppar på chr6/chr18, centrala 300 bp inbäddade i 1 000 bp, mot deras egen
fullängdspoäng som referens (median **+0,961**).

| strategi | Spearman ρ | 95 %-CI | medianpoäng |
|---|---|---|---|
| nollutfyllnad *(nuvarande beteende)* | 0,7347 | [0,6801; 0,7786] | **+0,116** |
| blandad flank | 0,7424 | [0,6930; 0,7878] | +0,686 |
| upprepning | 0,7621 | [0,7109; 0,8067] | +1,103 |
| **fast neutral flank** | **0,8219** | [0,7798; 0,8580] | **+1,078** |

Fast neutral flank vinner på både korrelation och på att medianpoängen ligger närmast
referensens.

| kriterium | krav | uppmätt | utfall |
|---|---|---|---|
| **I1** nollutfyllnad duger inte | icke-överlappande CI | 0,7786 mot 0,7798 | **PASS**, med marginal **0,0012** |
| **I2** minst en användbar | ≥ 0,70, undre CI > 0,60 | **0,8219** [0,7798; …] | **PASS** |
| **I3** polariteten håller | rätt tecken vid fyra element | alla fyra rätt | **PASS** |

---

## I1 passerar med 0,0012 — och det ändrar tolkningen

Nollutfyllnadens CI slutar på 0,7786; fast neutrals börjar på 0,7798. **Tolv tusendelar.** Formellt
icke-överlappande, i praktiken på gränsen.

Det tvingar en ärligare formulering än den jag utgick från. Nollutfyllnad bevarar
**rangordningen** förvånansvärt väl (ρ = 0,7347). Vad den förstör är **storleken**: medianpoäng
+0,116 mot referensens +0,961, och Eh5 faller från +3,448 till +0,348.

Så fällan jag beskrev i förregistreringen var verklig, men inte riktigt av det skäl jag trodde.
Den förstör inte vilken kandidat som rankas högst — den förstör alla absoluta tal, och därmed
varje tröskel man vill sätta.

Hade jag bara mätt korrelation och inte medianpoäng hade jag dragit fel slutsats i båda
riktningarna.

## I3: polariteten håller

| element | klass | poäng (300 bp, fast flank) | förväntat | fullängd |
|---|---|---|---|---|
| Eh5 | 2 | **+1,855** | + | +3,448 |
| Eh7 | 2 | **+2,228** | + | +2,586 |
| Eh1 | 1 | **−0,761** | − | −0,522 |
| Eh3 | 1 | **−0,236** | − | −8,838 |

Alla fyra tecken rätt. Samma polaritet som H3K27ac-mätningen och ATOH1 CUT&RUN.

---

## Praktisk regel för AP3, som följer av detta

**Magnituden komprimeras även med den bästa strategin.** Eh5 ger +1,855 mot fullängdens +3,448 —
drygt hälften. Eh3 ger −0,236 mot −8,838.

Därför gäller för all kandidatpoängsättning:

1. **Fast neutral flank**, samma flank för varje kandidat, så att poängen är jämförbar mellan dem.
   Flanken är hämtad från chr19 och är stängd i samtliga tolv GSE150010-mätningar.
2. **Kandidater rangordnas mot varandra**, aldrig mot genomiska fullängdsvärden. En kandidat med
   +1,9 är inte "sämre än Eh5" — den är mätt på en annan skala.
3. **Trösklar sätts på kandidatfördelningen**, inte på tal lånade från genomiska mätningar.

Punkt 2 och 3 är precis den sortens förväxling som hade gett en falsk trygghet: en kandidat som
ser svag ut mot Eh5:s +3,448 kan vara likvärdig.

---

## Begränsningar

1. **Kärnor ur verkliga enhancers, inte designade sekvenser.** En designad sekvens kan bete sig
   annorlunda — det är den bästa validering som finns utan MPRA.
2. **ρ = 0,82 betyder att rangordningen i huvudsak bevaras, inte helt.** Ungefär en tredjedel av
   variansen i rangordning går förlorad vid förkortning.
3. **Den neutrala flanken kan bidra med egen signal.** Den är stängd i alla mätningar, men
   "stängd" är inte "neutral". Att samma flank används för alla kandidater gör felet systematiskt
   och därmed oskadligt för rangordning — men det förskjuter absoluta tal.
4. **1 000 bp är modellens träningslängd, inte en biologisk sanning.**
5. **Ingen konstruktkontext.** En riktig AAV-kassett har minimal promotor, ITR och WPRE omkring
   enhancern. Modellen har aldrig sett vektorsekvens.

## Filer

- `results/inbaddning_20261130-121933.json`
- `scripts/inbaddning.py`
