# Robusthetsanalys av celltypningen — förregistrering

**Låses av commiten som inför denna fil, före all beräkning.**

## Frågan

Den externa valideringen gav ρ = 0,459, men HC-riktningen i celltypningens valideringssteg
hade bara 8 % marginal. Är resultatet en artefakt av **hur vi delade cellerna**?

## Den saknade kontrollen

Vi har aldrig kört det mest grundläggande testet: **vad händer om cellerna delas
slumpmässigt?**

Om en slumpmässig uppdelning av samma celler också ger ρ ≈ 0,45 mäter vi inte celltyp alls
— då mäter vi något som finns i datan oavsett hur den delas, och hela den externa
valideringen faller. Detta är det enda test som kan ogiltigförklara resultatet helt, och det
borde ha körts först.

## Analyser

**A. Slumpdelning (negativ kontroll).** Dela de 1 367 cellerna slumpmässigt i två lika stora
grupper, 20 oberoende upprepningar med fasta frön. Beräkna ρ som i huvudanalysen.

**B. Känslighet mot markörval.** Upprepa celltypningen med:
1. enbart *Atoh1* mot *Sox2*
2. enbart *Pou4f3* mot *Fgfr3*
3. utökad panel: *Atoh1, Pou4f3, Myo6, Myo7a* mot *Sox2, Fgfr3, Lfng, Hes5*

Variant 3 använder valideringsmarkörerna för delning. Det gör valideringssteget ogiltigt för
just den varianten och den redovisas enbart som känslighetsmått, aldrig som bekräftelse.

**C. Känslighet mot delningsandel.** Översta/understa 20 %, 33 % (originalet) och 50 %.

**D. Känslighet mot TSS-fönster.** ±2 kb, ±5 kb (originalet), ±10 kb.

## Kriterier — fastlagda före beräkning

**Resultatet är robust** kräver samtliga:

1. **Slumpdelning ger |ρ| < 0,10** i alla 20 upprepningar.
2. ρ ≥ **0,25** i alla varianter under B, C och D.
3. Ingen variant ger ρ som överstiger originalets 0,459 med mer än 0,10 — ett kraftigt
   högre värde vid någon godtycklig inställning skulle tyda på att måttet är instabilt,
   inte att vi hittat en bättre inställning.

**Ej robust** → den externa valideringen ska omklassas från "godkänd" till "ej avgjord", och
rapporterna ändras i enlighet med det. Ingen efterhandsmotivering av vilken variant som är
den "rätta".

## Vad som inte får göras

- Ingen inställning väljs ut i efterhand som den riktiga.
- Originalets inställning (±5 kb, tredjedelar, fyra markörer) står kvar som huvudanalys
  oavsett om någon variant ger högre ρ.
- Analysen körs en gång.
