# Resultat: klassificerarexperimentet — båda kriterierna föll, och tolkningen håller inte

Förregistrering `1d5aea5` (`docs/klassificerare_prereg.md`), skript committat `82fccfb` före
körning, resultat `results/klassificerare_20261202-161342.json`. Genombygge mm10.
`chr6`/`chr18` orörda.

## 1. Utfall

| arm | n pos/neg | AUROC | 95 %-CI |
|---|---:|---:|---|
| **klassificerare** (out-of-fold, 4 kromosomhållna folds) | 530/2 646 | **0,6947** | [0,6703; 0,7181] |
| ensemble `pred_P21cSC` (samma fönster) | 530/2 646 | 0,7819 | — |
| **parad skillnad** | | **−0,0873** | **[−0,1136; −0,0610]** |

| kriterium | krav | utfall | status |
|---|---|---|---|
| `K1` parad förbättring | `≥ +0,05` och CI utesluter noll | `−0,0873` [−0,1136; −0,0610] | **FAIL** |
| `K2` absolut nivå | `AUROC ≥ 0,85`, undre CI `> 0,82` | `0,6947` [0,6703; …] | **FAIL** |

Klassificeraren blev alltså **sämre** än den sexkanaliga regressorn, och skillnaden är
entydig åt det hållet.

Kontrollarmar:

| kontroll | AUROC | förväntat | |
|---|---:|---|---|
| GC ensamt | 0,5008 | ≈ 0,50 | ✓ matchningen håller |
| permuterade etiketter | 0,5050 | ≈ 0,50 | ✓ |
| **dinukleotidblandad sekvens** | **0,5792** | ska falla mot 0,50 | **✗ gör det inte** |

`val` (bekräftelse, ej kriterium, `n = 64/320`): `AUROC = 0,7034`.

## 2. Den förregistrerade tolkningen håller inte — och det är mitt fel

Förregistreringens avsnitt 5 säger att ett fall på både `K1` och `K2` *"talar för att 300 bp
sekvens inte bär distinktionen"*. **Den slutsatsen följer inte**, och jag skrev
förregistreringen samma dag.

Jämförelsen är inte rättvis. Ensemblen tränades på **199 956** fönster
(`results/orakel_300/seed20261122/training_history.json`). Klassificeraren tränades på
`≈ 2 400` fönster per fold — en faktor **84**. Att en modell med 84 gånger mindre
träningsmängd presterar sämre är inte ett besked om målvariabeln. Det är ett besked om
träningsmängden.

Förregistreringen låste arkitektur, mängder, folds och trösklar, men **inte
träningsbudgeten**, och jämförelsearmen hade därför en fördel som inte har med
frågeställningen att göra.

Detta är samma feltyp som dokumenterats elva gånger tidigare i projektet, och den fjärde
där felet är *en jämförelse vars två armar skiljer sig i mer än det som prövas*. Att
lärdomen skrevs ned i `docs/avgorbarhet_resultat.md` samma förmiddag hindrade den inte.
Den rutin som fattades var enkel: **lista allt som skiljer armarna åt, inte bara det som är
tänkt att skilja dem åt.**

`K1` och `K2` står som **FAIL**. De prövades som de skrevs, och döps inte om. Det som faller
bort är tolkningen, inte utfallet.

## 3. Vad som däremot står

**Signalen är till övervägande del kompositionell, inte grammatisk.** Klassificeraren når
`AUROC = 0,5792` på dinukleotidblandade sekvenser. En exakt dinukleotidblandning bevarar
dinukleotidsammansättningen men förstör all ordning. Eftersom GC ensamt ligger på `0,5008`
betyder det att den skiljande informationen i allt väsentligt är k-mer-sammansättning bortom
GC — inte motivens arrangemang.

Det påståendet är **inte** känsligt för träningsbudgeten: det är en jämförelse inom samma
modell, på samma sekvenser. Av klassificerarens `0,6947` ligger `0,5792` i komposition.

Det är i linje med `B1_MOTIV_SIGNATUR` i `ap3_v3_audit_resultat.md`, som fann att skillnaden
mellan persistenta och transienta kärnor bärs av 6-mer-frekvenser (`AGGTCA`, `GACTCA`).
Frekvenser, inte syntax.

## 4. Experimentet som faktiskt skiljer målvariabeln från resten

Rätt uppställning håller **förträningen identisk** och byter bara målet:

- **Arm 1:** den förtränade sexkanaliga `SmallCNN300`, fryst, poängsatt på `pred_P21cSC` —
  exakt som i denna körning.
- **Arm 2:** **samma förtränade vikter**, med ett nytt enkanaligt huvud finjusterat på
  samma diskriminering, out-of-fold på samma folds.

Båda armarna har då sett samma 199 956 fönster. Den enda skillnaden som återstår är målet,
vilket var hela frågan. Skillnaden mot denna körning är inte "mer n tills det vänder" — det
är att ta bort en confound som gör utfallet otolkbart, och kriterierna `K1`/`K2` står kvar
som fallna oavsett vad den körningen ger.

Det experimentet kräver en **ny** förregistrering, där listan över vad som skiljer armarna åt
skrivs ut explicit: förträning, träningsmängd, arkitektur, förstärkning, antal epoker,
inlärningstakt — och bara målet får skilja.
