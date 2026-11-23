# Klustringens kriterier v2 — resultat

**Förregistrering:** commit `93c812c`.
**Utfall: FÖRKASTAD.** Andra misslyckade försöket. Ingen tredje omgång, som utlovat.

## Resultat

Hårcellskluster 3 (385 celler), stödjecellskluster 0 (439 celler).

| kriterium | markör | HC | SC | kvot | krav | utfall |
|---|---|---|---|---|---|---|
| 1 | **Ocm** | 0,175 | 0,004 | **47,3×** | ≥ 3 | PASS |
| 2 | **Slc26a5** | 0,423 | 0,115 | **3,67×** | ≥ 3 | PASS |
| 3 | Hes5 | 1,114 | 1,667 | 1,50× | ≥ 2 | **FAIL** |
| 4 | Prox1 | 0,648 | 0,858 | 1,32× | ≥ 1,5 | **FAIL** |
| 5 | ingen icke-sensorisk dominans | — | — | — | — | PASS |
| 6 | ≥ 150 celler i vartdera | 385 / 439 | — | — | — | PASS |

## Hårcellssidan är inte längre en öppen fråga

**Ocm skiljer 47 gånger.** Oncomodulin är praktiskt taget frånvarande i stödjecellsklustret
(0,004 mot 0,175). Slc26a5 ger 3,67×. Två oberoende terminala hårcellsmarkörer.

Kluster 3 **är** hårceller. Det är den starkaste celltypsidentifieringen i hela projektet,
och den avslutar definitivt frågan som min felaktiga omtolkning väckte i går.

## Men stödjecellssidan faller igen — och det är biologi, inte metod

Hes5 ger 1,50× och Prox1 1,32×. Jag sänkte trösklarna från version 1 just för att ta hänsyn
till asymmetrin, och de faller ändå — på nästan exakt samma nivå som den kombinerade panelen
gav förra gången (1,48×).

Det tredje försöket skulle inte ge något annat, och slutsatsen står redan i siffrorna:

> **Kromatintillgänglighet vid stödjecellsgener skiljer inte hårceller från stödjeceller vid
> P2.** Hårceller har gott om öppet kromatin vid Hes5 (1,114) och Prox1 (0,648).

Det är väntat när man tänker efter: hårceller vid P2 härstammar nyligen från
stödjecellsliknande föregångare, och tillgänglighet stängs långsammare än uttryck upphör.
Samma fenomen som hela OtoSwitch-projektet handlar om — enhancers som står öppna innan de
avvecklas — fast betraktat från andra hållet.

Terminala hårcellsgener (Ocm, Slc26a5) är däremot dramatiskt diskriminerande, eftersom de
aldrig varit öppna i stödjeceller.

## Konsekvensen gäller

Förregistreringen sa: *"Faller klustringen står tredjedelsdelningen kvar... Ingen tredje
omgång."*

**Det gäller.** Den externa valideringen står på tredjedelsdelningen med sitt befintliga
förbehåll. Jag skriver inte ett tredje kriterium.

## Vad vi ändå vunnit

1. **Hårcellsidentiteten är fastslagen** med 47× separation på en terminal markör.
2. **En biologisk insikt:** vid P2 är stödjecellsgeners tillgänglighet inte celltypsskiljande.
   All markörbaserad celltypning i denna vävnad måste därför drivas av hårcellssidan.
3. Det förklarar i efterhand varför tredjedelsdelningen fungerade: den delade på
   *Atoh1/Pou4f3* mot *Sox2/Fgfr3*, och det var hårcellssidan som bar separationen.
4. **Det rättfärdigar den externa valideringens tolkning.** Den diskriminerande axeln är
   hårcell mot icke-hårcell, och hårcellsidentiteten är nu oberoende bekräftad.

## Vad som skulle krävas för att gå vidare på stödjecellssidan

Inte ett nytt kriterium, utan ett annat mätsätt: genuttryck i stället för tillgänglighet.
scRNA-datan i GSE157398 (GSM4764088/89) finns och är inte nedladdad. Uttryck skiljer
celltyperna där tillgänglighet inte gör det.

Det är en ny analys som kräver sin egen förregistrering — inte en tredje omgång av denna.
