# Förregistrering: är exklusivitetssignalen något mer än GC-halt?

**Skriven:** 2026-11-25, före mätning. **Committas före första körningen.**

---

## 1. Invändningen som ska prövas

Exklusivitetstestet (`afa5d9f`) gav AUROC **0,8614** och slutsatsen att AP3:s säkerhetsarm är
byggbar. I samma rapport skrev jag att den tyngsta invändningen är GC-halt:

| arm | informationsinnehåll |
|---|---|
| sekvens | 0,3614 |
| **GC-halt ensam** | **0,2832** |

GC står alltså för nära fyra femtedelar av sekvensens informationsinnehåll. *"Exklusiv"* är till
betydande del *"inte GC-rik"*.

**Att låta det stå som ett förbehåll räcker inte.** Följden är konkret: en optimerare som får
poäng för exklusivitet kan nå dit genom att sänka GC-halten, utan att sekvensen blir CNS-tyst i
en cell. Är signalen *enbart* GC är säkerhetsarmen inte byggbar — och slutsatsen i
`exklusivitet_resultat.md` måste dras tillbaka.

---

## 2. Designen

Klassificeraren **tränas inte om**. Samma modell (`results/exklusivitet/model_best.pt`, epok 2)
utvärderas på en delmängd där **GC-halten bär noll information per konstruktion**.

**GC-matchad parning.** För varje exklusiv topp i testmängden söks en promiskuös topp med
GC-halt inom **±0,005** (0,5 procentenheter). Varje promiskuös topp används högst en gång.
Par där ingen match finns utesluts. Frö `RANDOM_SEED = 20261122`.

Resultatet är en balanserad mängd där GC:s egen AUROC ska ligga nära 0,5 — vilket kontrolleras,
inte antas.

---

## 3. Kriterier

### G1 — matchningen fungerar

GC-haltens AUROC i den matchade mängden ska ligga i **[0,45; 0,55]**.

*Detta kriterium misslyckas om* matchningen inte tog bort GC-informationen. Då är G2 inte
tolkbart, och resultatet säger ingenting. Kontrollkriterium, inte hypotes.

### G2 — sekvenssignalen överlever

Sekvensklassificerarens AUROC i den matchade mängden ska vara **≥ 0,65** med 95 %-bootstrap-CI
(1 000 omdragningar) vars undre gräns **överstiger 0,55**.

*Detta kriterium misslyckas om* AUROC faller mot 0,5 när GC hålls konstant. Då var
exklusivitetssignalen i allt väsentligt bassammansättning, en designoptimerare kan nå höga poäng
genom att sänka GC utan att vinna något biologiskt, och **slutsatsen att AP3:s säkerhetsarm är
byggbar måste dras tillbaka.**

Tröskeln 0,65 är densamma som E1:s, satt av samma skäl: frågan är om signalen finns, inte om
den är stark. Kravet att undre CI överstiger 0,55 är tillagt här eftersom 0,5 är det som ska
uteslutas.

### G3 — de kanoniska elementen håller

Eh5 och Eh7 ska ligga över medianen bland de toppar i testmängden som har **GC-halt inom ±0,02
av deras egen**.

*Detta kriterium misslyckas om* deras höga poäng i huvudtestet kom av att de har ovanlig
GC-halt. Då hittade klassificeraren dem av fel skäl.

### Utfall

- **Signalen är mer än GC:** G1, G2 och G3 passerar. Exklusivitetsslutsatsen står, och
  designpipelinen behöver GC-begränsningen som försiktighetsåtgärd men inte som räddning.
- **Delvis:** G2 passerar men G3 faller → signal finns i stort men inte vid de element som
  betyder mest.
- **Dras tillbaka:** G2 faller → exklusivitetsresultatet var GC i förklädnad.
  `docs/exklusivitet_resultat.md` förses med en tillbakadragning, och AP3:s säkerhetsarm är inte
  byggbar med denna metod. Nästa steg vore då att träna om på GC-matchad data och se om något
  alls återstår.

Inga trösklar justeras efter körning.

---

## 4. Vad jag redan vet

Att GC ensam ger informationsinnehåll 0,2832 mot sekvensens 0,3614. Jag vet **inte** hur mycket
som återstår när GC hålls konstant — ingen stratifierad eller matchad utvärdering är gjord.

Skillnaden 0,3614 − 0,2832 = 0,078 är **inte** ett förhandsbesked om utfallet:
informationsinnehåll är inte additivt, och en matchad mängd kan ge både mer och mindre än
differensen antyder.

## 5. Vad testet inte avgör

1. **Modellen tränades på omatchad data** och kan ha lärt sig GC som genväg. Ett svagt utfall
   betyder att *denna* modell inte bär mer än GC — inte nödvändigtvis att sekvensen inte gör det.
   Omträning på matchad data är uppföljningen, inte detta test.
2. **En negativ vävnad**, som förut.
3. **Ingen mekanism.** Ett positivt utfall säger att något utöver GC finns, inte vad.
