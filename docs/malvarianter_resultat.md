# Resultat: `O1`:s fall var **inte** min winsorisering

Förregistrering `df0f12d`, skript `883f8ab` (träning) och `e31c58c` (utvärdering), båda
committade före körning. Resultat: `results/malvarianter_eval_20261203-144818.json`.
Genombygge **mm10**. Undanhållet: `chr4`/`chr19`. `chr6`/`chr18` orörda.

**Samlat utfall:** `P1` **FAIL**, `P2` **FAIL**, `P3a` **FAIL**, `P3b` **FAIL**, `P4` **PASS**.

Fyra fall, och varje fall svarar på sin fråga. Två av tre kandidatförklaringar till `O1` är
nu **uteslutna**.

---

## 1. Huvudtalen

GSE157398 (annat labb), `10 228` toppar på `chr4`/`chr19`. Celldelningen ankrad mot de lagrade
talen och identisk: `455` SC / `455` HC, `105 254` toppar.

| arm | ensemble ρ | per frö |
|---|---:|---|
| **`A_deras`** | **+0,4696** | +0,4580 / +0,4366 / +0,4521 |
| `B_winsor` | +0,4282 | +0,4181 / +0,4081 / +0,3973 |
| `C_rat` | +0,4275 | +0,4210 / +0,3997 / +0,4007 |
| `D_bgkorr` | +0,4097 | +0,3881 / +0,3833 / +0,3937 |

## 2. `P2` — **winsoriseringen var oskyldig**. Det var frågan som drev körningen

`ρ(C_rat) − ρ(B_winsor)` = **`−0,0008`** [−0,0074; +0,0048].

CI är snävt och centrerat på noll. Att ta bort winsoriseringen ändrar ingenting mätbart.

Det förregistrerade felscenariot sa: *"Detta kriterium misslyckas om winsoriseringen inte har
mätbar effekt. Då var den ett oskyldigt ingrepp, och `P1`:s utfall handlar helt om facitet."*
Det är precis vad som hände, och tolkningen är därmed förregistrerad och inte efterhandskonstruerad.

**Följden:** `O1`:s slutsats är **inte** en artefakt av min asymmetri. Den kandidaten stryks
från listan över oprövade, och `docs/omtraning_resultat.md` behöver ingen rättelse på den
punkten.

## 3. `P1` — den rena facitjämförelsen bekräftar `O1`, och starkare

`ρ(C_rat) − ρ(A_deras)` = **`−0,0421`** [−0,0504; −0,0328]. Inget ingrepp på någondera sidan.

`O1` mätte `−0,0226` med den winsoriserade armen. Utan ingrepp blir underskottet **större**,
inte mindre. Den egna täckningen är alltså ett sämre träningsmål, och det var den hela tiden.

Frönas intervall överlappar inte (`A`: `0,4366`–`0,4580`, `C`: `0,3997`–`0,4210`), och ingen av
de nio parvisa jämförelserna går åt `C`:s håll.

## 4. `P3` — bakgrundskorrigeringen gör det **sämre**, inte bättre

| jämförelse | parad skillnad |
|---|---|
| `D_bgkorr` − `C_rat` | **`−0,0181`** [−0,0258; −0,0107] |
| `D_bgkorr` − `A_deras` | **`−0,0598`** [−0,0697; −0,0498] |

Hypotesen som `O1` motiverade — att MACS2:s lokala `lambda`-korrigering tar bort en labbspecifik
komponent, och att en egen bakgrundskorrigering därför skulle överföra bättre — är **motbevisad**.
`D_bgkorr` är sämst av alla fyra armarna.

Den andra kandidaten är därmed också utesluten.

## 5. `P4` — alla fyra armarna är verkliga celltypsprediktorer *(obligatoriskt)*

| arm | naiv | fel kontrast | GC | permutation |
|---|---:|---:|---:|---:|
| `A_deras` | +0,4456 | +0,4959 | +0,6072 | −0,0076 |
| `B_winsor` | +0,4005 | +0,5509 | +0,5666 | −0,0007 |
| `C_rat` | +0,3809 | +0,5621 | +0,5658 | −0,0001 |
| `D_bgkorr` | +0,3508 | +0,5856 | +0,5466 | +0,0155 |

Varje arm slår alla sina fyra kontroller. Ingen av dem är en öppenhetsdetektor, så `P1`–`P3`
handlar om celltypsspecificitet och inte om generell tillgänglighet.

## 6. `P5` — fröspridningen är liten nog att kriterierna är avgörbara

| arm | medel | sd | spann |
|---|---:|---:|---:|
| `A_deras` | +0,4489 | 0,0111 | 0,0214 |
| `B_winsor` | +0,4078 | 0,0104 | 0,0209 |
| `C_rat` | +0,4071 | 0,0120 | 0,0213 |
| `D_bgkorr` | +0,3884 | 0,0052 | 0,0104 |

Spridningen (`sd 0,005`–`0,012`) är mindre än varje effekt som avgörs (`0,018`–`0,060`), utom
`P2`:s — och `P2`:s utfall *är* att det inte finns någon effekt, vilket är förenligt.

Spridningen är större än i förra körningen (`0,0022` för `A`), vilket är värt att notera: den
beror på vilken mängd som hålls undan, inte bara på armen.

## 7. Sekundärt: mönstret från `O3` upprepas i alla tre täckningsarmar

På de `35 710` undanhållna fönstren, utan kriterium:

| arm | mot deras facit | mot vårt facit |
|---|---:|---:|
| `A_deras` | +0,4067 | +0,4392 |
| `B_winsor` | **+0,4248** | **+0,4753** |
| `C_rat` | **+0,4266** | **+0,4740** |
| `D_bgkorr` | +0,4151 | +0,4683 |

**Varje** täckningstränad arm slår `A_deras` inom datamängden, mot **båda** facit — och är sämre
över labbgränsen. `O3` var alltså inte en egenskap hos en behandling utan hos täckningsmålet
som sådant, och det är nu uppmätt i tre oberoende varianter.

## 8. Vad som därför står

**Två av tre kandidater är uteslutna med mätning:**

1. ~~Asymmetrisk winsorisering~~ — `P2`: `−0,0008` [−0,0074; +0,0048]. Oskyldig.
2. ~~Labbspecifik bakgrund som lokal korrigering kan ta bort~~ — `P3a`: `−0,0181`. Korrigeringen
   gör det sämre.
3. **Toppankringen** står kvar som den enda namngivna, oprövade kandidaten. Konsensusfönstren är
   definierade ur deras toppanrop, så vårt facit lever på deras koordinatval
   (`docs/sjalvgranskning.md` punkt 6, `ρ`-fall `0,1057`).

**En ny hypotes följer av att `P3` föll, och den namnges som obeprövad.** Om det inte är
bakgrundsnormaliseringen som ger `signalValue` sin överförbarhet, är den närmast liggande
kandidaten dess **tröskling** — att MACS2 kastar bort signal under `p < 0,01` helt, i stället för
att skala ner den. Vår täckning behåller allt, inklusive det som i ett annat labb är brus. Det
vore prövbart med ett tröskelsatt täckningsmål, och det kräver sin egen förregistrering.

**Det som inte ändras:**

- `planb` står kvar som projektets orakel. Inget byte.
- `radata_matrix.parquet` används enbart som utvärderingsfacit. `R1`–`R3` i
  `docs/radata_resultat.md` står.
- De 30 kandidaterna ompoängsätts inte; oraklet är oförändrat.
- `orakel_300` står kvar som `NO-GO`.
- `chr6`/`chr18` är orörda, budgeten står på två användningar. `chr3`/`chr16` och `chr4`/`chr19`
  är förbrukade som undanhållna mängder.

## 9. Och en ärlig avgränsning

Tre körningar i rad (`O1`, diagnosen, den här) har nu gett mer precisa svar om *varför* ett
träningsmål fungerar sämre, utan att göra oraklet bättre. Varje steg har uteslutit en
förklaring, vilket är riktig vetenskap men avtagande nytta.

**Det som binder projektet är inte beräkning.** Det är frånvaron av en tillgänglighetsmätning i
mogna kokleära stödjeceller: `P21_SC_CUTAC` ger replikat-`ρ = 0,2667`, och vårt eget bästa är
`0,3832`. Ingen arkitektur, inget träningsmål och ingen bootstrap löser det.
`docs/projektlage_20261202.md` avsnitt 6 står oförändrat som projektets egentliga nästa steg.
