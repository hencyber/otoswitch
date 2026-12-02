# Förregistrering: generaliserar finjusteringens vinst till andra negativa klasser?

Skriven 2026-12-02, **före** varje körning. Genombygge **mm10**. `chr6` och `chr18` rörs
**inte** — det är en del av poängen (avsnitt 1).

---

## 1. Varför just denna fråga, och varför inte testmängden

`docs/mal_vs_komposition_resultat.md` visade att uppgiftsspecifik finjustering lyfter
`AUROC` från `0,7819` till `0,8548` out-of-fold på träningskromosomerna — över `O3`:s krav.
Den uppenbara frestelsen är att genast pröva en finjusterad modell på `chr6`/`chr18`.

**Det vore fel steg, av två skäl.**

*Först:* `chr6`/`chr18` har redan burit `AP1`-utvärderingen och `orakel_300`-grinden. En
tredje prövning urholkar mängdens status som oberoende, och den kostnaden ska inte betalas
för en modell vars egenskaper vi ännu inte känner.

*Sedan, och viktigare:* finjusteringen lärde modellen skilja `M_PERSIST` från **GC-matchad
stängd DNA**. Det är en kontrast. AP3:s generator optimerar mot oraklet och exploaterar
systematiskt vad oraklet råkar ha lärt sig — det är exakt vad `A2_SOX_SMUGGLING` visade när
den fann dolda `[0,65; 0,80)`-träffar under `D9a`:s tak. Ett orakel som bara lärt sig
"öppet mot stängt" är en öppenhetsdetektor, och en generator som optimerar mot den kommer
att producera öppna sekvenser utan mognadsspecificitet.

Frågan som avgör användbarheten är därför **inte** om vinsten håller på nya kromosomer, utan
om den håller mot **andra negativa klasser än den tränades mot**. Den frågan kan besvaras
helt inom träningskromosomerna.

## 2. Uppställning

Armarna `A` (fryst förtränad ensemble) och `A′` (samma vikter finjusterade på
`M_PERSIST` mot `K_slump`) återskapas exakt som i `mal_vs_komposition.py`: samma folds, samma
frön, samma steg, samma förstärkning. `A′` finjusteras **enbart** mot `K_slump` — ingen av de
andra negativa klasserna ingår i någon träning.

Båda armarna poängsätter sedan, out-of-fold, samma `530` positiva mot fyra negativa klasser:

| negativ klass | n | sedd i finjusteringen | vad den prövar |
|---|---:|---|---|
| `K_slump` GC-matchad stängd | 2 646 | **ja** | referens: vinsten som redan är uppmätt |
| **`M_TRANSIENT`** GC-matchad, neonatalt öppen / moget stängd | 483 | nej | **den biologiskt avgörande förväxlingen** |
| `K_blandad` dinukleotidblandade kopior | 2 650 | nej | är vinsten arrangemang eller sammansättning |
| `BRAIN_open` CNS-öppna fönster | 36 375 | nej | CNS-exklusivitet (`O3`:s fjärde delkrav föll här) |

Negativ tilldelas folds per kromosom på samma sätt som positiva; `K_blandad` ärver sin
förälders fold. En sekvens poängsätts alltid av en modell som inte tränats på dess kromosom.

**Kontroll:** vinsten mot `K_slump` ska reproducera `+0,0729 ± 0,01`. Gör den inte det är
återskapandet trasigt och ingenting annat i körningen gäller.

## 3. Upplösning — uträknad före trösklarna

Hanley-McNeils `SE` vid `AUROC ≈ 0,82`, `n_pos = 530`:

| negativ klass | n neg | `SE(AUROC)` | 80 % styrka, `r = 0` | 80 % styrka, `r = 0,8` |
|---|---:|---:|---:|---:|
| `K_slump` | 2 646 | 0,0116 | 0,0459 | 0,0205 |
| `M_TRANSIENT` | 483 | 0,0131 | 0,0520 | 0,0233 |
| `K_blandad` | 2 650 | 0,0116 | 0,0459 | 0,0205 |
| `BRAIN_open` | 36 375 | 0,0112 | 0,0445 | 0,0199 |

`A` och `A′` delar kropp och förträning, så korrelationen mellan deras prediktioner är hög
(`A′` mot `B` uppmättes till `0,86`). Den parade bootstrappen hanterar korrelationen själv;
tabellen anger var gränsen ligger i de två ytterfallen.

## 4. Kriterier

### `G1` — håller vinsten mot den biologiskt avgörande förväxlingen? *(primärt)*

**Krav:** parad vinst `AUROC(A′) − AUROC(A)` mot `M_TRANSIENT` ska ha 95 %-CI som utesluter
noll **och** punktskattning `≥ +0,0365`.

> *Detta kriterium misslyckas om* finjusteringen i allt väsentligt lärde modellen att skilja
> öppet från stängt. `M_TRANSIENT` är **öppet** — i neonatal stödjecell — men **stängt vid
> mognad**. En öppenhetsdetektor får ingen hjälp där. Då är den finjusterade modellen inte
> ett bättre orakel för AP3, hur bra den än ser ut mot stängd DNA.

Tröskeln `+0,0365` är hälften av den uppmätta vinsten mot den tränade klassen (`+0,0729`).
Motiveringen är inte matematisk utan praktisk: en vinst som till mer än hälften försvinner så
snart den negativa klassen byts är per definition kontrastspecifik, och en generator som
optimerar mot ett sådant orakel optimerar mot kontrasten, inte mot biologin.

Vid `r = 0,8` ligger 80 %-gränsen på `0,0233`, alltså under tröskeln; vid `r = 0` på `0,0520`,
alltså över. Kriteriet är därmed prövbart om korrelationen är så hög som den uppmätta `0,86`,
och det redovisas uttryckligen om den visar sig vara lägre.

### `G2` — blir CNS-exklusiviteten inte sämre *(sekundärt)*

**Krav:** parad vinst mot `BRAIN_open` ska ha 95 %-CI som utesluter noll **positivt**.

> *Detta kriterium misslyckas om* finjustering mot stängd DNA gör modellen sämre på att
> skilja mogna kokleära enhancers från CNS-öppna regioner. Det vore ett direkt hot mot AP3:s
> krav på noll aktivitet i CNS, och skulle betyda att vinsten mot `K_slump` köpts på
> exklusivitetens bekostnad.

### `G3` — arrangemang eller sammansättning *(deskriptivt, ingen tröskel)*

Vinsten mot `K_blandad` rapporteras med CI, utan pass/fail. `K_blandad` bevarar
dinukleotidsammansättning men förstör ordning; en stor vinst där talar för att finjusteringen
skärpt sammansättningskänslighet snarare än arrangemangskänslighet. Deklareras som
deskriptivt eftersom ingen tröskel går att motivera biologiskt i förväg.

## 5. Tolkning, bestämd i förväg

| `G1` | `G2` | slutsats |
|---|---|---|
| PASS | PASS | Finjusteringen lärde något som generaliserar över negativa klasser. **Då**, och först då, är en förregistrerad prövning på `chr6`/`chr18` motiverad — med redovisning av att det är tredje användningen. |
| PASS | FAIL | Vinsten är reell mot mognadsförväxlingen men köpt på CNS-exklusivitetens bekostnad. Oanvändbart för AP3 utan en separat CNS-spärr. |
| FAIL | — | Finjusteringen är kontrastspecifik: en öppenhetsdetektor. `0,8548` är då inte ett framsteg mot ett designorakel, och testmängden ska **inte** spenderas på den. |

`orakel_300` står kvar som **NO-GO** oavsett utfall. Ingen kandidatgenerering startas
(projektregel 1). Ett negativt `G1` är det mest informativa utfallet: det skulle visa att
vägen framåt inte går via mer finjustering av samma orakel.

**En körning.** Folds, frön, steg och trösklar låses i koden och committas före körning.
