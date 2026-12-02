# Förregistrering: är målvariabeln flaskhalsen — och slår modellen k-mer-komposition alls?

Skriven 2026-12-02, **före** varje körning. Genombygge **mm10**. `chr6` och `chr18` rörs inte
i något led. `chr9`/`chr13` (`val`) används inte som kriterium (`docs/klassificerare_prereg.md`
avsnitt 3: minsta upptäckbara skillnad där är `+0,100`).

Denna plan ersätter inte `docs/klassificerare_prereg.md`. `K1` och `K2` står som **FAIL**.

---

## 1. Varför en ny uppställning behövs

Den förra körningen jämförde en klassificerare tränad på `≈ 2 400` fönster med en ensemble
tränad på `199 956`. Skillnaden `−0,0873` gick därför inte att tolka: armarna skilde sig i
träningsbudget, inte bara i mål (`docs/klassificerare_resultat.md` avsnitt 2).

Samma körning gav dock ett fynd som **inte** beror på budgeten: klassificeraren nådde
`AUROC = 0,5792` på dinukleotidblandade sekvenser medan GC ensamt ger `0,5008`. Den
skiljande informationen är alltså till övervägande del k-mer-sammansättning, inte
arrangemang. Det reser en fråga som är viktigare än den ursprungliga: **tillför den djupa
modellen något alls utöver k-mer-räkning?**

## 2. Armar — och allt som skiljer dem åt

Lärdomen från förra körningen, tillämpad: skillnaderna listas uttömmande, inte bara den som
är tänkt att prövas.

| arm | förträning | uppgiftsfönster | uppdateringssteg | arkitektur | mål |
|---|---:|---:|---:|---|---|
| **A** fryst ensemble | 199 956 | 0 | 0 | `SmallCNN300`, 6 utgångar | `log1p`-regression |
| **A′** finjusterad regression | 199 956 | ≈ 2 400/fold | `S` | `SmallCNN300`, 6 utgångar | `log1p`-regression |
| **B** finjusterad klassificering | 199 956 | ≈ 2 400/fold | `S` | `SmallCNN300`, 1 utgång | `BCEWithLogitsLoss` |
| **C** k-mer-regression | 0 | ≈ 2 400/fold | — | linjär på 2 080 kanoniska 6-merer | `BCEWithLogitsLoss` |
| **D** från grunden | 0 | ≈ 2 400/fold | `S` | `SmallCNN300`, 1 utgång | `BCEWithLogitsLoss` |

`D` är redan körd (`AUROC = 0,6947`) och räknas om här endast om folds ändras; den ingår för
jämförelsens skull, inte som kriterium.

**`A′` mot `B` skiljer sig i exakt en sak: målet.** Samma förtränade vikter, samma fönster,
samma antal uppdateringssteg `S`, samma inlärningstakt, samma viktminskning, samma
RC-förstärkning (`RC_PROB`), samma folds, samma frö, samma enhet. Endast utgångslagret och
förlustfunktionen byts. `A′`:s mål för dessa fönster finns redan i matrisen — de stängda
negativen har giltiga nollor i alla sex kanaler (uppmätt 2026-12-02: `andel_valid = 1,000`,
`andel > 0 = 0,000` för samtliga kanaler, `n = 30 000`).

`A′` poängsätts på `pred_P21cSC`, precis som `A`.

**Mängder och folds:** identiska med `klassificerare_prereg.md` — `O3`:s konstruktion på
`train`, `530` positiva mot `2 646` GC-matchade negativa, `4` kromosomhållna folds
(`135/131/131/133` positiva), girig deterministisk tilldelning. Allt mäts out-of-fold.

**`C` i detalj:** kanoniska 6-merer (en 6-mer och dess omvända komplement räknas ihop:
`(4⁶ + 4³)/2 = 2 080` särdrag), räknade över de `295` positionerna i varje `300 bp`-fönster,
`log1p`-transformerade och standardiserade med medelvärde och spridning **beräknade enbart på
foldens träningsdel**. Logistisk regression med `L2`, straffstyrkan vald med `3`-faldig
korsvalidering **inom** foldens träningsdel över det fasta rutnätet
`C ∈ {0,01, 0,1, 1, 10}`. Ingen inställning sker på den utelämnade folden.

Valet `k = 6` är inte godtyckligt: `B1_MOTIV_SIGNATUR` i `docs/ap3_v3_audit_resultat.md` fann
att skillnaden mellan persistenta och transienta kärnor bärs av 6-mer-frekvenser (`AGGTCA`,
`GACTCA`, `FDR < 0,05`). `C` prövar alltså just den representation projektets egen mätning
pekat ut.

**Kontrollarmar** på samma out-of-fold-mängd: GC ensamt, permuterade etiketter,
dinukleotidblandad sekvens. De två första ska ligga vid `0,50`; gör de inte det är
matchningen eller folds trasiga och ingenting annat i körningen gäller.

## 3. Upplösning — uträknad före trösklarna

Hanley-McNeils `SE` vid `n = 530/2 646` och `AUROC ≈ 0,78` är `0,0124`. För en **parad**
skillnad på samma fönster, konservativt räknat som om prediktionerna vore oberoende, blir
`SE(skillnad) = 0,0175` och gränsen för 80 % styrka **`+0,0491`**; vid korrelation `0,5` är
gränsen `+0,0347`. Två modeller på samma sekvenser är positivt korrelerade, så den verkliga
upplösningen ligger mellan dessa.

Båda trösklarna nedan är satta till `0,05`, alltså över den konservativa gränsen.

## 4. Kriterier

### `T1` — var målet flaskhalsen? *(primärt)*

**Krav:** `AUROC(B) − AUROC(A′)`, parat på samma out-of-fold-fönster, ska ha
95 %-konfidensintervall som utesluter noll **och** punktskattning `≥ +0,05`.

> *Detta kriterium misslyckas om* ett byte av enbart målet — allt annat identiskt — inte
> lyfter separationen. Då är den sexkanaliga regressionen inte det som håller nere `pred_P21cSC`,
> och nästa förklaring att pröva är arkitektur eller sekvenslängd.

Varför `+0,05`: en mindre förbättring lämnar `AUROC` under `0,83` och därmed fortfarande
under `O3`:s krav `0,85`. En skillnad som inte kan flytta grinden är ingen väg framåt.

### `T2` — slår den djupa modellen k-mer-komposition? *(primärt, och det som kan ändra projektets riktning)*

**Krav:** `AUROC(bästa djupa arm) − AUROC(C)`, parat, ska ha 95 %-CI som utesluter noll
**och** punktskattning `≥ +0,05`. Bästa djupa arm bestäms som den av `A`, `A′`, `B` med högst
out-of-fold `AUROC` — valet görs på armarnas utfall, inte på skillnaden mot `C`, och gynnar
den djupa sidan.

> *Detta kriterium misslyckas om* en linjär modell på 2 080 k-mer-räkningar når lika långt som
> ett nät med `874 182` parametrar förtränat på `199 956` fönster. Då tillför den djupa
> modellen ingenting utöver sammansättning på denna uppgift, och `300 bp`-orakelspåret är
> inte en modelleringsfråga utan en datafråga.

Biologiskt skäl att det inte är en formalitet: en enhancer definieras av vilka faktorer som
binder och hur de står i förhållande till varandra. Bär diskrimineringen ingen
arrangemangsinformation utöver sammansättning, finns inget för en sekvensmodell att lära sig
som en frekvenstabell inte redan fångar — och då kan ingen arkitektur rädda `O3`.

## 5. Tolkning, bestämd i förväg

| `T1` | `T2` | slutsats |
|---|---|---|
| PASS | PASS | Målet var flaskhalsen och djup modellering tillför något. Ett nytt orakel med separat klassificeringshuvud är motiverat; `O3` prövas om i en **ny** förregistrering. |
| FAIL | PASS | Målet var inte flaskhalsen, men sekvensen bär mer än sammansättning. Kvar står arkitektur och sekvenslängd — eget experiment krävs. |
| PASS | FAIL | Motsägelsefullt: målbytet hjälper men ingen djup arm slår k-mer. Rapporteras som sådant; sannolikast ett tecken på att båda ligger nära k-mer-taket. |
| FAIL | FAIL | **Taket är uppgiften, inte modellen.** `300 bp` kring dessa fönster bär inte mer än k-mer-sammansättning. Nästa steg är inte en ny arkitektur utan nya data (`docs/experiment_som_saknas.md`). |

`orakel_300` står kvar som **NO-GO** oavsett utfall. Ingen kandidatgenerering startas på något
av utfallen (projektregel 1). Ett negativt `T2` är det mest informativa utfallet, och det
pekar bort från modellering.

**En körning.** Hyperparametrar, folds, frön och `S` låses i koden och committas före körning.
Inga trösklar ändras efter utfall.
