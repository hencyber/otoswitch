# Förregistrering: var `O1`:s fall mitt eget ingrepp?

Skriven 2026-12-03, **före** en enda träningskörning i den här omgången.
Genombygge **mm10**. `chr6`/`chr18` berörs av **inget** kriterium och ingår inte i någon
träning. `chr3`/`chr16` är förbrukade som undanhållen mängd och används **inte** som sådan här.

---

## 1. Varför den här körningen görs

`docs/omtraning_resultat.md`: `O1` föll, och `B_vart` var sämre än `A_deras` över labbgränsen
(`−0,0226` [−0,0331; −0,0125]). Båda förklaringar jag prövade i efterhand motbevisades.

Tre kandidater lämnades **oprövade**, och en av dem är ett ingrepp **jag själv införde**:

> `B` winsoriserades vid `p99.9`; `A` fick inget ingrepp. Motivet var att `signalValue` är
> implicit begränsad, och ingreppet rör `0,1 %` av fönstren, men asymmetrin är verklig.

Så länge den står oprövad vilar slutsatsen *"det kontinuerliga facitet duger att mäta med men
inte att träna på"* delvis på min egen asymmetri. Det är inte godtagbart att låta stå.

Den andra kandidaten blev **motiverad av fallet**: bakgrundskorrigerad täckning. Den förkastades
en gång därför att den var ett sämre *utvärderingsmål* (`ρ = +0,4229` mot `+0,4442`), men `O1`
visade att utvärderings- och träningsmål är skilda frågor, så det talet säger ingenting om dess
värde som träningsmål.

## 2. Uppställningen — en faktoriell design

Fyra armar, identiska i allt utom målet. Tre frön var, `12` träningskörningar.

| arm | mål | ingrepp |
|---|---|---|
| `A_deras` | `peak_matrix.parquet` (`signalValue`) | inget |
| `B_winsor` | egen täckning | skala `k_B`, winsorisering `p99.9` |
| `C_rat` | egen täckning | skala `k_C`, **ingen** winsorisering |
| `D_bgkorr` | lokalt bakgrundskorrigerad täckning | skala `k_D`, **ingen** winsorisering |

Designen isolerar tre saker var för sig:

- **`C` mot `B`** isolerar **winsoriseringen** — alltså min egen asymmetri.
- **`C` mot `A`** är den rena facitjämförelsen, utan ingrepp på någondera sidan.
- **`D` mot `C`** isolerar **bakgrundskorrigeringen**.

Skalfaktorn per arm sätter målets median till `A`:s, beräknad på träningsfönster. Den behövs
för att `MSE`-förlusten ska vara jämförbar och påverkar **inte** utvärderingsmåttet, eftersom
`log_ratio` normaliserar varje profil till medelvärde `1`.

**Bakgrundskorrigeringen** är glidande median över `±10` fönster (`±10 kb`) per kromosom, med
golv på `1 %` av global median (`src/otoswitch/bakgrund.py`, 32 tester mot en långsam referens).
Median och inte medel, så att en stark topp inte lyfter sin egen bakgrund. Uppmätt efter
korrigering: median exakt `1,0`, `p99.9` mellan `13,4` och `32,9`, max `2 500`–`10 868` — alltså
en svansstruktur jämförbar med råtäckningens, vilket är skälet att `C` och `D` båda körs
**utan** winsorisering.

### 2.1 Den undanhållna mängden: `chr4` + `chr19`

Samma förhandsbestämda regel som förra gången: av alla par av träningsautosomer, det par vars
sammanlagda fönsterantal ligger närmast den befintliga testmängdens storlek — nu med `chr3` och
`chr16` **uteslutna**, eftersom de är förbrukade.

`chr4` + `chr19` = `46 633` fönster mot testmängdens `46 382`, avvikelse `251`. Näst närmast var
`chr10`+`chr14` (`46 953`).

Fönstermängder: träning `363 047`, val `49 575` (`chr13`/`chr9`), undanhållet `46 633`.
`chr3`/`chr16` ligger åter i **träningen** — de är inte den undanhållna mängden här, och de
används inte till någon utvärdering.

**Jämförelser görs inte över körningsgränsen.** Den här omgångens `A_deras` är referensen, inte
förra omgångens, eftersom träningsmängderna skiljer sig. Förra omgångens tal citeras som
bakgrund, aldrig som arm.

## 3. Kriterier

Primärkriterierna mäts på **GSE157398** (Waldhaus/Wang, annat labb, scATAC), som ingen arms mål
är härledd ur, begränsat till toppar på `chr4`/`chr19`.

**Upplösningen är räknad före trösklarna:** `10 314` toppar, vilket vid `ρ ≈ 0,45` ger
`SE ≈ 0,0079` och en marginell CI-bredd omkring `0,031`. Den parade CI:n blir smalare — i `O1`
blev den uppmätt till `0,0206` vid `8 714` toppar. Kriterierna är alltså avgörbara för effekter
ned mot ett par hundradelar, och den effekt som ska avgöras (`O1`:s `0,0226`) ligger över det.

### `P1` — var winsoriseringen orsaken? *(primärt)*

**Krav:** parad bootstrap av `ρ(C_rat) − ρ(A_deras)`.

- **Utesluter CI noll positivt** → den egna täckningen **är** ett bättre träningsmål, och `O1`:s
  fall orsakades av mitt ingrepp. Då ska `docs/omtraning_resultat.md` och `decisions.md`
  rättas, och slutsatsen *"duger att mäta med men inte att träna på"* dras tillbaka.
- **Rymmer CI noll, eller utesluter det negativt** → `O1`:s slutsats står, och den är **inte**
  förklarad av winsoriseringen. Asymmetrin stryks då från listan över oprövade kandidater.

> *Detta kriterium misslyckas om* winsoriseringen var oskyldig och fallet har en annan,
> fortfarande okänd orsak. Då har jag uteslutit en av tre kandidater, vilket är ett giltigt och
> användbart utfall — men inte en förklaring.

### `P2` — winsoriseringens egen effekt *(primärt)*

**Krav:** parad bootstrap av `ρ(C_rat) − ρ(B_winsor)`. Detta är den direkta mätningen av vad
mitt ingrepp gjorde, oberoende av hur `C` står mot `A`.

> *Detta kriterium misslyckas om* winsoriseringen inte har mätbar effekt. Då var den ett
> oskyldigt ingrepp, och `P1`:s utfall handlar helt om facitet.

### `P3` — bakgrundskorrigeringens effekt *(primärt)*

**Krav:** parad bootstrap av `ρ(D_bgkorr) − ρ(C_rat)`, och av `ρ(D_bgkorr) − ρ(A_deras)`.

Hypotesen som `O1` motiverade är att MACS2:s lokala korrigering tar bort en labbspecifik
komponent. Håller den ska `D` överföra bättre än `C`.

> *Detta kriterium misslyckas om* bakgrundskorrigeringen inte hjälper överföringen. Då är
> "labbspecifik bakgrund" inte förklaringen till `O1`, och den tredje kandidaten —
> toppankringen — står kvar som den enda oprövade.

### `P4` — kontrollarmar *(obligatoriskt, projektregel 2)*

För **varje** arm, på GSE157398: huvudsignalen `log2(P1SC/P1HC)` ska slå naiv medelaktivitet,
GC-halt, permuterade etiketter och fel kontrast (`P21cSC/P21uSC`) med parad bootstrap.

> *Detta kriterium misslyckas om* en arm vinner utan att slå sina egna kontroller. Då jämförs
> öppenhetsdetektorer och `P1`–`P3` säger inget om celltypsspecificitet.

### `P5` — fröspridning *(diagnostik, ingen tröskel)*

Spridningen per arm rapporteras. `O4` mätte `sd 0,0022` för `A` och `0,0070` för `B`; om en arms
spridning närmar sig den effekt som ska avgöras är det kriteriet oavgörbart och ska sägas så.

## 4. Sekundärt, utan kriterium

På de undanhållna fönstren (`chr4`/`chr19`) rapporteras varje arm mot **båda** facit, som i
`O3`. Ingen tröskel: `O3` har redan visat att en täckningstränad arm vinner inom datamängden,
och att mäta om det ger ingen ny information. Det rapporteras för fullständighet.

## 5. Vad som inte ändras

- **`orakel_300` står kvar som `NO-GO`.**
- **`chr6`/`chr18` är orörda** och budgeten står på två användningar efter den här körningen.
- **De 30 kandidaterna ompoängsätts inte**, oavsett utfall. Byter oraklet krävs en egen
  förregistrering för `designref`, `D1`–`D11` och urvalet.
- Ingenting sägs om vuxna celler.
- **`chr4`/`chr19` är förbrukade som undanhållen mängd efter den här körningen** och får inte
  återanvändas som sådan.

Ett negativt utfall på alla tre primärkriterierna är ett giltigt utfall: det betyder att `O1`:s
fall varken beror på mitt ingrepp eller på labbspecifik bakgrund, och att den enda kvarvarande
namngivna kandidaten är toppankringen.
