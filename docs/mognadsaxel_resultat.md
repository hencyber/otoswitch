# Resultat: mognadsaxeln del 1 (facit)

**Förregistrering:** `docs/mognadsaxel_prereg.md`, commit `0b99a31`.
**Körd:** 2026-11-23. **Utfall: NO-GO. Del 2 (modellen) körs inte.**

---

## Kort

Klass 2-enhancerna vid *Atoh1* **stänger ned** sin H3K4me1 under mognaden, och för `Eh7`
sker det tidigt — 91,5 % av nedgången är klar redan vid P6, precis som litteraturen anger.

Men nedstängningen är **inte specifik**. En slumpmässig region på chr6 med samma längd, samma
TSS-avstånd och samma H3K4me1-nivå vid P1SC stänger ned lika mycket. Eh5 hamnar på 71:a
percentilen i sin egen matchade bakgrundsfördelning, Eh7 på 90:e — båda under det förregistrerade
kravet på 95.

Hela stödjecellsgenomet tappar H3K4me1-priming när cellen mognar. Eh5 och Eh7 följer med i den
rörelsen; de pekas inte ut av den.

---

## Utfall mot förregistrering

| kriterium | krav | uppmätt | utfall |
|---|---|---|---|
| **K1** klass 2 stänger, kontrastgruppen inte | båda > 0 och skillnad ≥ 1,0 | +2,531 mot +1,086, skillnad **+1,446** | **PASS** |
| **K2** över matchad bakgrund | båda > 95:e percentilen | Eh5 **46**, Eh7 **57** (decilmatchad) | **FAIL** |
| **K3** P6-ledet bär effekten | minst ett ≥ 50 % vid P6 | Eh5 42,6 %, **Eh7 91,5 %** | **PASS** |

**Go/No-Go enligt förregistreringen:** K2 faller → **No-Go**. Del 2 körs inte.

---

## Mätvärden

Genomnormaliserad H3K4me1 (varje replikat skalat mot sitt eget medelvärde av `signalValue`
över alla toppar i filen), mm10, GSE150010.

### Målgrupp — klass 2

| region | P1SC | P6SC | P21cSC | P21uSC | log2 P1/P6 | log2 P1/P21c |
|---|---|---|---|---|---|---|
| Eh5 | 2,528 | 1,738 | 0,673 | 1,023 | +0,538 | +1,894 |
| Eh7 | 2,904 | 0,533 | 0,314 | 1,045 | +2,424 | +3,168 |

### Kontrastgrupp — skulle inte stänga

| gen | P1SC | P6SC | P21cSC | log2 P1/P6 | log2 P1/P21c |
|---|---|---|---|---|---|
| Sox2 | 0,412 | 0,165 | 0,278 | +1,275 | +0,553 |
| Hes5 | 0,768 | 0,243 | 0,283 | +1,619 | +1,410 |
| Lfng | 3,942 | 1,740 | 4,599 | +1,175 | **−0,222** |
| Prox1 | 0,265 | 0,217 | 0,013 | +0,276 | **+3,607** |
| Fgfr3 | 0,364 | 0,093 | 0,166 | +1,865 | +1,086 |

**K1 passerade, men svagt.** Bara `Lfng` håller sin priming genom mognaden. `Prox1` faller
**+3,607** — mer än Eh7. Kriteriet bygger på kontrastgruppens *median*, och medianen räddas av
att tre av fem gener ligger mitt emellan. Hade jag satt kriteriet på max i stället för median
hade K1 fallit också. Det är inte ett starkt PASS, och det ska inte beskrivas som ett.

### Bred målgrupp — Dataset S4D

164 S4D-gener på chr6/chr18, 2 593 unika P1SC-toppar inom ±200 kb:

- median log2(P1SC/P6SC) = **+0,893**
- median log2(P1SC/P21cSC) = **+0,866**
- andel toppar med log2(P1/P6) > 0,5: **64,3 %**

Artikeln (PNAS 2024, huvudtexten, verifierad i vår egen kopia) anger **82,5 % (5 124 / 6 208)**
av klass 2-lika toppar med log2FC < −0,5 mellan P1 och P6 — men på **ATAC-tillgänglighet**, inte
H3K4me1. Vår 64,3 % på H3K4me1 går i samma riktning med lägre magnitud, på ett annat märke.
Siffran 82,5 % är nu läst ur primärkällan och inte längre en andrahandsuppgift.

Att 64 % av *alla* P1SC-toppar kring dessa gener faller är samtidigt själva förklaringen till att
K2 faller: bakgrundsfrekvensen är så hög att enskilda element inte sticker ut.

### Kontrollarmar

| arm | värde | tolkning |
|---|---|---|
| permuterade stadieetiketter (n = 20) | medel −0,659, spann [−3,03; +2,14] | observerat +2,531 ligger över alla 20 — mätningen är **inte brus** |
| ortogonal kontrast P21cSC vs P21uSC | −0,597 och −1,703 | **inte nära noll** — men se rättelsen nedan: det är koklea mot **utriculus**, inte två mogna stadier |
| naiv baslinje (S4D-median) | +0,866 | Eh5 (+1,894) och Eh7 (+3,168) slår den, men inte med marginal mot spridningen |
| nivåberoende | Spearman(P1SC-nivå, log2-nedgång) = −0,321 | svagt; n = 7 regioner, inte tolkbart |

Permutationsarmen är viktig: nedstängningen är **verklig**. Det är specificiteten som saknas,
inte signalen.

> **Rättelse 2026-11-30.** Jag beskrev den ortogonala armen som "två mogna stadier". Det är fel.
> Verifierat mot GEO:s `Sample_source_name`: **`P21cSC` är koklea, `P21uSC` är utriculus** —
> `c` och `u` står för organ, inte för behandling. Armen är alltså en **vävnadskontrast** vid
> samma ålder, inte en åldersjämförelse.
>
> Det gör den till en **starkare** ortogonal kontroll än jag trodde: ett annat organ är ett
> bättre "ska inte korrelera"-negativ än två redundanta åldrar. Inget utfall ändras — armen
> gjorde sitt jobb — men beskrivningen var osaklig, och slutsatsen i stycket nedan gäller
> skillnaden mellan två organ, inte mellan två åldrar.

Att P21cSC och P21uSC skiljer sig 0,6–1,7 log2-enheter
vid Eh5/Eh7 betyder att kokleär och utrikulär stödjecell skiljer sig påtagligt vid just dessa
regioner. Replikatkonkordansen för P21uSC
är dessutom lägst i hela materialet (0,407).

---

## Regel 12: är det negativa utfallet verkligt?

Ett falskt negativt ser ut som ett resultat och stoppar inga larmklockor. Innan K2:s FAIL får
stå kontrollerades det mot rådatan — och **jag hittade ett fel i min egen förregistrering**.

K2 matchar bakgrund på *decil* av P1SC-nivå. Båda målregionerna ligger i översta decilen, och den
är bred (0,10–2,49). Den matchade bakgrunden fick därför median-P1SC **0,40–0,49** mot målens
**2,53–2,90** — 5–6× svagare regioner. Bara 16 % av bakgrunden låg inom ±50 % av målets nivå.
På svag signal är log2-kvoter instabila (pseudocount 0,01 gör att 0,10 → 0,001 ger +3,4), så
bakgrundens nedgångar kunde vara uppblåsta av precis den instabilitet matchningen skulle förhindra.

Omkörning med **kalibermatchning** (P1SC inom ±25 %, `scripts/maturity_part1_regel12.py`):

| region | mål P1SC | bakgrund P1SC | observerat | bakgrundsmedian | percentil |
|---|---|---|---|---|---|
| Eh5 | 2,528 | 2,248 (n = 792) | +1,894 | +1,015 | **71,5** |
| Eh7 | 2,904 | 2,552 (n = 621) | +3,168 | +0,923 | **90,5** |

Nu är bakgrunden verkligt matchad. Percentilerna stiger — Eh7 från 57 till 90,5 — men **båda
ligger kvar under 95**. Decilmatchningens brist var verklig och ändrade inte utfallet.
**Det negativa resultatet är verifierat.**

Asymmetrin i detta prov är avsiktlig och står i skriptets huvud: det får bara **stärka** ett FAIL.
Hade kalibermatchningen lagt en målregion över 95 vore slutsatsen "K2 är inte utvärderingsbart som
förregistrerat, kräver ny förregistrering" — inte "K2 passerar". Allt annat vore
efterhandsräddning.

---

## Vad detta betyder

**Inte** att premissen är fel. Det mäter inte det.

Vad som visades: H3K4me1 vid klass 2-enhancerna faller under mognaden, tidigt för Eh7, och det
är inte brus. Vad som inte visades: att det fallet är något annat än den generella postnatala
nedstängningen av stödjecellens primade kromatin.

Tre förbehåll som gör frågan öppen snarare än avgjord:

1. **n = 2.** Hela målgruppen är Eh5 och Eh7. Två element bär inget specificitetstest. Att Eh7
   hamnar på 90,5:e percentilen med ett tvåelementsurval är inte urskiljbart från slumpen.
2. **Fel märke för frågan?** Artikelns 82,5 % gäller ATAC. H3K4me1 är priming, inte aktivitet —
   Tao et al. beskriver nedstängningen som tvåstegs, där H3K27-deacetylering är det andra steget.
   **H3K27ac finns i datan men bara för P1SC och P1HC**, inte för P6 eller P21. Mognadsaxeln i
   H3K27ac går alltså inte att mäta med det vi har.
3. **Kontrastgruppen höll inte.** Fyra av fem SC-identitetsgener tappar också priming. Antagandet
   att stödjecellens identitetsregioner står kvar genom mognaden är inte uppfyllt i datan, och
   det var det antagandet K1 vilade på.

Det tredje förbehållet är samma biologi som klustringen visade i går: tillgänglighet och priming
vid stödjecellsgener skiljer inte det man hoppas vid dessa åldrar. Två oberoende analyser har nu
pekat på samma sak.

---

## Vad som inte görs

Ingen ny tröskel, ingen tredje matchningsvariant, ingen omviktning av kontrastgruppen för att få
K1 att hålla starkare. Kriterierna låstes i `0b99a31` och utfallet står.

Ett fjärde försök på samma fråga med samma data hade varit att leta efter en formulering som
passerar. Vill man gå vidare krävs antingen fler klass 2-element (en genomtäckande definition av
klass 2-lika toppar, som artikeln använde, i stället för två kurerade element) eller H3K27ac vid
P6 och P21 — data som inte finns i GSE150010. Båda kräver egen förregistrering.

## Filer

- `results/maturity_part1_20261123-230312.json` — förregistrerad körning
- `results/maturity_part1_regel12_20261123-230542.json` — regel 12-kontrollen
- `scripts/maturity_axis_part1.py`, `scripts/maturity_part1_regel12.py`
- `src/otoswitch/maturity.py` — genomnormaliseringen

## En notering om implementationen

Förregistreringen angav "Dataset S4D, TSS ±200 kb" utan att säga vilken *enhet* som mäts inom
fönstret. Jag valde P1SC-toppar inom fönstren, eftersom artikelns egen enhet är toppar
(6 208 klass 2-lika toppar) och ett 400 kb-fönster som helhet domineras av bakgrund. Det valet
gjordes **efter** att förregistreringen committats, och det ska stå här snarare än passera tyst.
Det påverkar inte K1–K3, som alla avgörs på de kurerade regionerna.
