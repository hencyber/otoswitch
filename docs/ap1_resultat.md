# AP1 Test 1 — resultat

**Körning:** `results/ap1_test1_20261122-194216.json`
**Utfall mot förregistrerade kriterier: NO-GO.**

Kriterierna låstes i commit 9105a04, före körningen. Ingenting nedan har justerats efteråt.

## Resultat

12 fönster à 131 072 bp (4 förspecificerade gener + 8 slumpade med fast frö), 2052 bins med
uppmätt signal, 44 API-anrop. Primärmått: Spearman ρ mellan predikterad log2(SC/HC) och
uppmätt log2(P1SC/P1HC).

| arm | ρ | 95 % CI |
|---|---|---|
| **Huvudsignal SC vs HC** | **+0,190** | [+0,145, +0,234] |
| Kontroll: naiv medelaktivitet | +0,163 | [+0,119, +0,208] |
| Kontroll: sekvens-GC | +0,104 | [+0,057, +0,149] |
| Kontroll: fel celltyp (lever/hjärna) | −0,066 | [−0,107, −0,027] |
| Kontroll: permuterade etiketter | +0,010 | — |

| kriterium | utfall |
|---|---|
| ρ ≥ 0,30 | **FAIL** (0,190) |
| CI utesluter noll | PASS |
| Slår alla kontrollarmar | **FAIL** |

## Tolkning

**Den naiva kontrollen förklarar nästan hela signalen.** "Medelaktivitet" — summan av de två
predikterade profilerna, utan någon celltypsinformation alls — ger ρ = 0,163 mot huvudsignalens
0,190. Konfidensintervallen överlappar kraftigt. Modellen vet alltså *var kromatin är öppet i
koklea i allmänhet*, men skiljer i praktiken inte stödjecell från hårcell.

GC-halt ensam ger 0,104. Drygt halva den rapporterade signalen är trivial sekvensstatistik.

Permutationsarmen ligger på 0,010, vilket visar att pipelinen inte genererar falsk korrelation
av sig själv.

## Det som hade blivit ett falskt genombrott

Torrkörningen använde **enbart Atoh1-fönstret**. Där är ρ = **+0,414** — över tröskeln, med CI
som utesluter noll. Hade vi stannat där, eller valt locus efter att ha tittat, hade resultatet
blivit "AlphaGenome 2 förutsäger stödjecellskromatin vid Atoh1" med en snygg figur.

Per fönster ser det ut så här:

| fönster | mängd | ρ |
|---|---|---|
| Atoh1 | B | **+0,414** |
| Gfi1 | B | +0,119 |
| Pou4f3 | B | +0,063 |
| Lfng | B | +0,016 |
| random:2 | A | +0,328 |
| random:6 | A | +0,024 |
| random:5 | A | −0,027 |
| random:1 | A | −0,052 |
| random:7 | A | −0,086 |
| random:3 | A | −0,152 |
| random:4 | A | −0,350 |

**Median per fönster: +0,016.** Slumpfönstren sprider symmetriskt kring noll. Atoh1 är en
uteliggare, inte ett representativt fönster.

Det sammanslagna ρ på 0,190 kommer därmed till stor del från skillnader *mellan* fönster, inte
från förutsägelseförmåga *inom* fönster. (Per-fönster-medianen är en efterhandsdiagnostik, inte
ett förregistrerat mått, och redovisas som sådan — men den pekar åt samma håll som
primärmåttet.)

## Vad resultatet inte säger

- Det säger **inte** att AlphaGenome 2 är en dålig modell. Det säger att dess
  `imputed_exploratory`-prediktioner för koklea inte bär celltypsupplösning — vilket är precis
  vad DeepMinds egen märkning varnar för.
- Det säger **inte** att enhancer-designidén är fel. Det säger att den inte kan vila på AG2:s
  zero-shot-imputering av innerörat.
- Det testar inte mognad. AG2:s koklea-condition saknar ålder, och facit är P1.

### Kända svagheter i testet

1. 12 fönster är få. Fler skulle strama åt CI, men per-fönster-spridningen tyder inte på att
   riktningen skulle ändras.
2. Facit är bulk-narrowPeak binnat till 128 bp — grovt mot modellens 1 bp-upplösning.
3. Åldersglappet (ålderslös condition mot P1-facit) missgynnar modellen. Det var känt och
   dokumenterat före körningen, och är ett skäl till att tröskeln sattes till 0,30 och inte 0,40.


## Efterkontroll mot primarkallan (2026-11-22, kvall)

Efter korningen lastes AlphaGenomes officiella dokumentation. Den forandrar inte siffrorna men
andrar hur de ska tolkas.

`imputed_exploratory` definieras av DeepMind som: *"Not measured here, and the condition's
measured assays do not reliably constrain this readout. Performance in this regime is not
benchmarked and can be poor or systematically misleading."*
(<https://www.alphagenomedocs.com/user_guides/imputation.html>)

Dokumentationens eget exempelfilter utesluter exploratory-spar helt. Vara kokleaconditions har
inget uppmatt accessibility- eller uttrycksspar - endast CAGE ar `observed` - och CAGE stodjer
inte accessibility-imputering enligt regeltabellen. Darfor ar ATAC exploratory.

**Resultatet ar alltsa precis vad leverantoren forutsager.** Det gor bidraget tydligare, inte
svagare: vi har kvantifierat vad "can be poor" betyder i en konkret vavnad dar ingen matning
finns, med kontrollarmar som visar att den apparenta signalen inte overlever en naiv baslinje.

En rattelse som rot analysplanen men inte detta resultat: klass 1/2-enhancers ar definierade i
**zebrafisk**, inte mus, och i mus stanger Class 2 mellan P1 och P6 - inte P1 till P21. Se
docs/decisions.md. Test 1 jamforde celltyp vid P1 och berors inte.

## Beslut

Förregistrerat utfall: **No-Go för AP2 på AG2-spåret.** Plan B aktiveras — lokal CREsted-modell
tränad enbart på uppmätt ATAC (aldrig på AG2-output, se licensvillkoren).

Detta är ett användbart fynd, inte ett misslyckande: såvitt vi kunnat se är det den första
publika kvantifieringen av AlphaGenome 2:s domängräns mot innerörat, med kontrollarmar som
visar *varför* den apparenta signalen inte håller.
