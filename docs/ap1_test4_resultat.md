# Test 4 — resultat

**Körning:** `results/ap1_test4_20261122-204031.json`
**Förregistrering:** commit `577d6f8`, skriven före beräkning.
**Utfall: EJ BEKRÄFTAD.**

## Hypotesen

Att AlphaGenome 2 skulle vara bättre på celltypsskillnaden vid regulatoriska element än över
genomet i stort. Grunden var efterhandsfyndet ρ = 0,737 vid de nio PNAS-kartlagda
Atoh1-enhancerna.

## Resultat

n = 5 899 bins över elva fönster. cCRE-indelning ur ENCODE (`encodeCcreCombined`, mm10).

| grupp | n | huvudsignal | naiv | fel celltyp |
|---|---|---|---|---|
| cCRE enhancer | 1 460 | **+0,206** [0,153–0,255] | +0,065 | −0,064 |
| cCRE promotor | 286 | +0,091 | **+0,297** | +0,269 |
| cCRE (alla) | 1 842 | +0,193 | +0,078 | −0,036 |
| **övriga bins** | 4 057 | **+0,260** [0,229–0,290] | +0,276 | −0,147 |
| PNAS-enhancers | 70 | +0,737 | −0,138 | **+0,416** |

Δρ (enhancer − övriga) = **−0,054**, CI [−0,115, +0,004].

| kriterium | utfall |
|---|---|
| 1. ρ vid enhancer-cCREs ≥ 0,40 | **FAIL** (0,206) |
| 2. Δρ > 0, CI utesluter noll | **FAIL** (−0,054) |
| 3. Slår naiva armen på samma bins | PASS |
| 4. Fel celltyp stiger mindre | PASS |
| 5. n ≥ 100 | PASS |

## Vad det betyder

**Hypotesen är falsifierad, inte bara obekräftad.** Modellen är inte bättre vid regulatoriska
element — den är marginellt *sämre* (0,206 mot 0,260). Riktningen är fel, inte bara svag.

Vid enhancer-cCREs slår huvudsignalen visserligen den naiva armen tydligt (0,206 mot 0,065),
så den lilla signal som finns där *är* celltypsspecifik. Men nivån är låg.

Promotorarmen visar motsatsen: där är den naiva armen (0,297) nästan tre gånger starkare än
huvudsignalen (0,091), och fel celltyp (0,269) nästan lika stark. Promotorer förutsägs alltså
av generell aktivitet, inte av celltyp — precis som förregistreringen förutsåg och skälet till
att enhancerarmen var den som räknades.

## Efterhandsfyndet är avfärdat — och vi vet varför

ρ = 0,737 vid de 70 PNAS-enhancerbinsen reproducerades. Men den fjärde kontrollarmen avgör
saken: vid **exakt samma bins** ger lever/hjärna-prediktionen ρ = **+0,416**.

En prediktion för helt fel vävnad korrelerar alltså starkt med uppmätt stödjecell-mot-hårcell
vid de binsen. Det är inte celltypsförståelse. Det är ett lokus där allt korrelerar — troligen
för att signalen där domineras av om regionen är öppen överhuvudtaget.

Hade vi rapporterat 0,737 som fyndet hade vi publicerat en siffra vars kontrollarm låg på
0,416. Kriterium 4 fanns i förregistreringen just för detta.

## Konsekvens

Ingen. Test 4 var konstruerat att **inte** kunna ändra Go/No-Go för AP2 — det beslutet togs på
Test 1:s kriterier och står fast.

Det Test 4 ger är att en lockande hypotes är stängd med data i stället för att bli hängande
som "intressant, borde följas upp". Plan B fortsätter oförändrat.

## Ett vunnet metodfynd

Per-bin-korrelation inom öppna regioner är ett svårt mått: både naiva armen och fel-celltyp
armen kan nå 0,3–0,4 där. Utvärderingen av Plan B:s CREsted-modell måste använda samma fyra
kontrollarmar — annars kommer samma lockande siffror tillbaka, då för vår egen modell.
