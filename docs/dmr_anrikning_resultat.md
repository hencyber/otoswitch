# Resultat: DMR-anrikning mot författarnas egna anrop

**Förregistrering:** `docs/dmr_anrikning_prereg.md`, commit `f53153c`.
**Körd:** 2026-11-24. **Utfall: NO-GO.** E1 faller.

---

## Kort

Klass 2-lika toppar är **inte** anrikade i de novo SC-specifika DMR:er. De är **utarmade** —
0,48× mot matchad bakgrund.

| DMR-mängd | klass 2 | bakgrund | anrikning | p |
|---|---|---|---|---|
| **de novo SC-specific** | 0,55 % | 1,14 % | **0,48×** | 0,999 |
| de novo HC-specific | 0,82 % | 1,76 % | 0,47× | 1,000 |
| de novo common | 4,77 % | 5,59 % | 0,85× | 0,958 |
| pre-established | 1,60 % | 1,17 % | **1,37×** | 0,057 |

Premissens mekanismhypotes — att klass 2-enhancers låses av de novo-metylering under
stödjecellsmognad — får inget stöd. Den motsägs.

---

## Utfall mot förregistrering

| kriterium | krav | uppmätt | utfall |
|---|---|---|---|
| **E1** anrikning i de novo SC | ≥ 2× och p < 0,01 | **0,48×**, p = 0,999 | **FAIL** |
| **E2** SC-specifikt > HC-specifikt | > | 0,48 mot 0,47 | PASS |
| **E3** de novo > förbefintligt | > | 0,48 mot 1,37 | **FAIL** |

**E2 passerar men betyder ingenting här.** Jag skrev in det som en polaritetskontroll för att
fånga fallet att klass 2 råkade ligga i HC-specifika DMR:er. Båda värdena är utarmningar
(0,48 och 0,47), så "SC mer än HC" är sant på tredje decimalen av två nästan identiska
negativa tal. Kriteriet fyllde inte sin funktion, och att räkna det som ett godkänt kriterium
vore missvisande. Det är samma sorts fel som projektet redan samlat fyra exempel på: ett
kriterium kan passera av fel skäl.

---

## Varför detta test väger mer än de tidigare

Alla tidigare mognadstester har varit kontinuerliga signaljämförelser med vår egen
kalibermatchning. Detta är det första som använder en **externt definierad regionmängd**:
författarnas egna DMR-anrop, beräknade av dem, med deras metoder, på deras data.

Det spelar roll just nu, eftersom granskningen av Flotoswitch v0.5.0 visade att deras
motsvarande fas 5-analys är byggd på **vår** kod — och därför inte kan vara oberoende
bekräftelse av något vi gjort (`docs/granskning_flotoswitch_v050.md`). Det här testet har inte
det problemet.

Matchningen höll: klass 2 ATAC-median 1,2550, bakgrund 1,2128 — 3 % ifrån. Och eftersom
bakgrunden också är ATAC-öppna konsensustoppar, matchade på ATAC-nivå, är den generella
hypometyleringen av öppet kromatin kontrollerad.

---

## Den rad som pekar åt andra hållet

`pre-established` är den **enda** mängden där klass 2-topparna är anrikade: **1,37×**,
p = 0,057.

Om det vore verkligt skulle det betyda att klass 2-regionerna redan var differentiellt
metylerade **före** mognaden — alltså en annan historia än låsning under den.

**Men p = 0,057 och jag förregistrerade 0,01.** Det är inget resultat. Det står här som det
enda som inte pekar i samma riktning som allt annat, och som något att pröva om frågan tas upp
igen — inte som ett fynd.

---

## Vad som nu är prövat, och av vilken sort

| mått | märke | regiondefinition | utfall |
|---|---|---|---|
| Del 1 (n = 2) | H3K4me1 | vår | K2 faller |
| Genomtäckande (n = 4 378) | H3K4me1 | vår | M1, M2 faller |
| Replikering (annat labb) | H3K4me1 | vår | riktning håller, storlek inte |
| **DMR-anrikning** | **DNA-metylering** | **extern (författarnas)** | **E1 faller** |

Fyra tester, tre märken, två dataset, och nu en extern regionmängd. **Premissens prediktion —
att klass 2-enhancers stängs ned eller låses mer än jämförbar stödjecellskromatin — har inte
fått stöd i något av dem.**

Det är inte samma sak som att premissen är fel. Men det är fyra oberoende försök att finna stödet
där det borde finnas, och fyra utfall utan det.

---

## Begränsningar

1. **Vi har inte artikeln.** "De novo SC-specific" tolkas som *regioner som får metylering under
   stödjecellsmognad, specifikt i stödjeceller*. Betyder etiketten något annat ändras testets
   innebörd. Det stod i förregistreringen och gäller fortfarande.
2. **Små absoluta tal.** De novo SC-specifika DMR:er täcker 0,046 % av genomet. Klass 2 ger
   ~24 träffar, bakgrunden ~50. Riktningen är konsekvent över alla tre de novo-mängderna, men
   enskilda procenttal ska inte övertolkas.
3. **Överlappning, inte metyleringsnivå.** Vi testar om författarna kallade regionen
   differentiellt metylerad, inte hur mycket eller åt vilket håll.
4. **DAPT-kontrasterna användes inte**, av dokumenterade skäl: GSM7026040/42 har titel och
   filnamn omkastade på `TDT` mot `TDT_GFP`, och GSM7026044 har titeln `P6_SC_DAPT` men
   `developmental stage: P0`, explant-kultur och annan muslinje än P6_SC in vivo. Ingen av dem
   är en säker kontrast från det publika materialet.

## Filer

- `results/dmr_anrikning_20261124-200904.json`
- `scripts/dmr_anrikning.py`
- `data/raw/GSE224563_dmr/` med `MANIFEST.json` (sha256 per fil)
