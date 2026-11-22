# Extern validering — resultat

**Förregistrering:** commit `4a7f2ba`, skriven före all analys av GSE157398.
**Utfall: GODKÄND** (återställd 2026-11-22 efter permutationstest).

> **OMTOLKNINGEN DRAGEN TILLBAKA 2026-11-22:** med författarnas egna hårcellsmarkörer
> (Otof, Slc26a5, Myo15, Ocm) är HC-gruppen anrikad 2–3,5×, och cellerna var FACS-sorterade
> för just hårceller och stödjeceller. Detta mäter stödjecell mot hårcell som avsett. Se
> `extern_validering_revidering.md`.

> Statusen har växlat två gånger. Godkänd mot sina egna kriterier, sedan omklassad till
> *ej avgjord* när robusthetsanalysen föll på ett illa konstruerat kriterium, och nu
> återställd efter ett korrekt specificerat permutationstest
> (`extern_permutationstest_resultat.md`, p = 0,005 mot båda nollhypoteserna).
>
> **Förbehåll som ska följa med siffran:** den skarpaste nollhypotesens högsta värde av 200
> var +0,460 mot observerat +0,471 — en marginal på 0,011. Markörbaserad celltypning ur
> glest scATAC är ett skört verktyg.

## Datamängden

GSE157398: Waldhaus/Wang, Mass General Brigham. scATAC-seq, P2 muskoklea, 1 367 celler,
106 254 toppar, mm10. Träningsdatan kom från Segil, USC — **annat labb, annan institution,
annan metod.**

Modellen är oförändrad: ingen omträning, ingen finjustering. Alla tre frön utvärderade.

## Resultat (n = 105 254 toppar)

| arm | medel över 3 frön | sd |
|---|---|---|
| **Huvudsignal SC vs HC** | **+0,459** | 0,010 |
| Kontroll: naiv medelaktivitet | −0,004 | 0,028 |
| Kontroll: fel kontrast | −0,008 | 0,028 |
| Kontroll: sekvens-GC | −0,129 | 0,000 |
| Kontroll: permuterade etiketter | −0,006 | — |

| kriterium | utfall |
|---|---|
| 1. Celltypningen validerad | PASS |
| 2. ρ ≥ 0,25 | **PASS** (0,459) |
| 3. Slår alla kontrollarmar | PASS |
| 4. Alla tre frön positiva | PASS |

## Varför resultatet är starkare än det interna testet

ρ = 0,459 externt mot 0,416 internt — modellen presterar **bättre** på data den aldrig sett,
från ett annat labb. Och kontrollarmarna kollapsar till noll.

Förklaringen ligger i måttets konstruktion. Internt jämfördes två separat sorterade
bulkprover med olika sekvensdjup, så generell tillgänglighet bidrog till korrelationen —
därav den naiva armen på 0,335. Här kommer SC- och HC-signalen från **samma celler i samma
experiment**, så allt som inte är celltypsspecifikt tar ut sig självt. Den naiva armen faller
till −0,004.

Det gör det externa testet både **renare och hårdare**: nästan ingenting utom celltypsspecifik
sekvenssignal kan ge en hög korrelation här. Att modellen ändå når 0,459 är det starkaste
belägget vi har för att den lärt sig biologi och inte protokoll.

## Förbehållet: HC-valideringen är tunn

Valideringssteget krävde att celltypningen bekräftas på markörer som inte användes för att
dela cellerna:

| markörer | HC-grupp | SC-grupp | marginal |
|---|---|---|---|
| SC (Lfng, Hes5) | 0,00018 | **0,00030** | 1,7x — tydlig |
| **HC (Myo6, Myo7a)** | **0,00014** | 0,00013 | **1,08x — mycket tunn** |

SC-riktningen är övertygande. **HC-riktningen är det inte.** Åtta procents marginal på två
markörer är nära brus, och kriteriet passerade på riktningen snarare än på styrkan.

Troliga skäl: vid P2 i apex är hårcellerna få och omogna, *Myo6* och *Myo7a* slås på sent i
mognaden, och scATAC per cell är glest. Men det är förklaringar, inte belägg.

**Vad det betyder.** HC-gruppen är sannolikt anrikad på hårceller men inte ren. Det
försvagar sannolikt korrelationen snarare än blåser upp den — en orenare kontrast borde ge
lägre ρ, inte högre. Men vi kan inte utesluta att delningen fångar något annat än celltyp.

Kriteriet var förregistrerat som en riktningstest och passerade som skrivet. Jag flyttar inte
stolpen i efterhand. Men den som läser 0,459 ska läsa denna tabell bredvid.

## Vad som skulle avgöra saken

Datasetet kommer från möss med `Fgfr3-iCre; Ai14; Atoh1-GFP` — alltså genetisk märkning av
stödje- och hårceller. Den informationen finns i experimentet men följer inte med GEO-filerna.
Finns den i artikeln (PMID 33837132) eller på förfrågan från författarna ersätter den vår
härledda delning helt, och förbehållet försvinner.

## Status i självgranskningen

Punkt 4 (ingen oberoende datamängd) är åtgärdad. Kvar: IDR mellan replikat, omräkning från
rådata, slumpregionsarm.
