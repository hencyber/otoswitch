# AP1 — förregistrerad analysplan

**Status:** utkast. Committas som låst version innan första riktiga körningen.
**Regel:** trösklarna nedan får inte ändras efter att data setts. Git-historiken är beviset.

---

## 0. Ett fynd som ändrar planen

Underlagsrapporten och Geminis regeluppsättning bygger båda på att AP1 körs som
celltillstånds-konditionering på **mus**-scRNA-seq (P1/P2 vs P20/P21). Det går inte.

Från `alphagenome/models/v2/dna_client.py`, verifierat i installerad källkod 2026-11-22:

```python
if cell_conditioning is not None and organism != Organism.HOMO_SAPIENS:
    raise ValueError(
        'Cell conditioning is only supported for Homo sapiens'
        f' (organism={organism.name}).'
    )
```

`encode_cells()` kräver dessutom human `AnnData` med Ensembl `ENSG`-id i `.var_names`.

Dessutom: docstringen säger att `cell_conditioning` låser upp
`OutputType.SC_GENE_EXPRESSION_DENOISED` — alltså *denoisat genuttryck*. Att konditioneringen
även styr `SC_ATAC`/`ATAC` är **inte dokumenterat** och måste testas, inte antas. Hela projektets
premiss ("imputera omätta epigenomiska spår för ett osett celltillstånd") hänger på den frågan.

AP1 delas därför i två oberoende test. Båda måste passera.

---

## AP1a — Förstår modellen innerörats epigenetik alls? (mus, utan konditionering)

**Fråga:** predikterar AG2, med ontologibaserad `condition` och `organism=MUS_MUSCULUS`, den
uppmätta kromatinöppningen i muskoklea vid *Atoh1* — och fångar den nedstängningen mellan P1
och vuxen?

**Indata:** endast DNA-sekvens + condition. Ingen scRNA, ingen ATAC.
**Facit:** GSE157398 (scATAC, P1/P2), GSE150010 (ATAC + H3K27ac, P1).

**Före körning måste fastställas:**
- Vilka conditions finns för `MUS_MUSCULUS`? Kör `client.supported_conditions(organism=...)` och
  spara hela tabellen till `results/supported_conditions_mouse.csv`. Finns koklea eller inneröra
  överhuvudtaget? Om inte: vilken är närmaste rimliga surrogatvävnad, och vad innebär det för
  tolkningen?
- Exakta koordinater för *Atoh1* klass 2-långdistansenhancers. Hämtas ur PNAS december 2024
  (ref. 43/44 i underlagsrapporten) — **läses ur primärkällan, skrivs inte från minnet.**
  Genombygge anges explicit; liftover mm10→mm39 loggas om det behövs.

## AP1b — Fungerar konditioneringsmekanismen på epigenetik? (human, vävnad med facit)

**Fråga:** när man matar in human scRNA från ett celltillstånd, förändras då de predikterade
`SC_ATAC`-spåren i rätt riktning — eller påverkar konditioneringen bara genuttryck?

Detta testas **inte** i innerörat, eftersom det är där facit saknas. Det testas i en human vävnad
där matchad scRNA + scATAC finns publikt, så att frågan blir besvarbar.

Passerar AP1b inte, är AP2 (imputerad human inneröre-epigenomkarta) meningslös oavsett hur bra
AP1a ser ut. Då gäller Plan B: lokalt tränad CREsted-modell.

---

## Primärmått (båda testen)

**Delta mot delta**, inte nivå mot nivå:

> korrelation mellan *predikterad förändring* och *uppmätt förändring* mellan två celltillstånd,
> vid förhandsdefinierade regioner.

Global korrelation över hela fönstret rapporteras som sekundärmått. Aldrig som rubrik — den är
uppblåst av promotorer och CpG-öar.

Rapporteras: Pearson, Spearman, AUROC för "stängs/stängs inte", med 95 %-konfidensintervall via
bootstrap över regioner (n ≥ 1000).

## Obligatoriska kontrollarmar

Ingen siffra rapporteras utan alla fem.

| Arm | Syfte | Förväntan om modellen är verklig |
|---|---|---|
| Riktig konditionering / condition | huvudsignal | högst |
| Permuterade celletiketter | bakgrundsnivå | ≈ 0 |
| Fel celltyp (lever/blod) | celltypsspecificitet | klart lägre |
| Naiv baslinje: medel-ATAC över celltyper | slår vi "gissa genomsnittet"? | klart lägre |
| Sekvensbaslinje: GC-halt + avstånd till TSS | slår vi trivial statistik? | klart lägre |

## Go / No-Go — fastställt i förväg

**Go till AP2** kräver samtliga:
1. AP1a: delta-korrelation Spearman ρ ≥ 0,40 vid *Atoh1*-regionerna, och nedre 95 %-CI > 0.
2. AP1a: huvudsignalen slår alla fyra kontrollarmar med icke-överlappande konfidensintervall.
3. AP1b: konditionering flyttar SC_ATAC-prediktioner signifikant i rätt riktning.
4. Riktningen på klass 2-enhancers är korrekt (stängning, inte öppning) — ett mått som pekar åt
   fel håll ogiltigförklarar resultatet oavsett korrelationens storlek.

**No-Go → Plan B (CREsted).** Dokumenteras och publiceras som negativt fynd. Det är ett
legitimt och användbart resultat: ingen har publikt testat AG2:s domängräns mot innerörat.

Ingen tredje kategori. Inget "nästan". Inga justerade trösklar.

## Reproducerbarhet

Varje körning skriver `results/ap1_<tidsstämpel>.json`: git-commit, modellversion, genombygge,
dataset-ID och checksummor, cell-ID:n, antal celler per arm, slumpfrön, samtliga mått per arm.
Kan en körning inte återskapas ur den filen är den inte ett resultat.

## Öppna frågor innan planen låses

1. Vilka mus-conditions finns i AG2? (kräver API-nyckel)
2. Vilken human vävnad har bäst matchad scRNA + scATAC för AP1b?
3. Täcker GSE157398 verkligen mogna stödjeceller (P20/P21), eller behövs ytterligare dataset?
4. Exakta koordinater och genombygge för klass 2-enhancers ur PNAS 2024.
