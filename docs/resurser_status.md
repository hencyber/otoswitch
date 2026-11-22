# Resurser: vad vi har, vad som saknas

Status 2026-11-22. Projektet ar privat och icke-kommersiellt; allt nedan ar hamtat for
eget bruk.

## Hamtat och klart

| resurs | var | anvands till |
|---|---|---|
| ATAC-facit, 4 populationer x 2 replikat | `data/raw/GSE150010/` + sha256 | AP1, Plan B |
| Genkoordinater mm10/hg38 | `data/regions.json` | regionmangd B |
| AG2 conditions, 2799 human + 720 mus | `results/supported_conditions_*.csv` | conditionval |
| AG2-prediktioner, 12 fonster | `data/interim/ag2_cache/` | AP1, omkorbar utan kvot |
| **TF-motiv (JASPAR CORE)** | `data/motifs/` | **Plan B och AP3** |

Motiven tackers projektets hela designlogik:

| faktor | matris | bredd | roll |
|---|---|---|---|
| SOX2 | MA0143.5 | 7 bp | PA i skadad vuxen stodjecell |
| ATOH1 | MA1467.3 | 7 bp | huvudstrombrytaren |
| POU4F3 | MA0791.2 | 12 bp | pionjarfaktor |
| **GFI1** | **MA0038.3** | **11 bp** | **repressor - AUTO-AV-avstangningen** |
| HES1 / HEY1 | MA1099.3 / MA0823.1 | 8 / 10 bp | Notch-bromsen |
| TBX2 / IKZF2 | MA0688.2 / MA2326.1 | 9 / 6 bp | subtypsfaktorer |

## Saknas - kraver manuellt steg

### PNAS Dataset S4: 6 208 "Class 2-like" mus-toppar
Det enskilt mest varda som fattas. Ett regionset definierat i primarlitteraturen, oberoende
av vara data, direkt kopplat till hypotesen - vida battre an vara fonster runt fyra gener.

PMC:s botskydd stoppar bade skript och webblasarautomation, och EuropePMC:s
supplementary-API svarar inte. Det maste hamtas for hand:

1. Oppna <https://pmc.ncbi.nlm.nih.gov/articles/PMC11665905/>
2. Ga till "Supplementary Materials"
3. Ladda ned `pnas.2418098121.sd04.xlsx` (och garna sd01, som har enhancerkoordinaterna)
4. Lagg dem i `data/raw/pnas2024/`

Darefter kan de las in och fa checksumma som ovrig radata.

### AlphaGenome-artikeln i Nature
<https://www.nature.com/articles/s41586-025-10014-0> ligger bakom inloggning. Det mesta vi
behovde fanns dock i dokumentationen (se decisions.md) - artikeln ar nu en bonus, inte en
blockerare.

## Medvetet valt bort

- **Google Antigravity gratis-niva**: varden ar kvot och databasatkomst, men vart arbete
  ligger i ett repo med tester och CI och ska inte flyttas for att en plattform ar gratis.
  Kan sokas nar ett konkret behov finns.
- **Co-Scientist Hypothesis Generation**: genererar och rankar hypoteser. Vi har fler
  hypoteser an vi kan validera; AP1 visade att valideringen ar det svara.
- **AlphaGenome Atlas**: endast manniska, variantcentrerat. Hjalper inte musvalideringen.
- **AlphaFold / AlphaProteo / AlphaMissense**: protein respektive kodande varianter. Var
  flaskhals ar icke-kodande reglerande DNA.
