# Resources: What We Have, What Is Missing

Status 2026-11-22. The project is private and non-commercial; everything below is fetched for
internal use.

## Fetched and ready

| resource | where | used for |
|---|---|---|
| ATAC ground truth, 4 populations × 2 replicates | `data/raw/GSE150010/` + sha256 | AP1, Plan B |
| Gene coordinates mm10/hg38 | `data/regions.json` | region set B |
| AG2 conditions, 2,799 human + 720 mouse | `results/supported_conditions_*.csv` | condition selection |
| AG2 predictions, 12 windows | `data/interim/ag2_cache/` | AP1, re-runnable without quota |
| **TF motifs (JASPAR CORE)** | `data/motifs/` | **Plan B and AP3** |

The motifs cover the project's entire design logic:

| factor | matrix | width | role |
|---|---|---|---|
| SOX2 | MA0143.5 | 7 bp | ON in damaged adult supporting cell |
| ATOH1 | MA1467.3 | 7 bp | master switch |
| POU4F3 | MA0791.2 | 12 bp | pioneer factor |
| **GFI1** | **MA0038.3** | **11 bp** | **repressor — AUTO-OFF silencing** |
| HES1 / HEY1 | MA1099.3 / MA0823.1 | 8 / 10 bp | Notch brake |
| TBX2 / IKZF2 | MA0688.2 / MA2326.1 | 9 / 6 bp | subtype factors |

## Missing — requires manual step

### PNAS Dataset S4: 6,208 "Class 2-like" mouse peaks
The single most valuable thing missing. A region set defined in the primary literature, independent
of our data, directly tied to the hypothesis — far better than our windows around four genes.

PMC's bot protection stops both scripts and browser automation, and EuropePMC's
supplementary API does not respond. It must be fetched manually:

1. Open <https://pmc.ncbi.nlm.nih.gov/articles/PMC11665905/>
2. Go to "Supplementary Materials"
3. Download `pnas.2418098121.sd04.xlsx` (and ideally sd01, which has the enhancer coordinates)
4. Place them in `data/raw/pnas2024/`

Afterward they can be loaded and checksummed like other raw data.

### The AlphaGenome paper in Nature
<https://www.nature.com/articles/s41586-025-10014-0> sits behind a login. Most of what we
needed was however in the documentation (see `decisions.md`) — the paper is now a bonus, not a
blocker.

## Deliberately opted out of

- **Google Antigravity free tier**: value is quota and database access, but our work
  lives in a repo with tests and CI and should not be moved because a platform is free.
  Can be applied for when a concrete need arises.
- **Co-Scientist Hypothesis Generation**: generates and ranks hypotheses. We have more
  hypotheses than we can validate; AP1 showed that validation is the hard part.
- **AlphaGenome Atlas**: human only, variant-centered. Does not help mouse validation.
- **AlphaFold / AlphaProteo / AlphaMissense**: protein and coding variants respectively. Our
  bottleneck is non-coding regulatory DNA.
