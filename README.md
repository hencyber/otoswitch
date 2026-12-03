# OtoSwitch

[![CI](https://github.com/hencyber/otoswitch/actions/workflows/ci.yml/badge.svg)](https://github.com/hencyber/otoswitch/actions/workflows/ci.yml)

Computational pipeline for AI-designed, **self-silencing synthetic enhancers** (~200–350 bp)
intended to switch on the hair-cell program in damaged adult supporting cells in the cochlea — and turn
themselves off again as soon as the cell begins to become a hair cell.

> **Start here:** For the current project status (updated 2026-12-03), see the 1-page wet-lab executive summary in [`docs/HANDOFF_BRIEF.md`](docs/HANDOFF_BRIEF.md) and the full source-cited synthesis in [`docs/projektlage_20261202.md`](docs/projektlage_20261202.md).
>
> **Translation note:** All repository documentation was translated from the original Swedish to English. Original Swedish pre-registration commits are preserved verbatim in git history for auditability.

## Status: AP1 run, outcome NO-GO for the AG2 track

The first work package has been completed. Result against the pre-registered criteria:

| arm | ρ | 95% CI |
|---|---|---|
| **Primary signal: supporting cell vs hair cell** | **+0.190** | [+0.145, +0.234] |
| Control: naive mean activity | +0.163 | [+0.119, +0.208] |
| Control: sequence GC | +0.104 | [+0.057, +0.149] |
| Control: wrong cell type (liver/brain) | −0.066 | [−0.107, −0.027] |
| Control: permuted labels | +0.010 | — |

The threshold was 0.30, set in advance. The naive control — which contains no
cell-type information at all — reaches 0.163 with overlapping CI. **AlphaGenome 2's
`imputed_exploratory` predictions for cochlea therefore do not carry cell-type resolution.**

The Atoh1 window alone would have yielded ρ = +0.414 and looked like a breakthrough. The median across all
twelve windows is +0.016. The full analysis is in [`docs/ap1_resultat.md`](docs/ap1_resultat.md).

The next step is Plan B: a local CREsted model trained solely on measured ATAC. (For subsequent Plan B, external validation, AP3 candidate selection, raw-read audit, and conversion-state results through 2026-12-03, see [`docs/HANDOFF_BRIEF.md`](docs/HANDOFF_BRIEF.md) and [`docs/projektlage_20261202.md`](docs/projektlage_20261202.md).)

## Methodology

Four rules that determine whether the project is worth anything. The full set is in
[`CLAUDE.md`](CLAUDE.md).

1. **Pre-registration.** Thresholds and control arms are committed before execution. The git timestamp is
   the proof that they were not moved afterward.
2. **Negative controls mandatory.** No number is reported without them. A correlation against
   measured ATAC means nothing until it has beaten "guess the average" and GC content.
3. **Provenance for every number.** Coordinates are fetched from UCSC via script, datasets carry sha256,
   every result file carries git commit, model version, genome build, and imputation level. CI rejects
   result files without it.
4. **Negative results are verified just as hard as positive ones.** A dtype bug once produced a false
   "no hits" on cochlea and almost scrapped the main track unnecessarily.

## Getting started

```bash
git clone https://github.com/hencyber/otoswitch.git && cd otoswitch
```

```bash
uv sync
```

```bash
cp .env.example .env   # fill in ALPHA_GENOME_API_KEY
```

```bash
uv run pytest
```

The tests require no API key, no network, and no downloaded data.

### Re-running the analysis

```bash
uv run python scripts/verify_datasets.py      # verify that the GEO accessions exist
```

```bash
uv run python scripts/fetch_regions.py        # coordinates from UCSC, mm10
```

```bash
uv run python scripts/download_data.py        # ATAC ground truth with checksums
```

```bash
uv run python scripts/inspect_peaks.py        # QC of ground truth
```

```bash
uv run python scripts/run_test1.py --dry-run  # one window, 4 API calls
```

```bash
uv run python scripts/run_test1.py            # full run, 48 calls
```

Predictions are cached in `data/interim/ag2_cache/`, so a re-run costs no quota and yields
bit-identical results.

## Structure

```
src/otoswitch/     config, ground-truth loading, AG2 client with cache, metrics
scripts/           executable steps, each with its own provenance output
tests/             31 tests against known answers
docs/              analysis plan (pre-registered), results, decision log, handoff brief
data/              manifests and coordinates; raw data is downloaded, not versioned
results/           result files with full provenance, QC tables
```

## Branches

- `main` — reviewed and run. Analysis plans are locked here before execution.
- `develop` — integration. Everything goes via PR with green CI.

CI runs ruff and pytest on Python 3.11 and 3.12, and also guards against result files without
provenance and against embedded API keys.

## License and terms

**Private project.** Non-commercial research, nothing is published or shared. The repo is private.

Code: MIT ([`LICENSE`](LICENSE)). Results from the AlphaGenome API are governed by separate,
**non-commercial** terms — see [`NOTICE.md`](NOTICE.md). Nothing here is medical
advice.
