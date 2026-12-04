# OtoSwitch

[![CI](https://github.com/hencyber/otoswitch/actions/workflows/ci.yml/badge.svg)](https://github.com/hencyber/otoswitch/actions/workflows/ci.yml)

Computational pipeline for pre-registered sequence-to-chromatin modeling and **self-silencing synthetic enhancer** design (~200–350 bp)
for cochlear supporting-cell → hair-cell reprogramming (mouse `mm10`).

> **Start here:** For the current project status (updated 2026-12-04), see the 1-page wet-lab executive summary in [`docs/HANDOFF_BRIEF.md`](docs/HANDOFF_BRIEF.md) and the full source-cited synthesis in [`docs/projektlage_20261202.md`](docs/projektlage_20261202.md).
>
> **Translation note:** All repository documentation was translated from the original Swedish to English. Original Swedish pre-registration commits are preserved verbatim in git history for auditability.

## Status (2026-12-04): Computational phase complete — ready for wet-lab testing

| Work package | Question | Outcome |
|---|---|---|
| **AP1 (AlphaGenome 2)** | Does AG2 predict cochlear SC vs HC chromatin from scRNA-seq? | **NO-GO** (`ρ = +0.239 < 0.30`; beats controls, misses threshold; [`docs/ap1_resultat_v2.md`](docs/ap1_resultat_v2.md)) |
| **AP1 (Plan B — `planb` 1 kb CNN)** | Does a custom sequence-to-ATAC model transfer across labs? | **GO** — held-out `chr6`/`chr18` **ρ = 0.408** (`n = 37,210`; raw-read re-alignment from `231,259,538` SRA reads: **+0.4442**); external lab GSE157398 **ρ = 0.459** (ensemble **+0.4696**); third lab 10x Multiome scATAC GSE310785 (`chr13`/`chr9`) **ρ = 0.3462** `[+0.3263, +0.3659]` |
| **AP2 (Human data)** | Human cochlear cross-species transfer | **PARTIAL (fetal PCW 14–16, `E-MTAB-16331`)** — `H1` PASS (`ρ = +0.2382` `[+0.2332, +0.2432]`, `n = 142,524`), `H2` FAIL (GC `−0.3492` & naive mean `−0.3292` exceed main on PCW16 sparsity), `H3` PASS (`SOX2` `OR = 1.47`, `SOX9` `1.51`, `ATOH1` `0.63`, `POU4F3` `0.64`; AP-1 depleted). **Not adult human cochlea** ([`docs/ap2_human_resultat.md`](docs/ap2_human_resultat.md)) |
| **AP3 (Generative design)** | ~200–350 bp self-silencing SC enhancer shortlist | **30-sequence SOX dose-response panel** scored on 1 kb `planb` ([`results/ap3/urval_vatlabb_20261130-194343.csv`](results/ap3/urval_vatlabb_20261130-194343.csv); note `n_gfi1 = 0` — tests SOX grammar, not yet a finished self-silencing construct); **300 bp oracle (`orakel_300`) NO-GO** (`vs_K_slump_300` AUROC `0.7474 < 0.85`), so no 300 bp generation was run |

**Key scientific findings & honest limits:**
- **Binding caveat on every ρ:** Measured on peak-anchored windows; off-peak, ρ drops by `0.1057` and the margin over the naive baseline halves ([`docs/slumpregioner_resultat.md`](docs/slumpregioner_resultat.md)).
- **Open class 2 is not sufficient for conversion:** In P0 explants (GSE310785), the validated 4,378 class 2 regions are already open in supporting cells (`0.7702` vs pool `0.5028`), yet cells do not convert without Notch inhibition (`0.44%` vs `5.69%`), and class 2 *closes* in converting cells (`−0.5815`, `p = 5.2 × 10⁻⁹¹`).
- **No native transient conversion class at P0 (`K1`–`K3` FAIL; `T1`–`T4` PASS):** In the `139` converting `tDC_CompE` cells (GSE310785), apparent transient opening (`tDC_UNIK` at `log2 ≥ +1.0`) is `87.0%` permutation noise; reproducible opening is driven by early ATOH1-bound hair-cell activators (`47.48%` vs `5.81%`, `OR = 14.66`), while mature AP-1/NR factors (`Rora`, `Atf3`, `Nr4a1`, `Rorb`, `Sox9`) switch off and HC repressors (`Gfi1`, `Bach2`) switch on. A self-silencing enhancer therefore requires active HC repression layered onto SC activators ([`docs/konvertering_oppnar_resultat.md`](docs/konvertering_oppnar_resultat.md), [`docs/konvertering_tf_resultat.md`](docs/konvertering_tf_resultat.md)).
- **Cross-species regenerative grammar (`GSE273764`, `RG0–RG3` PASS) & human fetal transfer (`E-MTAB-16331`, PARTIAL):** Adult regenerative zebrafish SCs (`danRer11`, 12 mpf) match neonatal mouse Class 2 motif grammar (`ρ = +0.5474`, `p = 9.78 × 10⁻⁴`, `Δρ = +0.6179` vs HC) and retain `SOX2`/`SOX9` (`OR = 2.38`/`2.21`), whereas non-regenerative mature mouse `M_PERSIST` sheds SOX and expands `RORB`/`AGGTCA` (`OR = 4.36`/`1.64`; [`docs/regen_grammar_resultat.md`](docs/regen_grammar_resultat.md)). In human fetal cochlea (`GRCh38`, PCW 14–16; **not adult**), mouse `planb` reaches `ρ = +0.2382` (`H1` PASS) but fails `H2` on PCW16 SC:HC (`18.4:1`) sparsity; `H3` confirms conserved `SOX2`/`SOX9` SC and `ATOH1`/`POU4F3` HC grammar while AP-1 (`FOS::JUN`/`JUNB`) is depleted ([`docs/ap2_human_resultat.md`](docs/ap2_human_resultat.md)).
- **Measured experimental bottleneck:** Public mature SC accessibility (`P21_SC_CUTAC`, GSE224563) has replicate concordance `ρ = 0.2667` (`296/4,000` windows in both replicates). See [`docs/HANDOFF_BRIEF.md`](docs/HANDOFF_BRIEF.md) for the two proposed wet-lab experiments and the 30-candidate test panel.

## Methodology

Four rules that determine whether the project is worth anything. The full set of 15 pre-registration, control, and verification rules is in
[`METHODOLOGY.md`](METHODOLOGY.md).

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

### Key reproducible analyses

All unit tests run without downloaded datasets or API keys (`uv run pytest`). Scripts that touch public GEO/SRA data support `--dry-run` and log full provenance JSONs to `results/`:

```bash
# 1. Verify GEO accessions and download mm10 ground-truth peaks / reference coordinates
uv run python scripts/verify_datasets.py
uv run python scripts/fetch_regions.py
uv run python scripts/download_data.py

# 2. Cross-lab validation on GSE310785 (10x Multiome P0 explants + Notch inhibition)
uv run python scripts/notch_p1p2.py --dry-run

# 3. Unbiased conversion-state chromatin opening and matched scRNA TF analysis (tDC_CompE)
uv run python scripts/konvertering_oppnar.py --dry-run
uv run python scripts/konvertering_tf.py --dry-run
```

For the full list of pre-registered analyses, raw-read re-alignment (`231,259,538` SRA reads), and negative controls, see [`docs/projektlage_20261202.md`](docs/projektlage_20261202.md).

## Structure

```
src/otoswitch/     config, ground-truth loading, AG2 client with cache, metrics
scripts/           executable steps, each with its own provenance output
tests/             368 tests (353 data-free in CI, 15 data-gated) against known answers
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

Non-commercial research. Code: MIT ([`LICENSE`](LICENSE)). Results from the AlphaGenome API are governed by separate, **non-commercial** terms — see [`NOTICE.md`](NOTICE.md). Nothing here is medical advice.
