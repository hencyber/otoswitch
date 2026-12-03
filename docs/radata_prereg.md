# Pre-registration: Recomputing the Ground Truth from Raw Data

> *English translation of the original Swedish pre-registration (original timestamped commit preserved in git history). No thresholds, numbers, or criteria were modified.*

Written 2026-12-02, **before** downloading a single FASTQ file and before any computation.
Genome build **mm10**. No criterion below touches `chr6`/`chr18`.

---

## 1. What This Tests

`docs/sjalvgranskning.md` item 1 is the project's last unanswered objection:

> All ground truth comes from `narrowPeak` files produced by the article authors. Every number in
> the project inherits their methodological choices.

That holds literally. `data/processed/peak_matrix.parquet` — the model's training target, every
`ρ`, the entire class 2 definition — is derived from `signalValue` in eight `narrowPeak` files. We have
never seen a read.

This run retrieves **raw FASTQ**, builds our own alignment, and recomputes coverage over
the project's **existing** 1,000 bp consensus windows. The windows do not change; only the numbers in them
are recomputed from scratch.

**What it does not test.** That two pipelines agree does not show that either of them is
right. Moreover, the consensus windows are defined from their peak calls, so *where* we measure still
inherits their method. That is self-audit item 6, measured as a `ρ` drop of `0.1057`
outside peak anchoring, and this run does not touch that objection.

## 2. What Actually Exists — Verified Against Primary Source Before Decision

| question | answer | how it was verified |
|---|---|---|
| Are bigWig or BAM available for ATAC? | **No** — only supplementary file is `narrowPeak.gz` | GEO FTP listing of `GSM4519366/suppl/`, HTTP 200 |
| Are raw reads available? | **Yes**, 16 ATAC runs under `PRJNA630881` | SRA `efetch rettype=runinfo` across 81 samples |
| Is P6 ATAC available? | **No, not as reads either** | sample titles of all 16 ATAC runs read from SRA XML |
| FASTQ with independent checksums? | **Yes**, ENA serves `fastq.gz` + md5 | ENA `filereport`, md5 per file |

The 16 ATAC runs are our eight, plus `E17HC_ATOH1_CutnRun` ×2 (mislabeled as ATAC-seq in
SRA) and `P1SC_{control,nonpermissive,permissive}_48h` ×2 each. **The claim that P6 ATAC
was never deposited now holds at the read level**, not just at the peak level.

A note that belongs here, because it nearly led astray: `https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi`
returned `HTTP 200` with a reCAPTCHA page. Had that been interpreted as content, the conclusion would have been
"no supplementary files exist". That is project rule 12's error type, avoided by switching
to FTP and E-utilities, which are machine-readable.

## 3. Pipeline — The Authors', as Far as Specified

The authors' own description (`GSE150010_family.soft.gz`, `!Sample_data_processing`):

> *"For ATACseq, reads were trimmed based on quality score and then aligned to reference mouse
> genome (mm10) using bowtie2. PCR-duplicates were removed by Sambamba, and then peaks were
> called by MACS2 from individual replicate using filter p value < 0.01."*

Our pipeline, with tool container images pinned by digest:

| step | tool | digest |
|---|---|---|
| trimming | `fastp 1.0.1` | `sha256:d17d1ef366c69cfee83684f117bc6657ddf0c8182950c6986b11366dfcd43d9b` |
| alignment | `bowtie2 2.5.5` | `sha256:d1f46765ab7c21ac43c5ae12f7291b80d2e07f2aba5d277eb3db5534c3f26eed` |
| sorting/coverage | `samtools 1.25` | `sha256:d9652375d1cccafca56738b2c7c4fe6c5234dd798af3c3874f96f5f49f92c8a1` |
| dedup | `sambamba 1.0.1` | `sha256:c10cc00a218b682cf8d5a255fd53a5e73ef6f5f720a12e20b354b040a6a33fe9` |
| peak calling | `macs2 2.2.9.1` | `sha256:5009013d700d473c4aa4ceb514fd28cbe31919125578c4bc1866efcfee5ff2d2` |

The index is built from the project's **own** `data/raw/genome/mm10.fa` (sha in manifest), not from a
downloaded prebuilt index. The reason is project rule 7: we know exactly which build it is.

### 3.1 Declared Deviations — Everything That Differs and Is Not What We Measure

This section exists because rule 13 requires that everything differing between arms be written out, not just
what is intended to differ.

1. **Trimming tool and parameters are unspecified by the authors.** We use `fastp`
   with default settings and automatic adapter detection. Their choice is unknown.
2. **bowtie2 parameters are unspecified.** We run `--very-sensitive -X 2000` (`-X 2000` because
   ATAC fragments regularly exceed the default `500` limit, which otherwise discards
   valid pairs).
3. **The metric differs in principle.** Our number per window is summed base depth, depth-normalized
   per sample. Their number is MACS2's `signalValue`, i.e., *fold enrichment* over a local `lambda`.
   This is **not** a monotonic function of coverage: a window in a locally noisy region is penalized
   in theirs but not in ours. This is the largest expected source of disagreement, and it is
   not an error in either pipeline.
4. **No Tn5 shift (`+4/−5`)** is applied. At 1,000 bp window width the effect is second-order;
   their choice is unknown.
5. **No blacklist filtering.** The authors mention none.
6. **`samtools bedcov` counts base depth, not fragment midpoints.** A common ATAC choice is
   midpoints; summed depth is a monotonic proxy at this resolution.

## 4. Ceiling on Agreement — Calculated Before the Thresholds

Their values are quantized, which sets an **upper bound** on how high a Spearman against them
can be, no matter how accurate our measurement is. The ceiling is computed from their own matrix
(`train` chromosomes, `n = 409,680`) as the correlation between their tied ranking and a
continuous ordering fully consistent with it:

| population | levels | largest tie | zeros | **ceiling for ρ** |
|---|---:|---:|---:|---:|
| `P1SC` | 4,828 | 61.6% | 61.6% | **0.8750** |
| `P1HC` | 804 | 36.4% | 36.4% | **0.9654** |
| `P21cSC` | 876 | 80.1% | 80.1% | **0.6971** |
| `P21uSC` | 4,481 | 58.7% | 58.7% | **0.8928** |
| `log2(P1SC/P1HC)` | 35,455 | 21.5% | — | **0.9897** |

**This is the reason not to set an absolute threshold.** A cutoff of `ρ ≥ 0.80` for all
populations would have failed for `P21cSC` by pure structure — `80.1%` of windows sit at zero — and
the failure would have said nothing about the measurement. Thresholds are therefore expressed as a **fraction of the calculated
ceiling**.

This is the same error type as three times previously in the project (rule 13), and it was caught this
time by calculating resolution *before* locking rather than after.

## 5. Criteria

Everything below is computed on `train` and `val` chromosomes. `chr6`/`chr18` are included in **no** criterion.

### `R0` — Does Our Pipeline Work at All? *(gate: if it fails, nothing else is interpreted)*

Two parts. `R0a` is independent of the authors' peak calls; `R0b` is intentionally dependent on them.

**`R0a` marker promoters (TSS ± 2 kb, our own coverage).** The panel is chosen **against their data
before running**, per the project's own rule that markers are not chosen from memory. Four candidates
failed that check and are excluded: `Fgfr3` (`log2 = −0.871`), `Prox1` (`−0.739`),
`Myo6` (`+0.150`), and `Ikzf2` (`+0.632`).

| role | genes | their `log2(P1SC/P1HC)` |
|---|---|---|
| supporting cell | `Sox2`, `Fabp7`, `Lfng`, `Hes5` | +0.933 / +11.422 / +3.899 / +1.371 |
| hair cell | `Myo7a`, `Gfi1`, `Otof`, `Ocm` | −0.944 / −1.456 / −1.334 / −2.194 |

**Requirement:** in our coverage, mean `log2(P1SC/P1HC)` must be `> 0` across the SC panel and `< 0` across
the HC panel, **and** at least `7` of `8` individual signs must match.

`7 of 8` rather than `8 of 8`: the two weakest elements sit at `|log2| ≈ 0.94`, barely a
factor of two, and a different normalization can flip such a sign. Eleven log2 units at `Fabp7`
it cannot flip. Having **all** eight flip requires a pipeline error.

`Lfng` is furthermore the reporter line's gene (`Lfng-GFP`, the authors' sorting protocol), so its
sign is a direct check that the right cells ended up in the right sample.

> *This criterion fails if* samples were swapped, read pairs mismatched, wrong genome build used,
> or alignment effectively failed. Then every number in `R1`–`R5` is meaningless, and
> the run is reported as a pipeline failure — not as a result about the ground truth.

**`R0b` class 2 set (`train`, declared circular).** Median `log2(P1SC/P1HC)` across the
class 2-like peaks must be `> 0` in our coverage. Circular because the set is defined
from their SC selectivity — and that is precisely why it is a pipeline check rather than a
biological finding. It is labeled as such in the report.

### `R1` — Does the Signal Hold per Population? *(secondary)*

**Requirement:** Spearman(our coverage, their value) `≥ 0.50 × ceiling` for **each** population, with
the ceiling from section 4. This yields the pre-calculated cutoffs `0.4375` / `0.4827` / `0.3486` /
`0.4464`.

`0.50` is not an arbitrary half: deviation 3 in section 3.1 — `signalValue` is fold
enrichment over local `lambda`, not coverage — is a non-monotonic transform, and it alone
can cost a large fraction of rank agreement without anything being wrong. Below half of what is
achievable, however, is more than a known transform reasonably explains.

> *This criterion fails if* a population turns out to carry mainly pipeline-specific
> content. `P21cSC` is the most exposed (`80.1%` zeros, lowest ceiling), and a failure there means
> the project's maturation channel rests on their peak calls more than on the reads.

### `R2` — Does the **Contrast** Hold? *(primary)*

**Requirement:** Spearman(our `log2(P1SC/P1HC)`, their `log2(P1SC/P1HC)`) `≥ 0.60 × 0.9897 = 0.5938`.

The contrast is the primary metric because it is what the model was trained on and what every
reported `ρ` in the project is compared against. Quantization is nearly irrelevant here (ceiling `0.9897`),
and the local `lambda` that perturbs `R1` partially cancels, since both populations are measured in
the same genomic regions.

`0.60`: below that, less than a third of the shared rank variance (`0.60² = 0.36`) is
shared between the two derivations, in which case the training target is more a property of the
`narrowPeak` pipeline than of chromatin.

> *This criterion fails if* the contrast is not robust to how it is derived. Then the model's
> training target is partly an artifact of MACS2's background model, and every `ρ` in the project — including
> `0.408`, `0.459`, and `0.3462` — must be read with that caveat stated explicitly.

### `R3` — Does the Model's Main Result Survive an Independent Derivation of the Ground Truth? *(primary)*

`results/planb/model_best.pt` is evaluated on `chr13`/`chr9` against **two** ground truths: theirs and ours,
across the exact same windows.

**Requirement:** (i) `ρ(prediction, our ground truth) > 0` with a 95% bootstrap CI excluding zero, and
(ii) the **paired** drop `ρ(theirs) − ρ(ours)` must be `< 0.1057`.

`0.1057` is not chosen arbitrarily: it is the project's **largest already-measured** methodological degradation —
the `ρ` drop outside peak-anchored windows (`docs/slumpregioner_resultat.md`, self-audit
item 6). If an independent derivation of the ground truth costs more than the largest degradation we have already
measured and accepted, it is a new quantity and not noise.

The model was trained on `train`; `chr13`/`chr9` are validation chromosomes, and the magnitude of memorization
has been measured at `0.0097` (`docs/notch_subpop_resultat.md`). `chr6`/`chr18` are not touched.

> *This criterion fails if* the model performs substantially worse against an independently derived
> ground truth. Then it has partly learned the `narrowPeak` pipeline's signature rather than chromatin's
> sequence dependence, which is a heavy verdict affecting all of AP1.

### `R4` — Replicate Agreement from the Reads *(diagnostic, no threshold)*

Spearman between our two replicates per population, across consensus windows. `docs/idr_resultat.md`
measured `11.78×`–`26.86×` overlap on their peak calls; a continuous correlation from the reads
tells us whether the data or the peak calls set the limit. No threshold is set, because no
number can be justified in advance.

### `R5` — Custom Peak Calling *(descriptive, no threshold)*

MACS2 `p < 0.01` per replicate, as specified by the authors. Peak counts and Jaccard against their
`narrowPeak` are reported. **No threshold**, because their exact MACS2 invocation is
unspecified (`-f BAMPE`? `--nomodel`? `--shift`?) and a threshold on an unknown invocation would be a
guess with authority.

## 6. What Is Reported Regardless of Outcome

- Eh1–Eh7 all lie on `chr6`. They are measured and reported in our coverage as **descriptive,
  without a criterion**, and no decision in this run depends on them. This is written here in advance
  so it cannot become a post-hoc choice.
- The coverage matrix is deposited as `data/processed/radata_matrix.parquet` with manifest, so every
  future run can choose its ground truth explicitly.
- If `R2` or `R3` fails, **no** existing result is silently replaced. Every affected number receives an
  explicit caveat, and the new ground truth is reported alongside the old one.
- An outcome where our ground truth gives a **higher** `ρ` than theirs is not an error and must not be corrected away.

## 7. What This Does Not Change

`orakel_300` remains `NO-GO`. `N2` and `P2` remain `FAIL`. Nothing is claimed about adult
cells. The test-set budget (`chr6`/`chr18`, two uses) is unchanged after this
run.

---

# Addendum: Download Route Switched to AWS, with Stronger Integrity Checks

Written 2026-12-02, **before** download and before any computation. **No criterion is changed** —
`R0`–`R5` stand verbatim. What changes is where the reads are fetched from and how their integrity
is verified.

## Why: Measured, Not Assumed

| source | single stream | four parallel |
|---|---:|---:|
| ENA (`ftp.sra.ebi.ac.uk`) | 0.36–0.44 MB/s | **0.03 MB/s** |
| AWS SRA Open Data (`sra-pub-run-odp`) | 1.57 MB/s | **19.3 MB/s** |
| NCBI (`sra-download.ncbi.nlm.nih.gov`) | — | HTTP 404 |

ENA gets **worse** with more streams, so there is no parallelization to gain there. 14 GB of
fastq.gz would have taken around ten hours. AWS delivers the same reads as `.sra` (8.8 GB) in
minutes.

## What Is Lost, and What Replaces It

ENA's advantage was an **md5 per fastq file, published by a different organization** than the one that
produced the data. `fasterq-dump` output is not byte-identical to ENA's fastq.gz, so that
checksum cannot be used on the AWS route.

Three checks replace it, and together they are stricter:

1. **`vdb-validate`** verifies the `.sra` format's **internal** checksums, i.e., that the file is
   exactly what NCBI wrote. This is a stronger guarantee than an external md5 over a converted copy.
2. **Read and base counts are cross-checked** against `spots` and `bases` in SRA's `runinfo` **and** against
   `read_count`/`base_count` in ENA's `filereport` — two independent metadata sources. A discrepancy of
   even a single read halts the run.
3. **sha256 over the `.sra` file** is recorded in our own manifest, so future runs can prove they
   read the exact same bytes.

## Consequence for the Pipeline

`.sra` files are retained as archived raw data (`data/raw/GSE150010_sra/`, gitignored). FASTQ is generated with
`fasterq-dump` **per run inside the alignment step** and deleted immediately afterward, because
uncompressed FASTQ for all eight runs is around 45 GB whereas `.sra` is 8.8 GB.

Tool: `sra-tools 3.4.1`,
digest `sha256:a0bea7ab01218629ac25ecec77e35f30ededf330aeb8820eada5b13af6e1edcb`.

Deviation 1 in section 3.1 remains unchanged: `fastp` is run on `fasterq-dump` output just as
it would have been run on ENA's fastq.

---

# Addendum: `sra-tools 3.4.1` Is Broken in This Environment, `3.2.1` Used Instead

Written 2026-12-02, **before** any computation. No criterion is changed.

`sra-tools 3.4.1` segfaults on **every** tool in this environment — `vdb-validate`, `vdb-dump`,
and `sra-stat` — regardless of whether the container is run as the caller or as root, and regardless of
whether `HOME` is writable. The bug is therefore in the tool, not the files and not permissions.

That the files are intact was verified in two independent ways before switching versions, so the conclusion does not
rest on a new tool happening to say yes:

1. **Size against metadata.** All eight `.sra` files match `size_MB` from SRA's `runinfo` with
   ratio `1.000`–`1.001`.
2. **`sra-tools 3.2.1` reads the same files without issue** and produces the exact counts: `SRR11714299` has
   `12,144,408` read pairs and `911,468,879` bases, matching both SRA and ENA.
   `vdb-validate 3.2.1` reports `md5 ok` for every column and `is consistent`.

**Locked:** `sra-tools 3.2.1`,
digest `sha256:d388f70b57293aaaab21275ebfc7e6bde9f51103561cda9a36cb410375c12179`.

This is worth recording for a reason beyond traceability: a segfaulting
integrity tool looks like a corrupted download. Had I read it as "the file is corrupt",
I would have re-downloaded 8.6 GB and hit the same error again. A failing tool is not a verdict on
the data — the same error type described by project rule 12, except in the tooling layer.
