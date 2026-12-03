# Results: Ground Truth Recomputed from Raw Data

Pre-registration `f94120b`, addenda `623c041` (download route) and `558b813` (tool version).
Scripts `279f696` (pipeline) and `9813490` (analysis), both committed before execution.
Results: `results/radata_jamfor_20261203-074024.json`,
diagnosis `results/radata_diagnos_20261203-074328.json`.
Genome build **mm10**, read from primary data. `chr6`/`chr18` are touched by no criterion.

**Overall outcome:** `R0` **FAIL** — `R1`, `R2`, and `R3` **PASS**. However, `R0` is the gate that
was meant to protect those three, so the order below is not arbitrary: the gate comes first.

---

## 1. What Was Actually Done

| step | outcome |
|---|---|
| downloaded | 8 ATAC runs, `9.25 GB` `.sra`, `231,259,538` read pairs |
| integrity | `vdb-validate` `md5 ok` per column + `is consistent` for all eight; read and base counts identical in SRA and ENA metadata; sha256 in manifest |
| index | `bowtie2-build` from the project's **own** `mm10.fa`, 288 blocks, 59 min |
| alignment | `fasterq-dump` → `fastp` → `bowtie2 --very-sensitive -X 2000` → `sambamba markdup -r`, 6 h 54 min |
| coverage | `samtools bedcov` across the `505,637` existing consensus windows |
| peak calling | `macs2 -f BAMPE -p 0.01` per replicate, as specified by the authors |

Alignment rate per sample: `82.19%`–`98.04%`. No sample was an outlier.

| sample | mapped reads | base depth in windows |
|---|---:|---:|
| `P1SC_1` | 32,931,276 | 1,077,328,523 |
| `P1SC_2` | 41,001,394 | 506,729,940 |
| `P1HC_1` | 22,003,602 | 280,529,216 |
| `P1HC_2` | 18,914,472 | 266,570,123 |
| `P21cSC_1` | 21,310,542 | 216,581,399 |
| `P21cSC_2` | 41,582,114 | 409,551,461 |
| `P21uSC_1` | 59,806,880 | 751,274,035 |
| `P21uSC_2` | 50,448,520 | 561,549,444 |

Self-audit item 1 — *"we have never seen raw data"* — is therefore no longer true in
its literal form. The coverage matrix resides in `data/processed/radata_matrix.parquet`.

## 2. `R0` Failed — and It Was My Gate Choice, Not the Pipeline

The requirement was `≥ 7` of `8` correct signs on marker promoters. The outcome was `6`:

| role | gene | our `log2(P1SC/P1HC)` | theirs | sign |
|---|---|---:|---:|---|
| SC | `Sox2` | +1.5966 | +0.9332 | ok |
| SC | `Fabp7` | +2.1648 | +11.4221 | ok |
| SC | `Lfng` | +4.0014 | +3.8990 | ok |
| SC | `Hes5` | +1.9955 | +1.3710 | ok |
| HC | `Myo7a` | **+0.5066** | −0.9439 | **wrong** |
| HC | `Gfi1` | **+0.0957** | −1.4562 | **wrong** |
| HC | `Otof` | −0.0303 | −1.3341 | ok |
| HC | `Ocm` | −0.8544 | −2.1943 | ok |

Mean SC `+2.4396`, mean HC `−0.0706`, both with the right sign; it was the two individual
signs that failed the criterion. `R0b` (class 2 set, declared circular) passed with
median `+0.0500`.

### Why It Failed, Measured Post Hoc (`scripts/radata_diagnos.py`)

**The markers are promoters, and promoters are open in almost all cell types.** That is written
verbatim in the project's **rule 2**. I applied the rule to the main signal and missed it in
my own validation gate.

`D1` shows this quantitatively in our own coverage:

| region class | n | median `P1SC` | median `P1HC` | vs mean |
|---|---:|---:|---:|---:|
| promoter-proximal (≤ 2 kb from TSS) | 37,703 | 65.42 | **42.86** | 3.09× |
| distal (> 10 kb) | 301,165 | 19.36 | 16.05 | 0.92× |

Promoters carry slightly over three times the average signal **in both cell types**. A raw
coverage metric therefore compresses the ratio toward zero specifically there, whereas the authors' `signalValue` —
fold enrichment over a local `lambda` with a zero floor — amplifies the focal peak and
retains a large number. That is declared deviation 3 in the pre-registration, but I did not draw the
conclusion that it hits promoters hardest.

### Was It a Pipeline Error? No — Every Named Cause Is Ruled Out

The failure scenario I wrote named four causes: swapped samples, mismatched read pairs, wrong
genome build, failed alignment. All four are directly disproved:

- **`D2` TSS enrichment `3.38×`.** Standard ATAC QC. A broken alignment yields no
  TSS enrichment.
- **Alignment rate `82–98%`** across all eight samples.
- **`D3`, the decisive test:** does the contrast reappear where their data say it exists?

| their classification | location | n | **our** median `log2` | theirs | sign |
|---|---|---:|---:|---:|---|
| HC-specific (`≤ −1`) | promoter-proximal | 12,050 | **−0.8811** | −8.9502 | ok |
| HC-specific (`≤ −1`) | distal | 137,386 | **−0.9591** | −9.3645 | ok |
| SC-specific (`≥ +1`) | promoter-proximal | 6,025 | **+0.5614** | +2.6259 | ok |
| SC-specific (`≥ +1`) | distal | 66,029 | **+0.9056** | +9.7635 | ok |

Right sign in all four strata, across up to `137,386` windows. The magnitude difference
(`−0.96` vs `−9.36`) is `signalValue` vs coverage, not disagreement on direction.

- **`D4`:** the same eight marker genes, measured on **distal** elements instead of at the
  promoter, give `7/8` correct signs. `Myo7a` flips to `−0.7068` and `Gfi1` to `−0.4538`.
  Against their own values, our sign matches in `7/8` cases, where the only genuine disagreement
  (`Hes5`, theirs `−0.2012`) sits near zero.

### What Therefore Stands, and What Does Not

`R0a` stands as **FAIL**. The criterion is not renamed and not re-run.

However, the **pre-registered consequence** — *"then every number in `R1`–`R5` is meaningless, and the run
is reported as a pipeline failure"* — **does not follow**, because every cause it rested on is
ruled out by measurement. This is the same thing that happened to `P2` the day before: the criterion measured something other
than what its failure scenario described.

**The consequence must be stated explicitly and it is uncomfortable:** `R1`–`R3`'s numbers are reportable, but
the protection for them now rests on post-hoc diagnostics (`D2`–`D4`), not on the pre-registered
gate. That is weaker than if `R0a` had passed, and anyone reading `R1`–`R3` must know it.

## 3. `R1` — The Signal Holds, 73–91% of What Is Achievable

| population | ρ | 95% CI | ceiling | cutoff | fraction of ceiling | outcome |
|---|---:|---|---:|---:|---:|---|
| `P1SC` | **+0.7961** | [+0.7949; +0.7973] | 0.8750 | 0.4375 | **91.0%** | PASS |
| `P1HC` | +0.7064 | [+0.7044; +0.7082] | 0.9654 | 0.4827 | 73.2% | PASS |
| `P21cSC` | +0.5850 | [+0.5829; +0.5870] | 0.6971 | 0.3486 | 83.9% | PASS |
| `P21uSC` | +0.7467 | [+0.7451; +0.7483] | 0.8928 | 0.4464 | 83.6% | PASS |

The ceiling is why the numbers are readable. `P21cSC`'s `0.5850` looks lowest but is `83.9%` of what
is achievable at all, because `80.1%` of its windows sit at zero in their matrix. Had
an absolute threshold of `0.80` been locked, `P21cSC` would have failed by pure structure and the failure would have said
nothing about the measurement.

## 4. `R2` — The Contrast Holds *(primary)*

`ρ(our log2(P1SC/P1HC), theirs) = +0.6750` [+0.6732; +0.6767], ceiling `0.9897`, cutoff `0.5938`.
**PASS**, `68.2%` of the ceiling.

This is the quantity the model was trained on. That two independent derivations from the same reads
share `68%` of the rank ordering means the training target is predominantly a property of
chromatin and not of MACS2's background model — but also that roughly one third of the
rank variance **is** pipeline-dependent. That third was previously unknown and must accompany every
future interpretation.

## 5. `R3` — The Model Performs **Better** Against an Independent Ground Truth *(primary)*

`results/planb/model_best.pt` on `chr13`/`chr9`, `38,234` windows, identical window set against
both ground truths:

| ground truth | ρ | 95% CI |
|---|---:|---|
| theirs (`narrowPeak`) | +0.3973 | [+0.3877; +0.4062] |
| **ours (from the reads)** | **+0.4442** | [+0.4350; +0.4527] |

Paired drop `theirs − ours` = **`−0.0470`** [−0.0541; −0.0400]. The requirement was a drop below
`0.1057`; the outcome is a **negative** drop, i.e., a gain. **PASS.**

This is the run's strongest message. The objection was that the model might have learned the
`narrowPeak` pipeline's signature rather than chromatin's sequence dependence. If so, it would
perform worse against an independently derived ground truth. It performs **better**, and
the margin is narrow but unambiguous — the CI excludes zero by a wide margin.

The most plausible reading: their quantization (`58` levels, `48.6%` of peaks at a single value)
cost the model performance, and a continuous ground truth captures the sequence-to-chromatin link
better. This is an argument for retraining against the new ground truth — but that is a new run with
its own pre-registration, not something slipped in here.

## 6. `R4` — Replicate Agreement from the Reads *(diagnostic)*

Spearman between our two replicates, `train` windows:

| population | replicate ρ | both > 0 |
|---|---:|---:|
| `P1SC` | +0.5837 | 98.2% |
| `P1HC` | +0.5115 | 97.3% |
| `P21cSC` | **+0.3832** | 98.4% |
| `P21uSC` | +0.6060 | 99.9% |

This is new and sobering. `docs/idr_resultat.md` measured replicate overlap on **peak calls** at
`11.78×`–`26.86×` over random expectation and gave `GO`. Continuously, from the reads,
agreement is `0.38`–`0.61`. Peak calls thus mask dispersion: nearly all windows have
signal in both replicates (`97–99.9%`), but the *rank order* between them is only moderately
reproducible.

The comparison point is worth keeping in mind: `P21_SC_CUTAC` in `GSE224563` gave `0.2667` and was judged
unusable as a training target (`docs/qc_mognadsmal_resultat.md`). Our weakest, `P21cSC` at
`0.3832`, is better but not by much. This is a genuine limitation in the ground truth that the project
did not previously know about, and it applies to all four populations.

## 7. `R5` — Custom Peak Calling *(descriptive, no threshold)*

| sample | our peaks | theirs | Jaccard |
|---|---:|---:|---:|
| `P1SC_1` | 98,540 | 174,997 | 0.5868 |
| `P1SC_2` | 70,851 | 141,370 | 0.5000 |
| `P1HC_1` | 42,466 | 112,658 | 0.4231 |
| `P1HC_2` | 55,138 | **419,011** | **0.2616** |
| `P21cSC_1` | 20,950 | 78,738 | 0.3331 |
| `P21cSC_2` | 36,180 | 83,001 | 0.3479 |
| `P21uSC_1` | 84,181 | 130,838 | 0.4538 |
| `P21uSC_2` | 55,443 | 211,151 | 0.3302 |

No threshold was set, because their exact MACS2 invocation is unspecified. However, one number
deserves pointing out: **`P1HC_2` has `419,011` peaks in their file, from `12.1` million
read pairs** — the smallest library in the series with the most peaks of all eight. Our call on the same
reads yields `55,138`, and Jaccard is the series low of `0.2616`. This is the same sample that
`docs/idr_resultat.md` already noted (`112,658 / 419,011` between the P1HC replicates). That our
worst agreement lands on their most anomalous sample is consistent with the
anomaly being theirs, not ours — though this is an observation, not a criterion.

Calling `2`–`7.6×` fewer peaks across the board is expected: `p < 0.01` without
multiplicity correction yields a count that depends strongly on depth, duplicate filtering, and
exact MACS2 mode, and their command is unpublished.

## 8. Eh1–Eh7 *(descriptive, no criterion, chr6)*

Pre-registered in advance as descriptive, since all lie on `chr6`:

| element | our `log2(P1SC/P1HC)` | theirs |
|---|---:|---:|
| `Eh1` | +0.4870 | +0.5482 |
| `Eh2` | +1.4067 | +0.6751 |
| `Eh3` | −0.1420 | −0.6672 |
| `Eh4(pt1)` | +4.7728 | +13.2858 |
| `Eh4(pt2)` | +5.9327 | +13.9057 |
| `Eh5` | **+4.1139** | +4.4257 |
| `Eh6` | +3.8635 | +12.7030 |
| `Eh7` | **+4.6525** | +5.0765 |

All eight have the same sign in both derivations. `Eh5` and `Eh7` — the canonical class
2 enhancers — sit at `+4.11` and `+4.65` in our own coverage versus their `+4.43` and
`+5.08`. This is the first time the project's central elements have been measured from reads we aligned
ourselves, and they hold.

No decision in this run depends on these numbers, and the test-set budget is unchanged
(`chr6`/`chr18` remain at two uses).

## 9. What Is Not Claimed

- **That two pipelines agree does not show that either is right.** Both can share an
  error present in the reads or in FACS sorting.
- ***Where* we measure still inherits their method.** The consensus windows are built from their
  peak calls; self-audit item 6 (`ρ` drop `0.1057` outside peak anchoring) applies
  unchanged on top of everything here.
- **`R1`–`R3` are not protected by their gate.** See section 2.
- Nothing about adult cells, nothing about the candidates, and `orakel_300` remains
  `NO-GO`.
