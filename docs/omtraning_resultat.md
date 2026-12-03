# Results: Retraining Against the Continuous Ground Truth

Pre-registration `6e162e2` with correction in the same file, scripts `4de32ff` (training) and
`9ecd208` (evaluation), both committed before execution.
Results: `results/omtraning_eval_20261203-112022.json`,
diagnosis `results/omtraning_diagnos_20261203-112500.json`.
Genome build **mm10**. `chr6`/`chr18` are not touched. Held-out: `chr3`/`chr16`.

**Overall outcome:** `O1` **FAIL** — `O2` **PASS**, `O3` **PASS**.

**Decision per pre-registration:** the existing model remains.
`data/processed/radata_matrix.parquet` is used **solely as an evaluation ground truth** alongside
the old one, not as a training target.

---

## 1. A Correction of My Own Earlier Claim

I wrote yesterday that `R3` pointed to a clear next step: that retraining against the new ground truth
*ought* to yield a better model. **That was one conclusion too far, and it is now falsified.**

`R3` measured that the new ground truth is a better **evaluation target**. That it would therefore be a
better **training target** does not follow, and the premise check in
`results/radata_malkvalitet_20261203-092623.json` could not distinguish the two questions — it
also measured only the evaluation side. The pre-registration's failure scenario named that exact
distinction, and it occurred.

## 2. `O1` — **FAIL**, and in the Opposite Direction *(primary)*

GSE157398 (Waldhaus/Wang, different lab, scATAC), `8,714` peaks on `chr3`/`chr16`.
Reconstruction of the cell split was anchored against the stored numbers and matched them exactly:
`455` SC / `455` HC cells, `105,254` peaks, identical validation values.

| arm | seed 20261122 | 20261123 | 20261124 | ensemble |
|---|---:|---:|---:|---:|
| `A_deras` | +0.4507 | +0.4551 | +0.4534 | **+0.4697** |
| `B_vart` | +0.4256 | +0.4320 | +0.4180 | **+0.4472** |

Paired difference `B − A` = **`−0.0226`** [−0.0331; −0.0125]. The CI excludes zero — on the wrong side.
All nine pairwise comparisons go in A's favor; the seed ranges (`0.4507`–`0.4551` vs
`0.4180`–`0.4320`) **do not overlap at all**.

The criterion required B to beat A. B is worse, by a margin and without overlap.

## 3. `O3` — **PASS**: B Is Better, but Only Within the Dataset *(secondary)*

`37,971` windows on `chr3`/`chr16`:

| ground truth | `A_deras` | `B_vart` | paired `B − A` |
|---|---:|---:|---|
| theirs (`signalValue`) | +0.4377 | **+0.4570** | +0.0193 [+0.0147; +0.0241] |
| ours (coverage) | +0.4890 | **+0.5341** | +0.0451 [+0.0409; +0.0493] |

B beats A against **both** ground truths on the held-out chromosomes. The gain is therefore real and not
home-field advantage — `O3` existed precisely to distinguish the two, and it distinguishes them.

**The pattern is thus unambiguous: better within the dataset, worse across the lab boundary.** This is the same
shape the project has already encountered once: `docs/generalisering_resultat.md` showed that
fine-tuning raised performance on the seen contrast (`+0.0728`) and **destroyed**
maturation discrimination (`−0.1793`). Here the axis is different — lab instead of contrast — but
the conclusion has the same shape.

## 4. `O2` — **PASS**: Both Arms Are Real Cell-Type Predictors *(mandatory)*

Each arm against its four controls on GSE157398, paired bootstrap:

| arm | naive | wrong contrast | GC | permutation |
|---|---|---|---|---|
| `A_deras` | +0.4916 [+0.4669; +0.5161] | +0.5355 [+0.5043; +0.5668] | +0.5894 [+0.5598; +0.6231] | ρ −0.0087 |
| `B_vart` | +0.4424 [+0.4213; +0.4644] | +0.5628 [+0.5301; +0.5948] | +0.5676 [+0.5370; +0.5966] | ρ −0.0102 |

All eight margins exclude zero. Neither arm is a pure openness detector, so `O1`'s
outcome is about cell-type specificity and not about one arm having accidentally measured accessibility.

## 5. `O4` — Seed Spread *(diagnostic)*

| arm | mean | sd | range |
|---|---:|---:|---:|
| `A_deras` | +0.4530 | **0.0022** | 0.0044 |
| `B_vart` | +0.4252 | **0.0070** | 0.0140 |

B is `3.2×` more seed-variable. That is a finding in itself: the continuous target yields not only worse
transfer but also less stable training. Had the spread been of the same order of magnitude as
the difference between arms, `O1` would have been undecidable — it is not (`0.0226` vs `sd 0.0022`/`0.0070`),
so the criterion is decided.

## 6. Why Did `O1` Fail? Two Explanations Were Tested. **Both Were Disproved.**

`scripts/omtraning_diagnos.py`, post hoc and labeled as such.

### Candidate 1: Did B Learn General Accessibility? **No.**

The pre-registration's failure scenario said: *"if its background signal teaches the model general
accessibility that does not transfer to another lab's cell typing"*. If that were the case, B's
deficit would be concentrated at promoters and GC-rich regions. It is not:

| stratum | n | `A` | `B` | `B − A` |
|---|---:|---:|---:|---|
| all | 8,714 | +0.4697 | +0.4472 | −0.0225 [−0.0325; −0.0123] |
| promoter-proximal | 1,433 | +0.2123 | +0.1738 | −0.0379 [−0.0788; **+0.0006**] |
| distal | 5,874 | +0.5002 | +0.4825 | −0.0176 [−0.0294; −0.0059] |
| GC high | 2,895 | +0.2734 | +0.2404 | −0.0333 [−0.0575; −0.0104] |
| GC low | 2,917 | +0.5729 | +0.5497 | −0.0232 [−0.0375; −0.0077] |
| weak contrast | 4,357 | +0.1273 | +0.1329 | **+0.0064** [−0.0135; +0.0242] |
| **strong contrast** | 4,357 | +0.5372 | +0.5057 | **−0.0316** [−0.0434; −0.0205] |

The deficit is **largest where the contrast is strong**, i.e., in the most cell-type-specific
regions, and is nonexistent where it is weak. The promoter stratum's CI includes zero. Moreover,
B's main signal correlates **less** with GC than A's (`−0.2587` vs `−0.3579`) and equally
with TSS proximity (`−0.2441` vs `−0.2478`).

The explanation I wrote in advance therefore does not hold, and it is not used.

### Candidate 2: Did Target Noise Attenuate Learning? **No, and in the Wrong Direction.**

`R4` measured our ground truth's replicate agreement at `0.38`–`0.61`. Noise in the target attenuates
learning, and attenuation hits hardest where the signal is large — which fit the deficit
being largest at strong contrast. The test: stratify the external peaks by how much **our own**
replicates disagree in the same region (`7,329` peaks with overlapping consensus windows).

| stratum | n | `A` | `B` | `B − A` |
|---|---:|---:|---:|---|
| replicates **agree** | 3,664 | +0.4657 | +0.4419 | **−0.0240** [−0.0393; −0.0094] |
| replicates **disagree** | 3,665 | +0.4859 | +0.4820 | −0.0041 [−0.0196; +0.0120] |

The deficit is **larger where replicates agree** and disappears where they disagree. If
target noise were the cause, it would be the reverse. The candidate fails.

### What Therefore Stands: The Failure Is Robust and **Unexplained**

`O1` stands as FAIL. The cause is not known, and I do not put one in its place. Three candidates are
**untested** and are therefore named as untested:

1. **The asymmetry I introduced myself.** `B` was winsorized at `p99.9`; `A` received no intervention.
   The rationale was that `signalValue` is implicitly capped, and the intervention affects `0.1%` of windows,
   but the asymmetry is real. An arm `B` without winsorization is its own pre-registerable test.
2. **Lab-specific contrast structure.** Our coverage measures GSE150010's FACS-sorted SC/HC difference
   including that sort's own contamination; MACS2's local background correction may remove
   a component that does not transfer. That the deficit is concentrated at strong contrast is
   *consistent* with this — but consistency is not evidence.
3. **Peak anchoring.** The consensus windows are defined from their peak calls, so our target lives on
   their coordinate choice (self-audit item 6, `ρ` drop `0.1057`).

One observation that now becomes a motivated hypothesis rather than a discarded track:
**background-corrected coverage**. I rejected it before pre-registration because it was
a worse *evaluation target* (`ρ = +0.4229` vs raw coverage's `+0.4442`). `O1` shows that the two
questions differ, so that number says nothing about its value as a *training target*. It is now
the leading candidate for a next test — and that test requires its own pre-registration.

## 7. What This Means, and What It Does Not Mean

**Means:**

- The existing `planb` model remains the project's oracle. No switch.
- The recomputed ground truth is good enough to **measure** with — `R1`–`R3` in `docs/radata_resultat.md` stand —
  but not to **train** on in its current form.
- Self-audit item 1 remains addressed: we have inspected the raw data, and it yielded a
  usable evaluation ground truth plus a negative verdict on training.
- The control arm worked as intended: `A_deras` retrained reached `val 0.23805` versus the frozen
  model's `0.23767`, despite `363,110` training windows instead of `409,680`.

**Does not mean:**

- That continuous coverage is a bad training target **in principle**. Three untested candidates
  remain, and one of them is an intervention I introduced myself.
- Anything about `orakel_300`, which remains `NO-GO`.
- Anything about the 30 candidates. They are not re-scored; the oracle is unchanged, so their scores
  remain unchanged.
- Anything about adult cells.

`chr6`/`chr18` are untouched. The test-set budget remains at two uses. `chr3`/`chr16` are
now spent as a held-out set and must not be reused as such.
