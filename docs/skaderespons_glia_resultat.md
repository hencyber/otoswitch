# Result: Damage-Responsive Elements in Retinal Müller Glia (`GSE135406`)

**Date:** 2026-12-12
**Pre-registration:** `docs/skaderespons_glia_prereg.md` (criteria committed in `711206d`,
amended in `fe36a38`, both before any selection code existed)
**Result JSON:** `results/skaderespons_glia_20261212-222340.json`
**Genome build:** `mm10`/`GRCm38`. **AlphaGenome output:** none.

## Verdict: FAIL on `DR3_SPECIFICITY`. No element list is produced.

| Criterion | Outcome | Figure |
|---|---|---|
| `DR1_INDUCTION` | PASS (numerically) | 25,023 regions, empirical FDR `0.0244` |
| `DR2_BOTH_INSULTS` | PASS (numerically) | 24,992 of 25,023 corroborate in light damage |
| `DR3_SPECIFICITY` | **FAIL** | baseline-versus-baseline yields 58.4 % as many regions |
| `DR4_GRAMMAR` | not run | gated behind `DR3` |
| `DR5_ORACLE` | not run | gated behind `DR3` |

The pre-registration states that a `DR3` failure means the `DR1` list is an artefact and nothing
is sent to the wet lab. That is honoured here: no panel, no ranked list, nothing sent.

## What failed, and what did not

`DR3` has three sub-tests. Two of them pass:

| Sub-test | Threshold | Measured | |
|---|---|---:|---|
| Permutation null | median `< 5 %` of observed | `0.0244` | passes |
| Abundance trend | `|rho| < 0.15` | `-0.0592` | passes |
| Baseline versus baseline | `< 5 %` of observed | **`0.584`** | **fails** |

The abundance test clearing at `-0.0592` matters: CPM normalization is **not** the problem, and
the result is not a sparse-count artefact. The failure is specific to the choice of baseline.

**The decisive control.** Running the identical pipeline on two *baselines* against each other,
`ldP00` versus `devP60`, where no injury difference is claimed, returns **14,609 regions**, which
is 58.4 % of the 25,023 that the NMDA contrast returns. A pipeline that reports fourteen thousand
damage-responsive elements in a contrast containing no induction at all cannot be trusted to have
found genuine ones in the contrast that does.

Two further observations point the same way:

1. **`DR2` passes too well.** 24,992 of 25,023 regions, or 99.9 %, corroborate in light damage.
   Two mechanistically different insults inducing almost exactly the same 25,000 elements is not
   plausible; a shared technical difference between `devP60` and every other library is.
2. **`ldP00` concordance is 55.0 %.** More than half the `DR1` regions sit equally high in a
   library that GEO labels `condition: Light damage`, `time: Adult`.

**Library correlation structure, measured on the 99,300 candidates:**

| Pair | Mean *r* |
|---|---:|
| control vs control | **0.924** |
| NMDA vs NMDA | 0.754 |
| `ldP00` vs `ldP00` | 0.747 |
| control vs `ldP00` | 0.667 |
| control vs NMDA | 0.450 |
| control vs light damage | 0.381 |
| light damage vs light damage | 0.356 |

The two control libraries form the tightest cluster in the dataset, while every other arm is
diffuse even internally. Any region where `devP60` is reproducibly low will read as induced
against that cloud, which is the mechanism behind the 25,023.

## Correction to our own control (recorded, not quietly fixed)

`DR3.2` was pre-registered as a Spearman correlation between per-region `log2FC` and "the
per-region difference in mean library depth between the contrasted groups". Library depth is a
per-library quantity, so that difference is the same constant for every region: the test as
written is degenerate. The first implementation substituted the fraction of a region's signal
lying in the injured arm, which is **circular** with `log2FC` by construction and returned
`rho = +0.7465`, an apparent catastrophic depth artefact that does not exist.

Replacing it with an abundance trend gives `rho = -0.0592`. The first number was our bug, not the
data's. It is recorded here because the wrong number would have sent the diagnosis to sequencing
depth instead of to the baseline, and because `DR3` fails either way for an entirely different and
genuine reason.

## What this means

With `devP60` as the only uninjured control, the deposited mouse Müller glia ATAC data cannot
support selection of individual damage-responsive elements at the stringency a 3-to-5 element
panel requires. This is a statement about this contrast in this deposit, not about whether retinal
injury elements exist, and not about Dr Tao's underlying reasoning that cochlear supporting cells
and Müller glia are functionally similar, which this analysis did not test. `DR4`, the criterion
that would have tested the retina-to-cochlea grammar premise, never ran.

## Options not yet taken

None of these is started, and each would need its own pre-registration first:

1. **Within-arm time course.** Compare late against early timepoints inside one insult, for
   example NMDA 48 hr against NMDA 3 hr. Both sides share the protocol, which removes the
   `devP60` problem entirely. It tests response dynamics rather than induction over uninjured
   tissue, so it answers a narrower question.
2. **Zebrafish arm.** 20 libraries on `GRCz10`, 248,761 peaks, not examined here.
3. **Dr Tao's injured cochlea data.** He offered to look for damage-responsive elements in it and
   to have our model check whether the grammar matches. That path does not depend on this dataset.

## Provenance

- Download and manifest: `scripts/download_gse135406.py`, commit `34583df`.
- Pre-registration `711206d`; amendment `fe36a38`; both precede
  `scripts/skaderespons_glia.py`, so the ordering is checkable in the history.
- 13 hermetic tests in `tests/test_skaderespons_glia.py`, verified to pass in a tree containing
  only tracked files, with the analysis parquet absent (Rule 15).
