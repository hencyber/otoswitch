# The Missing Experiment

> **SUPERSEDED 2026-12-02 by [`docs/projektlage_20261202.md`](projektlage_20261202.md).**
> This document is preserved unchanged as the timestamped pre-registration of criteria `K0`–`K4`, which
> stand verbatim. However, its status summary is eight days old and partly wrong: the peak set
> is listed as `4,567` with sha256 `d2d00364…`, whereas the actual set is `4,378` with sha256
> `d2c845d1…` (corrected in `docs/granskning_20261124.md`). Everything that happened since — `planb`,
> `orakel_300`'s `NO-GO`, fine-tuning contrast specificity, maturation-target replicate QC, and
> `P1`/`P2` — is in the replacement. Read that for status; read this for the criteria.

**Written:** 2026-11-24, after all three published paths to an accessibility measurement in
mature supporting cells proved closed (`docs/mognadsaxel_syntes.md` section 4).

**What this document is:** a specification of which measurement would decide OtoSwitch's
premise, why no published measurement does so, and which criteria would apply.

**What it is not:** a lab protocol. I am a bioinformatician, not an experimentalist. Everything below
about cells, antibodies, and sorting is based on what published studies **have done** and that can
be verified in their methods — not on personal bench experience. Every such point carries its source.
Protocol details, antibody selection, animal ethics, and cost must be judged by someone who does this.

---

## 1. The question, as narrowly as it can be posed

> Do *Atoh1* class 2 enhancers lose their **active** enhancer mark (H3K27ac) or their
> **accessibility** (ATAC) between P1 and P6 in sorted cochlear supporting cells — more than matched
> control regions do?

Everything in the project hangs on the answer. If yes, there is a window to reopen, and class 2 logic
is the right target for a synthetic enhancer. If no, the premise is wrong, and the design should not be built.

---

## 2. Why no published measurement answers

| what exists | why it is not enough |
|---|---|
| GSE150010: ATAC at P1, P21. H3K27ac at **P1 only** | **P6 ATAC was never deposited** — all 81 samples and three sub-series inspected. The paper's own 82.5% measurement can therefore not be reproduced by anyone from public material |
| GSE224563: sorted SC at P1, P8, P21 with H3K4me1, H3K4me3, H3K27me3, WGBS, CUTAC | **No H3K27ac.** And CUTAC carries no reproducible signal: replicate concordance 0.13–0.17 with **negative** correlation in the strongest bins |
| GSE224563: scMultiome at P1, P8, P70 wt + deafened | **Whole cochlea, unsorted.** 51.9% Mpz+ (Schwann) at P8; at P70 only 396/754 cells and **0.0% Atoh1+ or Pou4f3+** |
| H3K27ac in cochlea, all of GEO | **Exists only at P1 or embryonically** in sorted cells. The only adult sample is whole cochlea in one replicate (GSE303887) |

The search was systematic: GEO E-utilities across `cochlea`/`organ of Corti`/`inner ear` crossed with
`ATAC` and `H3K27ac`, all mouse series inspected at sample level. See
`docs/externa_data_mognadsaxeln.md`.

---

## 3. The good news: the preparation is already demonstrated

This is the document's most important point, and it makes the experiment much narrower than "new
bench work" sounds.

**Nguyen et al. (GSE224563) sorted supporting cells at P1, P8, and P21** and ran CUT&Tag for
H3K4me1, H3K4me3, and H3K27me3, plus CUTAC and WGBS — two replicates per age. Sorting
mature supporting cells is therefore not the bottleneck. It has been done and published.

**What is missing is one antibody.** Same preparation, same ages, same number of replicates — with
**H3K27ac** instead of or in addition to the marks they ran.

And Tao et al. (GSE150010) ran H3K27ac CUT&RUN on sorted P1 supporting cells, i.e., that exact
mark on that exact cell type — just not at P6 or later.

The experiment is therefore: **take the Nguyen preparation and run the Tao mark.** Both halves are
published. No one has put them together.

### What I cannot judge

Whether H3K27ac CUT&RUN or CUT&Tag works on the cell counts that sorting at P6–P21 yields, which
antibody is appropriate, and what it costs. Those are questions for someone who does this. I note
only that both things separately have been done on these cells.

---

## 4. The specification

### Cells

Sorted cochlear supporting cells at **P1, P6, and P21**. P6 is the critical timepoint — the literature
places class 2 closing between P1 and P6 (PNAS 2024, main text, verified in our copy:
82.5% of class 2-like peaks with log2FC < −0.5 from P1 to P6).

GSE224563 used P8. If P6 is not practical, P8 is an acceptable second choice, but then the
timepoint lies after the window and that must be noted in the interpretation.

Hair cells at P1 are needed as a cell-type control (see criterion K0).

### Marks

1. **H3K27ac** — primary. Active enhancer mark, the link in Tao et al.'s two-step model that
   no one has measured after P1.
2. **ATAC** — if possible. It is the paper's own measure and what would make the 82.5% figure
   reproducible.

H3K4me1 is not needed: it has been measured in two datasets and yields irreconcilable answers (see section 6).

### Replicates

**At least three, preferably four.** Every dataset the project has used has n = 2 without IDR, and that stands as
an open weakness in `sjalvgranskning.md`. With three replicates, IDR can be run; with two, it cannot.

However — and this is an honest correction of my own first assumption — **more replicates are not
the main problem.** I measured how much the effect estimate shifts between replicates in our own
material: single-replicate estimates were +0.366 and +0.349, i.e., 0.017 apart.
Between **datasets**, the same metric shifted from −0.262 to −0.041. Dispersion between labs is
twenty times dispersion between replicates.

Conclusion: replicates protect against chance, but what sank us was **method and
preparation dependence**. That is why the next point is more important than replicate count.

### Quantification — this is the requirement that makes the difference

**Save and deposit continuous coverage (bigWig) and aligned reads, not just
peak calls.**

It was peak calls that sank us twice:

- DiffBind could not be emulated from `.narrowPeak`: a peak without a call in the comparison sample receives
  the value 0 instead of its actual coverage, which produced 22,000–28,000 "differential" peaks
  nearly independent of threshold, vs the paper's 6,208.
- A binary presence rule excluded Eh5 and Eh7 — the canonical class 2 enhancers — because one
  comparison replicate had a weak call (signalValue 2.87 vs 37.4).

An experiment that deposits bigWig and BAM makes its own measurement reproducible by others. It is
the single cheapest measure in the entire specification, and it costs disk space, not
bench work.

---

## 5. Regions — already fixed, nothing needs to be chosen post hoc

This is what the project has actually produced, and it makes the experiment pre-registrable
before a single cell is sorted.

| set | n | file |
|---|---|---|
| Class 2 enhancers at *Atoh1*, mm10 | 2 (Eh5, Eh7) | `data/enhancers.json` |
| Class 1 enhancers, ATOH1-bound | 3 (Eh1–Eh3) | same; Eh4 does **not** bind ATOH1 and does not belong here |
| Class 2-like peaks, genome-wide | **4,567** | `data/processed/klass2_lika_toppar.bed`, sha256 `d2d0036444b77568…` |
| Distal SC-selective controls (> 500 kb from S4D gene) | 21,085 | deterministically reproducible |
| SC identity regions | 5 genes | `data/regions.json`, verified against `ncbiRefSeqCurated` |

The class 2-like set is validated in three independent ways: Eh5/Eh7 are included, Eh1/Eh3 are excluded, and
the SOX2 motif is enriched 35.3% vs background 26.3% (p = 0.001; paper's Sox2 consensus
42.98%). In addition, it is SC-enriched in H3K4me1 in an independent dataset (+0.669).

**Important caveat:** the set's **cell-type selectivity** is established. Its ability to predict
**maturation behavior** is not — replication failed on exactly that. The set may be used as a
region selection, not as a predictor from which an outcome is expected.

---

## 6. Pre-registered criteria

These can be committed before the experiment is run. Every criterion carries its failure scenario
(rule 13).

### K0 — cell-type control

Class 2-like peaks must have higher H3K27ac in P1 SC than in P1 HC.

*Fails if* sorting does not yield cells comparable to previous studies. Then nothing
else is interpretable.

**Expected outcome is known and self-measured** from GSE150010 (genome-normalized H3K27ac, both
replicates, our mm10 coordinates):

| element | class | P1SC | P1HC | log2(SC/HC) |
|---|---|---|---|---|
| Eh5 | 2 | 1.541 | 0.122 | **+3.55** |
| Eh7 | 2 | 1.331 | 0.066 | **+4.14** |
| Eh1 | 1 | 0.308 | 5.383 | **−4.09** |
| Eh3 | 1 | 0.000 | 4.565 | **−8.84** |

That makes K0 an unusually strong control: class 2 must be strongly SC-specific and class 1
strongly HC-specific, with a span of over 12 log2 units between Eh3 and Eh7.

*Note on provenance:* sister project Flotoswitch reports +5.69 and +6.02 for Eh5/Eh7 and −2.46 /
−6.41 for Eh1/Eh3. **The pattern and signs match exactly, but the magnitudes differ by ~2 log2 units
consistently** — likely a different normalization. The numbers in the table are our own, measured from
primary data, and those are what apply here. That the two measurements are consistent in direction but
not in level is itself an argument for stating normalization explicitly (section 7, point 1).

### K1 — class 2 loses H3K27ac

Median log2(P1SC / P6SC) H3K27ac across the 4,567 class 2-like peaks must be **> 0**, with
permutation test p < 0.01.

*Fails if* H3K27ac remains. Then there is no decommissioning to reopen at these
elements, and the premise is wrong in its simplest form.

### K2 — the decline is specific

The median must exceed caliber-matched background (±25% on P1 level, **not** decile matching — see
section 7) by **≥ 0.5 log2 units**, p < 0.01.

*Fails if* matched background loses just as much. Then one is measuring a general postnatal
shutdown of supporting-cell chromatin, not a targeted decommissioning of a regeneration program.
**This is the criterion that failed twice in H3K4me1**, and it is the core of the question. The threshold
0.5 is the paper's own cutoff for calling a peak "lost."

### K3 — the P6 timepoint carries the effect

At least half of the P1 → P21 decline must be complete by P6.

*Fails if* the decline happens late. Then one is describing a different process from the literature, and
the P6 timepoint — the entire reason for the experiment — adds nothing.

### K4 — Eh5 and Eh7 individually

Both must point in the same direction as the group.

*Fails if* the canonical elements deviate from the 4,567 "like" peaks. Then the set
does not generalize them, and class 2 logic does not apply to the elements it is named after.

### Go / No-Go

- **Go:** K0 and K1 and K2 pass. The premise is tested and holds; the AP3 design has a target.
- **Partial:** K1 passes but K2 fails → the decline exists but is not class 2-specific. Same
  outcome as in H3K4me1, now in the right mark, and then it is a real verdict.
- **No-Go:** K1 fails → H3K27ac remains at class 2 during maturation. The premise is wrong.

---

## 7. Methodological requirements following from our own errors

These are not general advice. Every point is an error we made and corrected, and they are cheap to
avoid in advance.

1. **Genome-wide normalization, not per window.** Per-window normalization flipped the sign at
   Eh5 (−1.00 vs +1.93), because the entire *Atoh1* locus is silenced 6.8× and normalization divides
   away exactly that.
2. **Caliber matching, not decile matching.** Decile matching in the tail of the distribution yielded a
   background with median 0.40 vs the targets' 2.53 — five times weaker regions.
3. **Verify negative outcomes against raw data** (rule 12). A false negative looks like a
   result. A `403` from NCBI looked like a missing file; a dtype filter looked like the
   model lacked cochlear cells.
4. **Measure replicate concordance before pre-registration.** The CUTAC arm was the entire reason to fetch
   GSE224563 and failed on reproducibility. Had thresholds been locked first, a pre-registered
   analysis would have died on data that could never support it.
5. **Choose markers against the data, not from memory.** `Myo6`/`Myo7a` gave 1.14× at P2 and caused an
   erroneous retraction; `Ocm` gives 47.3×. And `Hes5` is absent in mature supporting cells for
   biological reasons — that must not be interpreted as the cells being wrong.
6. **State the genome build explicitly and verify it against chromosome length**, not against a label.
   mm10 chr1 = 195,471,971; mm39 = 195,154,279.

---

## 8. What this experiment does not solve

1. **Human relevance.** Everything above is mouse. Human adult cochlear epigenomic ground truth does not exist, and
   AlphaGenome 2 has zero inner-ear cell types among its 2,799 human conditions.
2. **Maturation predictivity of the class 2 set.** The experiment tests the regions, not the set as
   a predictor. That question requires K1–K2 to first give a verdict to test against.
3. **Whether a synthetic enhancer works.** Even a full Go only says the window exists — not
   that it can be reopened with 200–350 bp. That requires MPRA or reporter in vivo, and sits in
   AP3 behind a stage-gate that is not open.

---

## 9. Summary

What is missing is **H3K27ac (and if possible ATAC) on sorted cochlear supporting cells at P1, P6,
and P21, with ≥ 3 replicates, deposited as bigWig and BAM.**

Both halves are published separately: Nguyen et al. have the sorting at P1/P8/P21, Tao et al.
have H3K27ac on sorted P1 supporting cells. No one has put them together, and that is why the premise
after two days of analysis is still untested.

The regions are fixed and versioned. The criteria can be committed in advance. The
computational part is built and tested — it is only waiting for a measurement that exists.

---

## 10. The criteria as executable code (2026-11-24)

The criteria are now implemented, tested, and partially run. The point: the analysis is built
**before** the data exists, so no threshold can be influenced by having seen the numbers.

| part | file |
|---|---|
| K0–K4 as pure functions | `src/otoswitch/criteria.py` |
| 32 tests against hand-computed answers | `tests/test_criteria.py` |
| Runner and evaluability | `scripts/run_experiment_criteria.py` |

Every criterion carries its failure scenario **in the code**, so a report can never display
an outcome without simultaneously displaying what the criterion would have caught. A test checks
that no criterion is missing its scenario.

### K0 has been run on real data

K0 only needs H3K27ac at P1 SC and P1 HC, which exist. That is an end-to-end validation
of the entire chain — peak set, normalization, ratios, criterion logic:

```
4567 toppar, median log2(P1SC/P1HC) = +0,4878
  Eh5  klass 2   +3,455
  Eh7  klass 2   +3,945
  Eh1  klass 1   −4,009
  Eh3  klass 1   −8,838
PASS  K0_celltypskontroll
Utfall: EJ UTVARDERAT (saknar K1, K2)
```

~~The numbers lie within 0.2 log2 units of the independent measurement. The difference is a
binning detail — two implementations meeting within that tolerance is a reasonable
consistency check.~~

**Corrected 2026-11-24.** It was not a binning detail but a bug: the runner
re-implemented `maturity._profile` with different edge handling, and the profile function
also did not measure the entire region. After the fix, the runner gives **Eh5 +3.551 and
Eh7 +4.140** — identical to the standalone measurement. Calling a discrepancy between two
implementations of the same thing a "consistency check" was wrong; it was two answers to
the same question. See `docs/granskning_20261124.md` finding 5.

K1–K4 cannot be run. When H3K27ac at P6 and P21 exists, they will run without a single line of new code.

### Two real bugs that the tests found

**1. The permutation test degenerates on bimodal data.** `permutation_p` on two sharply
separated distributions gave **p = 0.47 despite a difference of 5.0**: when pooled, the
median of each random half lands at the boundary between modes and jumps between them.

K1 and K2 therefore use **bootstrap CI** instead, which estimates uncertainty in the
observed difference. The warning is in the function's docstring and a test locks in
the degeneration so it cannot be silently removed.

*Does this affect earlier results?* No — checked. The class 2 analysis's
log2(P1SC/P6SC) distribution has **89.5% unique values**, the most common value occurs in
5.8% of cases, and the quantiles are smooth. It is continuous, not bimodal, so the
permutation test was not degenerate there. The reported p-values stand.

**2. The verdict said "NO-GO" for an experiment that had never been done.** `verdict()` treated
a **missing** criterion as a **failed** one, so a run with only K0 reported
"NO-GO (K1 fails)." That could have been read as a scientific result.

Fixed with explicit precedence: if K0 fails → `EJ TOLKBART`; if K1 fails → `NO-GO`; if any
mandatory criterion is missing → `EJ UTVARDERAT (saknar …)`. The first two apply even if later
criteria were not run, because those verdicts are decisive on their own. Regression test added.

That is the most serious bug in today's work, and it was only in the reporting —
not in the measurement. **A criterion that could not be run is not a negative result.**
