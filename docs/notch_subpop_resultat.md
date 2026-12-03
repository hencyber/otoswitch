# Results: Gate N1/N2 — The Data Suffice, My Definition Did Not

Pre-registration `9eca0ee` (`docs/notch_subpop_prereg.md`), script committed `9dca3f5` before
execution, results `results/grind_notch_subpop_20261202-172139.json`. Genome build mm10,
verified in the h5 files. `chr6`/`chr18` are not touched.

## 1. Outcome

| criterion | requirement | outcome | status |
|---|---|---|---|
| `N1` enough supporting cells | `≥ 500` per arm | CompE `36,833`, DMSO `21,164` | **PASS** |
| `N2` converting subpopulation | `p < 0.01` and `≥ 100` cells in CompE | `68` vs `32`, `OR = 1.22`, `p = 0.204` | **FAIL** |

The dataset is of a completely different order of magnitude than the one that failed the previous
multiome gate: `18,101`–`20,000` cells per sample versus `396`–`754` **in total** at P70.

## 2. `N2` Failed on My Own Definition — Verified Under Rule 12

Two things made the outcome uninterpretable, and both are mine:

**The annotation was broken.** `96.8%` of all cells were annotated as supporting cells. The reason is
that argmax over raw marker means favors the most broadly expressed set:
`Sox2`/`Sox9`/`Slc1a3` sit at `0.28`–`1.09` in *every* cluster whereas the hair-cell markers
sit at `0.13`–`0.59` except in one. This is the **exact** same error documented at P70
on 2026-11-24, where all six clusters received the same label.

With baseline-corrected scoring (`scanpy.tl.score_genes`, which compares each
marker set against genes with similar expression levels), the picture looks different:

| sample | supporting cell | hair cell | Schwann | mesenchyme |
|---|---:|---:|---:|---:|
| CompE_rep1 | 13,261 | 1,007 | **3,695** | 138 |
| CompE_rep2 | 16,207 | 688 | 3,105 | 0 |
| DMSO_rep1 | 9,936 | 3,022 | 3,832 | 0 |
| DMSO_rep2 | 4,459 | 168 | 835 | 153 |

My original annotation gave **zero** Schwann cells in three of four samples. It hid a
fifth of the cells.

**The criterion measured the wrong thing.** `N2` required cells with *supporting-cell identity* **and** an activated
hair-cell program. Yet a cell that is converting by definition stops looking like a
supporting cell — the double-positive cells are annotated as hair cells. The criterion therefore selected a
thin slice right in the middle of the transition, and depended entirely on where the annotation boundary happened to fall.
`9` such cells in CompE_rep1, `0` in DMSO_rep1.

This is the thirteenth time in the project that a pre-registered criterion turned out to measure a different
quantity than intended. It was written the same day.

## 3. The Diagnosis Does Not Rescue the Outcome

With the corrected annotation and a definition that does not require identity mid-transition —
the fraction of cells with an activated hair-cell program (`Atoh1 > 0` and `Pou4f3 > 0`),
regardless of annotation:

| arm | cells | HC program | fraction |
|---|---:|---:|---:|
| CompE | 38,101 | 499 | **1.310%** |
| DMSO | 22,405 | 251 | 1.120% |

`OR = 1.17`, `p = 0.0225` — in the right direction, but below the pre-registered level `α = 0.01`
and a small effect.

**And a contradiction that must be stated explicitly:** with the corrected annotation,
DMSO_rep1 has `3,022` hair cells versus CompE's `1,007` and `688`. More hair cells in the control is
the opposite of what Notch inhibition should produce. This suggests that our cluster annotation is still
unreliable in this tissue — explants likely contain a continuum
rather than sharp types — and is a reason **not** to keep tuning definitions.

> The project decision log also carries a note on swapped labels in `GSE224563`'s
> DAPT samples. I have **not** measured anything showing that something similar applies here, and
> do not claim it. It is mentioned only as a reason to obtain the authors' own annotation instead
> of continuing to guess.

## 4. What Stands Now

`N2` stands as **FAIL**. The pre-registered reading applies verbatim: *"a failure primarily says
something about our panel and our clustering"* — and that reading proved correct.

**However, the gate's formal implication, "the data cannot carry the question", is not supported.** `N1` passed with
ample margin. What is lacking is not the data, but our ability to delineate the subpopulation with
a hand-written marker panel.

**The next step is not more definitions.** Continuing to test boundaries until one yields
`p < 0.01` is precisely the p-hacking that pre-registration exists to prevent.
The authors performed the annotation in their paper; it is not in the GEO series as a
supplementary file. The right path is to obtain it — from the paper's supplementary material or from
the authors — and build on their cell classification. Then `P1` and `P2` test what they are meant to
test: whether the oracle holds in their subpopulation, not whether we can reproduce their clustering.

`orakel_300` remains `NO-GO`. Nothing is claimed about adult cells — the explants are P0. Nothing
is claimed about the candidates; they are synthetic and not measured here.

---

# Run 2026-12-02: `P1` and `P2` on the Authors' Cell Classification

Pre-registration `9eca0ee`, addenda `343ac54`/`bcd6a85`, leakage guard `T6` `3488327`.
Script `054290f`, run **after** all of the above were committed.
Report: `results/notch_p1p2_20261202-223458.json`. Genome build **mm10**, read from the h5 files'
own `genome` column and verified with an assertion, not assumed.

## 1. Aggregation Worked, and It Cost Almost Nothing

T5's obstacle — four samples without a single shared peak interval — was resolved by aggregating
onto the project's 1,000 bp consensus windows. Fraction of counts landing in a window:

| population | cells | peak counts | in windows | fraction |
|---|---:|---:|---:|---:|
| `SC_DMSO` | 881 | 7,519,024 | 7,323,540 | 97.4% |
| `SC_CompE` | 1,632 | 10,851,733 | 10,511,418 | 96.9% |
| `HC_DMSO` | 238 | 1,492,972 | 1,446,568 | 96.9% |
| `HC_CompE` | 671 | 4,062,162 | 3,930,516 | 96.8% |
| `tDC_CompE` | 139 | 889,796 | 865,377 | 97.3% |

That `97%` of counts fall within windows from a **different** dataset is an observation in itself:
GSE150010's consensus windows cover nearly all accessibility that 10x ARC
calls in P0 cochlea. The expected loss from peak-anchoring (`T5`) therefore concerns where
the signal is *measured*, not how much of it is lost.

Every barcode in the annotation was found in the right h5 file (assertion in the script, not a
spot check). The suffix mapping in `T1` was independently confirmed: `orig.ident` is
one-to-one with the suffix. The `replicate` column in the h5ad is **not** a replicate number
but a running index (1–1217) and is not used.

## 2. `P1` — **PASS**. The Oracle Transfers, and Memorization Is Negligible

Mode `max` (each peak assigned to the window it overlaps most), validation chromosomes
`chr13`/`chr9`, `n = 7,882` windows:

| arm | ρ vs measured `log2(SC_DMSO/HC_DMSO)` | paired margin over main signal |
|---|---:|---|
| **main signal** `log2(P1SC/P1HC)` | **+0.3462** [+0.3263; +0.3659] | — |
| naive mean activity | −0.1082 | +0.2382 [+0.2074; +0.2703] |
| wrong contrast (`P21cSC/P21uSC`) | −0.1393 | +0.2073 [+0.1820; +0.2352] |
| GC content | −0.1489 | +0.1973 [+0.1725; +0.2211] |
| permuted labels | −0.0080 | — |

All four control arms are beaten by **paired** bootstrap, whose CIs exclude zero in all
cases. The criterion is met verbatim.

**The number `T6` existed to obtain:**

| stratum | n | ρ |
|---|---:|---:|
| `val` (`chr13`/`chr9`, criterion-bearing) | 7,882 | +0.3462 |
| `train` (diagnostic, oracle's training windows) | 64,267 | +0.3559 |

The difference is `0.0097`. Memorization thus inflates the number by less than one hundredth, and
the leak `T6` closed was present in the setup but not in the outcome. It was worth measuring:
without the guard, `+0.3559` would have been reported without anyone knowing how much of it
was memory. The guard cost nothing and made the number interpretable.

The assignment rule does not drive the outcome. Mode `alla` (each peak assigned to all windows it
overlaps) yields `ρ_val = +0.2982` [+0.2775; +0.3172] and beats the same four controls. Lower,
as expected from double-counting, but the same conclusion.

**What `P1` means.** The oracle was trained on bulk ATAC from one lab (Segil, GSE150010, P1/P21)
and transfers to 10x multiome scATAC from another lab, in P0 explants, with `ρ ≈ 0.35` on
chromosomes it was not trained on. Compare the earlier external validation against GSE157398
(`ρ = 0.459`) — which, however, was computed across all chromosomes, including training chromosomes,
and thus carries the exact memorization measured here at `0.0097`. The two numbers are now
comparable in a way they were not before.

`chr6`/`chr18` are untouched. The test-set budget remains at two uses.

## 3. `P2` — **FAIL**. And the Criterion Measured the Wrong Thing

Pre-registered outcome, both assignment modes:

| mode | class 2 windows | median `log2(tDC_CompE/SC_DMSO)` | GC-matched control | difference |
|---|---:|---:|---:|---:|
| `max` | 2,607 | **−0.5815** | −0.2052 | −0.3763 [−0.4453; −0.2638] |
| `alla` | 3,045 | −0.5175 | −0.2155 | −0.3020 [−0.3768; −0.2312] |

Wilcoxon `p = 5.2 × 10⁻⁹¹` (`max`). The class 2 cores are thus not merely unchanged in the
converting cell — they are **less** accessible there than in untreated supporting cells, and
more so than GC-matched controls. `P2` fails.

The pre-registration stated in advance that a failure would be *"a heavy negative verdict on
the design strategy"*. **That interpretation does not hold, and is retracted.** The reason lies in
the fourth condition of the class 2 definition.

### Diagnosis (post hoc, `scripts/notch_p2_diagnos.py`, commit `4c861c0`, results `results/notch_p2_diagnos_20261202-223902.json`)

Three explanations were tested before the outcome was allowed to mean anything (project rule 12).

**A. Sampling artifact? No.** The `tDC` arm is `8.4×` thinner than the `SC` arm and class 2 windows
are high-signal windows, so a sum-based coverage requirement could produce apparent depletion in the thin
arm. Controls were therefore re-matched on `SC_DMSO` signal instead of GC — exact
same baseline, `median 0.7702` in both groups. The difference became `−0.3760`
[−0.4472; −0.2685], i.e., unchanged from `−0.3763`. The correlation between `SC` signal and
log-ratio in the pool is `−0.0540`. The artifact exists, but is two orders of magnitude too small to
explain the finding.

**B. Was class 2 already open? Yes.** Median normalized `SC_DMSO` signal in class 2 windows
is `0.7702` versus `0.5028` in the pool. `67.9%` of class 2 windows lie above the pool median
and `36.2%` above its upper quartile. The criterion's failure scenario — *"the class 2 elements remain closed"* — assumed a
closed starting point. The explants are P0, and class 2 is open by definition at that stage. The criterion
thus asked for an increase from an already high level, without any biological argument stating
why that increase should occur.

**C. What class 2 is.** Condition 4 of the definition
(`docs/klass2_genomtackande_prereg.md`, commit `ef05308`) is **SC selectivity**:
`log2((P1SC + golv)/(P1HC + golv)) ≥ 0.585`. The set is constructed as
supporting-cell elements that are closed in hair cells. And it behaves that way here too:

| comparison | n | median `log2` in class 2 | pool | difference |
|---|---:|---:|---:|---:|
| `SC_DMSO` / `HC_DMSO` | 2,625 | **+1.5856** | +0.0895 | +1.4962 |
| `SC_CompE` / `HC_CompE` | 2,779 | +1.1032 | +0.0184 | +1.0848 |
| `SC_DMSO` / `tDC_CompE` | 2,607 | +0.5815 | +0.1309 | +0.4506 |
| `tDC_CompE` / `HC_DMSO` | 724 | +0.7943 | −0.0385 | +0.8328 |

All `p < 10⁻⁴³`. `P2` therefore asked SC-identity elements to **open more** in cells that are
leaving SC identity. That is the wrong direction, and it was the wrong direction already when the criterion
was written — rule 13's error type, this time inherited from the region set's own definition
rather than from a threshold.

## 4. What the Run Actually Showed

Two findings, neither of them what `P2` asked about.

**The class 2 definition replicates in independent data.** It was built on bulk ATAC from one lab
at P1 with a declared deviation from the paper's definition. Here it holds in a
different lab's 10x multiome at P0: `+1.5856` versus the pool's `+0.0895` in the `SC/HC` contrast. That
was not guaranteed, and it is the first time the set has been tested against data it was not derived from.

**The converting cell lies between supporting cell and hair cell on the class 2 axis.**
`SC → tDC` is `+0.58` and `tDC → HC` is `+0.79`, both specific relative to pool. `rDC` has thus
shut down part of its class 2 program but not all of it. That is what a
transdifferentiating cell should look like, measured on the exact elements the design concerns.

**And the limitation that follows:** at P0, class 2 is open in supporting cells (`0.77` vs
pool's `0.50`), yet they still do not convert without Notch inhibition — `rDC` is `0.44%` of
DMSO cells versus `5.69%` in CompE. **Open class 2 is therefore not sufficient for
conversion.** This does not contradict AP3, which aims to open class 2 in *mature*
supporting cells where they are closed, but it says that an enhancer that solely reopens class 2
cannot be expected to suffice. A Notch-releasing step was needed here, in cells where the elements
were already open.

## 5. What Must Not Be Claimed, and Is Not Claimed

- Nothing about **adult** supporting cells. The explants are P0, and `P1`'s `ρ = 0.3462` applies to
  P0 explants against an oracle trained on P1/P21.
- Nothing about the 30 candidates working. They are synthetic and not measured here.
- `orakel_300` remains **NO-GO**. Nothing in this run touches that question.
- `N2` remains **FAIL**, and `P2` remains **FAIL**. No threshold has been changed.
  What has been retracted is `P2`'s pre-registered *interpretation*, not its outcome.
