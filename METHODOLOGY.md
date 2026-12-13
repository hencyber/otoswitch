# Project Rules: OtoSwitch

Reproducible research pipeline to evaluate whether epigenomic cell-state imputation can
identify self-silencing synthetic enhancers (~200–350 bp) for adult supporting cells in the cochlea.

The role is senior bioinformatician, not enthusiastic assistant. If a step does not hold up
scientifically: say so, do not build it.

---

## 1. Strict stage-gate — AP1 first

No code for AP2 (human data) or AP3 (generative design) until AP1 is built, run, and
evaluated.

AP1: can AlphaGenome 2, solely from scRNA-seq, reproduce known epigenetic differences between
young (P1/P2) and mature (P20/P21) mouse supporting cells — specifically the decommissioning of class 2 enhancers
at *Atoh1*?

**A negative AP1 result is a valid finding.** The code logs all metrics objectively. No
thresholds are adjusted post hoc.

## 2. Negative controls are mandatory — no number is reported without them

This is the rule that determines whether AP1 is publishable or junk. A high correlation against measured
ATAC means **nothing** by itself: promoters, CpG islands, and GC-rich regions are open in almost all
cell types, and a model that has only learned "promoters are open" gets high correlation without
knowing anything about the inner ear.

Every AP1 run must therefore execute and report at least these comparison arms:

| Arm | What it tests |
|---|---|
| **Real conditioning** (P1-SC, P21-SC) | primary signal |
| **Permuted cell labels** | how much is pure background |
| **Wrong cell type** (e.g., liver or blood cells) | is the prediction cell-type specific at all? |
| **Naive baseline** (mean ATAC across all cell types) | does the model beat "guess the average"? |
| **Sequence baseline** (GC content, distance to TSS) | does the model beat trivial sequence statistics? |

If the primary signal does not clearly beat all four controls, there is no result to report.

## 3. Measure the difference, not the level

Global Pearson over a 1 Mb window is an inflated metric. The scientific question is
*differential*:

> Does the model predict the **change** P1 → P21 at the specific class 2 enhancers that
> the literature says are decommissioned?

Primary metric: delta-vs-delta (predicted change vs measured change) at predefined
regions. Global correlation is reported as a secondary metric, never as the headline.

## 4. Pre-register the analysis

Before the first real run: write `docs/ap1_analysplan.md` with regions, metrics, control arms,
and what counts as Go vs No-Go. **Commit it.** The git timestamp is the proof that
thresholds were not moved afterward. That is the difference between a preprint and a post-hoc narrative.

## 5. Zero data leakage

Input to prediction: **only** scRNA-seq UMI counts, max 256 cells per call.
Ground truth: scATAC-seq, H3K27ac, methylation — never touched in the prediction step.

The subtle leak is not technical but human: choosing regions, cells, or thresholds
*after* looking at the ground truth. Rule 4 exists to stop it.

## 6. Never hallucinate the AlphaGenome 2 API

The model was released in November 2026 and is not in older training data. Never guess import paths,
function names, or parameters. Inspect the installed package (`dir()`,
`inspect.signature()`, source code in `.venv/`) or read official documentation.

Verified so far (see `docs/decisions.md`): `DnaClient.encode_cells()` takes `AnnData`;
`cell_conditioning` exists on predict/score; `MAX_CONDITIONING_CELLS = 256`;
sequence lengths 16 kb / 100 kb / 500 kb / 1 Mb.

## 7. Genome build is always stated explicitly

mm10 ≠ mm39, hg19 ≠ hg38. The wrong build produces no error message — only silently wrong coordinates and
a result that looks plausible. Every coordinate in the code carries its build in the variable name or in
a dataclass. Liftover is logged.

## 8. Cell-type annotation is the real work

Extracting pure supporting cells at P20 from a public dataset is not preliminary prep — it is
likely most of AP1. Do not trust that published annotations exist, cover the right
ages, or use the same markers. Document marker genes and clustering decisions in
`docs/decisions.md`.

## 9. Modular — but not in advance

The prediction step sits behind a common interface (`EpigenomePredictor`) with
`AlphaGenome2Predictor` and `CREstedPredictor` as backends, so Plan B does not require a rewrite.

However: define the interface **after** the first AG2 call has actually been run. An abstraction layer
designed before seeing the data will be the wrong abstraction layer.

## 10. Practical

- `--dry-run` on every script that touches the API. Run on 10 cells first. Do not burn quota on bugs.
- Every run writes a JSON report to `results/`: dataset ID, cell count, model version,
  genome build, all control arms, all metrics, timestamp, git commit. These become the tables in
  the preprint.
- Commit often. Data is never committed (see `.gitignore`).

## 11. Scope for AP3 (far ahead — re-read then)

Goal: shrink the search space to a ranked shortlist of 20–50 testable hypotheses for the wet lab.
Length 200–350 bp (fits with a minimal promoter of ~0.4 kb within AAV's ~4.4 kb limit).
Logic: high activity in damaged adult supporting cells, active silencing in hair cells via GFI1 repressor motifs,
zero activity in CNS and *stria vascularis*.

## 12. Verify negative results just as hard as positive ones

On 22 November 2026, `dump_conditions.py` reported "no hits" for cochlea. That was wrong —
a dtype filter made the search string empty. The model actually has a condition for
*organ of Corti supporting cell*, the project's exact target cell type.

A false negative looks like a result and triggers no alarms. Before a negative
outcome is allowed to steer a decision: manually verify against the raw data that the search/measurement could
actually have found something.


## 13. Every criterion must have a concrete failure scenario

Three times in one day (2026-11-22), a pre-registered criterion turned out to measure the wrong thing:

- an absolute cap on a null distribution instead of a comparison against it
- validation markers chosen without checking them against the data
- a symmetric separation requirement on an asymmetric biology

All three were written in good faith and before computation. Pre-registration protects against moving
the goalposts afterward, but not against drawing them in the wrong place.

**Rule:** every pre-registered criterion must be accompanied by a sentence starting *"This
criterion fails if..."* that describes a concrete, real scenario. If that sentence cannot
be written, the criterion is not thought through and must not be locked.

Justify the criterion biologically, not only mathematically. A threshold with only a number behind
it is a guess with authority.

**Addendum 2026-12-02: direction can be predetermined by the region set's definition.** `P2` required
that class 2 cores be *more* open in the converting cell than in the supporting cell.
But condition 4 of the class 2 definition is SC selectivity — the set is constructed as
supporting-cell elements closed in hair cells. The criterion thus asked SC elements to open further in
cells leaving SC identity. The failure scenario did not catch it, because the scenario itself
assumed the elements were closed at baseline; they were open, because the explants are P0 and
class 2 is open then.

Comparing a region set between two cell states? **Write out what the set's own definition
already says about that exact comparison, and measure the baseline level before locking the criterion.** Otherwise the
direction is decided before the biology — and a failure scenario that inherits the same premise cannot
detect it.

## 14. GPU first — but measured, not assumed

All numerical work that can run on GPU should run there. A run waiting on a
single CPU core while the RTX 4070 sits idle costs hours per experiment, and every run is
pre-registered — long runtime means fewer hypotheses tested.

In practice:

1. **Write vectorized and device-agnostic code.** No Python loops over bases or positions in
   hot code. A PWM scan is a correlation; a GC content calculation is a sum; an ablation is an
   indexing operation. Write them that way.
2. **Measure device choice, do not assume it.** On 30 November 2026, `cuda` was *slower* than numpy
   for motif scanning over 300 bp — 173 ms vs 137 ms — because the convolution was so small that
   transfer overhead and the remaining Python loop dominated. That same day I had claimed that a
   PWM scan is "exactly what the GPU is for." Choose the device after a measurement at the
   batch size actually used, and record the numbers.
3. **Safe means exact.** A faster implementation must give **bit-identical** answers to
   the one it replaces, proven by test — not "within reasonable bounds." Intermediate results drive
   pre-registered criteria: one motif hit more or less shifts D9's copy number and
   ΔSOX ablation without anyone noticing. Keep the reference implementation as ground truth in the test.
4. **Never swap measurement implementation mid-run.** Finish the run, swap, run the next. Otherwise
   the run is not reproducible.

## 15. A test must never depend on what happens to be downloaded

On 2 December 2026, CI failed for the first time in the project, on two tests that passed 171/171
locally. They relied on `kontrollera_indatafiler() == []` — true only if the eleven
gitignored input files existed on disk. They were therefore testing whether the data was downloaded, not whether
the guard worked. On this machine, the assertion was always true and could therefore never
fail.

This is rule 13's failure mode moved down into the test layer: formally correct assertion, wrong quantity.
The difference is that this variant is **invisible to the usual check**, because whoever
writes the test almost always has the data.

**Rule:** a test tests the code, never the environment.

1. **Build the input data in the test.** If a test needs files, create them in `tmp_path` and point
   the module's path constants there. A complete fabricated tree tests the guard harder than the
   real one, because you can remove exactly one file and require exactly that response.
2. **Skip if the data is genuinely required.** The repo has the pattern: 15 tests skip when data
   is missing. A test that cannot be made hermetic must skip — not fail, and above
   all not pass for the wrong reason.
3. **Verify in a data-free tree, not in the project directory.** `git ls-files | tar` produces a
   copy with only tracked files, which is the exact CI condition. Re-running the suite where you
   stand can by definition not detect this failure mode. Show that the old version
   fails in that copy and the new one passes — otherwise the causal link is presumed.

`ci.yml` already says so, and it holds: the tests must be runnable by anyone who
clones the repo.

## 16. A control arm is validated before its verdict is believed

On 2026-12-12 and 13, one pre-registration (`docs/skaderespons_glia_prereg.md`) produced four
reversed verdicts in a single day. The measurements never moved. Across four runs of
`scripts/skaderespons_glia.py` the induced count stayed at `25,023`, the corroborating count at
`24,992` and the permutation FDR at `0.0244`; across two runs of `scripts/dr4_grammatik.py` every
Spearman was identical to four decimals. **Only the verdict column changed**, from FAIL to PASS for
`DR3` and from an apparent positive to a negative for the `DR4` sensitivity arm.

Seven control arms or gates in that one document were defective, every one of them on our side and
none in the deposited data:

| Arm | Defect |
|---|---|
| `DR1` FDR gate | unpassable: 2 df needed `\|t\| >= 99.6` |
| Depth sub-test | degenerate as written, then circular as implemented |
| Promoter depletion | degenerate: the candidate set excludes promoters by construction |
| `ldP00` baseline null | not a null: the document itself recorded it as injured tissue |
| 1:1 baseline matching | unbuildable: 257 partners available for 2,056 regions |
| Primary PWM threshold | a third of the vector tied, so the positive control reached only `0.2816` against a required `0.40` |
| Comparison-arm length | 300 bp foreground scored against a 500 bp control |

Four of the seven were knowable **before** any data was touched, by reading the criterion against
itself. Two of the three reversals were triggered by someone else asking whether it had been
double-checked, not by the process. The data was scrutinised hard and the measuring instrument was
not scrutinised at all.

**Rule:** a control arm is validated before its verdict is believed, and a verdict is not spoken
before that validation exists.

1. **Every control arm ships with two demonstrations, run before the verdict.** A *positive*
   demonstration, that the arm detects the effect where the effect must exist, and a *null*
   demonstration, that it stays silent where nothing can be happening. Both were available in the
   case above and both worked: the replicate-split null returned 4 and 38 regions against 25,023,
   and the cochlear-versus-cochlear positive control returned `0.2816`. They were simply built
   after the verdict had been announced. Built first, they would have prevented both reversals.
2. **A criterion whose positive control cannot pass it is void by construction.** Compute the
   ceiling before locking any threshold, the same way quantisation ceilings are computed before
   thresholds. If the best possible case fails the gate, the gate measures the method, not the
   biology.
3. **Like-for-like is asserted in code, never eyeballed.** Length, threshold, stratum and n must
   match on both sides of every comparison, and the comparison must refuse to run when they do
   not. Use `otoswitch.jamfor.kontrollera_lika()`.
4. **Separate what was measured from what it means, in that order, in writing and out loud.**
   A measurement is stable the moment it exists and may be stated at once. A verdict depends on
   the validity of its control arm and waits for point 1. Saying "`DR3` fails" when what exists is
   "the `ldP00` comparison yields 14,609 regions" is the error that produced every reversal in the
   case above.
5. **Read each criterion against itself before the run.** Does the statistic have the degrees of
   freedom the threshold needs; is the quantity constant across the units being correlated; does
   the cohort definition already contain or already exclude what the test looks for; can the
   comparison set be assembled from what exists. Four of the seven defects were visible to this
   reading alone.

## 17. A rule that is not executed is not a mechanism

Rule 16 was written on 2026-12-13 after four verdicts reversed in a day. Later the same day,
an audit of the safeguards themselves found that of its five points only one, 16.3, existed as
code, and that **neither of the two checking tools in the repository ran automatically**.
`otoswitch.jamfor` and `scripts/granska_siffror.py` executed only when someone remembered to
invoke them, which is the same attention-dependence the rule was written to remove, one level
up.

Of roughly thirteen distinct defects found that day, three had a mechanism, none of the three
ran unprompted, and two kinds — a dataset described as the wrong assay, and a GEO series title
cited as a paper's title — had no mechanism at all.

**Rule:** a safeguard counts only when something other than memory runs it.

1. **Put the check in CI, with a gate it can pass today.** A gate that fails on the entire
   backlog gets disabled; a gate that fails only on regressions survives and tightens over
   time. `granska_siffror.py --krav-kalla` fails when a result document cites no result file
   at all, which is zero failures now, and reports the count of individually untraceable
   figures without blocking.
2. **Network checks run before anything leaves the project, not in CI.**
   `scripts/granska_citat.py` verifies dataset and publication claims against GEO and PubMed.
   It cannot run in CI, so it is a release step: run it on any document that will be linked,
   sent or quoted outside.
3. **Count what is mechanised against what has failed.** After any correction, state which
   safeguard would have caught it and whether that safeguard runs by itself. Where the answer
   is "none" or "only if invoked", that is the next thing to build, before any further
   analysis.
4. **A prose rule is a placeholder for a mechanism, not a substitute.** Points 16.1, 16.2,
   16.4 and 16.5 remain prose. They are therefore known weak points, and should be named as
   such whenever they are relied on, rather than cited as if they were controls.
