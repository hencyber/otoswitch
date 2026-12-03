# Pre-registration: The Maturation Axis P1 → P6 → P21 in Supporting Cells

> *English translation of the original Swedish pre-registration (original timestamped commit preserved in git history). No thresholds, numbers, or criteria were modified.*

**Written:** 2026-11-23. **Committed before the first run.** The git timestamp is the proof (Rule 4).

---

## 1. The Question

The project's premise is that class 2 enhancers at *Atoh1* are open in the neonatal supporting cell and **shut down as the cell matures** — that is the very window OtoSwitch aims to reopen. So far, everything we have measured has lain on the cell-type axis (SC vs. HC at P1). The maturation axis has gone unevaluated because we only had ATAC at P1 and P21.

We now have H3K4me1 for **P1SC, P6SC, P21cSC, and P21uSC** (GSE150010, mm10). Tao et al. (2021) describe decommissioning as two-step: removal of H3K4me1 priming plus H3K27 deacetylation between P1 and P6. H3K4me1 is therefore the right mark, and **the P6 step is the decisive one** — the literature places class 2 closure between P1 and P6, not P1 and P21.

Two questions, in order. If the first fails, the second is meaningless.

- **Part 1 (ground truth):** Do class 2 enhancers shut down their H3K4me1 between P1SC and P6SC/P21cSC, measured against regions that should *not* close?
- **Part 2 (model):** Does our existing SmallCNN — trained on ATAC, never on H3K4me1 and never on P6 — predict that closure on held-out chromosomes?

---

## 2. What I Have Already Seen (Full Disclosure)

I am **not blind** to parts of this, and pre-registration is worthless if I pretend to be.

Seen while determining whether the data are sufficient at all:

| measurement | value |
|---|---|
| H3K4me1 replicate concordance (chr6+chr18, 1 kb bins, Spearman) | P1SC 0.629 · P6SC 0.560 · P21cSC 0.563 · P21uSC 0.407 |
| genome-normalized H3K4me1, log2(P1SC/P6SC) | Eh5 +0.44 · Eh7 +2.48 · Eh1 +4.22 · Eh3 +6.62 |
| genome-normalized H3K4me1, log2(P1SC/P21cSC) | Eh5 +1.93 · Eh7 +3.03 · Eh1 +4.21 · Eh3 +6.62 |
| window mean across the Atoh1 locus (524 kb) | P1SC 0.234 → P6SC 0.090 → P21cSC 0.034 |
| ATOH1 CUT&RUN (E17HC) at the enhancers | Eh1 43.2 · Eh2 33.6 · Eh3 67.4 · Eh4 0.0 · Eh5 0.0 · Eh6 0.0 · Eh7 0.0 |

**Not** seen, and these are what decide the outcome:

- H3K4me1 at the persistent SC-identity regions (the contrast group, see 4.2) — no value computed for any of them, at any stage.
- The distribution over matched background regions.
- Any model prediction on this axis.
- Any figure for P21uSC beyond replicate concordance.

The thresholds below are set based on replicate concordance (a measure of how much precision is attainable) and on biology — not on the contrast group's values, which are uncomputed.

---

## 3. Normalization: The Choice That Decides the Sign

This is the most important methodological question, and I almost got it wrong.

`src/otoswitch/measured.py::population_signal` normalizes each replicate to mean 1 **within the window**. For the cell-type axis that is right: P1SC and P1HC share the locus's activity level, so the window mean is pure depth difference and should be divided out.

For the maturation axis it is devastating. The entire Atoh1 locus is silenced **6.8×** from P1SC to P21cSC (0.234 → 0.034). Per-window normalization divides out that exact drop, and then one measures not "does the element close?" but "does the element close more than its neighbors?". Same data, both normalizations:

| element | per-window, log2(P1SC/P21cSC) | genome-normalized, log2(P1SC/P21cSC) |
|---|---|---|
| Eh5 | **−1.00** (rises 2×) | **+1.93** (drops 3.8×) |
| Eh7 | +0.15 | +3.03 |

**Opposite sign on the project's central claim.** Per-window normalization would have concluded that Eh5 *opens* during maturation.

**Decision:** the maturation axis uses **genome-wide normalization** — each replicate is scaled by its own mean `signalValue` across all peaks in the file, not across the window. Global silencing of the locus is part of the biology (Tao et al.), not a nuisance to divide out.

`population_signal` is **not** changed. It is used by already-reported cell-type results, and changing it afterward would silently shift older numbers. The maturation axis gets its own path, `maturity_signal`, with the normalization mode in the signature and in the report JSON.

Caveat to state in the report: scaling by the mean of `signalValue` corrects for the peak caller's signal scale, not for library depth. It is less wrong for this question, not right in an absolute sense.

---

## 4. Regions (Locked Now)

### 4.1 Target Group — Should Close

Class 2 enhancers at *Atoh1*, mm10, from `data/enhancers.json` (PNAS 2024, Dataset S1+S5):

- `Eh5` chr6:64,910,151–64,911,247
- `Eh7` chr6:64,917,064–64,917,690

Only two elements. That is few, so group-level statistics on them are weak — they are reported individually, and the broad outcome is decided by the Dataset S4D regions (4.3).

### 4.2 Contrast Group — Should NOT Close

Supporting cells remain supporting cells at P21. Regions carrying supporting-cell *identity* should retain their H3K4me1 priming through maturation. TSS ±5 kb for `Sox2`, `Hes5`, `Lfng`, `Prox1`, `Fgfr3` (coordinates from `data/regions.json`, verified against `ncbiRefSeqCurated` with exact `name2` match and strand).

This is the right contrast. **Class 1 is not used as a contrast**, which is a change from what I initially thought: class 1 (`Eh1`–`Eh3`) are hair-cell enhancers that were never SC-active, so their drop says nothing about maturation. Moreover, ATOH1 CUT&RUN shows that `Eh4` — labeled class 1 in our data — **does not bind ATOH1 at all** (0.0 in both replicates, vs. 33–67 at Eh1–Eh3). Class 1 is thus not a homogeneous group in mouse, and three of our six class 1 elements are `Eh4` segments. A contrast group built on that label would have been half composed of elements that do not belong there.

### 4.3 Broad Target Group

Dataset S4D (PNAS 2024, `data/raw/pnas2024/pnas.2418098121.sd04.xlsx`): the early hair-cell genes around which the paper reports that 82.5% of class 2-like peaks lose accessibility between P1 and P6. Regions are taken from the sheet, TSS ±200 kb, restricted to chr6 and chr18 (held-out chromosomes, so Part 2 can be run on the same set).

That figure, 82.5%, will be verified from the sheet before being cited — so far it is secondhand information from the sister project and must not be passed on on faith.

### 4.4 Matched Background

For each target region, 100 background regions are drawn on the same chromosome, matched on (a) same length class ±20%, (b) distance to nearest TSS within the same decile, (c) P1SC-H3K4me1 level within the same decile. Seed is `RANDOM_SEED = 20261122`. Matching on P1SC level is necessary: without it, strong elements are compared against weak ones, and a strong element has more to lose.

---

## 5. Metrics

**Primary metric Part 1:** per region, genome-normalized $\Delta = \log_2(\text{P1SC} / \text{P6SC})$ and $\log_2(\text{P1SC} / \text{P21cSC})$, pseudocount 0.01. Reported as the difference between target group and contrast group, and as the target region's percentile in its own matched background distribution.

**Primary metric Part 2:** Spearman ρ between the model's predicted $\log_2(\text{P1SC}/\text{P21cSC})$ and measured, across the Dataset S4D regions on chr6/chr18. Delta-vs-delta, never level (Rule 3).

**Secondary:** P21uSC separately (damaged/untreated cochleae differ, and replicate concordance there is only 0.407 — weakest in the entire dataset).

Control arms, all five mandatory (Rule 2):

| arm | what it tests |
|---|---|
| main signal | P1SC → P6SC/P21cSC |
| permuted stage labels | how much is pure background |
| orthogonal contrast P21cSC vs P21uSC | **cochlea vs. utricle at the same age** — does the model capture "maturation" or merely "difference"? |
| naive baseline: mean H3K4me1 across all stages | do we beat "guess the average"? |
| sequence baseline: GC content and distance to TSS | do we beat trivial sequence statistics? |

---

## 6. Criteria, Each with Its Failure Scenario (Rule 13)

The reproducibility ceiling is measured, not assumed: H3K4me1 replicates correlate at 0.56–0.63 at the stages we need. A requirement for delta-vs-delta near 0.5 would have demanded more precision than the ground truth itself possesses.

### K1 — class 2 closes, contrast group does not

Both `Eh5` and `Eh7` must have $\log_2(\text{P1SC}/\text{P21cSC}) > 0$, and the median of the contrast group (4.2) must be **at least 1.0 log2 unit lower** than the mean of Eh5/Eh7.

*This criterion fails if* supporting-cell identity regions (Sox2, Hes5, Lfng, Prox1, Fgfr3) lose H3K4me1 just as much as class 2 enhancers. Then we are measuring general postnatal chromatin condensation across the whole cell — not targeted shut-off of a regeneration program — and there is no specific window to reopen. That is a completely plausible outcome: H3K4me1 drops globally across the locus, and if it drops equally everywhere the entire premise is wrong.

### K2 — the effect is larger than matched background

Eh5 and Eh7 must both lie above the **95th percentile** of their own matched background distribution (4.4), and the median of Dataset S4D regions must lie above the 75th percentile of theirs.

*This criterion fails if* a random region with the same length, same TSS distance, and same P1SC level shuts down just as much. Then closure is not a property of class 2 enhancers but of postnatal chromatin with that profile, and Eh5/Eh7 are just two regions among thousands like them.

### K3 — the P6 step carries the effect

At least one of Eh5/Eh7 must reach **half** of its total P1→P21c drop already by P6SC.

*This criterion fails if* the drop occurs evenly or late. The literature (PNAS 2024, Dataset S4D) places class 2 closure between P1 and P6. If it occurs instead between P6 and P21, we are describing a different process than the paper describes, and the P6 step — the entire reason for fetching these data — adds nothing. Noted in advance: Eh5 and Eh7 already behave differently in what I have seen (Eh7 drops early, Eh5 late), so "at least one of two" is set deliberately, not as a back door.

### K4 — the model beats all four controls

Spearman ρ for the main signal must be **≥ 0.25** across Dataset S4D regions on chr6/chr18, with 95% CI (1,000 bootstraps) **non-overlapping** with any of the four control arms' CIs.

*This criterion fails if* the naive baseline enters the CI. That has happened before in this project: the margin over naive was only +0.073 on the cell-type axis. A model that has only learned "strong peaks stay strong" gets high correlation on an axis where nearly everything drops, without knowing anything about maturation.

### K5 — the orthogonal contrast must be weak

ρ for P21cSC vs P21uSC must be **less than half** of the main signal's ρ.

*This criterion fails if* the model predicts the difference between two mature stages just as well as the maturation transition. Then it has learned a generic "these regions differ" signal, not a maturation direction, and the sign of our prediction is uninterpretable.

### Go / No-Go

- **Go:** K1, K2, and K3 pass (ground truth holds) **and** K4 and K5 pass (model captures it).
- **Partial:** K1–K3 pass but K4 or K5 fails → closure is real but our model does not see it. Reported as a negative result **about the model**, not about the biology.
- **No-Go:** K1 or K2 fails → the ground truth does not support the premise at these regions. Part 2 is **not** run. A negative AP1 result is a valid finding (Rule 1).

No thresholds are adjusted after the run. If a criterion fails, it is reported as failed.

---

## 7. Data Leakage

Input to the model: DNA sequence only. Ground truth (H3K4me1, P6SC, P21cSC, P21uSC) is never touched in the prediction step. The model was trained on ATAC at P1SC/P1HC/P21cSC/P21uSC with chr6 and chr18 strictly held out — it has never seen H3K4me1, never seen P6, and never seen these chromosomes.

Remaining leakage risk: the model *was* trained on P21cSC/P21uSC **ATAC**. The maturation axis in H3K4me1 is a different mark, but not an independent observation of the same cells. That must be stated in the report, and ρ for Part 2 must not be described as zero-shot.

---

## 8. What Is Reported

A JSON to `results/` with: dataset ID and sha256 per file, normalization mode, genome build (mm10), all regions with coordinates, all five control arms, all five criteria with outcomes, replicate concordance per stage, timestamp, git commit. Plus `docs/mognadsaxel_resultat.md` with the outcome against this pre-registration — including any failing criteria.
