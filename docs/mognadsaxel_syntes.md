# Synthesis: The Maturation Axis

**Written:** 2026-11-23, after both Part 1 and the genome-wide Class 2 analysis returned NO-GO.
**Revised 2026-11-24** twice: first after the replication attempt in GSE224563 failed,
then after the multiome gate failed. Revisions are marked in the text; nothing has been silently
rewritten, and the original wordings remain in the git history.

Summarizes what has been measured, what has been refuted, and where the boundary lies.

All numbers are taken from the `results/` files, not from memory. The source is cited alongside each table.

> **Revision 1 in one sentence:** the finding that Class 2-like peaks lose *less* H3K4me1 than
> matched background (−0.262) **did not replicate** in another lab's data (−0.041 on the
> preregistered primary metric). It therefore stands as an observation in GSE150010, not as a
> property of Class 2-like peaks — and the two-step hypothesis in Section 5 is **retracted**.
>
> **Revision 2 in one sentence:** all three routes to an accessibility measurement at mature
> ages have now been tested and closed. The conclusion is not "we have not found the data" but
> **"we have searched systematically and it does not exist"** — see Sections 4 and 7.

---

## 1. Why the Maturation Axis Is the Project's Core Question

OtoSwitch rests on one premise: Class 2 enhancers at *Atoh1* are open in the neonatal
supporting cell and **close as the cell matures**. That is the window a synthetic enhancer would
reopen. Without that decommissioning, there is nothing to design against.

Until yesterday, everything the project had measured was the cell-type axis — supporting cell versus hair cell at P1. The maturation axis
P1 → P21 was completely unevaluated. It has now been measured, twice, and the answer is not what we hoped.

---

## 2. What Is Established

### 2.1 The Class 1/2 Split Has Physical Support in Mouse

This is the strongest new finding. The class label in `data/enhancers.json` was **transferred from
zebrafish** — this was stated explicitly as a caveat in the file. ATOH1 CUT&RUN in E17 hair cells
(GSM4519392/93, both replicates, highest overlapping `signalValue`):

| element | class | rep 1 | rep 2 |
|---|---|---|---|
| Eh1 | 1 | 35.7 | 50.6 |
| Eh2 | 1 | 25.2 | 42.0 |
| Eh3 | 1 | 57.6 | 77.3 |
| Eh4 (3 parts) | 1 | **0.0** | **0.0** |
| Eh5 | 2 | 0.0 | 0.0 |
| Eh6 | – | 0.0 | 0.0 |
| Eh7 | 2 | 0.0 | 0.0 |

Class 1 Eh1–Eh3 are ATOH1-bound; Class 2 Eh5/Eh7 are not. The split is no longer a
cross-species transfer.

**Added in Revision 2: H3K27ac at P1 yields the same split, independent of ATOH1 binding.**
Independent measurement from GSE150010, genome-normalized, both replicates:

| element | class | log2(P1SC/P1HC) H3K27ac |
|---|---|---|
| Eh5 | 2 | **+3.55** |
| Eh7 | 2 | **+4.14** |
| Eh1 | 1 | **−4.09** |
| Eh3 | 1 | **−8.84** |

Class 2 is strongly supporting-cell-specific in active enhancer marking, Class 1 strongly
hair-cell-specific — a span of over 12 log2 units. **Two independent marks yield the same
split**, and this is now the project's best-supported biological finding.

*Source: own measurement, verified against primary data. The sister project reports the same signs and pattern
but magnitudes ~2 log2 units higher, likely due to a different normalization; the numbers above are ours.*

**And a correction:** `Eh4` is labeled Class 1 but does not bind ATOH1. Class 1 is not homogeneous in mouse,
and three of our six Class 1 elements are Eh4 segments.

*Source: own measurement, `docs/decisions.md` 2026-11-23.*

### 2.2 Decommissioning Is Real, but Broad

| measurement | value | source |
|---|---|---|
| H3K4me1 log2(P1SC/P6SC), Eh7 | **+2.424** | `maturity_part1_...230312.json` |
| H3K4me1 log2(P1SC/P21cSC), Eh7 | +3.168 | same |
| fraction of Eh7's decline complete by P6 | **91.5%** | same |
| whole Atoh1 locus window mean P1SC → P6SC → P21cSC | 0.234 → 0.090 → **0.034** | same |
| fraction of all P1SC peaks near S4D genes with log2(P1/P6) > 0.5 | **64.3%** (n = 2,593) | same |

Permutation of stage labels (n = 20) gave a mean of −0.659, range [−3.03, +2.14] against observed
+2.531 — **the decline is not noise.**

But it is broad. 64% of all P1SC peaks around these genes drop. Eh7 is not unique; it follows
a genome-wide shift.

### 2.3 A Genome-Wide Class 2 Set Can Be Built, and It Is Validated

4,567 peaks, defined from P1SC-versus-P1HC ATAC and proximity to Dataset S4D genes.
Three independent gates:

| validation | measured | paper's reference |
|---|---|---|
| Eh5, Eh7 included | both | the canonical Class 2 enhancers |
| Eh1, Eh3 excluded | both | Class 1 is not SC-selective in ATAC |
| **SOX2 motif** | **35.3%** vs background 26.3%, p = 0.0010 | 42.98% (Sox2 consensus, Dataset S5B) |

*Source: `klass2_genomtackande_20261123-232520.json`.*

The set captures the same trans-code as the paper's.

**Revision 2026-11-24:** the validation holds, and it has now been strengthened by a fourth independent
test. In GSE224563 the same set is H3K4me1-enriched in P1SC versus P1HC with a median of **+0.669** — a
different lab, a different protocol, a different mark from the one in which the set was defined. The set's
**cell-type selectivity** is thus unusually well supported.

However, the phrasing *"that is what makes the next point a result"* was too strong. That a
set is the right set on the cell-type axis does not make it a valid predictor on the maturation axis.
That exact distinction decided the replication. See Section 3.1.

---

## 3. What Is Refuted

### 3.1 Decommissioning at Class 2 Is Not Specific

| comparison | Class 2 | control | outcome |
|---|---|---|---|
| Eh5 vs caliper-matched background | +1.894 | median +1.015 | **71.5th percentile** (requirement > 95) |
| Eh7 vs caliper-matched background | +3.168 | median +0.923 | **90.5th percentile** (requirement > 95) |
| 4,567 Class 2-like peaks, log2(P1SC/P6SC) | **+0.443** | matched background **+0.705** | **−0.262, wrong direction** |

*Sources: `maturity_part1_regel12_...230542.json`, `klass2_genomtackande_...232520.json`.*

With n = 2 the outcome was weak. With n = 4,567 it is unambiguous: Class 2-like peaks lose
**less** H3K4me1 between P1 and P6 than matched peaks that are open in both cell types. By P21c
the difference vanishes entirely (−0.060, p = 0.979).

**Revision 2026-11-24 — this did not replicate.** Tested in GSE224563 (different lab, different
protocol) with the direction predicted in advance, preregistration `a982bb0`:

| metric | GSE150010 (ours) | GSE224563 | p |
|---|---|---|---|
| log2(P1SC / P6 resp. P8 SC) — **primary** | **−0.248** | **−0.048** | **0.0030** |
| log2(P1SC / P21 SC) — secondary | −0.041 | −0.253 | 0.0010 |

*Recomputed 2026-11-24 after code review (`docs/granskning_20261124.md`). Thresholds are
unchanged; two bugs in the implementation were fixed.*

*Source: `replikering_h3k4me1_20261124-002627.json`,
`docs/replikering_h3k4me1_resultat.md`.*

**Revised 2026-11-24:** with the corrected code, **R1 passes** (the direction replicates, p = 0.0030),
while R2 fails — the effect is 2.7× below the preregistered window. The outcome is therefore
*partially replicated*, not *unreplicated*: **the direction holds in two datasets, the magnitude only in
one.** The age pattern is still inverted between datasets (strong at P6 and weak at P21c in
ours, weak at P8 and strong at P21 in theirs), so it is not the same phenomenon shifted in time.

That the P21 figure (−0.291) lies close to our original (−0.262) is **not a replication**: P8 was
preregistered as the primary metric, and with four age comparisons across two datasets, a chance
resemblance in magnitude is not a finding.

The "unambiguous" in "with n = 4,567 it is unambiguous" thus applied to statistical certainty within one
dataset, not to the generality of the finding. **Large n protects against chance, not against dataset-specific
artifact.** The most likely explanation is now peak calling, depth, or sorting in GSE150010 — the same
weakness `sjalvgranskning.md` already lists: the ground truth consists of others' peak calls without IDR.

### Yet the Section Heading Still Stands, and It Is Important to See Why

What fell is the claim that Class 2-like peaks lose **less** than background, with magnitude
−0.262. What did **not** fall is the heading: *decommissioning at Class 2 is not specific.*

| dataset | Class 2 vs matched background | interpretation |
|---|---|---|
| GSE150010 | −0.262 (loses less) | no faster decommissioning |
| GSE224563 | −0.041 (effectively no difference) | no faster decommissioning |

**Both datasets say the same thing about the premise's prediction.** The premise predicts that Class
2 enhancers close *faster* than their surroundings during maturation. Neither GSE150010 nor
GSE224563 shows that — one points weakly in the opposite direction, the other shows nothing.

That is the only thing consistent across both datasets, and it is why Section 3.1 still stands
while Section 5 is retracted. The negative outcome regarding the premise holds; the positive
interpretation of *why* does not.

### 3.2 The Contrast Group Did Not Hold

The assumption that supporting-cell identity regions remain open through maturation is not met:

| gene | log2(P1SC/P21cSC) |
|---|---|
| Lfng | **−0.222** (holds) |
| Sox2 | +0.553 |
| Fgfr3 | +1.086 |
| Hes5 | +1.410 |
| Prox1 | **+3.607** |

Four of five lose priming, `Prox1` more than Eh7. K1 passed only because the criterion was set on
the *median*; on the max it would have failed.

This is the same biology the clustering showed: accessibility and priming at supporting-cell genes
do not separate what one hopes at these ages. **Three independent analyses now point to the same conclusion.**

---

## 4. The Boundary: The Data Do Not Exist

This governs everything above and is the single most important conclusion.

**GSE150010 completely lacks P6 SC ATAC-seq.** All 81 samples inspected, plus the three subseries
(GSE150000 = 48, GSE150001 = 7, GSE150002 = 26; the sum matches, coverage is complete). P6SC
exists only as `H3K4me1_CutnRun` and `H3K4me3_CutnRun`.

The paper's methods and Fig. 6 legend nevertheless state "accessible in P1 SCs versus P1 HCs and P6 SCs".
**The paper's 82.5% measurement can therefore not be reproduced by anyone from the public material.**
SRA does not help — the sample does not exist.

Furthermore: only `.narrowPeak` files are deposited, no BAM or bigWig. DiffBind cannot be re-run.

| mark | P1SC | P1HC | P6SC | P21cSC | P21uSC |
|---|---|---|---|---|---|
| ATAC | ✓ | ✓ | **–** | ✓ | ✓ |
| H3K4me1 | ✓ | ✓ | ✓ | ✓ | ✓ |
| H3K27ac | ✓ | ✓ | **–** | **–** | **–** |
| H3K27me3 | ✓ | ✓ | – | – | – |

~~The maturation axis can therefore only be measured in **H3K4me1**.~~ And H3K4me1 is priming, not activity.

> **Corrected 2026-11-24** (`docs/granskning_flotoswitch_v050.md` Section 3). The claim was wrong,
> and it is contradicted by our own inventory in `docs/externa_data_mognadsaxeln.md`, which notes
> WGBS at P6. The accurate table is:
>
> | mark at P6 | exists | measured by us |
> |---|---|---|
> | H3K4me1 | yes | yes |
> | **DNA methylation (WGBS)** | **yes** | **no** |
> | **H3K27me3** (P8, P21) | **yes** | **no** |
> | ATAC | no | – |
> | H3K27ac | no | – |
>
> What does not exist at P6 is **accessibility and acetylation**. I overgeneralized that
> to "only H3K4me1". Methylation is moreover the mark Nguyen et al. identify as
> the mechanism.
>
> **The methylation axis has now been tested** (`docs/dmr_anrikning_resultat.md`), and in the strongest
> way possible: against the authors' **own** DMR calls, i.e., an external region set
> independent of our methods. Class 2-like peaks are **depleted** in de novo SC-specific DMRs
> — **0.48×** vs matched background, p = 0.999. E1 fails. The premise's mechanism hypothesis receives no
> support.
>
> *The DAPT contrasts could not be used: GSM7026040/42 have title and filename swapped for TDT
> vs TDT_GFP, and GSM7026044 is titled P6 but has `developmental stage: P0` plus explant culture.*

**Revision 2026-11-24.** We searched for data outside GSE150010 and found **GSE224563**
(Nguyen et al., *PNAS* 2023, mm10): sorted supporting cells at P1, P8, and P21 with H3K4me1,
H3K27me3, WGBS, and **CUTAC** (an accessibility assay) — all as bigWig. Downloaded, 16 files,
16/16 sha256 OK, mm10 verified against chromosome lengths.

This changes the table above in two ways, one good and one bad:

| arm in GSE224563 | replicate concordance | usable |
|---|---|---|
| H3K4me1 P1SC / P8SC / P21SC / P1HC | 0.633 / 0.673 / 0.684 / 0.677 | **yes** |
| CUTAC, all four arms | 0.125–0.169, **negative** in the strongest bins | **no** |

The H3K4me1 arms yielded the replication in Section 3.1 — and it failed. **The CUTAC arm, which was the entire
reason for seeking out the data, proved unusable**: negative correlation between replicates in the
strongest bins means the peaks sit in different places, i.e., no shared signal.
Checked at both 200 bp and 1 kb, so it is not a binning artifact.

**Revision 2, same day: the third route is also closed.** GSE224563 has scMultiome
(RNA + peaks in the same cells) at P1, P8, P70 wildtype, and P70 deafened. The four h5 files were fetched
as a deliberate gate before the fragment files (199 MB vs 5 GB), and the gate failed:

| stage | cells | Sox2+ | Pou4f3+ | Atoh1+ | Mpz+ | non-sensory epithelium |
|---|---|---|---|---|---|---|
| P8 | 9,673 | 7.5% | 1.2% | 0.6% | **51.9%** | 24% |
| P70 wildtype | **396** | 15.7% | 0.3% | **0.0%** | 3.3% | **41%** |
| P70 deafened | **754** | 30.6% | 0.0% | **0.0%** | 2.9% | **48%** |

The multiome samples are **whole cochlea, not sorted sensory epithelium**. Over half the P8 sample is
Schwann cells. At P70 there are no hair cells at all, and the samples are 396 and 754 cells, respectively.
The fragment files were not downloaded: the limitation lies in the cell preparation, not in the file format.

### Summary: All Three Routes to Accessibility at Mature Ages

| route | status | reason |
|---|---|---|
| ATAC at P6 in GSE150010 | **does not exist** | never deposited; 81 samples + 3 subseries inspected |
| CUTAC at P1/P8/P21, GSE224563 | **unusable** | replicate concordance 0.13–0.17, negative in the strongest bins |
| scMultiome at P1/P8/P70, GSE224563 | **cannot carry the question** | whole cochlea, 396–754 cells at P70, zero hair cells |

**The accessibility axis is not unmeasured for lack of searching.** It is unmeasurable with published data.
That is a stronger and more useful conclusion than "we have not found it".

*Sources: `docs/externa_data_mognadsaxeln.md` Sections 7–8, `results/qc_gse224563_*.json`,
`results/gate_multiome_*.json`.*

---

## 5. The Hypothesis the Result Pointed Toward — RETRACTED 2026-11-24

> **Retracted.** The hypothesis below rested entirely on the −0.262 finding, which did not replicate (Section
> 3.1). Without it there is no observed pattern pointing toward the two-step model, and the reasoning
> has no remaining basis. It is left here unchanged, because a retracted hypothesis should remain readable
> and auditable — not deleted.
>
> What I got right: I stated explicitly that it was a hypothesis and not a finding, and that
> it could not be tested with the data we had. What I got wrong: I let it stand as "what the
> result points toward" when the result rested on a single dataset built on others' peak calls without
> IDR. A hypothesis that can only be falsified by data that do not exist should have been stated more weakly than
> that.

### Original Text (2026-11-23)

Tao et al. describe decommissioning as **two-step**: removal of H3K4me1 priming *plus*
H3K27 deacetylation. Our result — Class 2-like peaks retain their H3K4me1 better than
background while the paper reports that their accessibility disappears — is consistent with
**H3K4me1 not being the step that closes Class 2.** Priming may remain while accessibility and
acetylation leave.

That would be good news for the premise: an element that retains priming is easier to reopen than
one that has lost it.

**But it is a hypothesis, not a finding, and it cannot be tested with what we have.** H3K27ac exists
only for P1. Presenting this as support for the premise would be precisely the post-hoc narrative the entire
preregistration discipline exists to prevent.

---

## 6. Where the Project Stands

| axis | status | strongest numbers | source |
|---|---|---|---|
| **Cell-type axis** (SC vs HC, P1) | **Measured and validated** | Plan B ρ = 0.4255 vs AG2 0.2279, paired difference **+0.1976** [+0.1418, +0.2513] | `planb_headtohead_...212435.json` |
| **Model: open vs closed chromatin** | **TOOL HOLDS** (2026-11-25) | AUROC **0.9594** [0.9562, 0.9627] vs GC content 0.7910 | `bakgrundstest_...011834.json` |
| **Model: SOX-dependent selectivity** | **DESIGN RULE HOLDS** (2026-11-25) | ΔSOX −0.2572 [−0.2892, −0.2247] vs shuffle null −0.007; **3.8×** over background | `motivberoende_v2_...013009.json` |
| **Model: CNS channel** | **NO-GO** (2026-11-25) | channel works (ρ = 0.5111, 11.6× separation) but places Eh5/Eh7 at the 65.8th and 75.9th percentiles despite measured zero | `hjarnkanal_...020647.json` |
| **Tissue exclusivity from sequence** | **PREDICTABLE** (2026-11-25) | AUROC **0.8614** [0.8482, 0.8747] vs GC 0.7832 and strength 0.6193; finds Eh5/Eh7 at the 89.7th and 98.3rd percentiles | `exklusivitet_...022238.json` |
| **— GC control of same signal** | **MORE THAN GC** (2026-11-25) | under GC matching (GC AUROC 0.4993) retains **0.7723** [0.7462, 0.7972] | `gc_kontroll_...023640.json` |
| **— what the signal consists of** | **EXPLAINABLE** (2026-11-30) | exclusive elements are distal (**29 kb** vs 1.7 kb) and CpG-poor (0.21 vs 0.35); SOX2 enriched, though M1 was measured with the wrong statistic | `exklusivitet_motiv_...120235.json` |
| External validation, other lab | **Passed** | ρ = 0.4709 / 0.4527 / 0.4532; Null A max 0.2232, Null B max 0.4599, p = 0.005 | `permutation_test_...230602.json` |
| AlphaGenome 2 zero-shot, mouse cochlea | **NO-GO** | ρ = 0.2393 [0.2133, 0.2642] vs naive 0.1751 | `ap1_test1_...203552.json` |
| **Maturation axis** | **NO-GO in H3K4me1** | Class 2-like +0.443 vs background +0.705 | `klass2_genomtackande_...232520.json` |
| **Replication of maturation finding** | **PARTIALLY REPLICATED** (rev. 2 2026-11-24) | direction holds (−0.048, p = 0.0030), magnitude does not (R2 2.7× below window) | `replikering_h3k4me1_...104338.json` |
| **Cell-type selectivity of Class 2 set** | **Supported in two datasets** (rev. 2026-11-24) | SOX2 35.3% vs 26.3%; P1SC/P1HC **+0.669** in GSE224563 | same two files |
| Accessibility axis (CUTAC) | **Unmeasurable** (rev. 2026-11-24) | replicate concordance 0.13–0.17, negative at the top | `qc_gse224563_*.json` |
| Accessibility axis (scMultiome) | **Cannot carry the question** (rev. 2 2026-11-24) | 396/754 cells at P70, 0.0% Atoh1+, 51.9% Mpz+ at P8 | `gate_multiome_*.json` |
| **Methylation axis** (external DMR set) | **NO-GO** (2026-11-24) | Class 2 **depleted** 0.48× in de novo SC-specific DMRs | `dmr_anrikning_...200904.json` |
| Own scATAC clustering | Rejected, 2 attempts | hair-cell identity established: Ocm **47.3×** | `cluster_eval_v2.json` |

The cell-type axis stands. The maturation axis does not — and after the replication attempt, neither does
the negative finding about it.

**Revision 2026-11-24: distinguish the two things the set can be useful for.**

- **As an SC-selective, SOX-enriched region set it is unusually well supported**: four independent tests
  across two datasets and three marks (ATAC, H3K4me1, motif content).
- **As a predictor of decommissioning it has no demonstrated validity.** That is what the
  replication tested, and it failed.

That distinction governs what the set may be used for in future analyses, and it must not be blurred.

**Remaining weaknesses on the cell-type axis** (unchanged, from `sjalvgranskning.md`): the margin over
the naive baseline internally is only +0.073, Null B's maximum lay 0.011 below observed ρ, the ground truth
consists of others' peak calls without IDR, and no recomputation from raw FASTQ has been performed.

---

## 7. What Would Actually Move the Question

Not another analysis of the same files.

**Revised list 2026-11-24.** Item 1 in the original list — "H3K27ac or ATAC at P6
and P21, not published" — is partly resolved: we searched, and **H3K27ac after P1 truly does not
exist** (all mouse series in GEO checked at sample level; the only adult one is whole cochlea in
one replicate). An accessibility measurement at mature ages *exists* (CUTAC in GSE224563) but carries
no reproducible signal.

Remaining, ordered by how much they decide:

1. ~~**scMultiome ATAC fragments in GSE224563**~~ — **struck 2026-11-24.** I wrote that it was
   "the only remaining route to accessibility at mature ages" and that P70-deafened was
   "OtoSwitch's actual target cell, measured". The gate showed that the samples are whole cochlea with 396–754
   cells at P70 and zero hair cells. **The data exist but cannot carry the question.** I wrote that claim
   after reading the sample list and the paper's abstract, before measuring in the files.
2. **Raw FASTQ from SRA, realigned.** Solves the DiffBind problem and one item on
   `sjalvgranskning.md`, and is now better motivated than yesterday: the most likely explanation for the replication is
   that our finding was an artifact of GSE150010's peak calling. Recomputing from reads would
   settle that. **However**, it does not solve the P6 gap — the reads do not exist — and requires tools that
   are not installed (`bowtie2`, `macs2`, `samtools`, `sra-toolkit`).
3. **scRNA instead of chromatin.** Expression discriminates supporting cells where accessibility does not
   — the lesson from clustering. GSM4764088/89 are in the same GEO series, not yet downloaded.
   Requires its own preregistration.

Honestly on the situation after Revision 2: of the original three routes, one is struck and the other two
are expensive and uncertain. The most honest answer to "what would move the question" is **new wet-lab work** —
H3K27ac or ATAC in **sorted** supporting cells at P6, which nobody has published.

That is not a defeat for the analysis, but its result. We now know precisely which experiment is
missing and why the three published alternatives do not suffice. That is more than the project knew
two days ago, and it is something one can plan around.

---

## 8. Methodological Lessons That Generalize

These cost the most and are worth the most.

**Normalization can flip the sign.** Per-window normalization gives Eh5 log2(P1SC/P21cSC) =
**−1.00** (rises 2×), genome-wide normalization gives **+1.93** (drops 3.8×). The cause: the entire
locus is silenced 6.8×, and per-window normalization divides out exactly that. `population_signal`
is right for the cell-type axis and wrong for the maturation axis. Left untouched; the maturation axis got its own path.

**Decile matching is not matching in the tail of a distribution.** Part 1's K2 matched background on decile
of P1SC level. Both target regions sat in the top decile, which is wide — the background got median
0.40 against the targets' 2.53. Caliper matching (±25%) produced truly matched background. **The outcome
held**, but I did not know that until I checked.

**Binary presence rules are hostage to the peak caller.** A definition "called in both P1SC replicates,
in neither P1HC replicate" excluded Eh5 and Eh7 — the very elements it was meant to generalize — because
P1HC replicate 2 had a weak call (2.87 vs SC's 37.4). Rejected before measurement.

**A negative outcome must be verified just as hard as a positive one** (Rule 12). The Rule 12 check
of K2 exposed a real flaw in my own preregistration. That the outcome did not change was luck,
not method. The asymmetry was encoded in the script: the check is only allowed to **strengthen** a FAIL.

**Preregistration protects against moving the goalpost, not against drawing it in the wrong place**
(Rule 13). Four criteria have now turned out to measure the wrong thing: an absolute cap on a null distribution,
markers chosen without checking against the data, a symmetric requirement on asymmetric biology, and now
decile matching in a tail. All written in good faith and before computation.

### Added 2026-11-24

**Large n protects against chance, not against dataset-specific artifact.** The maturation finding had n = 4,567
and p = 0.001 within GSE150010, and did not replicate. I wrote "with n = 4,567 it is unambiguous".
It was unambiguous about chance, not about generality — and I walked right past that distinction.
A p-value measures only one of the two things.

**Measure replicate concordance before you preregister, not after.** The CUTAC arm was the entire reason to
fetch GSE224563. It failed on reproducibility (0.13–0.17, negative in the strongest bins). Had
I preregistered first and measured second, a preregistered analysis would have died on data that
could never carry it.

**A QC criterion may be adjusted after seeing the numbers; a hypothesis criterion may not.** My
first usability rule required concordance to *rise* toward the strongest bins. It
rejected H3K4me1 arms with concordance 0.63–0.68, and was wrong — range restriction lowers
correlation at the top even for genuine signal. I changed the rule and recorded that I had done so.
The difference from post-hoc rescue is that a QC rule concerns data usability, not the
outcome of the hypothesis.

**A replication with predicted direction is worth more than yet another analysis of the same data.** It
cost one preregistration and one run, and it settled a question that four analyses on
GSE150010 could not settle. That the positive control passed (+0.669) is what makes the
outcome interpretable rather than a technical failure.

**Document the number you did not highlight.** At P21 the replication difference was −0.291, close to
the original's −0.262. It is recorded in `decisions.md` along with the reasons it is not a replication —
so that it cannot be picked up later as if it were a finding.

### Added in Revision 2

**Put the gate before the cost, not after.** Multiome h5 (199 MB) was fetched before the fragment files
(5 GB) specifically because h5 carries both modalities and can therefore decide whether the fragments are worth anything.
The gate failed, and 5 GB plus a cell-typing pipeline were saved. That ordering was a choice, not an
accident, and it is general: **fetch what can falsify the prerequisite first.**

**A gate criterion can give the right answer for the wrong reason.** My requirement was "≥ 3× enrichment vs other
cells". At P70 all six clusters were annotated as supporting cell, making the ratio meaningless by
construction. Checking against absolute marker levels confirmed the no but changed the cause — from "no
enrichment" to "wrong tissue and too few cells". Had I settled for the ratio I would have had the right
conclusion and the wrong explanation, and the wrong explanation would have steered the next decision.

**Claim nothing about data until you have counted in it.** Twice in two days I wrote something
that sounded certain after reading a sample list or an abstract, and had to correct it
after measurement: the Flotoswitch numbers, and that P70-deafened "exists measured". The pattern is clearer than
the individual mistakes. A sample list says what was collected, not what can be measured.

---

## 9. Honest Summary

*Rewritten 2026-11-24, updated the same day after the multiome gate. Earlier versions are in the
git history.*

The maturation axis has been measured as far as published data allow, in two datasets from two labs.

**What holds.** The H3K4me1 decline at Class 2 enhancers is present in GSE150010, it is
not noise (above all 20 permutations), and for Eh7 it happens early as the literature states.
The Class 1/2 split has physical support in mouse via ATOH1 CUT&RUN. The Class 2 set is SC-selective
and SOX-enriched, supported across two datasets and three marks.

**What does not hold.** The **magnitude** of the difference between Class 2-like peaks and matched
background. Our metric was −0.248 within GSE150010 (n = 4,378, statistically strong) but −0.048 in
another lab's data — same sign, 2.7× below the preregistered window. The direction thus replicates,
the magnitude does not.

**Added 2026-11-24:** why the magnitude does not replicate has now been measured, not guessed
(`docs/representationstest_resultat.md`). Measuring on peak calls instead of continuous
coverage explains **16%** of the gap. The project's earlier phrasing — that the difference was
"specific to GSE150010's peak calls" — was therefore mostly wrong. The remaining 84% lies in
lab, protocol, or P6 versus P8, and the two datasets genuinely disagree on the magnitude.

**What is nonetheless consistent across both datasets.** The premise predicts that Class 2 enhancers
close *faster* than their surroundings. Neither GSE150010 (−0.262) nor GSE224563 (−0.041) shows
that. One points weakly in the opposite direction, the other shows nothing — but **neither supports
the premise's prediction.** The negative outcome on the premise therefore holds in two datasets; it is
the interpretation of *why* that fell.

**What therefore stands.** We have no stable *explanation* for the maturation axis, and no
measurement supporting the premise. That is a weaker position than yesterday, when I thought we had both a
robust negative result and a mechanistic interpretation of it. This position is more accurate.

**And the premise has not been tested — but now we know why.** It requires accessibility or
acetylation in *sorted* supporting cells at P6. Three published routes to **accessibility** were tested and all
three are closed: ATAC at P6 was never deposited, CUTAC at P1/P8/P21 carries no reproducible
signal (concordance 0.13–0.17, negative at the top), and scMultiome at P1/P8/P70 is whole cochlea with
396–754 cells at P70 and zero hair cells. H3K27ac after P1 does not exist in GEO at all.

**Correction 2026-11-24:** that applies to accessibility and acetylation. **DNA methylation at P6 and
H3K27me3 at P8/P21 exist** (GSE224563, bigWig, mm10) and are unmeasured by us. Methylation is the
mark Nguyen et al. identify as the mechanism. The premise is therefore untested in the mark most
likely to carry it — not because the data are missing, but because we have not measured it.

That is the difference between "we did not find it" and "it does not exist". The second wording is
the one we can now stand behind, and it points to a concrete experiment rather than continued searching.

**The tally over two days:** three preregistered NO-GOs, one failed replication attempt, one
failed gate, two rejected clusterings, one retracted hypothesis, four preregistered criteria
that turned out to measure the wrong thing, two own claims corrected after measurement, and a handful of errors
caught before they became conclusions.

No threshold was moved after the fact. That is what the discipline is for.

And the yield is not zero. We have: the Class 1/2 split physically supported in mouse, an
SC-selective SOX-enriched region set validated in two datasets, hair-cell identity established with
47.3× separation, a cell-type model that beats AlphaGenome 2 by +0.198 and generalizes to another
lab — and an exact specification of which experiment is missing to test the premise.

It is still cheaper to know this now than after designing enhancers against a premise
no one has measured.
