# Pre-Registration: Are Class 2 Enhancers Enriched in the Authors' Own DMR Calls?

> *English translation of the original Swedish pre-registration (original timestamped commit preserved in git history). No thresholds, numbers, or criteria were modified.*

**Written:** 2026-11-24, prior to measurement. **Committed before the first run.**

---

## 1. Why This Test, and Why Now

The maturation axis has failed in H3K4me1 twice. The review of Flotoswitch v0.5.0 revealed that
**DNA methylation exists at P6** — the mark Nguyen et al. (*PNAS* 2023) identify as the mechanism —
and that our synthesis erroneously claimed only H3K4me1 was measurable.

However, running yet another continuous signal test with caliper matching would be the fourth of
the same kind. And Flotoswitch's phase 5 has already done exactly that, **using our own code**,
rendering their outcome unusable as independent confirmation (see
`docs/granskning_flotoswitch_v050.md`).

Instead, something better exists: **the authors have deposited their own DMR calls.**

| set | regions | total bp | fraction of genome |
|---|---|---|---|
| `DMR_de_novo_SC-specific` | 3,058 | 1.24 Mb | 0.046% |
| `DMR_de_novo_HC-specific` | 6,746 | 3.32 Mb | 0.122% |
| `DMR_de_novo_common` | 9,683 | 4.51 Mb | 0.165% |
| `DMR_pre-established` | 2,850 | 1.28 Mb | 0.047% |

All mm10, sha256 in `data/raw/GSE224563_dmr/MANIFEST.json`.

**This is a different kind of test from everything we have run.** All previous metrics were
continuous signal comparisons. This is a set-overlap test against an **externally defined** region
set — computed by the paper's authors, with their methods, on their data. Independent of our
criteria, our peak set, and Flotoswitch.

---

## 2. The Question

> Do our Class 2-like peaks overlap the authors' **de novo SC-specific** DMRs more often than
> matched background does?

The premise predicts yes: if Class 2 enhancers are locked by de novo methylation during
supporting-cell maturation, they should be enriched in precisely that set.

### Interpretive Dependence That Must Stand

We assume "de novo SC-specific" means *regions that gain methylation during supporting-cell
maturation, specifically in supporting cells*. That is the reasonable reading of the name and of
the paper's thesis, and `!Sample_description` lists the sets on all WGBS samples, so they are a
series-level product of the methylation analysis.

**However, we do not have the paper.** If "de novo" means something else — for instance, regions
distinguishing HC from SC regardless of age — the meaning of the test changes. That must be stated
in the result, and it is a limitation we cannot resolve without the paper.

---

## 3. Method

**Regions:** the 4,378 Class 2-like peaks in `data/processed/klass2_lika_toppar.bed` (sha256
`d2d0036444b77568…`), unchanged.

**Background:** reproducible P1SC consensus ATAC peaks that are **not** Class 2-like,
caliper-matched ±25% on P1SC ATAC signal — the same construction as in `ef05308` and `a982bb0`.
Matching is performed on ATAC level, not methylation, since methylation is what is being measured.

**Metric:** the fraction of regions overlapping at least one DMR in the set, for Class 2 and
background respectively. Enrichment = ratio of the fractions. Permutation test on the difference
in fractions, 1,000 resamples.

---

## 4. Criteria

### E1 — Enrichment in de novo SC-Specific DMRs

The fraction of Class 2-like peaks overlapping a de novo SC-specific DMR must be **at least 2×**
the background fraction, with permutation test **p < 0.01**.

*This criterion fails if* Class 2-like peaks overlap SC-specific DMRs as often as matched SC-open
peaks do. Then de novo methylation is not targeted at Class 2 but at open supporting-cell
chromatin in general — and methylation is then not the mechanism locking specifically the
regeneration program. The 2× threshold is the same order of magnitude the project has required on
other enrichments (the clustering's 2×/3×), and is the minimum enrichment that makes methylation a
plausible **primary** mechanism rather than a marginal correlate.

### E2 — Polarity: SC-Specific Greater Than HC-Specific

Enrichment in `de_novo_SC-specific` must **exceed** enrichment in `de_novo_HC-specific`.

*This criterion fails if* Class 2 peaks are equally or more enriched in HC-specific DMRs. Class 2
is by definition SC-selective (verified: H3K27ac log2(SC/HC) = +3.55 and +4.14 at Eh5/Eh7). If
they instead lay in HC-specific DMRs, that would mean our Class 2 set is not what we think it is,
or that the DMR labels mean something other than what we assumed (Section 2). This is a control
criterion, not a hypothesis.

### E3 — De novo, Not Pre-Established

Enrichment in `de_novo_SC-specific` must **exceed** enrichment in `pre-established`.

*This criterion fails if* Class 2 peaks are equally enriched in pre-established methylated
regions. Then the signal is about where methylation already existed before maturation, not about
locking during it — and the premise is about locking. The two sets are nearly equal in size (3,058
vs 2,850 regions, 1.24 vs 1.28 Mb), so the comparison is not skewed by size.

### Outcomes

- **Go:** E1, E2, and E3 pass. De novo SC-specific methylation is targeted at Class 2 enhancers,
  and the premise's mechanism is supported in an external, independent region set.
- **Partial:** E1 passes, but E2 or E3 fails → enrichment exists but is not specific to the right
  DMR class. Reported as such, and the interpretation of the DMR labels must then be examined.
- **No-Go:** E1 fails → methylation is not targeted at Class 2 more than at SC-open chromatin in
  general.

No thresholds are adjusted after the run.

---

## 5. Full Disclosure of What I Already Know

Pre-registration is worthless if I pretend to be blind to something I have seen.

1. **Flotoswitch's phase 5 gives FAIL** on its corresponding R2 criterion: Class 2 does not beat
   all four controls in either WGBS or H3K27me3, measured as continuous signal. **I therefore
   expect that E1 may fail.** However, their test uses our code and a different metric; this test
   is a set overlap against external DMR calls and could give a different answer.
2. I have **not** computed any overlap, in any direction, for any of the four sets.
3. The thresholds (2×, p < 0.01, and the two ordering conditions) are set for the same reasons as
   the project's earlier enrichment thresholds, not against any observed number.

That an outcome is expected does not make the test meaningless — but calling it "blind" would be
inaccurate, and therefore this is stated here.

---

## 6. What the Test Cannot Decide

1. **Direction of methylation is not measured.** We test overlap with DMR calls, not methylation
   level. If a region is enriched in de novo SC-specific DMRs, we know the authors called it
   differentially methylated, not by how much or in which direction.
2. **The DAPT contrasts are not used**, and that is a deliberate choice: GSM7026040/42 have
   **title and filename swapped** on `TDT` vs `TDT_GFP`, and GSM7026044 has the title `P6_SC_DAPT`
   but `developmental stage: P0` plus explant culture and a different mouse strain than P6_SC in
   vivo. None of those contrasts is safe from the public material. That is a hazard worth
   documenting, not an analysis worth running.
3. **No causality.** Enrichment does not say that methylation causes locking.

## 7. Reporting

JSON to `results/`: fractions and enrichments for all four DMR sets, permutation p, region counts,
sha256 for both peak set and DMR files, genome build, git commit, timestamp. Plus
`docs/dmr_anrikning_resultat.md`.
