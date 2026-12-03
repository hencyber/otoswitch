# Results: DMR Enrichment Against the Authors' Own Calls

**Pre-registration:** `docs/dmr_anrikning_prereg.md`, commit `f53153c`.
**Run:** 2026-11-24. **Outcome: NO-GO.** E1 fails.

---

## Summary

Class 2-like peaks are **not** enriched in de novo SC-specific DMRs. They are **depleted** — 0.48×
against matched background.

| DMR set | Class 2 | background | enrichment | p |
|---|---|---|---|---|
| **de novo SC-specific** | 0.55% | 1.14% | **0.48×** | 0.999 |
| de novo HC-specific | 0.82% | 1.76% | 0.47× | 1.000 |
| de novo common | 4.77% | 5.59% | 0.85× | 0.958 |
| pre-established | 1.60% | 1.17% | **1.37×** | 0.057 |

The premise's mechanistic hypothesis — that Class 2 enhancers are locked by de novo methylation
during supporting-cell maturation — receives no support. It is contradicted.

---

## Outcome Against Pre-Registration

| criterion | requirement | measured | outcome |
|---|---|---|---|
| **E1** enrichment in de novo SC | ≥ 2× and p < 0.01 | **0.48×**, p = 0.999 | **FAIL** |
| **E2** SC-specific > HC-specific | > | 0.48 vs 0.47 | PASS |
| **E3** de novo > pre-established | > | 0.48 vs 1.37 | **FAIL** |

**E2 passes but means nothing here.** I wrote it as a polarity control to catch the case where
Class 2 happened to lie in HC-specific DMRs. Both values are depletions (0.48 and 0.47), so "SC
more than HC" is true in the second decimal place of two nearly identical negative results. The
criterion did not serve its function, and counting it as a passed criterion would be misleading.
This is the same kind of error the project has already collected four examples of: a criterion can
pass for the wrong reason.

---

## Why This Test Carries More Weight Than Previous Ones

All previous maturation tests were continuous signal comparisons using our own caliper matching.
This is the first to use an **externally defined region set**: the authors' own DMR calls,
computed by them, with their methods, on their data.

That matters right now because the review of Flotoswitch v0.5.0 showed that their corresponding
phase 5 analysis is built on **our** code — and therefore cannot serve as independent confirmation
of anything we did (`docs/granskning_flotoswitch_v050.md`). This test does not have that problem.

Matching held: Class 2 ATAC median 1.2550, background 1.2128 — 3% apart. And because the
background is also ATAC-open consensus peaks, matched on ATAC level, the general hypomethylation
of open chromatin is controlled for.

---

## The Row Pointing the Other Way

`pre-established` is the **only** set in which Class 2 peaks are enriched: **1.37×**, p = 0.057.

If real, that would mean Class 2 regions were already differentially methylated **before**
maturation — i.e., a different story from locking during it.

**However, p = 0.057 and I pre-registered 0.01.** That is not a result. It stands here as the only
thing not pointing in the same direction as everything else, and as something to test if the
question is revisited — not as a finding.

---

## What Has Now Been Tested, and of What Kind

| metric | mark | region definition | outcome |
|---|---|---|---|
| Part 1 (n = 2) | H3K4me1 | ours | K2 fails |
| Genome-wide (n = 4,378) | H3K4me1 | ours | M1, M2 fail |
| Replication (another lab) | H3K4me1 | ours | direction holds, magnitude does not |
| **DMR enrichment** | **DNA methylation** | **external (authors')** | **E1 fails** |

Four tests, three marks, two datasets, and now an external region set. **The premise's prediction
— that Class 2 enhancers close or lock more than comparable supporting-cell chromatin — has
received no support in any of them.**

That is not the same as saying the premise is false. But it is four independent attempts to find
support where it ought to exist, and four outcomes without it.

---

## Limitations

1. **We do not have the paper.** "De novo SC-specific" is interpreted as *regions that gain
   methylation during supporting-cell maturation, specifically in supporting cells*. If the label
   means something else, the meaning of the test changes. That was stated in the pre-registration
   and still applies.
2. **Small absolute numbers.** De novo SC-specific DMRs cover 0.046% of the genome. Class 2 gives
   ~24 hits, background ~50. The direction is consistent across all three de novo sets, but
   individual percentages should not be overinterpreted.
3. **Overlap, not methylation level.** We test whether the authors called the region
   differentially methylated, not by how much or in which direction.
4. **The DAPT contrasts were not used**, for documented reasons: GSM7026040/42 have title and
   filename swapped on `TDT` vs `TDT_GFP`, and GSM7026044 has the title `P6_SC_DAPT` but
   `developmental stage: P0`, explant culture, and a different mouse strain than P6_SC in vivo.
   None of them is a safe contrast from the public material.

## Files

- `results/dmr_anrikning_20261124-200904.json`
- `scripts/dmr_anrikning.py`
- `data/raw/GSE224563_dmr/` with `MANIFEST.json` (sha256 per file)
