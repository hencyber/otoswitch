# Audit of Flotoswitch v0.5.0 (2026-11-24, Second Review)

Flotoswitch has moved from v0.4.1 to v0.5.0 since yesterday's review: three new commits,
**19,233 new lines**. The directory and repo are untouched by us — read-only inspection.

This review produced one finding that changes how the entire comparison must be read, and a **correction
of a factual error in our own synthesis**.

---

## 1. Code flow runs OtoSwitch → Flotoswitch, not the reverse

This must stand first, because everything else depends on it.

Flotoswitch v0.5.0 contains `src/otoswitch/criteria.py` with identifiers **I coined in this
project today**:

| identifier | OtoSwitch | Flotoswitch |
|---|---|---|
| `K0_celltypskontroll` | 3 occurrences | **3** |
| `K1_tappar_h3k27ac` | 3 | **3** |
| `K2_specifik_mot_bakgrund` | 3 | **3** |
| `failure_scenario` | 7 | **7** |
| `consensus_reproducible` | in `maturity.py` | **1** |
| `REQUIRED` tuple | identical | identical |

Plus `json_safe` / `dumps_strict_json` (our NaN fix), `caliper_match_indices` (our
caliper matching), and `docs/EXPERIMENT_SOM_SAKNAS_K0_K4.md` (our experiment specification).

**The chronology is unambiguous:**

| | created |
|---|---|
| `OtoSwitch/src/otoswitch/criteria.py` | 2026-11-24 **10:08** (`07e0f10`) |
| `Flotoswitch/src/otoswitch/criteria.py` | 2026-11-24 **18:02** (`9ad6b8c`) |

Eight hours later. Flotoswitch's README also states that the project reads `../OtoSwitch` via
`OTOSWITCH_REF`.

### Why this matters, and why it is not an accusation

The same person copying their own work between their own repos is completely legitimate. But the
**epistemic** consequence is decisive:

> **Flotoswitch's phase 5 cannot serve as independent confirmation of anything in OtoSwitch.**

Their analyses use our criterion functions, our thresholds, our consensus construction, and our
caliper matching. Taking their outcomes as support for our conclusions would be counting our own analysis
twice — through a repo where pre-registration and results sit in the same commit.

**And I was close to doing exactly that.** During the review I first wrote that their phase 5 FAIL
on methylation was "independent convergence" with our H3K4me1 results. It is not. It is our
own method, run on another mark, in another repo. Exactly the circularity that rule 2 and the entire
control-arm discipline exist to prevent.

---

## 2. What IS worth taking: the pointer to the methylation axis

Flotoswitch's `scripts/download_phase5_primary_data.py` points to samples in GSE224563 that we have not
fetched. **Verified directly against GEO, not against their claim:**

| mark | samples | file format |
|---|---|---|
| **WGBS** | P1_HC, P1_SC, **P6_SC**, P21_SC, **P6_SC_DAPT** (2 replicates each, 10 files) | bigWig, mm10 |
| **H3K27me3** CUT&Tag | P1_HC, P1_SC, P8_SC, P21_SC (2 replicates each, 8 files) | bigWig, mm10 |

Confirmed GSM numbers and filenames: `GSM7026008/9_WGBS_P6_SC_rep1/2.bw`,
`GSM7026010_WGBS_P21_SC_rep1.bw`, `GSM7026024_P8_SC_H3K27me3_CutnTag_rep1.bw`,
`GSM7026044_P6_DAPT-cSC-WGBS-73-rep1.bw`, etc.

### Why this matters to us

**DNA methylation exists at P6.** That is the exact age the literature points to, and it is the
mark Nguyen et al. (*PNAS* 2023) identify as **the mechanism** — methylation replaces
H3K27me3 repression in mature supporting cells, and TET-mediated demethylation is required for
neonatal supporting cells to transdifferentiate.

Furthermore, **P6_SC_DAPT** exists: Notch-inhibited supporting cells at P6, i.e., cells driven
toward transdifferentiation. That is a functional perturbation, not merely a time series.

---

## 3. Correction: our synthesis contains a factual error

`docs/mognadsaxel_syntes.md` section 4 says:

> "The maturation axis can therefore only be measured in **H3K4me1**."

**That is wrong.** The maturation axis can be measured in:

- **H3K4me1** at P1, P6/P8, P21 — done
- **DNA methylation (WGBS)** at P1, **P6**, P21 — exists, not done
- **H3K27me3** at P1, P8, P21 — exists, not done

What does **not** exist at P6 is accessibility (ATAC) and acetylation (H3K27ac). That was the
correct conclusion, and I over-generalized it to "only H3K4me1."

Worse: **our own inventory contradicts the claim.** `docs/externa_data_mognadsaxeln.md`
section 2 has the table `| **WGBS** (methylation) | ✓✓ | – (P6 ✓✓) | ✓✓ |` — so we already noted
on 2026-11-24 that WGBS exists at P6, and then wrote a conclusion that ignored it.

That is my own error, not something Flotoswitch caused. But reviewing their phase 5 is what
exposed it, and that is the concrete takeaway of this audit.

---

## 4. What still cannot be taken

| item | reason |
|---|---|
| Phase 5 results (WGBS/H3K27me3 barrier) | Built on our code → not independent. Moreover, `PREREGISTRERING_FAS5…md` and `phase5_epigenetic_barrier.json` sit in the **same commit** (`9ad6b8c`, 18:02) |
| `Lfng_RE1`–`RE3` coordinates | Still hardcoded with PNAS 2025 as source. We do not have the paper; coordinates we cannot trace to a primary source are not used |
| `SmallCNN v2/v3` results | Unchanged reason: different architecture, same-commit pre-registration |
| dCas9-TET1 sgRNA panel (26 guides, Tmc1/Ocm/Cabp2/Otof) | Mechanistically motivated in Nguyen, but a design artifact behind our AP3 stage-gate (rule 1). Not data |
| MPRA v5, AAV constructs, CRO brief | Same: AP3 |
| Human scRNA (GSE213796 W9.2) | AP2, gated |

A note on their own numbers, without adopting them: their phase 5 gives R1 **FAIL** (replicate QC below
0.50) and R2 **FAIL** (class 2 does not beat all four controls in either WGBS or H3K27me3).
That is consistent with our pattern — but as section 1 shows, it may not be counted as support.

---

## 5. What follows

Two things, in order:

1. **The correction in section 3 is made now.** The synthesis must not stand with a claim contradicted by our
   own data inventory.
2. **The methylation axis is worth its own pre-registered analysis.** Arguments for: it is the mark
   the literature singles out as the mechanism, P6 exists, there is a functional DAPT perturbation, and
   our K0–K4 criteria are already built and tested. Argument against: the specificity test has now
   failed in two marks, so the outcome is likely the same.

   **Knowing Flotoswitch's outcome in advance does not change the value of pre-registration**, as long as
   no thresholds are adjusted toward it. However, the pre-registration must state that the outcome was known in
   advance — otherwise "blind" is an inaccurate description.

## Methodological lesson

**Code reuse between one's own projects makes them dependent, and the dependency is invisible in
the result files.** None of Flotoswitch's JSON reports state that the criteria come from
OtoSwitch. Had I not recognized my own identifier names, I would have counted their phase 5 as
independent confirmation.

That is an argument for every result file to carry provenance for its **method**, not only
for its data — in the same way our CI already requires `git_commit` and `genome_build` in every
report.
