# External Data for the Maturation Axis: What Is Published

**Searched:** 2026-11-23, after both part 1 and the genome-wide class 2 analysis gave NO-GO and
the synthesis concluded that the decisive measurement is missing in GSE150010.

Every accession and every file size below has been verified against GEO's own records, not from memory
or from a summary.

---

## Summary

**The accessibility axis is solved.** GSE224563 (Nguyen et al., *PNAS* 2023) has sorted
supporting cells at **P1, P8, and P21** with both an accessibility measurement (CUTAC) and H3K4me1 —
as **bigWig**, i.e., continuous coverage, not peak calls. Same genome build as ours (mm10).

**The H3K27ac axis is not.** Exhaustive search in GEO: H3K27ac from sorted cochlear
supporting cells exists **only at P1**. Nowhere at P6 or later.

Furthermore: bigWig solves the second obstacle from the class 2 analysis — with continuous coverage,
no pseudocount is needed, and ratios are finite.

---

## 1. How the search was conducted

GEO E-utilities against `db=gds`, hit counts:

| query | hits |
|---|---|
| `cochlea AND ATAC AND mouse[orgn]` | 66 |
| `"organ of Corti" AND ATAC` | 12 |
| `cochlea AND H3K27ac` | 37 |
| `"inner ear" AND H3K27ac` | 14 |
| `"supporting cell" AND H3K27ac` | 0 |

All mouse series in the H3K27ac hits were inspected at sample level. Plus literature search.

---

## 2. Main finding: GSE224563

**Nguyen et al., "DNA methylation in the mouse cochlea promotes maturation of supporting cells
and contributes to the failure of hair cell regeneration", *PNAS* 2023.**
DOI `10.1073/pnas.2300839120`, PMID `37549271`. 52 samples, **mm10 / GRCm38**.

### The maturation axis in sorted supporting cells

| mark | P1 SC | P8 SC | P21 SC |
|---|---|---|---|
| **CUTAC H3K4me2** (accessibility) | ✓✓ | ✓✓ | ✓✓ |
| **H3K4me1** | ✓✓ | ✓✓ | ✓✓ |
| **H3K27me3** | ✓✓ | ✓✓ | ✓✓ |
| **WGBS** (methylation) | ✓✓ | – (P6 ✓✓) | ✓✓ |

Two replicates per cell. Also P1 HC (CUTAC, H3K4me1, H3K4me3, H3K27me3, WGBS), E13.5
prosensory, and P0/P6 SC after DAPT.

### Verified files — all 14 we need, all bigWig

| sample | GSM | size |
|---|---|---|
| P1_SC_H3K4me1 rep1 / rep2 | GSM7026018 / 19 | 15.4 / 30.2 Mb |
| P8_SC_H3K4me1 rep1 / rep2 | GSM7026028 / 29 | 35.1 / 34.5 Mb |
| P21_SC_H3K4me1 rep1 / rep2 | GSM7026030 / 31 | 15.6 / 13.2 Mb |
| P1_HC_CUTAC rep1 / rep2 | GSM7026032 / 33 | 44.2 / 63.3 Mb |
| P1_SC_CUTAC rep1 / rep2 | GSM7026034 / 35 | 30.3 / 9.0 Mb |
| P8_SC_CUTAC rep1 / rep2 | GSM7026036 / 37 | 21.7 / 37.6 Mb |
| P21_SC_CUTAC rep1 / rep2 | GSM7026038 / 39 | 2.3 / 6.7 Mb |

**Total 359 MB.** `pyBigWig 0.3.30` is already in `.venv` — no new tools needed.

A note on verification: NCBI's FTP mirror returned `403` on randomly different files on
each attempt. That initially looked like missing files. Upon re-running, the errors shifted, which
revealed pure rate limiting — and GEO's own download page
(`/geo/download/?acc=GSM...`) confirmed all 14. **A `403` is not a verdict that a
file is missing.** The same kind of false negative that rule 12 exists for.

### Single-cell data in the same series

| sample | file |
|---|---|
| P1 cochlea scMultiome ATAC + RNA | `atac_fragments.tsv.gz`, 1,052 MB |
| P8 cochlea scMultiome ATAC + RNA | fragment file |
| **P70 wildtype** scMultiome ATAC + RNA | fragment file |
| **P70 deafened** scMultiome ATAC + RNA | fragment file |

Fragment files, not peak matrices — thus aggregatable per cell type with custom clustering.

---

## 3. Why this is exactly what was missing

Three things unlock simultaneously.

**1. Accessibility at P8 and P21 in sorted supporting cells.** That was what did not exist.
GSE150010 has ATAC at P1 and P21 but **not at P6**, and H3K27ac only at P1. CUTAC at P1, P8,
P21 provides the axis we tried to measure. P8 is close to the P6 window the literature points to.

**2. Independent replication of our negative result.** H3K4me1 at P1, P8, and P21 SC — the same
mark we measured, **different lab, different protocol** (CUT&Tag vs CUT&RUN), independent sorting. If our
finding (class 2-like peaks lose *less* H3K4me1 than matched background) holds there too, it is
not an artifact of Tao et al.'s peak calls. That is the strongest control available.

**3. bigWig instead of peak calls.** The entire DiffBind problem in the class 2 analysis came from a
peak without a call in P1HC receiving the value 0 instead of its actual coverage. With continuous
coverage, that disappears. It is also the method the paper itself used (`bigwigCompare`).

**4. Adult and *deafened* adult supporting cell.** P70 wildtype vs P70 deafened scMultiome ATAC. According to
the paper's abstract, hair-cell loss in a chronically deafened model **partially** restores
accessibility. That is OtoSwitch's actual target cell — the damaged adult supporting cell — and it is
measured.

### And the paper's own wording is worth noting

The abstract says that loss of transdifferentiation capacity was previously linked
*"in part"* to H3K4me1 decommissioning, and puts forward DNA methylation as what replaces
H3K27me3 repression in mature supporting cells.

The field has thus itself moved away from H3K4me1 as the whole explanation. **Our negative
result aligns with that movement, not against it.** That is not a validation of our
measurement — but it makes the outcome less surprising than it looked yesterday.

---

## 4. H3K27ac after P1 does not exist

Exhaustive review of all mouse series in GEO with H3K27ac and cochlea/inner ear:

| series | H3K27ac exists at | sorted? |
|---|---|---|
| GSE150010 (Tao) | P1 SC, P1 HC, P1 SC +48 h | yes |
| GSE149254 (Yap/Tead) | E12.0 PG, E13.5 PG | yes |
| GSE150386 / GSE150391 (POU4F3) | P1 HC | yes |
| **GSE305205** (chromatin architecture) | **P0** whole cochlea | no |
| **GSE303887** (SIX1 adult) | **adult** whole cochlea, 1 replicate + IgG | **no** |
| GSE108130 (Six1) | embryo / cochlea, age unclear | no |

**Sorted supporting cell with H3K27ac exists only at P1.** The only adult H3K27ac is whole cochlea in one
replicate (GSE303887) — where hair cells, supporting cells, *stria vascularis*, and neurons are mixed, so it
cannot support a supporting-cell-specific question.

The conclusion from the synthesis therefore stands: **the two-step hypothesis — priming retained, acetylation gone —
cannot be tested with published data.** But CUTAC measures accessibility, which is the other
link in the same hypothesis and closer to the paper's own metric.

---

## 5. What this does not solve

1. **CUTAC is not ATAC.** H3K4me2-directed cleavage at accessible chromatin. Correlates with ATAC
   but is its own measure, and must be treated as such — not silently folded in as "ATAC."
2. **Still no P6.** P8 instead. The literature places class 2 closing between P1 and
   P6; P8 lies after the window, not in it.
3. **Replicate imbalance is large.** P21_SC_CUTAC rep1 is 2.3 Mb vs rep2's 6.7 Mb; P1_SC_CUTAC rep1
   30.3 Mb vs rep2's 9.0 Mb. File size is not depth, but a 3-fold difference is a warning flag
   that must be quantified as replicate concordance before anything is measured — exactly as we did for
   GSE150010 (0.56–0.63).
4. **Different sorting, different lab.** The advantage for replication is the disadvantage for comparability.
   Batch effect against GSE150010 cannot be ruled out, so the two series may not be mixed in one and
   the same measurement.
5. **No H3K27ac after P1.** See above.

---

## 6. Next step, if it is to be done

A separate pre-registration is required, and it has two parts that must be kept separate:

**A. Replication.** Does our H3K4me1 result hold in GSE224563? Same question, same mark, different
lab. Here there is a pre-registered expectation to test against — which is rare and valuable:
class 2-like peaks should lose *less* H3K4me1 than matched background. A replication with a
direction predicted in advance is a stronger test than anything we have run so far.

**B. The new question.** Do class 2-like peaks close their *accessibility* (CUTAC) P1 → P8 → P21
more than matched background? That is the question part 1 and the class 2 analysis could not ask.

The order matters. A first: if replication fails, we do not know what we are measuring in B.

Before both: replicate concordance per sample and age, as in `maturity_part1`. The reproducibility ceiling
sets the thresholds, not a guess.

## Sources

- [Nguyen et al., PNAS 2023 (DOI 10.1073/pnas.2300839120)](https://www.pnas.org/doi/10.1073/pnas.2300839120)
  · [PubMed 37549271](https://pubmed.ncbi.nlm.nih.gov/37549271/)
- GEO: [GSE224563](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE224563),
  [GSE182202](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE182202),
  [GSE303887](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE303887),
  [GSE305205](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305205)
- [Tao et al., Dev Cell 2021 (GSE150010), PubMed 34331868](https://pubmed.ncbi.nlm.nih.gov/34331868/)

---

## 7. Downloaded and QC'd 2026-11-24

All 14 bigWigs fetched (359.2 MB), `scripts/download_gse224563.py`, manifest with sha256 per
file. **14/14 sha256 OK**, and **14/14 have mm10 chromosome lengths** (chr1 = 195,471,971; mm39 would
give 195,154,279). Genome build is thus verified against chromosome length, not only against GEO's label.

NCBI returned `403` on four of fourteen files during download. Backoff resolved all of them — a `403`
is rate limiting, not a missing file.

### The QC outcome changes the plan

`scripts/qc_gse224563.py`, replicate concordance on chr6+chr18, 1 kb bins, bins > 0 in both:

| stage | mark | n bins | all | top 25% | top 10% |
|---|---|---|---|---|---|
| P1SC | **H3K4me1** | 80,175 | **0.633** | +0.480 | +0.328 |
| P8SC | **H3K4me1** | 132,193 | **0.673** | +0.745 | +0.681 |
| P21SC | **H3K4me1** | 48,367 | **0.684** | +0.513 | +0.423 |
| P1HC | CUTAC | 206,812 | 0.125 | **−0.358** | **−0.357** |
| P1SC | CUTAC | 48,178 | 0.169 | −0.138 | +0.046 |
| P8SC | CUTAC | 116,789 | 0.163 | **−0.261** | **−0.202** |
| P21SC | CUTAC | 5,597 | 0.128 | **−0.295** | **−0.338** |

**H3K4me1 holds. CUTAC does not.**

H3K4me1 gives 0.633–0.684 — essentially identical to our own measurement on GSE150010 (0.629 / 0.560 /
0.563), despite different lab and different protocol. Two independent datasets, same reproducibility ceiling.
That is a strong mutual validation of both.

CUTAC gives 0.125–0.169 overall, and **negative correlation in the strongest bins** (−0.20 to
−0.36). That is not low strength — it is the signature of no shared signal: the replicates' peaks
sit in different places. P21SC CUTAC moreover has only 5,597 usable bins vs P1HC's 206,812,
a 37-fold difference, which matches that the P21 files are 2.3 and 6.7 MB vs up to 63 MB.

The check was run at both 200 bp and 1 kb, and at both resolutions the pattern holds.
**It is therefore not a binning artifact** — which was the suspicion motivating the check,
since CUTAC is punctate and H3K4me1 is broad.

### A correction of my own usability criterion

The first version required concordance to **rise** toward the strongest bins. That rule
rejected P1SC and P21SC H3K4me1 despite concordance of 0.63 and 0.68, and it was wrong: selecting
"high in either replicate" induces range restriction, so correlation drops toward the top even for
genuine signal. Only P8SC happened to rise.

What is diagnostic is **negative** correlation. The criterion was changed to "≥ 0.40 overall and remaining
positive in the top 10%," and the change was made after seeing the numbers. That is permissible here —
this is a QC rule about data usability, not a pre-registered hypothesis criterion — but it
must be stated, not passed over silently.

### Consequence

| arm | status |
|---|---|
| **Replication of our H3K4me1 result** (P1 → P8 → P21) | **Usable.** Can be pre-registered. |
| **Accessibility axis via CUTAC** | **Not usable** from these bigWigs. |

The accessibility arm was the entire reason for looking for the data. It fails on
reproducibility, not on biology.

**Remaining path to accessibility:** the scMultiome ATAC fragment files in the same series — P1, P8,
P70 wildtype, and **P70 deafened**. Those are actual ATAC fragments, aggregatable per cell type with custom
clustering, and not dependent on the CUTAC bigWigs that have now proved unusable. Cost: ~1 GB per
sample and a custom cell-typing pipeline, with the clustering lesson that the hair-cell side must carry
the separation (Ocm 47.3×).

That this was discovered **before** pre-registration and not after is the whole point of measuring
replicate concordance first.

---

## 8. The multiome gate 2026-11-24: fragment files are not fetched

The four multiome `.h5` files were fetched first (199 MB), because a 10x multiome h5 carries **both**
modalities for the same cells — gene expression for cell typing and a peak matrix for accessibility.
The fragment files are 5 GB and are only needed if one wants to call peaks at custom regions. The order
was a deliberate gate: if supporting cells cannot be identified, there is no maturation axis to measure,
and 5 GB would be wasted.

4/4 sha256 OK, both modalities present (`Gene Expression`, `Peaks`), mm10.

### The gate fails

`scripts/gate_multiome_celltypes.py`, driven by gene expression (the clustering lesson), Leiden on
PCA, marker panel per cell type:

| stage | cells | supporting cell | hair cell |
|---|---|---|---|
| P1 | 10,043 | **OK** | **OK** |
| P8 | 9,673 | NO | NO (22 cells) |
| P70 wildtype | **396** | NO | NO |
| P70 deafened | **754** | NO | NO |

### Why — and it is not my criterion that fails

My first criterion was "≥ 3× enrichment over other cells." At P70wt, **all six
clusters** were annotated as supporting cell, making a ratio against others meaningless by construction. It was
therefore worth checking whether the "no" was an artifact. Absolute marker levels:

| stage | cells | Sox2+ | Hes5+ | Pou4f3+ | Atoh1+ | Mpz+ | Epcam/Krt8 > 0.5 |
|---|---|---|---|---|---|---|---|
| P8 | 9,673 | 7.5% | 2.3% | 1.2% | 0.6% | **51.9%** | 24% |
| P70wt | 396 | 15.7% | 0.3% | 0.3% | **0.0%** | 3.3% | **41%** |
| P70deaf | 754 | 30.6% | 0.1% | 0.0% | **0.0%** | 2.9% | **48%** |

The "no" is real, though for a different reason than the criterion implied:

1. **The multiome samples are whole cochlea, not sorted sensory epithelium.** At P8, **51.9% of
   cells are Mpz+** — Schwann cells. Mesenchyme and Schwann dominate. The sensory epithelium is
   a small minority.
2. **At P70 there are no hair cells at all** (Pou4f3 and Atoh1 in 0.0% of cells). There is no
   cell-type axis to measure there.
3. **The cell count is too small.** 396 and 754 cells total, of which Sox2+ is 15.7% and 30.6% — i.e.,
   roughly 60 and 230 candidates respectively. Compare with GSE157398's 1,367 FACS-sorted cells,
   where our own clustering was still rejected twice.

**That Hes5 is absent at P70 is likely expected biology, not an argument.** Hes5 is a
Notch target in neonatal supporting cells and declines with maturation. It must not be used as evidence that
the Sox2+ cells are not supporting cells.

**And an honest boundary:** the authors obviously identified supporting cells in these samples
— that is the basis for their conclusion about deafened mice. That we cannot isolate a usable
population says primarily something about our marker panel and our cell count, not necessarily
about their analysis. The claim here is limited: **with our panel and at these cell counts, it is not
possible to extract a supporting-cell population of usable size.**

### Decision

**The fragment files (~5 GB) are not fetched.** The limitation sits in the cell preparation, not in the
file format — fragments of the same cells solve neither the absence of hair cells at P70 nor the 396
cells.

### Correction of sections 3 and 6 in this document

There I wrote that the scMultiome fragments were "the only remaining path to accessibility at
mature ages" and that "P70-deafened is OtoSwitch's actual target cell — the damaged adult
supporting cell — and it is measured."

**That was too optimistic.** The data exists, but it does not carry that question: 754 cells whole cochlea,
48% non-sensory epithelium, zero hair cells. I wrote that after reading the sample list and the
paper's abstract, before having measured anything in the files. That is exactly the kind of
secondhand optimism that rule 12 exists for.
