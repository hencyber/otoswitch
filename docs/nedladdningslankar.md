# Links to Download Manually

These sources block automated fetching (Cloudflare and reCAPTCHA respectively). In a regular
browser they work directly. I have not attempted to bypass the protections.

Status below: **verified** = I received HTTP 200 with an honest client identity.
**Blocked** = bot protection responded; should work in a browser.

---

## STATUS 2026-11-22: all sources checked

All files below have now been downloaded and inspected. **The cell-type labels are not
published anywhere.** What was found instead:

- The supplement's methods section: cells were FACS-sorted on tdTomato (supporting cells) and GFP
  (hair cells) — decisive for interpretation, see `extern_validering_revidering.md`
- The authors' own marker panel in `Seurat_pipeline.R` (Otof, Slc26a5, Insm1, Ikzf2)
- Their eleven scRNA cell types: MES, SAT, PC/DC/IBC, END, SCH, HC, latSC, PRO, medSC, RF, IMM
- The clustering: SnapATAC leiden, resolution 0.2, seed 10 → six scATAC clusters

No barcodes, no cluster tables, no cluster-specific peak files. The word "barcode"
appears zero times in the supplement.

The PNAS 2025 paper produced **no new sequencing data** and reused the same code — no
new annotation there either.

**Only remaining path: email the authors.**

## 1. What we needed: the cell-type labels

The paper behind GSE157398 clustered the scATAC data and calls cluster 1 hair cells and cluster 2
supporting cells. If those labels are found, the external validation becomes a genuine
hair-cell-vs-supporting-cell comparison instead of supporting-cell-vs-others.

They are not in GEO and not in the authors' GitHub repo. Two places remain to check:

| what | link | status |
|---|---|---|
| **Supplemental Material (PDF, 3.6 MB)** | <https://pmc.ncbi.nlm.nih.gov/articles/instance/8494220/bin/supp_gr.271080.120_Supplemental_Material_.pdf> | blocked |
| **Supplemental Code (ZIP, 37.5 kB)** | <https://pmc.ncbi.nlm.nih.gov/articles/instance/8494220/bin/supp_gr.271080.120_Supplemental_Code.zip> | blocked |
| Publisher supplement index | <https://genome.cshlp.org/lookup/suppl/doi:10.1101/gr.271080.120/-/DC1> | verified (200) |
| Paper in PMC | <https://pmc.ncbi.nlm.nih.gov/articles/PMC8494220/> | blocked |

**Look for:** a file mapping cell barcodes (e.g., `AAACGAAAGCGTGTTT-1`) to cluster
or cell type, or cluster-specific peak files such as `P2_scATACseq_cluster1_peaks.narrowPeak`.

Place whatever you find in `data/raw/GSE157398/`.

## 2. Already fetched — no need to download again

| what | where |
|---|---|
| scATAC peaks, barcodes, matrix (Apex) | `data/raw/GSE157398/` |
| ATAC ground truth, 8 files | `data/raw/GSE150010/` |
| PNAS supplements | `data/raw/pnas2024/` |
| mm10 genome | `data/raw/genome/` |

## 3. Checked and empty — do not look here

| what | link | what was there |
|---|---|---|
| GEO series supplement | <https://ftp.ncbi.nlm.nih.gov/geo/series/GSE157nnn/GSE157398/suppl/> | only `GSE157398_RAW.tar` and `filelist.txt` — no cluster files |
| Authors' code | <https://github.com/shuzwang/P2_cochlea> | only R scripts plus three reference files |
| Code repo as ZIP | <https://github.com/shuzwang/P2_cochlea/archive/refs/heads/master.zip> | verified (200), same content |

## 4. If none of this yields the labels

Email the authors. Corresponding author on the paper is **Joerg Waldhaus**, University of
Michigan; first author **Shuze Wang**. Ask for cluster membership per barcode for
the scATAC data in GSE157398, or the cluster-specific peak files.

That is a reasonable request — they have published everything else openly, and intermediate steps are omitted
mostly out of habit, not reluctance.

## 5. Also worth fetching: the second paper

GSE157398 is also linked to PNAS 2025, *"Retinoic acid receptor assembly dynamics governs
dual functions in cochlear organogenesis"* (doi 10.1073/pnas.2426739122, PMC12232719). It may
contain a newer annotation of the same data.

<https://pmc.ncbi.nlm.nih.gov/articles/PMC12232719/>
