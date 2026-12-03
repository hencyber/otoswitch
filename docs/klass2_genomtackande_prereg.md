# Pre-registration: Genome-Wide Class 2 Definition

> *English translation of the original Swedish pre-registration (original timestamped commit preserved in git history). No thresholds, numbers, or criteria were modified.*

**Written:** 2026-11-23, after Part 1 gave NO-GO on n = 2. **Committed before the measurement.**

---

## 1. Why

Part 1 failed on K2: Eh5 and Eh7 shut down, but no more than matched background. The strongest objection to that outcome was **n = 2**. Two elements cannot carry a specificity test.

The paper (PNAS 2024) solved the same problem with a genome-wide set: 6,208 class 2-like peaks around 1,143 early hair-cell genes. This is an attempt to construct the corresponding set and re-run the specificity question with n in the thousands.

---

## 2. What CANNOT Be Reproduced, and Why

Two independent obstacles, both verified against the primary source. They are the reason this cannot be a faithful replication.

### 2.1 There Is No P6 SC ATAC-seq

The paper's metric is `log2FC < −0.5` in **accessibility** between P1 and P6 SC, and the methods cite "previously published HC and SC chromatin accessibility data (15)" where ref 15 = GSE150010.

We examined **all 81 samples** in GSE150010 via GEO (`targ=gsm`) and its three subseries (GSE150000 = 48, GSE150001 = 7, GSE150002 = 26 samples; 48 + 7 + 26 = 81, i.e., complete). **P6SC exists solely as `H3K4me1_CutnRun` and `H3K4me3_CutnRun`. No P6 ATAC-seq exists in the study.**

Fig. 6's legend nevertheless states "Class 2 peaks are selectively accessible in P1 SCs versus P1 HCs and P6 SCs". Either the authors used H3K4me1 at P6 as an accessibility proxy without writing so, or data that were never deposited. **This is a discrepancy in the published documentation, not something we can resolve computationally.** Downloading raw data from SRA does not help: the reads for P6 ATAC do not exist either.

Consequence: the maturation measurement is made on **H3K4me1**, the only mark available at P6. Our figure can therefore not be compared with the paper's 82.5% as if they measured the same thing.

### 2.2 DiffBind Requires Reads, Not Peak Calls

The paper used DiffBind on `log2FC`. GEO deposited **only `.narrowPeak`** for all samples (verified in `!Sample_supplementary_file_1` for ATAC and CUT&RUN samples); BAM and bigWig files do not exist, only raw SRA.

We tried approximating with `signalValue` ratios over a consensus peak set. That gave **27,769 peaks at threshold 0.25 and 22,221 at 2.0** — 3.6–4.5× too many, and almost independent of the threshold. The reason: a peak not *called* in P1HC gets value 0, not its actual coverage, so the log2 ratio becomes huge regardless of threshold. DiffBind counts reads in all consensus peaks and obtains a finite value. **Peak calls cannot emulate DiffBind.**

Local tool inventory: no `bowtie2`, `bwa`, `hisat2`, `macs2`, `samtools`, `bedtools`, or `sra-toolkit` is installed, and 60 GB of free disk space. Realigning from SRA is therefore a separate project — and still does not solve 2.1.

---

## 3. The Definition Used (Our Own, Declared as a Deviation)

A peak is **class 2-like** if all four conditions hold:

1. **Reproducible:** called in both P1SC ATAC replicates (GSM4519366, GSM4519367).
2. **Gene-associated:** the peak midpoint lies within **200 kb** of the TSS of a gene in Dataset S4D (1,142 genes; the paper's 1,143). TSS from `ncbiRefSeqCurated` (mm10), exact `name2` match, strand-aware.
3. **Real peak:** genome-normalized P1SC signal ≥ **0.674** = the median peak signal across all 174,930 P1SC peaks. Excludes the weakest half of calls.
4. **SC-selective:** `log2((P1SC + floor) / (P1HC + floor)) ≥ 0.585` (= 1.5×), using the same floor 0.674 as pseudocount.

The floor is what makes the difference compared to 2.2: instead of pseudocount 0.01 — which turns a missing HC call into an infinite ratio — the median peak signal is used. A peak absent in HC then receives the ratio `(s + 0.674) / 0.674`, which is finite and proportional.

### Why These Specific Numbers

1.5× is the smallest difference that exceeds ATAC replicate noise in this dataset. The median floor is parameter-free — it is the data's own midpoint, not a chosen number.

**The calibration has been performed, and what it rested on must be explicit:** threshold choices were tested against (a) the set size landing in the same order of magnitude as the paper's 6,208, and (b) the two positive and two negative controls in Section 4 coming out right. It does **not** touch H3K4me1 or any maturation metric. The result is **4,567 peaks** (0.74× the paper's 6,208).

Moreover, the outcome is not knife-edge: Eh5/Eh7 are included and Eh1/Eh3 are excluded across **all** tested thresholds (ratio 0.585–2.0 × floor 0.674–1.348, eight combinations, n from 157 to 4,567).

---

## 4. Validation Gates

The set must pass these before M1–M3 may be interpreted.

**V1 (positive control, outcome already known):** `Eh5` and `Eh7` must be included. They are the canonical class 2 enhancers; a definition that excludes them does not generalize them. **Known: both included.**

This condition sank an earlier proposal. A binary rule ("called in both P1SC replicates, in neither P1HC replicate") yielded 4,060 peaks but **excluded both Eh5 and Eh7**, because P1HC replicate 2 has a weak call (signalValue 2.87 and 2.15, respectively) where P1SC has 37.4/25.2 and 46.5/28.4 — 13× and 21× higher. A binary presence rule is hostage to the peak caller's threshold in the weakest replicate. That rule was therefore rejected before anything was measured.

**V2 (negative control, outcome already known):** `Eh1` and `Eh3` must **not** be included. In ATAC they are open in both P1SC and P1HC (SC 11–23, HC 7–14) and thus not SC-selective — consistent with Fig. 6's legend, where class 1 is defined by closing at P6, not by HC selectivity. **Known: both excluded.**

*(This corrects a statement in Part 1, where I described class 1 as "hair-cell enhancers that were never SC-active." That applies to ATOH1 binding, not accessibility.)*

**V3 (blind):** the SOX2 motif (JASPAR `MA0143.5`) must occur in class 2-like peaks **significantly more often than in matched background** (permutation test, 1,000 resamples, p < 0.01). The paper reports SOX as the top-ranked motif in mouse class 2 peaks and SOX motifs in **over 60%** of them; Dataset S5B gives Sox3 consensus in 65.08% (4,040 / 6,208) and Sox2 consensus in 42.98% (2,668 / 6,208). Our frequency is reported against these figures.

*This has not been computed.* Motif scanning: PWM log-odds against background frequency 0.25 per base, threshold 80% of maximum score, both strands, `mm10.fa`.

**V3 fails if** the SOX2 frequency in our set sits at background level. Then the definition has captured SC-selective peaks without the trans-code that makes class 2 class 2, and the set is not the paper's set under another name — it is something else. In that case that is reported, and M1–M3 are not interpreted as an outcome about class 2.

---

## 5. Primary Question: Criteria M1–M3

Metric: `log2(P1SC / P6SC)` and `log2(P1SC / P21cSC)` in **H3K4me1**, genome-normalized per replicate file, pseudocount 0.01, as in `src/otoswitch/maturity.py`.

**Matched background:** for each class 2-like peak, a background peak is drawn from the reproducible P1SC peaks that are **not** class 2-like, **caliber-matched** on P1SC-H3K4me1 level within ±25% (not decile — that was the error in Part 1) and on the same chromosome. Seed `RANDOM_SEED = 20261122`.

### M1 — the set closes more than matched background

The median of `log2(P1SC/P6SC)` in class 2-like peaks must exceed the background median, by permutation test (1,000 permutations of group labels), **p < 0.01**.

*This criterion fails if* the medians coincide. Then class 2-like peaks shut down at the same rate as any reproducible P1SC peak with the same H3K4me1 level, and "class 2" is not a property that predicts decommissioning — merely a label for SC-selective accessibility. That is a completely plausible outcome: Part 1 showed that 64% of all P1SC peaks around these genes decline, and with such a high background rate little remains to separate.

### M2 — the difference is large enough to matter

The median difference against matched background must be **≥ 0.5 log2 units**.

*This criterion fails if* the difference is statistically significant but vanishingly small. At n ≈ 4,500 almost any difference becomes significant; the p-value alone says nothing about magnitude. The 0.5 cutoff is the paper's own threshold for calling a peak "lost accessibility" — the smallest change they themselves treated as real.

### M3 — the effect sits in gene association, not in SC selectivity

Control set: peaks satisfying conditions 1, 3, and 4 (reproducible, real, SC-selective) but lying **> 500 kb** from every S4D TSS. Class 2-like peaks must shut down **more** than this set, permutation test p < 0.01.

*This criterion fails if* distal SC-selective peaks shut down just as much. Then we are measuring "SC-selective accessibility disappears during maturation" — a general phenomenon — and proximity to an early hair-cell gene adds nothing. That would be the same flaw as Part 1's K2, only with larger n, and it is the objection that actually has to be answered.

### Go / No-Go

- **Go:** V3 passes and M1, M2, M3 pass.
- **Partial:** V3 passes, M1 and M2 pass, M3 fails → shutdown is real and sufficiently large, but not specific to class 2. Reported as such.
- **No-Go:** V3 fails, or M1 fails.

No thresholds are adjusted after the run. No third definition. If this fails, Part 1's NO-GO stands as the project's verdict on the maturation axis in H3K4me1, and the next step requires data that do not exist (H3K27ac at P6/P21) — not another analysis of the same files.

---

## 6. Reporting

JSON to `results/`: the four definition conditions with their numbers, set size, V1–V3, M1–M3, actual matching quality (background H3K4me1 median vs. targets), permutation distributions, all sha256 hashes, genome build, git commit, timestamp. Plus `docs/klass2_genomtackande_resultat.md`, including any failing criteria.
