# Code Audit 2026-11-24: Six Findings, Fixed, Everything Recomputed

**Scope:** `src/otoswitch/` and `scripts/`. Six confirmed findings, all fixed.
All maturation analyses have been recomputed with corrected code.

**One pre-registered outcome changed.** That stands first, because it must not be buried.

---

## 1. The replication outcome changed: NOT REPLICATED → PARTIALLY REPLICATED

| criterion | before fix | after fix |
|---|---|---|
| R1 direction replicates | −0.0412, **p = 0.011** → **FAIL** | −0.0481, **p = 0.0030** → **PASS** |
| R2 magnitude | 0.041 → FAIL | 0.048 → **FAIL** |
| R3 gene association | +0.020, p = 0.088 → FAIL | +0.012, p = 0.216 → **FAIL** |
| **Outcome** | **EJ REPLIKERAT** | **DELVIS REPLIKERAT** |

**The thresholds in `a982bb0` are unchanged.** What changed is the implementation of two
bugs (findings 1 and 4 below). R1 required p < 0.01 and stood at 0.011 — right above the cutoff.
With corrected code, it stands at 0.0030.

### What it means, without spin

**The direction replicates. The magnitude does not.**

Our original finding was that class 2-like peaks lose *less* H3K4me1 than matched background,
with a difference of −0.262. In GSE224563 the difference is −0.048: the same sign, **2.7 times below**
the pre-registered R2 window [0.131; 0.524]. And R3 fails more clearly than before (p = 0.216
vs 0.088).

So: that class 2-like peaks do not lose *more* than background is now confirmed in two datasets
from two labs. That the difference is as large as −0.262 is not — that figure is
specific to GSE150010.

That is a **more precise** conclusion than yesterday's "not replicated," and it points the same way as
the synthesis's main point: the premise predicts faster decommissioning at class 2, and neither
dataset shows it.

### Why this is not post-hoc rescue

The line for being honest about this: I changed **code**, not thresholds, and I changed it
because an audit found two real bugs — one of which (asymmetric reproducibility)
meant the code did not even implement the condition stated in the pre-registration. Fixing
that brings the code *to* the pre-registration, not away from it.

Still, the outcome crossed a threshold, and it must be read with that knowledge. Anyone who
distrusts the change can run both versions: `9875559` has the old code, `HEAD` the new,
and all thresholds are in `a982bb0`.

---

## 2. The six findings

### Finding 1 — `maturity.py:69`: the full region was not measured

`n = (end - start) // bin_size` silently ignored everything after the last full bin: on average
**10.9%** of each class 2-like peak, at most **49.7%**. Eh5 (1,096 bp) was measured as 1,000 bp.
A 199 bp peak was measured as 100 bp, and 263 of the peaks are under 200 bp.

**Fix:** bins are rounded up. The `hit` filter prevents anything outside the region from being counted.
Seven tests in `tests/test_maturity.py`, including that a peak sitting only in the tail is now seen.

### Finding 2 — `maturity.py:70`: narrow region produced silent NaN

A region narrower than `bin_size` gave `n = 0`, an empty profile, and `.mean()` on it gave NaN with
a RuntimeWarning. NaN causes K1–K3 to FAIL, which **looks like a negative scientific
outcome instead of a data error**.

**Fix:** `max(1, …)`, so a profile is never empty. Regression tests for 99 bp and 0 bp.

### Finding 3 — `criteria.py:43`: NaN produced invalid JSON

`json.dumps` writes NaN as bare `NaN`, which is not valid JSON. `jq` interprets it as
null; JavaScript and R reject the file. Reachable via K3 as soon as the median at P1 does not exceed
P21. The project's reports are meant to become the preprint's tables.

**Fix:** `_jsonable()` converts non-finite numbers to `null`, recursively through `detail`.
Verified: all four new reports pass `jq -e`.

### Finding 4 — `klass2_genomtackande.py:151`: reproducibility was asymmetric

The condition "called in both P1SC replicates" was implemented as "called in replicate 1 and
overlapping something in replicate 2." The set therefore depended on file order in a module constant:
**81,980** reproducible peaks with `GSM4519366` first, **92,441** with `GSM4519367` first.
A peak in replicate 2 missing from replicate 1 could never enter.

**Fix:** `consensus_reproducible()` in `maturity.py` builds the union, merges overlapping
intervals, and requires overlap in all replicates — symmetric by construction. Seven tests,
including that the result is identical regardless of order.

### Finding 5 — `run_experiment_criteria.py:88`: duplicated code gave two answers

The script re-implemented `maturity._profile` with different edge handling. The same quantity got
two values: H3K27ac at Eh5 became +3.455 through the runner but +3.55 standalone.

**Yesterday I described that discrepancy as "a binning detail" and "a reasonable
consistency check." That was wrong** — it was two implementations of the same thing, one of which
was buggy. After the fix, the runner gives **+3.551 and +4.140**, identical to the standalone
measurement.

**Fix:** the runner calls the shared function.

### Finding 6 — `gate_multiome_celltypes.py:94`: NaN ratio with a single cluster

`v[~m].mean()` on a single cluster gives NaN, and `NaN >= MIN_RATIO` is False — so the gate
would have reported "EJ" for an uncomputable value. The same kind of false negative that rule 12
exists for, hidden because warnings are silenced in the file.

**Fix:** the ratio becomes `None`, is reported as "kvot ej beräkningsbar", and `identifiable()`
explicitly distinguishes uncomputable from failed.

---

## 3. What the recomputation gave

### Genome-wide class 2 — all conclusions unchanged

| | before | after |
|---|---|---|
| class 2-like peaks | 4,567 | **4,378** |
| V3 SOX2 enrichment | 35.3% vs 26.3% | **37.6% vs 28.9%**, p = 0.0010 |
| M1 difference | −0.262 | **−0.248** |
| M3 difference | +0.106 | +0.092, p = 0.0010 |
| secondary P21c | −0.060 | −0.041 |
| **outcome** | NO-GO (M1 fails) | **NO-GO (M1 fails)** |

V1, V2, V3 pass; M1, M2 fail; M3 passes. Unchanged.

### Maturation axis part 1 — unchanged

K1 PASS, K2 FAIL, K3 PASS → **GROUND TRUTH DOES NOT HOLD**. Eh7 has 91.3% (was 91.5%) of its
decline complete by P6. The S4D fraction with log2(P1/P6) > 0.5 moves from 64.3% to **65.4%**.

### Rule 12 check — unchanged

Eh5 moves from the 71.5th to the **76.0th** percentile, Eh7 from 90.5 to **90.0**. Both remain below
95. K2's FAIL stands.

### Criteria runner — now consistent

K0 passes with median **+0.5438** (was +0.4878; the change comes from both the
truncation fix and the smaller peak set). Eh5 +3.551 and Eh7 +4.140 now match the
standalone measurement exactly.

---

## 4. Summary

The bugs were real. Five of six changed no conclusions — numbers shifted by 0.01–0.02
log2 units, which is reassuring: the outcomes did not rest on the bugs.

The sixth did. Replication R1 lay 0.001 above its threshold and now lies below it.
The conclusion became more precise, not more favorable: **the direction replicates, the magnitude does not.**

The cell-type axis is untouched by all of this — it runs through `measured.py`, where windows are evenly
divisible (524288/128 = 4096) and no truncation occurs.

**Test suite:** 31 → **85 tests**. New: 22 in `tests/test_maturity.py`, 32 in
`tests/test_criteria.py`. All green, lint clean.
