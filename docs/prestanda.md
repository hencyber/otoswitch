# Performance: Where the Time Goes, and Which Device Is Actually Fastest

Rule 14 requires that device choice be measured and that the numbers be recorded. These are the numbers.

**Measured:** 2026-11-30, RTX 4070 Laptop (8 GB), 400 sequences per call.

---

## The profile that started this

The second AP3 run was CPU-bound: `nvidia-smi` showed **0%** GPU utilization while
the process sat at 100% of one core. The model resided on `cuda` the whole time (1,078 MiB allocated) —
the problem was that the CPU could not feed it fast enough.

Per 400 sequences, i.e., one eighth of a search step:

| step | time | share |
|---|---|---|
| **motif scanning, 8 motifs, Python loop** | **2,745.5 ms** | **81.2%** |
| ablation (`replace` + `find_hits`) | 223.0 ms | 6.6% |
| `dinuc_fill` (300 bp) | 130.9 ms | 3.9% |
| motif scanning, 8 motifs, numpy | 118.8 ms | 3.5% |
| `longest_repeat` | 68.2 ms | 2.0% |
| `one_hot` (1,000 bp) | 62.0 ms | 1.8% |
| **model forward (400 × 1,000, GPU)** | **31.8 ms** | **0.9%** |
| `gc` | 1.9 ms | 0.1% |

**The work already on GPU was 0.9% of the time.** The GPU was not idle because work
sat on the wrong device, but because 99% of the time was spent in Python loops that never left the CPU.

---

## Device choice: GPU did not always win

### Motif scanning (`otoswitch.motifscan`)

400 sequences × 8 motifs, both strands:

| | time | vs Python |
|---|---|---|
| Python triple loop (`find_hits`) | 2,228 ms | — |
| **numpy** | **137 ms** | **16.3×** |
| cuda | 173 ms | 12.9× |

**`cuda` is slower than numpy here.** The convolution is too small — 8 kernels on 300 positions —
so transfer to the device and the remaining Python loop over hits dominate. I had
claimed that a PWM scan is "exactly what the GPU is for"; the measurement said otherwise.

The gain lay in **removing the loop**, not in switching hardware. At larger batches or more
motifs the picture may change, and then it must be re-measured at the batch size actually used.

### One-hot encoding (`otoswitch.encoding`)

400 sequences × 1,000 bp with 4% N:

| | time | |
|---|---|---|
| `train_planb.one_hot` (loop over characters) | 42.3 ms | — |
| **`one_hot_batch`** (table lookup) | **3.6 ms** | **11.8×** |

Over a full run: 2.8 min → 0.2 min. Encoding is a table lookup, not a computation, so
it belongs on CPU — the tensor has to go to the device anyway, once, in batch. Moving the lookup to
GPU would add a transfer without removing work.

---

## What cannot be moved

| | why |
|---|---|
| `dinuc_fill` (131 ms) | a Markov chain: each base depends on the previous one. Cannot be vectorized without changing the random stream, which would change every previously reported ΔSOX. |
| `longest_repeat` (68 ms) | binary search over k-mer sets. Vectorizable with hashing, but 2% of time — not worth the risk yet. |
| model calls (32 ms) | already on GPU. |

---

## Safety: exact equality, proven by test

Both faster implementations keep their reference as ground truth in the test suite, and the requirement is
**bit-identical** — not "within reasonable bounds." Intermediate results drive pre-registered criteria:
one motif hit more or less shifts D9's copy number and ΔSOX ablation without anyone noticing.

| module | reference | test | covers |
|---|---|---|---|
| `otoswitch.motifscan` | `motivberoende.find_hits` | `tests/test_motifscan.py`, 8 tests | 300 and 1,000 bp, sequences with N, low threshold (deduplication across strands), consensus hit, coverage metric, shorter than motif, empty list |
| `otoswitch.encoding` | `train_planb.one_hot` | `tests/test_encoding.py`, 11 tests | 300/999/1,000/1,500 bp, N becomes all-zero, lowercase, unexpected characters, clipping, zero-padding, batch vs one-by-one, empty batch |

Neither is used by a run that has already started. Rule 14 item 4: never swap
measurement implementation mid-run — finish the run, swap, run the next.

## Wired in 2026-11-30, with equality proven at two levels

`designref.py` and `generera.py` now use `otoswitch.encoding` and `otoswitch.motifscan`.
The device choice is `SCAN_DEVICE = "cpu"`, with the measurement written in the source code — rule 14 item 2.

**Level 1, components:** 19 tests require bit-identical output against `motivberoende.find_hits`
and `train_planb.one_hot` respectively.

**Level 2, full pipeline.** I ran the old and new code side by side and compared
output field by field:

| | old | new | output |
|---|---|---|---|
| `designref.py`, 4,378 cores | — | **14.2 s** | **bit-identical** against the committed reference from before the switch |
| `generera.py --dry-run` | 16.3 s | **7.3 s** | **JSON and shortlist identical** |

The comparison was done by fetching the old `generera.py` from git, running both with the same seed, and
diffing result JSON (all fields except timestamp and commit) as well as the shortlist CSV. Zero difference.

The dry run's 2.2× underestimates the gain: it is dominated by startup — model loading and
flank fetching that reads all twelve narrowPeak files — whereas motif scanning is 81% of time
only in a full run.

## Measured effect on the generator run

The projection above said "~12 min." The measured runtime was **11 min 6 s** (17:27:39–17:38:45),
vs the first D9 run's **~1.5 h** — i.e., roughly **8×**. Same budget, same seed.

**But the number landed right partly for the wrong reason.** The projection accounted only for motif scanning
and `one_hot`. Once scanning disappeared, the next item rose to the surface:

| per 400 sequences | share of `shape()` after switch |
|---|---|
| motif scanning (numpy) | 118.8 ms | 64% |
| **`longest_repeat`** | **68.2 ms** | **36%** |

`longest_repeat` was **2.0%** of the old profile, and I left it alone with the justification
"not worth the risk yet." That justification no longer holds: `shape()` now costs
187 ms × 8 variants × 250 steps ≈ **6.2 min** out of the 11, of which just over two are in `longest_repeat`.

### And vectorization was the wrong answer twice over

Measured on 400 sequences × 300 bp, seven repetitions, same data:

| | time | |
|---|---|---|
| `designref.longest_repeat` (Python, ground truth) | 59.0 ms | — |
| per sequence, numpy | **84.2 ms** | **0.70× — slower** |
| **batch over sequences** | **22.9 ms** | **2.58×** |

The first version I wrote vectorized *within* a sequence: sliding window, matmul,
`np.unique`, per call. It became **slower** than the Python loop. The reason is that binary search
only takes ~5 iterations and the set loop exits at the first duplicate — numpy's per-call
startup overhead never pays for itself on 300 elements.

The gain lay in batching **across** sequences: 400 × 300 codes in base 5 at once, sorting each
row, comparing neighbors. The rejected version is not in the code, only in this table and in the
module's docstring — but the measurement is worth keeping, because it is the third example the same day
that "vectorize" and "faster" are not the same thing.

`longest_repeat` for a single sequence now delegates to the reference implementation, because that
wins in that case.

The lesson is general enough to be worth writing down: **a profile is only valid for the
implementation it was measured on.** Fixing the bottleneck turns the next item into the bottleneck, and a share
that was negligible can become dominant without the code changing.

## Reproducibility, which fell out for free

The run with the new code yielded the **exact** same result as run 2 with the old code:

| | |
|---|---|
| result JSON | identical in all fields except one (see below) |
| shortlist's 50 rows | **identical** |
| `alla_*.parquet`, 1,200 rows | **identical** |

The only field that differed was `reference_json_sha256` — and that was a bug in the meter, not in
the measurement. `designref.json` carries its own timestamp and git commit, so **the file hash changes on
every reference run even when every threshold value is unchanged**. Checked: the two
reference runs differ in precisely `git_commit` and `timestamp_utc`, and a sha256 over the
`reference` tree is identical (`ce8de55dcdcfb593…`).

A provenance check that always triggers is read by no one. `generera.py` therefore now logs
`reference_content_sha256` over the `reference` tree, which changes only when a threshold value actually
changes. The file hash is kept, but is no longer what one compares.
