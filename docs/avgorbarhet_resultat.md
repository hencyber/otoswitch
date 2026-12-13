# Decidability: Did `orakel_300`'s NO-GO Carry Information?

**Result JSON:** `results/avgorbarhet_20261202-155026.json`

Written 2026-12-02. **No new run, no model, no GPU** — pure arithmetic on numbers already sitting
in `results/orakel_300_eval_20261202-150245.json`. Script: `scripts/avgorbarhet.py`, formula
validated against simulation in `tests/test_avgorbarhet.py`.

The question is not whether `O1 Arm B` and `O3` failed. They did. The question is whether the
outcome carried information, or whether the criteria had a resolution coarser than the effect they
were supposed to detect. A criterion of the latter kind fails regardless of how good the model is,
and fixing the model after such an outcome is fixing the wrong thing.

**The outcome does not change.** `NO-GO` stands. The pre-registration requires all four criteria to
pass, and one of them failed in a way that is decided. What changes is **what is worth doing next**.

---

## 1. `O1 Arm B`: The Criterion Could Not Be Decided

| arm | n | effect (model − naive) | half-width 95% CI | excludes zero |
|---|---:|---:|---:|---|
| `arm_A` peak-anchored | 6,513 | **+0.1915** | 0.0273 | yes |
| **`arm_B_300`** | **263** | +0.0810 | **0.1634** | **no** |
| `arm_B_300_raw_diag` | 1,738 | +0.1403 | 0.0682 | yes |

Precision scales as `1/√n`, and that is **tested, not assumed**: extrapolated from `n = 1,738` to
`n = 263` gives predicted half-width `0.1754` vs measured `0.1634` (ratio `0.931`).

At `n = 263`, an effect of at least **`+0.1634`** was therefore required to exclude zero.

What effect was the arm supposed to look for? The project has already measured it. The
random-region arm (item 6, `docs/slumpregioner_resultat.md`) showed that the margin over the naive
arm **halves** outside peak-anchored windows: `+0.0884` peak-anchored vs `+0.0461` random, a factor
of `0.521`. Applied to Arm A's measured `+0.1915`, that gives an expected effect in Arm B of
**`+0.0999`**.

> **The criterion required 1.64 times the effect it was constructed to detect.**

It thus could not have passed even if the model had performed exactly as well outside peaks as the
project's own measurement predicts. `FAIL` says nothing about the oracle.

For `80%` power at effect `+0.0999`, **`n = 1,659`** reproducible windows are required. The run
yielded `263` out of `20,000` random windows (`1.31%`), which corresponds to roughly **`126,000`**
random windows to draw — `6.3×` what was used.

## 2. `O3`: One Genuine Failure, One Undecidable, and One Margin Within Its Own Noise

Standard errors per Hanley & McNeil (1982) at the actual set sizes. `M_PERSIST_TEST` has **`46`**
sequences — all of `O3` rests on them.

| subtest | AUROC | requirement | n pos/neg | SE | 95% CI | interpretation |
|---|---:|---:|---:|---:|---|---|
| **`vs_K_slump_300`** | 0.7474 | ≥ 0.85 | 46/230 | 0.0439 | [0.661; **0.833**] | **genuine FAIL** — CI excludes requirement |
| `vs_K_blandad_300` | 0.8250 | ≥ 0.80 | 46/230 | 0.0390 | [0.749; 0.901] | PASS, but `0.64 SE` — unresolved |
| `vs_M_TRANSIENT_TEST` | 0.7347 | ≥ 0.65 | 46/44 | 0.0525 | [0.632; 0.838] | PASS, `1.61 SE` |
| **`vs_BRAIN_open`** | 0.6343 | ≥ 0.70 | 46/3769 | 0.0444 | [0.547; **0.721**] | **undecidable** — CI contains requirement |

## 3. What `NO-GO` Actually Rests On

Of the five sub-requirements that decided the outcome, **one** is informative:

> The oracle cannot separate mature persistent cochlear supporting-cell enhancers from GC-matched
> closed sequences. `AUROC = 0.7474`, and the `95% CI` does not reach the requirement `0.85`.

This is the same barrier the AP3 v3 audit pointed to from the other side: genuine `M_PERSIST` cores
receive `P21cSC = 0.120` in the four-channel oracle, *lower* than GC-matched random sequences
(`0.378`). Two independent measurements, same wall.

The other four sub-requirements do not contribute: two could not be decided at their `n`, one
passed within its own standard error, and `O1 Arm B` required more than the effect there is to
find.

**Practical consequence.** Expanding `Arm B` to `126,000` random windows or enlarging the brain set
is wasted effort as long as the `K_slump` separation remains. The only sub-requirement that carries
information is also the only one pointing to a real property of the model, and that is where the
next effort should go. Fixing the undecidable arms first would be optimizing against measurement
noise.

**What this is not.** It is not a reason to re-run `O1` or `O3` with a larger `n` and call the
outcome approved. `NO-GO` stands. A future test of an improved oracle is a new pre-registration
with `n` set in advance from the calculation above — not a re-run of a failed criterion until it
flips. Item 9 of the self-audit (optional stopping) exists because that temptation is real.

## 4. Lesson: Rule 13 Must Be Calculated Forward

Project Rule 13 requires a concrete failure scenario per criterion. `O1` and `O3` had those,
well-written and in good faith. What was missing was a number for what effect the criterion could
**resolve** at the `n` it would actually receive.

That calculation takes a few minutes, requires no data, and can be done **before** the threshold is
locked: estimate `n`, estimate the effect from the project's prior measurements, and verify that
the requirement lies below that effect with margin. If it does not, the criterion is not testable
and must not be locked.

So far, precision has been checked post-hoc every time it was checked at all — `D11`, `D11′`,
`U3′`. This is the same calculation moved to the right point in time.
