# Results: `O1`'s Failure Was **Not** My Winsorization

Pre-registration `df0f12d`, scripts `883f8ab` (training) and `e31c58c` (evaluation), both committed before the run. Result: `results/malvarianter_eval_20261203-144818.json`. Genome build **mm10**. Held-out: `chr4`/`chr19`. `chr6`/`chr18` untouched.

**Overall outcome:** `P1` **FAIL**, `P2` **FAIL**, `P3a` **FAIL**, `P3b` **FAIL**, `P4` **PASS**.

Four failures, and each failure answers its question. Two of three candidate explanations for `O1` are now **ruled out**.

---

## 1. Main Numbers

GSE157398 (different lab), `10,228` peaks on `chr4`/`chr19`. Cell split anchored against the stored numbers and identical: `455` SC / `455` HC, `105,254` peaks.

| arm | ensemble ρ | per seed |
|---|---:|---|
| **`A_deras`** | **+0.4696** | +0.4580 / +0.4366 / +0.4521 |
| `B_winsor` | +0.4282 | +0.4181 / +0.4081 / +0.3973 |
| `C_rat` | +0.4275 | +0.4210 / +0.3997 / +0.4007 |
| `D_bgkorr` | +0.4097 | +0.3881 / +0.3833 / +0.3937 |

## 2. `P2` — **Winsorization Was Innocent**. That Was the Question Driving the Run

`ρ(C_rat) − ρ(B_winsor)` = **`−0.0008`** [−0.0074, +0.0048].

The CI is tight and centered on zero. Removing winsorization changes nothing measurable.

The pre-registered failure scenario stated: *"This criterion fails if winsorization has no measurable effect. Then it was a harmless intervention, and `P1`'s outcome is entirely about the ground truth."* That is exactly what happened, and the interpretation is therefore pre-registered rather than post hoc.

**Consequence:** `O1`'s conclusion is **not** an artifact of my asymmetry. That candidate is struck from the untested list, and `docs/omtraning_resultat.md` requires no correction on that point.

## 3. `P1` — The Clean Ground-Truth Comparison Confirms `O1`, More Strongly

`ρ(C_rat) − ρ(A_deras)` = **`−0.0421`** [−0.0504, −0.0328]. No intervention on either side.

`O1` measured `−0.0226` with the winsorized arm. Without intervention the deficit becomes **larger**, not smaller. Our own coverage is thus a worse training target, and it was all along.

The seeds' ranges do not overlap (`A`: `0.4366`–`0.4580`, `C`: `0.3997`–`0.4210`), and none of the nine pairwise comparisons go in `C`'s favor.

## 4. `P3` — Background Correction Makes It **Worse**, Not Better

| comparison | paired difference |
|---|---|
| `D_bgkorr` − `C_rat` | **`−0.0181`** [−0.0258, −0.0107] |
| `D_bgkorr` − `A_deras` | **`−0.0598`** [−0.0697, −0.0498] |

The hypothesis motivated by `O1` — that MACS2's local `lambda` correction removes a lab-specific component, and that our own background correction would therefore transfer better — is **refuted**. `D_bgkorr` is the worst of all four arms.

The second candidate is thus also ruled out.

## 5. `P4` — All Four Arms Are Genuine Cell-Type Predictors *(Mandatory)*

| arm | naive | wrong contrast | GC | permutation |
|---|---:|---:|---:|---:|
| `A_deras` | +0.4456 | +0.4959 | +0.6072 | −0.0076 |
| `B_winsor` | +0.4005 | +0.5509 | +0.5666 | −0.0007 |
| `C_rat` | +0.3809 | +0.5621 | +0.5658 | −0.0001 |
| `D_bgkorr` | +0.3508 | +0.5856 | +0.5466 | +0.0155 |

Every arm beats all four of its controls. None of them is a generic openness detector, so `P1`–`P3` are about cell-type specificity rather than general accessibility.

## 6. `P5` — Seed Spread Is Small Enough That the Criteria Are Decidable

| arm | mean | sd | span |
|---|---:|---:|---:|
| `A_deras` | +0.4489 | 0.0111 | 0.0214 |
| `B_winsor` | +0.4078 | 0.0104 | 0.0209 |
| `C_rat` | +0.4071 | 0.0120 | 0.0213 |
| `D_bgkorr` | +0.3884 | 0.0052 | 0.0104 |

The spread (`sd 0.005`–`0.012`) is smaller than every effect being decided (`0.018`–`0.060`), except `P2`'s — and `P2`'s outcome *is* that there is no effect, which is consistent.

The spread is larger than in the previous run (`0.0022` for `A`), which is worth noting: it depends on which set is held out, not only on the arm.

## 7. Secondary: The Pattern from `O3` Repeats Across All Three Coverage Arms

On the `35,710` held-out windows, without criterion:

| arm | vs. their ground truth | vs. our ground truth |
|---|---:|---:|
| `A_deras` | +0.4067 | +0.4392 |
| `B_winsor` | **+0.4248** | **+0.4753** |
| `C_rat` | **+0.4266** | **+0.4740** |
| `D_bgkorr` | +0.4151 | +0.4683 |

**Every** coverage-trained arm beats `A_deras` within the dataset, against **both** ground truths — and performs worse across the lab boundary. `O3` was thus not a property of a particular preprocessing treatment but of the coverage target as such, and it is now measured across three independent variants.

## 8. What Therefore Stands

**Two of three candidates are ruled out by measurement:**

1. ~~Asymmetric winsorization~~ — `P2`: `−0.0008` [−0.0074, +0.0048]. Innocent.
2. ~~Lab-specific background removable by local correction~~ — `P3a`: `−0.0181`. Correction makes it worse.
3. **Peak anchoring** remains as the only named, untested candidate. The consensus windows are defined from their peak calls, so our ground truth lives on their coordinate selection (`docs/sjalvgranskning.md` item 6, `ρ` drop `0.1057`).

**A new hypothesis follows from `P3` failing, and it is named as untested.** If it is not background normalization that gives `signalValue` its transferability, the closest candidate is its **thresholding** — that MACS2 discards signal below `p < 0.01` entirely rather than scaling it down. Our coverage keeps everything, including what in another lab is noise. That would be testable with a thresholded coverage target, and requires its own pre-registration.

**What does not change:**

- `planb` remains the project's oracle. No swap.
- `radata_matrix.parquet` is used solely as an evaluation ground truth. `R1`–`R3` in `docs/radata_resultat.md` stand.
- The 30 candidates are not rescored; the oracle is unchanged.
- `orakel_300` remains `NO-GO`.
- `chr6`/`chr18` are untouched, budget stands at two uses. `chr3`/`chr16` and `chr4`/`chr19` are spent as held-out sets.

## 9. And an Honest Boundary

Three runs in a row (`O1`, the diagnosis, this one) have now given more precise answers about *why* a training target performs worse, without making the oracle better. Each step ruled out an explanation, which is real science but diminishing returns.

**What binds the project is not computation.** It is the absence of an accessibility measurement in mature cochlear supporting cells: `P21_SC_CUTAC` gives replicate `ρ = 0.2667`, and our own best is `0.3832`. No architecture, no training target, and no bootstrap solves that. `docs/projektlage_20261202.md` Section 6 stands unchanged as the project's actual next step.
