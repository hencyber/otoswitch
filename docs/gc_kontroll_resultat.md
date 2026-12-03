# Results: The Exclusivity Signal Is More Than GC Content

**Pre-registration:** `docs/gc_kontroll_prereg.md`, commit `47199c7`.
**Run:** 2026-11-25. **Outcome: THE SIGNAL IS MORE THAN GC.** All three criteria pass.

---

## Summary

| set | sequence AUROC | GC AUROC |
|---|---|---|
| unmatched (2,637 peaks) | 0.8614 [0.8474; 0.8745] | 0.2168 [0.1996; 0.2336] |
| **GC-matched (680 pairs)** | **0.7723** [0.7462; 0.7972] | **0.4993** [0.4680; 0.5272] |

When GC content is held constant, the sequence AUROC drops from 0.8614 to **0.7723** — a loss of
0.089. What remains sits far above chance, with lower CI bound 0.7462.

**My heaviest objection to the previous result therefore did not hold.** GC contributes, but the
exclusivity signal is not base composition in disguise.

---

## Outcome Against Pre-Registration

| criterion | requirement | measured | outcome |
|---|---|---|---|
| **G1** matching works | GC AUROC in [0.45; 0.55] | **0.4993** | **PASS** |
| **G2** signal survives | ≥ 0.65, lower CI > 0.55 | **0.7723**, lower 0.7462 | **PASS** |
| **G3** canonicals hold | above median among GC-matched | Eh5 **85.0th**, Eh7 **96.7th** | **PASS** |

### Matching, Verified and Not Assumed

680 pairs out of 769 possible. Median GC **0.4495 in both classes**, largest pairwise difference
**0.004**. GC's own AUROC came out to 0.4993 — essentially a coin flip. G1 existed precisely so
this would be verified rather than assumed.

### The Canonical Elements Are Not Found on Their Base Composition

| element | GC | score | median among GC-matched | n GC-matched | percentile |
|---|---|---|---|---|---|
| Eh5 | 0.4290 | 0.8426 | 0.7056 | 499 | **85.0** |
| Eh7 | 0.4330 | 0.8926 | 0.6947 | 516 | **96.7** |

Compared against ~500 peaks with nearly identical GC content, they still rank high. The classifier
therefore does not find them because of unusual composition.

---

## What This Means

The conclusion in `exklusivitet_resultat.md` — that AP3's safety arm is buildable — **stands, and
now stands stronger** because its stated weakness has been tested rather than merely noted.

Still, the qualification remains in practical form: **GC explains 0.089 of AUROC.** A design
optimizer rewarded for exclusivity can still gain something by lowering GC content. It is no
longer a threat to the conclusion, but it is a requirement on the pipeline:

> Design candidates must be compared against natural Class 2 enhancers **at matched GC content**,
> and the exclusivity score must rise within that constraint. That rule is now motivated by a
> measurement, not by a suspicion.

---

## Limitations

1. **The model is trained on unmatched data.** It was thus allowed to learn GC as a shortcut and
   still retained 0.7723 without it. A model trained directly on GC-matched data could be better —
   that is the follow-up, not this test.
2. **680 pairs of 769.** 89 exclusive peaks lacked a GC match within ±0.005 and were excluded.
   They are systematically those with the most extreme GC content, making the matched set slightly
   narrower than the full distribution.
3. **One negative tissue.** Whole forebrain, as before. Exclusivity against brain is not
   exclusivity against everything.
4. **No mechanism.** We now know something beyond GC exists. What it is — motifs, repetitive
   structure, dinucleotide patterns — is untested. A motif analysis of what distinguishes
   exclusive from promiscuous strong enhancers is the natural next step.
5. **No MPRA.** The model can screen, not validate.

## Files

- `results/gc_kontroll_20261125-023640.json`
- `scripts/gc_kontroll.py`
- Model unchanged: `results/exklusivitet/model_best.pt` (epoch 2)
