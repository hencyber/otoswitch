# Pre-Registration: Is the Exclusivity Signal Anything More Than GC Content?

> *English translation of the original Swedish pre-registration (original timestamped commit preserved in git history). No thresholds, numbers, or criteria were modified.*

**Written:** 2026-11-25, prior to measurement. **Committed before the first run.**

---

## 1. The Objection to Be Tested

The exclusivity test (`afa5d9f`) yielded AUROC **0.8614** and the conclusion that AP3's safety arm
is buildable. In the same report I wrote that the heaviest objection is GC content:

| arm | information content |
|---|---|
| sequence | 0.3614 |
| **GC content alone** | **0.2832** |

GC thus accounts for nearly four-fifths of the sequence's information content. *"Exclusive"* is to
a substantial extent *"not GC-rich."*

**Leaving that as a caveat is not enough.** The consequence is concrete: an optimizer rewarded for
exclusivity can reach it by lowering GC content, without the sequence becoming CNS-silent in a
cell. If the signal is *purely* GC, the safety arm is not buildable — and the conclusion in
`exklusivitet_resultat.md` must be retracted.

---

## 2. The Design

The classifier is **not retrained**. The same model (`results/exklusivitet/model_best.pt`, epoch 2)
is evaluated on a subset where **GC content carries zero information by construction**.

**GC-matched pairing.** For each exclusive peak in the test set, a promiscuous peak with GC
content within **±0.005** (0.5 percentage points) is sought. Each promiscuous peak is used at most
once. Pairs with no match are excluded. Seed `RANDOM_SEED = 20261122`.

The result is a balanced set where GC's own AUROC should sit near 0.5 — which is verified, not
assumed.

---

## 3. Criteria

### G1 — Matching Works

GC content's AUROC in the matched set must lie in **[0.45; 0.55]**.

*This criterion fails if* matching did not remove the GC information. Then G2 is not
interpretable, and the result says nothing. Control criterion, not hypothesis.

### G2 — The Sequence Signal Survives

The sequence classifier's AUROC in the matched set must be **≥ 0.65** with 95% bootstrap CI
(1,000 resamples) whose lower bound **exceeds 0.55**.

*This criterion fails if* AUROC drops toward 0.5 when GC is held constant. Then the exclusivity
signal was essentially base composition, a design optimizer can reach high scores by lowering GC
without gaining anything biologically, and **the conclusion that AP3's safety arm is buildable
must be retracted.**

The 0.65 threshold is the same as E1's, set for the same reason: the question is whether the
signal exists, not whether it is strong. The requirement that the lower CI exceed 0.55 is added
here because 0.5 is what must be excluded.

### G3 — The Canonical Elements Hold

Eh5 and Eh7 must lie above the median among the peaks in the test set that have **GC content
within ±0.02 of their own**.

*This criterion fails if* their high scores in the main test came from having unusual GC content.
Then the classifier found them for the wrong reason.

### Outcomes

- **The signal is more than GC:** G1, G2, and G3 pass. The exclusivity conclusion stands, and the
  design pipeline needs the GC constraint as a precaution rather than as a rescue.
- **Partial:** G2 passes, but G3 fails → signal exists overall, but not at the elements that
  matter most.
- **Retracted:** G2 fails → the exclusivity result was GC in disguise.
  `docs/exklusivitet_resultat.md` is marked with a retraction, and AP3's safety arm is not
  buildable with this method. The next step would then be to retrain on GC-matched data and see
  whether anything remains at all.

No thresholds are adjusted after the run.

---

## 4. What I Already Know

That GC alone gives information content 0.2832 vs sequence's 0.3614. I do **not** know how much
remains when GC is held constant — no stratified or matched evaluation has been performed.

The difference 0.3614 − 0.2832 = 0.078 is **not** a preview of the outcome: information content is
not additive, and a matched set can yield either more or less than the difference suggests.

## 5. What the Test Does Not Decide

1. **The model was trained on unmatched data** and may have learned GC as a shortcut. A weak
   outcome means *this* model does not carry more than GC — not necessarily that sequence does
   not. Retraining on matched data is the follow-up, not this test.
2. **One negative tissue**, as before.
3. **No mechanism.** A positive outcome says that something beyond GC exists, not what it is.
