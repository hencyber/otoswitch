"""Motif scanning as convolution. Same hits as motivberoende.find_hits.

A PWM scan is a convolution over a one-hot-encoded sequence: the score at position i is
the sum of log-odds for the bases present there. `find_hits` in motivberoende.py is
written as a triple Python loop, which was reasonable when it ran four times on four
elements — but not when it runs 800,000 times in a generator run (6.1 ms per sequence
and motif set, i.e., 1.4 hours).

This module gives the same answer on GPU. `find_hits` is and remains the reference:
tests/test_motifscan.py requires EXACT equality on random and natural sequences, and
this module must not be used if that test fails.

Why exact equality rather than "close enough": hits drive the dSOX ablation and D9's
copy count. A scan that finds one hit more or fewer than the reference shifts a
pre-registered criterion without anyone noticing.
"""

from __future__ import annotations

import numpy as np
import torch

BASES = {"A": 0, "C": 1, "G": 2, "T": 3}
_COMPLEMENT = {0: 3, 1: 2, 2: 1, 3: 0}


def _encode(seq: str) -> tuple[np.ndarray, np.ndarray]:
    """One-hot (4 x L) plus a mask over positions that are NOT A/C/G/T."""
    s = seq.upper()
    x = np.zeros((4, len(s)), dtype=np.float32)
    bad = np.zeros(len(s), dtype=bool)
    for i, ch in enumerate(s):
        j = BASES.get(ch)
        if j is None:
            bad[i] = True
        else:
            x[j, i] = 1.0
    return x, bad


def reverse_complement_pwm(lo: np.ndarray) -> np.ndarray:
    """Log-odds for the reverse-complement strand."""
    out = np.empty_like(lo)
    for b, c in _COMPLEMENT.items():
        out[c] = lo[b][::-1]
    return out


def scan(seqs: list[str], lo: np.ndarray, thr: float,
         device: str | None = None) -> list[list[tuple[int, int]]]:
    """Hits (start, end) per sequence, on either strand, sorted.

    Identical output to motivberoende.find_hits, including skipping windows containing N
    and counting the same coordinate from both strands once.
    """
    if not seqs:
        return []
    dev = device or ("cuda" if torch.cuda.is_available() else "cpu")
    w = lo.shape[1]
    lens = {len(s) for s in seqs}
    if len(lens) != 1:
        return [scan([s], lo, thr, dev)[0] for s in seqs]
    length = lens.pop()
    if length < w:
        return [[] for _ in seqs]

    enc = [_encode(s) for s in seqs]
    x = torch.from_numpy(np.stack([e[0] for e in enc])).to(dev)
    bad = np.stack([e[1] for e in enc])
    # A window is invalid if any position in it is N: sliding sum over the mask.
    cs = np.concatenate([np.zeros((bad.shape[0], 1), dtype=int),
                         np.cumsum(bad.astype(int), axis=1)], axis=1)
    n_pos = length - w + 1
    invalid = (cs[:, w:w + n_pos] - cs[:, :n_pos]) > 0

    weights = np.stack([lo, reverse_complement_pwm(lo)]).astype(np.float32)
    # conv1d computes cross-correlation (no kernel flip), which is what a PWM scan does.
    scores = torch.nn.functional.conv1d(
        x, torch.from_numpy(weights).to(dev)).cpu().numpy()

    out: list[list[tuple[int, int]]] = []
    for k in range(len(seqs)):
        hits = set()
        for strand in (0, 1):
            ok = (scores[k, strand] >= thr) & ~invalid[k]
            for i in np.nonzero(ok)[0]:
                hits.add((int(i), int(i) + w))
        out.append(sorted(hits))
    return out


def coverage(seqs: list[str], los: dict[str, np.ndarray], frac_of_max: float,
             device: str | None = None) -> np.ndarray:
    """Fraction of bases covered by any consensus hit, per sequence. Union over motifs."""
    if not seqs:
        return np.zeros(0)
    mask = np.zeros((len(seqs), len(seqs[0])), dtype=bool)
    for lo in los.values():
        thr = frac_of_max * float(lo.max(axis=0).sum())
        for k, hits in enumerate(scan(seqs, lo, thr, device)):
            for a, b in hits:
                mask[k, a:b] = True
    return mask.mean(axis=1)
