"""One-hot encoding without a Python loop over bases. Bit-identical to train_planb.one_hot.

one_hot in train_planb.py loops over every character in the sequence. That was reasonable
when it ran a few thousand times; in a generator run it executes twice per variant, i.e.,
1.6 million times on 1,000 bp each.

Measured on 400 sequences x 1,000 bp (see docs/prestanda.md):

    train_planb.one_hot   62.0 ms
    one_hot_batch          1.6 ms      38x

Encoding is a table lookup, not a computation: hence numpy rather than GPU. Moving it to
the device would add a transfer without removing any work — and the tensor is transferred
there anyway, once, in batch.

train_planb.one_hot is the ground truth: tests/test_encoding.py requires bit-identical
output, including that N and other characters become all-zero and sequences longer than
SEQ_LEN are truncated.
"""

from __future__ import annotations

import numpy as np

SEQ_LEN = 1000
BASES = {"A": 0, "C": 1, "G": 2, "T": 3}

# Lookup table for all 256 byte values: row = base index, 4 = "not a base" (all-zero).
_LUT = np.full(256, 4, dtype=np.uint8)
for _b, _i in BASES.items():
    _LUT[ord(_b)] = _i
    _LUT[ord(_b.lower())] = _i          # one_hot calls .upper() first


def one_hot(seq: str, seq_len: int = SEQ_LEN) -> np.ndarray:
    """(4 x seq_len) float32. N and other characters become all-zero, not a guessed base."""
    b = np.frombuffer(seq.encode("ascii", "replace")[:seq_len], dtype=np.uint8)
    idx = _LUT[b]
    out = np.zeros((5, seq_len), dtype=np.float32)
    out[idx, np.arange(idx.size)] = 1.0
    return out[:4]                       # row 4 is discarded: that is where N landed


def one_hot_batch(seqs: list[str], seq_len: int = SEQ_LEN) -> np.ndarray:
    """(n x 4 x seq_len) float32 for a list of sequences."""
    n = len(seqs)
    out = np.zeros((n, 5, seq_len), dtype=np.float32)
    for k, s in enumerate(seqs):
        b = np.frombuffer(s.encode("ascii", "replace")[:seq_len], dtype=np.uint8)
        idx = _LUT[b]
        out[k, idx, np.arange(idx.size)] = 1.0
    return out[:, :4]


def longest_repeat_batch(seqs: list[str], kmax: int = 60) -> list[int]:
    """Longest substring occurring at least twice, for a LIST of sequences.

    The speedup comes from batching across sequences, not within one. Per-sequence
    vectorization was tried and was SLOWER than the Python loop (84.2 vs 59.0 ms per
    400 sequences, i.e. 0.70x): binary search takes only ~5 iterations, and the set
    loop exits on the first duplicate, so numpy's overhead never pays off.
    See docs/prestanda.md.

    Here k-mers are encoded as base-5 integers — N gets its own digit so "ANA" and
    "ACA" never count as the same repeat — and duplicates are found by sorting each
    row and comparing adjacent entries. Dup(k) is monotonic in k, so the largest k
    with a duplicate is the answer.

    Sequences with repeat >= kmax fall back to the exact scalar version.
    designref.longest_repeat is the ground truth; tests/test_encoding.py requires equality.
    """
    if not seqs:
        return []
    lens = {len(s) for s in seqs}
    if len(lens) != 1 or lens.pop() < 8:
        return [_longest_repeat_small(s, kmax) for s in seqs]
    n = len(seqs[0])
    codes = np.stack([_LUT[np.frombuffer(s.encode("ascii", "replace"), dtype=np.uint8)]
                      for s in seqs]).astype(np.int64)
    out = np.zeros(len(seqs), dtype=int)
    top = min(kmax, n // 2)
    for k in range(4, top + 1):
        win = np.lib.stride_tricks.sliding_window_view(codes, k, axis=1)
        keys = win @ (5 ** np.arange(k, dtype=np.int64))
        keys.sort(axis=1)
        dup = (keys[:, 1:] == keys[:, :-1]).any(axis=1)
        if not dup.any():
            break
        out[dup] = k
    for i in np.nonzero(out >= top)[0]:          # may have a repeat longer than kmax
        out[i] = _longest_repeat_small(seqs[i], 150)
    return [int(v) for v in out]


def longest_repeat(seq: str, kmax: int = 150) -> int:
    """Single sequence. The scalar case delegates to the reference implementation: it wins."""
    return _longest_repeat_small(seq, kmax)


def _longest_repeat_small(seq: str, kmax: int) -> int:
    lo_k, hi_k, best = 4, min(kmax, len(seq) // 2), 0
    while lo_k <= hi_k:
        k = (lo_k + hi_k) // 2
        seen, dup = set(), False
        for i in range(len(seq) - k + 1):
            if seq[i:i + k] in seen:
                dup = True
                break
            seen.add(seq[i:i + k])
        if dup:
            best, lo_k = k, k + 1
        else:
            hi_k = k - 1
    return best
