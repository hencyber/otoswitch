"""Canonical k-mer counts.

A 6-mer and its reverse complement represent the same physical site on DNA and are
counted together. This halves the feature count ((4^6 + 4^3)/2 = 2080) and makes the
model strand-independent without augmentation. Pure functions, tested against slow
reference implementations — counting errors here would shift an entire arm in
mal_vs_komposition.py without triggering any alarm.
"""

from __future__ import annotations

import numpy as np

from .encoding import BASES

_LUT = np.full(256, 255, dtype=np.uint8)
for _b, _i in BASES.items():
    _LUT[ord(_b)] = _i
    _LUT[ord(_b.lower())] = _i


def canonical_map(k: int) -> np.ndarray:
    """index -> canonical index (minimum of the k-mer and its reverse complement)."""
    n = 4**k
    idx = np.arange(n, dtype=np.int64)
    rc = np.zeros(n, dtype=np.int64)
    rest = idx.copy()
    for _ in range(k):
        bas = rest % 4
        rc = rc * 4 + (3 - bas)          # complement: A<->T (0<->3), C<->G (1<->2)
        rest //= 4
    return np.minimum(idx, rc)


def canonical_index(k: int) -> tuple[np.ndarray, int]:
    """Dense renumbering of canonical classes. Returns (mapping, n_features)."""
    kanon = canonical_map(k)
    unika = np.unique(kanon)
    om = np.full(4**k, -1, dtype=np.int64)
    om[unika] = np.arange(len(unika))
    return om[kanon], int(len(unika))


def counts(seqs: list[str], k: int = 6) -> np.ndarray:
    """(n_seq, n_features) canonical k-mer counts. k-mers containing N are skipped."""
    karta, n_feat = canonical_index(k)
    pot = (4 ** np.arange(k - 1, -1, -1)).astype(np.int64)
    ut = np.zeros((len(seqs), n_feat), dtype=np.float32)
    for i, s in enumerate(seqs):
        b = _LUT[np.frombuffer(s.encode("ascii", "replace"), dtype=np.uint8)]
        if len(b) < k:
            continue
        fonster = np.lib.stride_tricks.sliding_window_view(b, k)
        giltig = (fonster != 255).all(axis=1)
        if not giltig.any():
            continue
        idx = (fonster[giltig].astype(np.int64) * pot).sum(axis=1)
        ut[i] = np.bincount(karta[idx], minlength=n_feat)
    return ut
