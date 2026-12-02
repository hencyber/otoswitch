"""Kanoniska k-mer-rakningar.

En 6-mer och dess omvanda komplement ar samma fysiska stalle pa DNA:t och raknas ihop.
Det halverar sardragen ((4^6 + 4^3)/2 = 2080) och gor modellen strangoberoende utan
forstarkning. Rena funktioner, testade mot langsamma referenser - raknefel har flyttar
en hel arm i mal_vs_komposition.py utan att nagot larmar.
"""

from __future__ import annotations

import numpy as np

from .encoding import BASES

_LUT = np.full(256, 255, dtype=np.uint8)
for _b, _i in BASES.items():
    _LUT[ord(_b)] = _i
    _LUT[ord(_b.lower())] = _i


def canonical_map(k: int) -> np.ndarray:
    """index -> kanoniskt index (min av k-meren och dess omvanda komplement)."""
    n = 4**k
    idx = np.arange(n, dtype=np.int64)
    rc = np.zeros(n, dtype=np.int64)
    rest = idx.copy()
    for _ in range(k):
        bas = rest % 4
        rc = rc * 4 + (3 - bas)          # komplement: A<->T (0<->3), C<->G (1<->2)
        rest //= 4
    return np.minimum(idx, rc)


def canonical_index(k: int) -> tuple[np.ndarray, int]:
    """Tat omnumrering av de kanoniska klasserna. Ger (karta, antal sardrag)."""
    kanon = canonical_map(k)
    unika = np.unique(kanon)
    om = np.full(4**k, -1, dtype=np.int64)
    om[unika] = np.arange(len(unika))
    return om[kanon], int(len(unika))


def counts(seqs: list[str], k: int = 6) -> np.ndarray:
    """(n_seq, n_sardrag) kanoniska k-mer-rakningar. k-merer med N hoppas over."""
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
