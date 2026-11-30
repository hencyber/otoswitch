"""One-hot-kodning utan Python-loop over baser. Bitidentisk med train_planb.one_hot.

one_hot i train_planb.py loopar over varje tecken i sekvensen. Det var rimligt nar den
korde nagra tusen ganger; i en generatorkorning kors den tva ganger per variant, alltsa
1,6 miljoner ganger pa 1 000 bp vardera.

Matt pa 400 sekvenser x 1 000 bp (se docs/prestanda.md):

    train_planb.one_hot   62,0 ms
    one_hot_batch          1,6 ms      38x

Kodningen ar en tabellslagning, inte en berakning: darfor numpy och inte GPU. Att flytta
den till enheten skulle lagga till en overforing utan att ta bort nagot arbete - och
tensorn ska dit anda, en gang, i batch.

train_planb.one_hot ar facit: tests/test_encoding.py kraver bitidentisk utdata, inklusive
att N och andra tecken blir all-noll och att sekvenser langre an SEQ_LEN klipps.
"""

from __future__ import annotations

import numpy as np

SEQ_LEN = 1000
BASES = {"A": 0, "C": 1, "G": 2, "T": 3}

# Uppslagstabell for alla 256 bytevarden: rad = basindex, 4 = "ingen bas" (all-noll).
_LUT = np.full(256, 4, dtype=np.uint8)
for _b, _i in BASES.items():
    _LUT[ord(_b)] = _i
    _LUT[ord(_b.lower())] = _i          # one_hot gor .upper() forst


def one_hot(seq: str, seq_len: int = SEQ_LEN) -> np.ndarray:
    """(4 x seq_len) float32. N och andra tecken blir all-noll, inte en gissad bas."""
    b = np.frombuffer(seq.encode("ascii", "replace")[:seq_len], dtype=np.uint8)
    idx = _LUT[b]
    out = np.zeros((5, seq_len), dtype=np.float32)
    out[idx, np.arange(idx.size)] = 1.0
    return out[:4]                       # rad 4 slangs: dar hamnade N


def one_hot_batch(seqs: list[str], seq_len: int = SEQ_LEN) -> np.ndarray:
    """(n x 4 x seq_len) float32 for en lista sekvenser."""
    n = len(seqs)
    out = np.zeros((n, 5, seq_len), dtype=np.float32)
    for k, s in enumerate(seqs):
        b = np.frombuffer(s.encode("ascii", "replace")[:seq_len], dtype=np.uint8)
        idx = _LUT[b]
        out[k, idx, np.arange(idx.size)] = 1.0
    return out[:, :4]
