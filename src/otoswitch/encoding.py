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


def longest_repeat_batch(seqs: list[str], kmax: int = 60) -> list[int]:
    """Langsta delstrang som forekommer minst tva ganger, for en LISTA sekvenser.

    Vinsten ligger i att batcha over sekvenser, inte inom en. En per-sekvens-
    vektorisering provades och blev LANGSAMMARE an Python-loopen (84,2 mot 59,0 ms
    per 400 sekvenser, alltsa 0,70x): binarsokningen gor bara ~5 varv, och mangdloopen
    avbryter vid forsta dubletten, sa numpys uppstartskostnad vinner aldrig igen.
    Se docs/prestanda.md.

    Har kodas k-merna som heltal i bas 5 - N far egen siffra, sa "ANA" och "ACA"
    aldrig raknas som samma upprepning - och dubletter hittas genom att sortera
    varje rad och jamfora granngrannar. Dup(k) ar monoton i k, sa storsta k med
    dublett ar svaret.

    Sekvenser med upprepning >= kmax faller tillbaka pa den exakta skalarversionen.
    designref.longest_repeat ar facit; tests/test_encoding.py kraver likhet.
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
    for i in np.nonzero(out >= top)[0]:          # kan ha langre upprepning an kmax
        out[i] = _longest_repeat_small(seqs[i], 150)
    return [int(v) for v in out]


def longest_repeat(seq: str, kmax: int = 150) -> int:
    """En sekvens. Skalarfallet gar till referensimplementationen: den vinner."""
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
