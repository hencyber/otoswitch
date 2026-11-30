"""Motivskanning som konvolution. Samma traffar som motivberoende.find_hits.

En PWM-skanning ar en konvolution over en one-hot-kodad sekvens: poangen vid position
i ar summan av log-odds for de baser som star dar. `find_hits` i motivberoende.py ar
skriven som en Python-trippelloop, vilket var rimligt nar den korde fyra ganger pa fyra
element - men inte nar den kor 800 000 ganger i en generatorkorning (6,1 ms per
sekvens och motiv-uppsattning, alltsa 1,4 timmar).

Denna modul ger samma svar pa GPU. `find_hits` ar och forblir referensen:
tests/test_motifscan.py kraver EXAKT likhet pa slumpade och naturliga sekvenser, och
den har modulen far inte anvandas om testet faller.

Varfor exakt likhet och inte "tillrackligt nara": traffarna styr dSOX-ablationen och
D9:s kopietal. En skanning som hittar en traff mer eller mindre an referensen flyttar
ett forregistrerat kriterium utan att nagon ser det.
"""

from __future__ import annotations

import numpy as np
import torch

BASES = {"A": 0, "C": 1, "G": 2, "T": 3}
_COMPLEMENT = {0: 3, 1: 2, 2: 1, 3: 0}


def _encode(seq: str) -> tuple[np.ndarray, np.ndarray]:
    """One-hot (4 x L) plus en mask over positioner som INTE ar A/C/G/T."""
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
    """Log-odds for den omvanda komplementara strangen."""
    out = np.empty_like(lo)
    for b, c in _COMPLEMENT.items():
        out[c] = lo[b][::-1]
    return out


def scan(seqs: list[str], lo: np.ndarray, thr: float,
         device: str | None = None) -> list[list[tuple[int, int]]]:
    """Traffar (start, slut) per sekvens, pa nagon av strangarna, sorterade.

    Identisk utdata med motivberoende.find_hits, inklusive att fonster som
    innehaller N hoppas over och att samma koordinat fran bada strangarna
    raknas en gang.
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
    # Ett fonster ar ogiltigt om nagon position i det ar N: glidande summa over masken.
    cs = np.concatenate([np.zeros((bad.shape[0], 1), dtype=int),
                         np.cumsum(bad.astype(int), axis=1)], axis=1)
    n_pos = length - w + 1
    invalid = (cs[:, w:w + n_pos] - cs[:, :n_pos]) > 0

    weights = np.stack([lo, reverse_complement_pwm(lo)]).astype(np.float32)
    # conv1d korrelerar (ingen kernelvandning), vilket ar vad en PWM-skanning gor.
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
    """Andel baser tackta av nagon konsensustraff, per sekvens. Union over motiven."""
    if not seqs:
        return np.zeros(0)
    mask = np.zeros((len(seqs), len(seqs[0])), dtype=bool)
    for lo in los.values():
        thr = frac_of_max * float(lo.max(axis=0).sum())
        for k, hits in enumerate(scan(seqs, lo, thr, device)):
            for a, b in hits:
                mask[k, a:b] = True
    return mask.mean(axis=1)
