"""motifscan.scan maste ge EXAKT samma traffar som motivberoende.find_hits.

Traffarna styr dSOX-ablationen och D9:s kopietal. En skanning som hittar en traff mer
eller mindre an referensen flyttar ett forregistrerat kriterium utan att nagon ser det.
Darfor likhet, inte likhet "inom rimliga granser".
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "src"))

from otoswitch import motifscan  # noqa: E402

motivberoende = pytest.importorskip("motivberoende")
MOTIF_DIR = ROOT / "data" / "motifs"
FRAC = 0.80


def _los() -> dict[str, np.ndarray]:
    idx = MOTIF_DIR / "index.json"
    if not idx.exists():
        pytest.skip("motivfiler saknas")
    return {name: motivberoende.pwm_logodds(
        json.loads((MOTIF_DIR / meta["file"]).read_text())["pfm"])
        for name, meta in json.loads(idx.read_text())["factors"].items()}


def _random_seqs(n: int, length: int, seed: int, with_n: bool = False) -> list[str]:
    rng = np.random.default_rng(seed)
    alpha = list("ACGTN") if with_n else list("ACGT")
    p = [0.24, 0.24, 0.24, 0.24, 0.04] if with_n else None
    return ["".join(rng.choice(alpha, length, p=p)) for _ in range(n)]


@pytest.mark.parametrize("length", [300, 1000])
def test_identisk_med_find_hits_slumpad(length: int) -> None:
    seqs = _random_seqs(12, length, seed=1)
    for name, lo in _los().items():
        thr = FRAC * float(lo.max(axis=0).sum())
        fast = motifscan.scan(seqs, lo, thr, device="cpu")
        for s, got in zip(seqs, fast, strict=True):
            assert got == motivberoende.find_hits(s, lo, thr), name


def test_identisk_med_n_i_sekvensen() -> None:
    """Fonster som innehaller N ska hoppas over, inte behandlas som nollrader."""
    seqs = _random_seqs(8, 300, seed=2, with_n=True)
    for lo in _los().values():
        thr = FRAC * float(lo.max(axis=0).sum())
        for s, got in zip(seqs, motifscan.scan(seqs, lo, thr, device="cpu"),
                          strict=True):
            assert got == motivberoende.find_hits(s, lo, thr)


def test_identisk_vid_lag_troskel() -> None:
    """Lag troskel ger manga traffar och provar avdupliceringen mellan strangarna."""
    seqs = _random_seqs(6, 300, seed=3)
    for lo in _los().values():
        thr = 0.50 * float(lo.max(axis=0).sum())
        for s, got in zip(seqs, motifscan.scan(seqs, lo, thr, device="cpu"),
                          strict=True):
            assert got == motivberoende.find_hits(s, lo, thr)


def test_konsensus_hittas() -> None:
    """Den starkaste sekvensen ska ge en traff vid full troskel."""
    for lo in _los().values():
        cons = "".join("ACGT"[i] for i in lo.argmax(axis=0))
        seq = "A" * 50 + cons + "A" * 50
        thr = FRAC * float(lo.max(axis=0).sum())
        hits = motifscan.scan([seq], lo, thr, device="cpu")[0]
        assert (50, 50 + lo.shape[1]) in hits


def test_coverage_matchar_union_av_traffar() -> None:
    seqs = _random_seqs(5, 300, seed=4)
    los = _los()
    cov = motifscan.coverage(seqs, los, FRAC, device="cpu")
    for k, s in enumerate(seqs):
        mask = np.zeros(len(s), dtype=bool)
        for lo in los.values():
            thr = FRAC * float(lo.max(axis=0).sum())
            for a, b in motivberoende.find_hits(s, lo, thr):
                mask[a:b] = True
        assert cov[k] == pytest.approx(mask.mean())


def test_kortare_an_motivet_ger_inga_traffar() -> None:
    lo = next(iter(_los().values()))
    thr = FRAC * float(lo.max(axis=0).sum())
    assert motifscan.scan(["ACGT"], lo, thr, device="cpu") == [[]]


def test_tom_lista() -> None:
    lo = next(iter(_los().values()))
    assert motifscan.scan([], lo, 0.0, device="cpu") == []
