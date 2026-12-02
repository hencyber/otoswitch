"""Hanley-McNeils standardfel mot empirisk spridning.

Hela avgorbarhetsanalysen vilar pa att SE(AUROC) ar rimligt vid n_pos = 46. En formel
avskriven ur minnet ar precis det projektregel 6 forbjuder, sa den provas mot en
simulering dar sanningen ar kand: dra om tva normalfordelade populationer manga ganger
och jamfor formelns SE med den uppmatta spridningen.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

from avgorbarhet import halvbredd, hanley_mcneil  # noqa: E402


def empirisk_auroc(pos: np.ndarray, neg: np.ndarray) -> float:
    """AUROC som Mann-Whitney-U, med halv vikt pa bindningar."""
    alla = np.concatenate([pos, neg])
    r = np.argsort(np.argsort(alla, kind="stable"), kind="stable").astype(float) + 1
    # medelrang vid bindningar
    ordn = np.argsort(alla, kind="stable")
    s = alla[ordn]
    i = 0
    while i < len(s):
        j = i
        while j + 1 < len(s) and s[j + 1] == s[i]:
            j += 1
        if j > i:
            r[ordn[i:j + 1]] = np.mean(r[ordn[i:j + 1]])
        i = j + 1
    n1 = len(pos)
    u = r[:n1].sum() - n1 * (n1 + 1) / 2
    return float(u / (n1 * len(neg)))


@pytest.mark.parametrize(("n_pos", "n_neg", "sep"), [(46, 230, 0.9), (46, 44, 0.7),
                                                     (200, 200, 1.2), (46, 3769, 0.5)])
def test_hanley_mcneil_mot_simulering(n_pos, n_neg, sep):
    rng = np.random.default_rng(20261202)
    aucs = np.array([empirisk_auroc(rng.normal(sep, 1, n_pos), rng.normal(0, 1, n_neg))
                     for _ in range(600)])
    empirisk_sd = float(aucs.std(ddof=1))
    formel = hanley_mcneil(float(aucs.mean()), n_pos, n_neg)
    # Hanley-McNeil ar en approximation; kravet ar ratt storleksordning och riktning,
    # inte identitet. 25 % tolerans skiljer "anvandbar" fran "avskriven fel".
    assert abs(formel - empirisk_sd) / empirisk_sd < 0.25, (
        f"formel {formel:.4f} mot empiriskt {empirisk_sd:.4f}")


def test_hanley_mcneil_minskar_med_n():
    a = hanley_mcneil(0.75, 46, 230)
    b = hanley_mcneil(0.75, 460, 2300)
    assert b < a
    # Tio ganger fler i bada klasserna ska ge ungefar en tredjedels standardfel.
    assert 0.25 < b / a < 0.40


def test_hanley_mcneil_perfekt_separation_ger_noll():
    assert hanley_mcneil(1.0, 46, 230) == pytest.approx(0.0, abs=1e-9)


def test_halvbredd():
    assert halvbredd([-0.0798, 0.2470]) == pytest.approx(0.1634, abs=1e-4)
    assert halvbredd([0.1647, 0.2193]) == pytest.approx(0.0273, abs=1e-4)
