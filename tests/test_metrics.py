"""Tester för AP1:s mått.

Varje test jämför mot ett svar som är uträknat för hand eller följer av en matematisk
egenskap — aldrig mot vad koden råkar producera idag.
"""

from __future__ import annotations

import numpy as np
import pytest

from otoswitch.metrics import beats_control, bootstrap_ci, log_ratio, norm, spearman


class TestNorm:
    def test_mean_becomes_one(self):
        assert norm(np.array([1.0, 2.0, 3.0])).mean() == pytest.approx(1.0)

    def test_known_values(self):
        # medelvärde 2 -> varje element delas med 2
        np.testing.assert_allclose(norm(np.array([1.0, 3.0])), [0.5, 1.5])

    def test_all_zero_does_not_divide_by_zero(self):
        out = norm(np.zeros(5))
        assert np.all(out == 0) and np.all(np.isfinite(out))

    def test_scale_invariance(self):
        x = np.array([1.0, 4.0, 7.0])
        np.testing.assert_allclose(norm(x), norm(x * 1000))


class TestLogRatio:
    def test_identical_profiles_give_zero(self):
        x = np.array([1.0, 5.0, 2.0])
        np.testing.assert_allclose(log_ratio(x, x), np.zeros(3), atol=1e-12)

    def test_antisymmetric(self):
        a, b = np.array([1.0, 4.0]), np.array([3.0, 1.0])
        np.testing.assert_allclose(log_ratio(a, b), -log_ratio(b, a), atol=1e-12)

    def test_known_doubling(self):
        # Efter normalisering: a=[0.5,1.5], b=[1.0,1.0]. Med liten pseudoräknare
        # blir kvoterna ~0.5 och ~1.5 -> log2 ~ -1 och ~0.585.
        out = log_ratio(np.array([1.0, 3.0]), np.array([2.0, 2.0]), pseudocount=1e-12)
        np.testing.assert_allclose(out, [-1.0, np.log2(1.5)], atol=1e-6)

    def test_depth_invariance(self):
        """Samma biologi, dubbelt sekvensdjup, ska ge samma kvot.

        Detta är hela skälet till att vi normaliserar: qc_peaks.csv visade 2.6x
        skillnad i biblioteksstorlek mellan prover.
        """
        a, b = np.array([1.0, 3.0, 2.0]), np.array([2.0, 2.0, 4.0])
        np.testing.assert_allclose(log_ratio(a, b), log_ratio(a * 10, b), atol=1e-9)

    def test_zero_bin_stays_finite(self):
        out = log_ratio(np.array([0.0, 2.0]), np.array([1.0, 1.0]))
        assert np.all(np.isfinite(out))


class TestSpearman:
    def test_perfect_monotonic_is_one(self):
        x = np.arange(10.0)
        assert spearman(x, x**3) == pytest.approx(1.0)

    def test_reversed_is_minus_one(self):
        x = np.arange(10.0)
        assert spearman(x, -x) == pytest.approx(-1.0)


class TestBootstrapCI:
    def test_deterministic_with_same_seed(self):
        x = np.random.default_rng(0).normal(size=200)
        y = x + np.random.default_rng(1).normal(size=200)
        a = bootstrap_ci(x, y, np.random.default_rng(42), n_boot=100)
        b = bootstrap_ci(x, y, np.random.default_rng(42), n_boot=100)
        assert a == b

    def test_ci_brackets_point_estimate(self):
        rng = np.random.default_rng(7)
        x = rng.normal(size=300)
        y = x + rng.normal(size=300)
        lo, hi = bootstrap_ci(x, y, np.random.default_rng(3), n_boot=300)
        assert lo < spearman(x, y) < hi

    def test_uncorrelated_ci_includes_zero(self):
        rng = np.random.default_rng(11)
        lo, hi = bootstrap_ci(rng.normal(size=400), rng.normal(size=400),
                              np.random.default_rng(5), n_boot=300)
        assert lo < 0 < hi


class TestBeatsControl:
    def test_clear_win(self):
        assert beats_control((0.40, 0.55), (0.05, 0.15), 0.10)

    def test_overlap_is_not_a_win(self):
        assert not beats_control((0.18, 0.25), (0.12, 0.21), 0.16)

    def test_strong_negative_control_counts(self):
        """En kontroll på -0.39 bär lika mycket information som +0.39.

        Utan absolutbelopp hade torrkörningens lever/hjärna-arm (rho = -0.395)
        felaktigt räknats som svag, och Test 1 hade sett ut att passera.
        """
        assert not beats_control((0.27, 0.54), (-0.53, -0.24), -0.395)

    def test_control_without_ci_uses_point_estimate(self):
        assert beats_control((0.30, 0.45), None, 0.01)
        assert not beats_control((0.30, 0.45), None, 0.35)
