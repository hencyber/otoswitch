"""Tester för binning av uppmätt ATAC.

Binningen avgör vad varje siffra i AP1 betyder. En tyst off-by-one här hade förskjutit
hela jämförelsen mot modellen utan att något såg konstigt ut.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from otoswitch.measured import NARROWPEAK_COLS, peaks_to_bins


def peaks(*rows: tuple[str, int, int, float]) -> pd.DataFrame:
    records = [{"chrom": c, "start": s, "end": e, "name": ".", "score": 0, "strand": ".",
                "signalValue": v, "pValue": 0.0, "qValue": 0.0, "peak": -1}
               for c, s, e, v in rows]
    # columns= behovs for att en tom DataFrame annars saknar kolumner helt
    return pd.DataFrame(records, columns=NARROWPEAK_COLS)


class TestPeaksToBins:
    def test_empty_gives_all_zeros(self):
        out = peaks_to_bins(peaks(), "chr1", 0, 1000, bin_size=100)
        assert out.shape == (10,) and np.all(out == 0)

    def test_single_peak_lands_in_right_bin(self):
        # Topp vid 250-280 ligger helt inom bin 2 (200-299).
        out = peaks_to_bins(peaks(("chr1", 250, 280, 5.0)), "chr1", 0, 1000, bin_size=100)
        assert out[2] == 5.0
        assert np.all(np.delete(out, 2) == 0)

    def test_peak_spanning_bins_fills_all_of_them(self):
        out = peaks_to_bins(peaks(("chr1", 150, 350, 3.0)), "chr1", 0, 1000, bin_size=100)
        np.testing.assert_allclose(out[1:4], [3.0, 3.0, 3.0])
        assert out[0] == 0 and out[4] == 0

    def test_overlapping_peaks_take_max_not_sum(self):
        df = peaks(("chr1", 100, 200, 2.0), ("chr1", 120, 180, 7.0))
        out = peaks_to_bins(df, "chr1", 0, 1000, bin_size=100)
        assert out[1] == 7.0, "overlappande toppar ska ge max, inte summa"

    def test_other_chromosome_is_ignored(self):
        out = peaks_to_bins(peaks(("chr2", 250, 280, 9.0)), "chr1", 0, 1000, bin_size=100)
        assert np.all(out == 0)

    def test_peak_outside_window_is_ignored(self):
        out = peaks_to_bins(peaks(("chr1", 5000, 5100, 9.0)), "chr1", 0, 1000, bin_size=100)
        assert np.all(out == 0)

    def test_peak_clipped_at_window_start(self):
        """Topp som börjar före fönstret får inte ge negativa index."""
        out = peaks_to_bins(peaks(("chr1", 900, 1100, 4.0)), "chr1", 1000, 2000, bin_size=100)
        assert out[0] == 4.0 and np.all(out[1:] == 0)

    def test_peak_clipped_at_window_end(self):
        out = peaks_to_bins(peaks(("chr1", 1900, 2500, 4.0)), "chr1", 1000, 2000, bin_size=100)
        assert out[-1] == 4.0 and np.all(out[:-1] == 0)

    def test_offset_window_indexes_relative_to_start(self):
        """Bin 0 ska vara fönstrets början, inte kromosomens."""
        out = peaks_to_bins(peaks(("chr1", 64_000_100, 64_000_150, 6.0)),
                            "chr1", 64_000_000, 64_001_000, bin_size=100)
        assert out[1] == 6.0

    @pytest.mark.parametrize("bin_size", [1, 50, 128, 1000])
    def test_bin_count_matches_window(self, bin_size):
        out = peaks_to_bins(peaks(), "chr1", 0, 10_000, bin_size=bin_size)
        assert len(out) == 10_000 // bin_size
