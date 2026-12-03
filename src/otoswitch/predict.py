"""AlphaGenome 2 predictions with disk cache.

The cache exists for two reasons: API quota is finite, and any result must be
recomputable without another network call. The cache key includes everything that
affects the response.
"""

from __future__ import annotations

import hashlib
import os

import numpy as np

from .config import BIN_SIZE, CACHE, GENOME_BUILD


def _key(condition: str, chrom: str, start: int, end: int) -> str:
    raw = f"{GENOME_BUILD}|{condition}|{chrom}:{start}-{end}|ATAC"
    return hashlib.sha256(raw.encode()).hexdigest()[:24]


class Predictor:
    """Fetches AG2's predicted ATAC and bins it to the same grid as the ground truth."""

    def __init__(self) -> None:
        from alphagenome.models.v2 import dna_client

        self._dc = dna_client
        api_key = os.environ.get("ALPHA_GENOME_API_KEY")
        if not api_key:
            raise RuntimeError("ALPHA_GENOME_API_KEY saknas i miljön.")
        self._model = dna_client.create(api_key)
        self.model_version = __import__("alphagenome").__version__
        CACHE.mkdir(parents=True, exist_ok=True)
        self.n_api_calls = 0
        self.imputation_modes: set[str] = set()

    def atac(self, condition: str, chrom: str, start: int, end: int) -> np.ndarray:
        """Mean across AG2's ATAC tracks, binned to BIN_SIZE."""
        path = CACHE / f"{_key(condition, chrom, start, end)}.npy"
        if path.exists():
            return np.load(path)

        from alphagenome.data import genome

        out = self._model.predict_interval(
            interval=genome.Interval(chromosome=chrom, start=start, end=end),
            organism=self._dc.Organism.MUS_MUSCULUS,
            condition=condition,
            requested_outputs=[self._dc.OutputType.ATAC],
        )
        self.n_api_calls += 1

        track = out.atac
        # The confidence tier travels with every prediction and must never be dropped.
        self.imputation_modes.update(track.metadata.imputation_mode.unique().tolist())

        # Mean across tracks (ENCODE paired-ended and single-ended), then binning.
        values = np.asarray(track.values, dtype=float).mean(axis=1)
        n_bins = (end - start) // BIN_SIZE
        binned = values[: n_bins * BIN_SIZE].reshape(n_bins, BIN_SIZE).mean(axis=1)

        np.save(path, binned)
        return binned
