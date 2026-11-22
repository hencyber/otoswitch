"""AlphaGenome 2-prediktioner med disk-cache.

Cachen finns av två skäl: API-kvoten är ändlig, och ett resultat ska gå att räkna om
utan nytt nätanrop. Cachenyckeln innehåller allt som påverkar svaret.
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
    """Hämtar AG2:s predikterade ATAC och binnar till samma raster som facit."""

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
        """Medelvärde över AG2:s ATAC-spår, binnat till BIN_SIZE."""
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
        # Tillitsnivån följer med varje prediktion och får aldrig tappas bort.
        self.imputation_modes.update(track.metadata.imputation_mode.unique().tolist())

        # Medelvärde över spåren (ENCODE paired-ended och single-ended), sedan binning.
        values = np.asarray(track.values, dtype=float).mean(axis=1)
        n_bins = (end - start) // BIN_SIZE
        binned = values[: n_bins * BIN_SIZE].reshape(n_bins, BIN_SIZE).mean(axis=1)

        np.save(path, binned)
        return binned
