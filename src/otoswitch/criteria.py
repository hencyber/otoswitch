"""Pre-registered criteria K0-K4 for the experiment in docs/experiment_som_saknas.md.

Pure functions, no files and no I/O — so they can be tested against known answers.

Each criterion carries its **failure scenario** in code (rule 13). The report can
therefore never display an outcome without also showing what the criterion would have
caught. This is intentional: a threshold without a concrete scenario is a guess with
authority.

The thresholds here match the specification and are not changed when data arrive.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

# Pre-registered thresholds (docs/experiment_som_saknas.md section 6)
K1_MIN_MEDIAN = 0.0
K2_MIN_MARGIN = 0.5          # the paper's own cutoff for "lost accessibility"
K3_MIN_FRACTION = 0.5
P_MAX = 0.01
N_PERM_DEFAULT = 1_000


def _jsonable(v):
    """Make a value safe for json.dumps: NaN and inf become None, recursively for dicts/lists."""
    if isinstance(v, bool) or v is None or isinstance(v, str):
        return v
    if isinstance(v, (int, np.integer)):
        return int(v)
    if isinstance(v, (float, np.floating)):
        return float(v) if np.isfinite(v) else None
    if isinstance(v, dict):
        return {k: _jsonable(x) for k, x in v.items()}
    if isinstance(v, (list, tuple, np.ndarray)):
        return [_jsonable(x) for x in v]
    return v


@dataclass
class Outcome:
    """Outcome of a criterion, paired with its failure scenario."""

    name: str
    passed: bool
    value: float
    threshold: float
    failure_scenario: str
    detail: dict = field(default_factory=dict)

    def __str__(self) -> str:
        return (f"{'PASS' if self.passed else 'FAIL'}  {self.name}: "
                f"{self.value:+.4f} (krav {self.threshold:+.3f})")

    def as_dict(self) -> dict:
        """Serializable form. Non-finite numbers become None, not NaN.

        `json.dumps` writes NaN as bare `NaN`, which is not valid JSON under RFC 8259:
        jq interprets it as null, whereas JavaScript's JSON.parse and R's jsonlite reject
        the entire file. Since reports in results/ are meant to become the preprint's
        tables, they must never become unparseable. K3 produces NaN whenever the median
        at P1 does not exceed P21 — a completely possible outcome.
        """
        return {"name": self.name, "passed": bool(self.passed),
                "value": _jsonable(self.value), "threshold": _jsonable(self.threshold),
                "failure_scenario": self.failure_scenario,
                "detail": {k: _jsonable(v) for k, v in self.detail.items()}}


def permutation_p(a: np.ndarray, b: np.ndarray, rng: np.random.Generator,
                  n: int = N_PERM_DEFAULT, direction: str = "positive") -> tuple[float, float]:
    """Permutation test on the difference in medians. Returns (observed difference, p).

    direction="positive": p = fraction of permutations with difference >= observed.

    WARNING — degenerates on bimodal data. Pooling two sharply separated distributions
    places the median of each random half at the boundary between modes, jumping between
    them. Then p ≈ 0.5 regardless of how large the observed effect is. Discovered in
    tests: `full(200, 5.0)` vs `full(200, 0.0)` gave p = 0.47 despite a difference of 5.

    K1 and K2 therefore use bootstrap CIs instead. This function remains for existing
    scripts where distributions are continuous and the issue does not occur.
    """
    if len(a) == 0 or len(b) == 0:
        return float("nan"), 1.0
    obs = float(np.median(a) - np.median(b))
    pooled = np.concatenate([a, b])
    k = len(a)
    hits = 0
    for _ in range(n):
        p = rng.permutation(pooled)
        d = float(np.median(p[:k]) - np.median(p[k:]))
        if (d >= obs) if direction == "positive" else (d <= obs):
            hits += 1
    return obs, (1 + hits) / (1 + n)


def bootstrap_median_ci(x: np.ndarray, rng: np.random.Generator,
                        n: int = N_PERM_DEFAULT,
                        alpha: float = P_MAX) -> tuple[float, float]:
    """The median and the one-sided lower bound of its (1-alpha) CI."""
    if len(x) == 0:
        return float("nan"), float("nan")
    meds = np.array([np.median(rng.choice(x, size=len(x), replace=True))
                     for _ in range(n)])
    return float(np.median(x)), float(np.quantile(meds, alpha))


def bootstrap_diff_ci(a: np.ndarray, b: np.ndarray, rng: np.random.Generator,
                      n: int = N_PERM_DEFAULT,
                      alpha: float = P_MAX) -> tuple[float, float]:
    """The difference between medians and the one-sided lower bound of its CI.

    Resamples within each group, estimating the uncertainty of the observed difference
    rather than testing whether labels could have been random.
    """
    if len(a) == 0 or len(b) == 0:
        return float("nan"), float("nan")
    diffs = np.array([
        np.median(rng.choice(a, size=len(a), replace=True))
        - np.median(rng.choice(b, size=len(b), replace=True))
        for _ in range(n)])
    return float(np.median(a) - np.median(b)), float(np.quantile(diffs, alpha))


def k0_celltype_control(log2_sc_over_hc: np.ndarray,
                        per_element: dict[str, float] | None = None) -> Outcome:
    """K0: class 2 regions must have higher H3K27ac in P1 SC than in P1 HC.

    Cheap and strong control: the outcome is known from GSE150010 (Eh5 +3.55, Eh7 +4.14,
    Eh1 -4.09, Eh3 -8.84), so a deviation means sorting did not yield comparable cells —
    in which case no other criterion is interpretable.
    """
    med = float(np.median(log2_sc_over_hc)) if len(log2_sc_over_hc) else float("nan")
    return Outcome(
        name="K0_celltypskontroll",
        passed=bool(med > 0),
        value=med,
        threshold=0.0,
        failure_scenario=(
            "Misslyckas om sorteringen inte ger celler jämförbara med tidigare studier. "
            "Då är inget annat kriterium tolkbart och analysen stannar här."),
        detail={"n_regions": int(len(log2_sc_over_hc)),
                "per_element": per_element or {}})


def k1_loses_h3k27ac(log2_p1_over_p6: np.ndarray, rng: np.random.Generator,
                     n_perm: int = N_PERM_DEFAULT) -> Outcome:
    """K1: class 2-like peaks must lose H3K27ac between P1 and P6."""
    med, lo = bootstrap_median_ci(log2_p1_over_p6, rng, n_perm)
    return Outcome(
        name="K1_tappar_h3k27ac",
        passed=bool(med == med and lo > K1_MIN_MEDIAN),
        value=med,
        threshold=K1_MIN_MEDIAN,
        failure_scenario=(
            "Misslyckas om H3K27ac ligger kvar vid klass 2. Då finns ingen avaktivering "
            "att återöppna vid dessa element, och premissen är fel i sin enklaste form."),
        detail={"ci_lower_99": lo, "n_regions": int(len(log2_p1_over_p6)),
                "n_bootstrap": n_perm})


def k2_specific_vs_background(klass2: np.ndarray, background: np.ndarray,
                              rng: np.random.Generator,
                              n_perm: int = N_PERM_DEFAULT) -> Outcome:
    """K2: the drop must exceed caliper-matched background by at least 0.5 log2 units.

    This is the core of the question, and the criterion that failed twice in H3K4me1.
    """
    diff, lo = bootstrap_diff_ci(klass2, background, rng, n_perm)
    return Outcome(
        name="K2_specifik_mot_bakgrund",
        passed=bool(diff == diff and lo >= K2_MIN_MARGIN),
        value=diff,
        threshold=K2_MIN_MARGIN,
        failure_scenario=(
            "Misslyckas om matchad bakgrund tappar lika mycket. Då mäter man en generell "
            "postnatal nedstängning av stödjecellens kromatin, inte en riktad avstängning "
            "av ett regenerationsprogram."),
        detail={"ci_lower_99": lo,
                "klass2_median": float(np.median(klass2)) if len(klass2) else None,
                "background_median": (float(np.median(background))
                                      if len(background) else None),
                "n_klass2": int(len(klass2)), "n_background": int(len(background)),
                "n_bootstrap": n_perm})


def k3_p6_carries_effect(p1: np.ndarray, p6: np.ndarray, p21: np.ndarray) -> Outcome:
    """K3: at least half of the P1 -> P21 drop must be complete by P6.

    Computed on medians of the raw signal rather than log2 ratios, because the question
    is what fraction of the total drop has already occurred.
    """
    m1, m6, m21 = (float(np.median(x)) if len(x) else float("nan")
                   for x in (p1, p6, p21))
    total = m1 - m21
    frac = float((m1 - m6) / total) if total > 0 else float("nan")
    return Outcome(
        name="K3_P6_bar_effekten",
        passed=bool(frac == frac and frac >= K3_MIN_FRACTION),
        value=frac,
        threshold=K3_MIN_FRACTION,
        failure_scenario=(
            "Misslyckas om nedgången sker sent eller jämnt. Då beskriver man en annan "
            "process än litteraturen, och P6-ledet — hela skälet till experimentet — "
            "tillför inget."),
        detail={"median_P1": m1, "median_P6": m6, "median_P21": m21,
                "total_drop": total})


def k4_canonical_elements(group_median: float,
                          per_element: dict[str, float]) -> Outcome:
    """K4: Eh5 and Eh7 must point in the same direction as the group."""
    needed = ("Eh5", "Eh7")
    present = {k: v for k, v in per_element.items() if k in needed}
    agree = {k: bool(np.sign(v) == np.sign(group_median)) for k, v in present.items()}
    ok = bool(len(present) == len(needed) and all(agree.values()))
    return Outcome(
        name="K4_kanoniska_elementen",
        passed=ok,
        value=float(sum(agree.values())),
        threshold=float(len(needed)),
        failure_scenario=(
            "Misslyckas om de kanoniska klass 2-enhancerna avviker från de 'lika' "
            "topparna. Då generaliserar mängden inte dem, och klass 2-logiken gäller "
            "inte de element den är uppkallad efter."),
        detail={"group_median": float(group_median), "per_element": present,
                "agreement": agree})


REQUIRED = ("K0_celltypskontroll", "K1_tappar_h3k27ac", "K2_specifik_mot_bakgrund")


def verdict(outcomes: list[Outcome]) -> str:
    """Go/No-Go according to specification section 6.

    Distinguishes **not evaluated** from **failed**. A criterion that could not be run
    is not a negative result, and conflating the two would be serious: the report would
    show "NO-GO" for an experiment that was never performed.
    """
    by = {o.name: o for o in outcomes}

    def failed(name: str) -> bool:
        """Simply: is the criterion present AND did it fail?"""
        return name in by and not by[name].passed

    # Preemptive outcomes first: if K0 fails nothing else is interpretable, and if K1
    # fails K2 is irrelevant. These verdicts apply even if later criteria were not run.
    if failed("K0_celltypskontroll"):
        return "EJ TOLKBART (K0 faller)"
    if failed("K1_tappar_h3k27ac"):
        return "NO-GO (K1 faller)"

    missing = [n for n in REQUIRED if n not in by]
    if missing:
        return ("EJ UTVARDERAT (saknar "
                + ", ".join(n.split("_")[0] for n in missing) + ")")

    if failed("K2_specifik_mot_bakgrund"):
        return "DELVIS (K1 passerar, K2 faller)"
    return "GO" if all(o.passed for o in outcomes) else "DELVIS"
