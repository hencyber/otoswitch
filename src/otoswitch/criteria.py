"""Förregistrerade kriterier K0–K4 för experimentet i docs/experiment_som_saknas.md.

Rena funktioner, inga filer och ingen I/O — så att de går att testa mot kända svar.

Varje kriterium bär sitt **misslyckandescenario** i koden (regel 13). Rapporten kan
därför aldrig visa ett utfall utan att samtidigt visa vad kriteriet skulle ha fångat.
Det är avsiktligt: en tröskel utan ett konkret scenario är en gissning med auktoritet.

Trösklarna här är desamma som i specifikationen och ändras inte när data kommer.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

# Förregistrerade trösklar (docs/experiment_som_saknas.md avsnitt 6)
K1_MIN_MEDIAN = 0.0
K2_MIN_MARGIN = 0.5          # artikelns egen gräns för "lost accessibility"
K3_MIN_FRACTION = 0.5
P_MAX = 0.01
N_PERM_DEFAULT = 1_000


def _jsonable(v):
    """Gor ett varde sakert for json.dumps: NaN och inf blir None, dict/list rekursivt."""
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
    """Utfallet för ett kriterium, med sitt misslyckandescenario."""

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
        """Serialiserbar form. Icke-finita tal blir None, inte NaN.

        `json.dumps` skriver NaN som bart `NaN`, vilket inte ar giltig JSON enligt
        RFC 8259: jq tolkar det som null, medan JavaScripts JSON.parse och R:s
        jsonlite avvisar hela filen. Eftersom rapporterna i results/ ar avsedda att
        bli preprintens tabeller far de inte kunna bli oparsbara. K3 ger NaN sa snart
        medianen vid P1 inte overstiger P21 - ett fullt mojligt utfall.
        """
        return {"name": self.name, "passed": bool(self.passed),
                "value": _jsonable(self.value), "threshold": _jsonable(self.threshold),
                "failure_scenario": self.failure_scenario,
                "detail": {k: _jsonable(v) for k, v in self.detail.items()}}


def permutation_p(a: np.ndarray, b: np.ndarray, rng: np.random.Generator,
                  n: int = N_PERM_DEFAULT, direction: str = "positive") -> tuple[float, float]:
    """Permutationstest på medianskillnad. Returnerar (observerad skillnad, p).

    direction="positive": p = andel permutationer med skillnad >= den observerade.

    VARNING — degenererar på bimodal data. Slås två skarpt separerade fördelningar
    ihop hamnar medianen av varje slumpad halva vid gränsen mellan modera och hoppar
    mellan dem. Då blir p ≈ 0,5 oavsett hur stor den observerade effekten är. Upptäckt
    i tester: `full(200, 5.0)` mot `full(200, 0.0)` gav p = 0,47 trots en skillnad på 5.

    K1 och K2 använder därför bootstrap-CI i stället. Denna funktion finns kvar för de
    befintliga skripten, där fördelningarna är kontinuerliga och problemet inte uppstår.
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
    """Medianen och den ensidiga nedre gränsen för dess (1-alpha)-CI."""
    if len(x) == 0:
        return float("nan"), float("nan")
    meds = np.array([np.median(rng.choice(x, size=len(x), replace=True))
                     for _ in range(n)])
    return float(np.median(x)), float(np.quantile(meds, alpha))


def bootstrap_diff_ci(a: np.ndarray, b: np.ndarray, rng: np.random.Generator,
                      n: int = N_PERM_DEFAULT,
                      alpha: float = P_MAX) -> tuple[float, float]:
    """Skillnaden mellan medianer och den ensidiga nedre gränsen för dess CI.

    Resamplar inom varje grupp, vilket skattar osäkerheten i den observerade
    skillnaden - inte om etiketterna kunde varit slumpmässiga.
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
    """K0: klass 2-regionerna ska ha högre H3K27ac i P1 SC än i P1 HC.

    Billig och stark kontroll: utfallet är känt ur GSE150010 (Eh5 +3,55, Eh7 +4,14,
    Eh1 −4,09, Eh3 −8,84), så en avvikelse betyder att sorteringen inte gav jämförbara
    celler — och då är inget annat kriterium tolkbart.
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
    """K1: klass 2-lika toppar ska tappa H3K27ac mellan P1 och P6."""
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
    """K2: nedgången ska överstiga kalibermatchad bakgrund med minst 0,5 log2-enheter.

    Detta är frågans kärna, och det kriterium som föll två gånger i H3K4me1.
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
    """K3: minst halva nedgången P1 → P21 ska vara klar vid P6.

    Räknas på medianerna av råsignalen, inte på log2-kvoter, eftersom frågan är hur
    stor andel av den totala nedgången som hunnit ske.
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
    """K4: Eh5 och Eh7 ska peka samma väg som gruppen."""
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
    """Go/No-Go enligt specifikationen avsnitt 6.

    Skiljer **ej utvärderat** från **fallet**. Ett kriterium som inte kunnat köras är
    inte ett negativt resultat, och att blanda ihop dem vore allvarligt: rapporten
    skulle visa "NO-GO" för ett experiment som aldrig gjorts.
    """
    by = {o.name: o for o in outcomes}

    def failed(name: str) -> bool:
        """Kort och gott: finns kriteriet OCH foll det?"""
        return name in by and not by[name].passed

    # Foregripande utfall forst: faller K0 ar inget annat tolkbart, och faller K1 ar
    # K2 irrelevant. De beskeden galler aven om senare kriterier inte kortes.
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
