"""Precision statistics and outlier tests for an inter-laboratory study.

Definitions follow ISO 5725-2 (basic method for the repeatability and
reproducibility of a standard measurement method). See docs/method.md.
"""
from __future__ import annotations

import csv
import math
from dataclasses import asdict, dataclass, field
from typing import Dict, Iterable, List, Sequence

from .dist import f_ppf, t_ppf

UNITS = {"ppb": 1e-9, "ppm": 1e-6, "percent": 1e-2, "fraction": 1.0}


@dataclass(frozen=True)
class Row:
    lab: str
    material: str
    value: float


def read_results(path: str) -> List[Row]:
    """Read ``lab, material, value`` rows. Lines starting with # are ignored."""
    rows: List[Row] = []
    with open(path, newline="", encoding="utf-8-sig") as fh:
        reader = csv.DictReader(line for line in fh if not line.lstrip().startswith("#"))
        need = {"lab", "material", "value"}
        if reader.fieldnames is None or not need <= {f.strip() for f in reader.fieldnames}:
            raise ValueError("the file needs the columns: lab, material, value")
        for n, rec in enumerate(reader, start=2):
            rec = {k.strip(): (v or "").strip() for k, v in rec.items() if k}
            if not any(rec.values()):
                continue
            try:
                value = float(rec["value"])
            except ValueError:
                raise ValueError(f"row {n}: value is not a number: {rec['value']!r}") from None
            if not rec["lab"] or not rec["material"]:
                raise ValueError(f"row {n}: lab and material must not be empty")
            if not math.isfinite(value):
                raise ValueError(f"row {n}: value is not finite")
            rows.append(Row(rec["lab"], rec["material"], value))
    if not rows:
        raise ValueError("the file has no data rows")
    return rows


def by_material(rows: Iterable[Row]) -> Dict[str, Dict[str, List[float]]]:
    out: Dict[str, Dict[str, List[float]]] = {}
    for r in rows:
        out.setdefault(r.material, {}).setdefault(r.lab, []).append(r.value)
    return out


def _mean(xs: Sequence[float]) -> float:
    return sum(xs) / len(xs)


def _var(xs: Sequence[float]) -> float:
    m = _mean(xs)
    return sum((x - m) ** 2 for x in xs) / (len(xs) - 1)


def horwitz_sd(mean: float, unit: str = "ppb") -> float:
    """Predicted reproducibility standard deviation, in the unit of ``mean``.

    Horwitz function with Thompson's modification: 22% of the concentration below
    a mass fraction of 1.2e-7 (120 ppb), 0.02*c**0.8495 up to 0.138, and
    0.01*c**0.5 above that.
    """
    if unit not in UNITS:
        raise ValueError(f"unit must be one of {', '.join(UNITS)}")
    if mean <= 0:
        raise ValueError("the mean must be positive to predict a standard deviation")
    c = mean * UNITS[unit]
    if c < 1.2e-7:
        sd = 0.22 * c
    elif c <= 0.138:
        sd = 0.02 * c ** 0.8495
    else:
        sd = 0.01 * c ** 0.5
    return sd / UNITS[unit]


@dataclass
class Precision:
    material: str
    labs: int
    results: int
    mean: float
    s_r: float            # repeatability standard deviation
    s_L: float            # between-laboratory standard deviation
    s_R: float            # reproducibility standard deviation
    rsd_r: float          # percent
    rsd_R: float          # percent
    r_limit: float        # repeatability limit, 2.8 * s_r
    R_limit: float        # reproducibility limit, 2.8 * s_R
    predicted_rsd_R: float
    horrat: float
    balanced: bool
    notes: List[str] = field(default_factory=list)

    def as_dict(self) -> dict:
        return asdict(self)


def precision(cells: Dict[str, List[float]], material: str = "", unit: str = "ppb") -> Precision:
    """Repeatability and reproducibility for one material.

    ``cells`` maps each laboratory to its replicate results. Laboratories with a
    single result contribute to the mean but not to the repeatability variance.
    """
    labs = sorted(cells)
    p = len(labs)
    if p < 2:
        raise ValueError(f"{material or 'material'}: at least two laboratories are needed")
    n = [len(cells[k]) for k in labs]
    if sum(n) - p < 1:
        raise ValueError(f"{material or 'material'}: at least one laboratory must report replicates")
    means = [_mean(cells[k]) for k in labs]
    variances = [_var(cells[k]) if len(cells[k]) > 1 else 0.0 for k in labs]
    t1 = sum(ni * yi for ni, yi in zip(n, means))
    t2 = sum(ni * yi * yi for ni, yi in zip(n, means))
    t3 = float(sum(n))
    t4 = float(sum(ni * ni for ni in n))
    t5 = sum((ni - 1) * vi for ni, vi in zip(n, variances))
    s_r2 = t5 / (t3 - p)
    s_L2 = ((t2 * t3 - t1 * t1) / (t3 * (p - 1)) - s_r2) * (t3 * (p - 1) / (t3 * t3 - t4))
    notes: List[str] = []
    if s_L2 < 0:
        s_L2 = 0.0
        notes.append("between-laboratory variance estimated below zero and set to zero")
    s_R2 = s_L2 + s_r2
    mean = t1 / t3
    s_r, s_L, s_R = math.sqrt(s_r2), math.sqrt(s_L2), math.sqrt(s_R2)
    if mean > 0:
        pred = 100.0 * horwitz_sd(mean, unit) / mean
        horrat = (100.0 * s_R / mean) / pred
        rsd_r, rsd_R = 100.0 * s_r / mean, 100.0 * s_R / mean
    else:
        pred = horrat = rsd_r = rsd_R = float("nan")
        notes.append("mean is not positive; relative values are not reported")
    balanced = len(set(n)) == 1
    if not balanced:
        notes.append("unequal numbers of replicates; the general ISO 5725-2 formulas were used")
    if p < 8:
        notes.append(f"only {p} laboratories; ISO 5725-1 recommends at least 8 for a precision estimate")
    return Precision(material, p, int(t3), mean, s_r, s_L, s_R, rsd_r, rsd_R, 2.8 * s_r, 2.8 * s_R, pred, horrat, balanced, notes)


# --------------------------------------------------------------------------- outlier tests
def cochran_critical(p: int, n: int, alpha: float) -> float:
    """Critical value of Cochran's C for p laboratories with n replicates each."""
    if p < 2 or n < 2:
        raise ValueError("Cochran's test needs p >= 2 and n >= 2")
    f = f_ppf(1.0 - alpha / p, n - 1, (p - 1) * (n - 1))
    return 1.0 / (1.0 + (p - 1) / f)


def grubbs_critical(p: int, alpha: float) -> float:
    """Critical value of Grubbs' test for one outlying observation among p."""
    if p < 3:
        raise ValueError("Grubbs' test needs at least three values")
    t = t_ppf(1.0 - alpha / (2.0 * p), p - 2)
    return (p - 1) / math.sqrt(p) * math.sqrt(t * t / (p - 2 + t * t))


def _verdict(stat: float, c5: float, c1: float) -> str:
    if stat > c1:
        return "outlier"
    if stat > c5:
        return "straggler"
    return "accepted"


@dataclass
class TestResult:
    test: str
    lab: str
    statistic: float
    critical_5: float
    critical_1: float
    verdict: str

    def as_dict(self) -> dict:
        return asdict(self)


def cochran(cells: Dict[str, List[float]]) -> TestResult:
    """Cochran's test on the within-laboratory variances (largest variance)."""
    labs = [k for k in sorted(cells) if len(cells[k]) > 1]
    if len(labs) < 2:
        raise ValueError("Cochran's test needs at least two laboratories with replicates")
    counts = {len(cells[k]) for k in labs}
    if len(counts) != 1:
        raise ValueError("Cochran's test needs the same number of replicates in every laboratory")
    n = counts.pop()
    variances = {k: _var(cells[k]) for k in labs}
    total = sum(variances.values())
    if total == 0:
        raise ValueError("all within-laboratory variances are zero")
    worst = max(labs, key=lambda k: variances[k])
    stat = variances[worst] / total
    c5, c1 = cochran_critical(len(labs), n, 0.05), cochran_critical(len(labs), n, 0.01)
    return TestResult("Cochran (within-laboratory variance)", worst, stat, c5, c1, _verdict(stat, c5, c1))


def grubbs(cells: Dict[str, List[float]]) -> List[TestResult]:
    """Grubbs' test on the laboratory means: the highest and the lowest mean."""
    labs = sorted(cells)
    p = len(labs)
    if p < 3:
        raise ValueError("Grubbs' test needs at least three laboratories")
    means = {k: _mean(cells[k]) for k in labs}
    grand = _mean(list(means.values()))
    s = math.sqrt(sum((m - grand) ** 2 for m in means.values()) / (p - 1))
    if s == 0:
        raise ValueError("all laboratory means are equal")
    c5, c1 = grubbs_critical(p, 0.05), grubbs_critical(p, 0.01)
    hi = max(labs, key=lambda k: means[k])
    lo = min(labs, key=lambda k: means[k])
    g_hi, g_lo = (means[hi] - grand) / s, (grand - means[lo]) / s
    return [TestResult("Grubbs (highest laboratory mean)", hi, g_hi, c5, c1, _verdict(g_hi, c5, c1)),
            TestResult("Grubbs (lowest laboratory mean)", lo, g_lo, c5, c1, _verdict(g_lo, c5, c1))]


def outlier_tests(cells: Dict[str, List[float]]) -> List[TestResult]:
    return [cochran(cells)] + grubbs(cells)
