"""Exact and reference sample-size methods (the "scientific core").

This module implements the closed-form methods used by the Evidencia /
Negida Handbook sample-size calculator (https://sampsize.evidencia.ai), which
were recovered from its client bundle and verified against its live output.

References
----------
- Fleiss JL (1981). Statistical Methods for Rates and Proportions.
- Dupont WD (1988). Power calculations for matched case-control studies.
  Biometrics 44:1157-1168.
- Schoenfeld DA, Richter JR (1982). Nomograms for calculating the number of
  patients needed for a clinical trial with survival as an endpoint.
- Buderer NM (1996). Statistical methodology: incorporating the prevalence of
  disease into the sample size calculation for sensitivity and specificity.
- Hanley JA, McNeil BJ (1982). The meaning and use of the area under a ROC curve.
- Connor RJ (1987). Sample size for testing differences in proportions for the
  paired-sample design. Biometrics 43:207-211.
- Julious SA (2004). Sample sizes for clinical trials with Normal data.
  Stat Med 23:1921-1986.
- Cohen J (1988). Statistical Power Analysis for the Behavioral Sciences.

All functions are deterministic, use only the Python standard library, raise
``ValueError`` for invalid inputs, and return a dictionary with ``method``,
``formula``, ``parameters`` and the resulting sample size(s).  The one-way
ANOVA F test needs the noncentral F distribution and therefore lives in
``calculators.advanced_sample_size``.
"""
from __future__ import annotations

import math
from statistics import NormalDist
from typing import Any, Dict, List, Optional

__all__ = [
    "ceil_n",
    "z_two_sided",
    "z_one_sided",
    "z_power",
    "single_proportion",
    "two_proportions",
    "case_control_from_or",
    "cohort_from_rr",
    "matched_case_control",
    "paired_cohort",
    "survival_time",
    "correlation",
    "superiority_means",
    "superiority_effect_size",
    "noninferiority_binary",
    "noninferiority_means",
    "equivalence_means",
    "equivalence_binary",
    "single_mean",
    "paired_mean",
    "mcnemar",
    "diagnostic_accuracy",
    "auc",
    "anova_control",
]

_NORMAL = NormalDist()


def ceil_n(x: float) -> int:
    """Ceiling with a small tolerance so exact integers are not bumped up."""
    return math.ceil(x - 1e-9)


def z_two_sided(alpha: float) -> float:
    """Two-sided critical value z_{1-alpha/2}."""
    if not 0 < alpha < 1:
        raise ValueError("alpha must be between 0 and 1.")
    return _NORMAL.inv_cdf(1 - alpha / 2)


def z_one_sided(alpha: float) -> float:
    """One-sided critical value z_{1-alpha}."""
    if not 0 < alpha < 1:
        raise ValueError("alpha must be between 0 and 1.")
    return _NORMAL.inv_cdf(1 - alpha)


def z_power(power: float) -> float:
    """z_{1-beta} for the requested power."""
    if not 0 < power < 1:
        raise ValueError("power must be between 0 and 1.")
    return _NORMAL.inv_cdf(power)


def _check_prob(value: float, name: str) -> None:
    if not (isinstance(value, (int, float)) and 0 < value < 1):
        raise ValueError(f"{name} must be between 0 and 1 (exclusive).")


def _check_positive(value: float, name: str) -> None:
    if not (isinstance(value, (int, float)) and value > 0):
        raise ValueError(f"{name} must be greater than 0.")


# ----------------------------------------------------------------- proportions
def single_proportion(
    p: float,
    margin: float,
    confidence: float = 0.95,
    population: Optional[int] = None,
    fpc: bool = True,
) -> Dict[str, Any]:
    """Cochran's formula with optional finite-population correction.

    ``n = Z^2 p(1-p) / d^2`` and ``n_adj = n / (1 + (n-1)/N)``.
    """
    _check_prob(p, "p")
    _check_prob(margin, "margin of error")
    if not 0 < confidence < 1:
        raise ValueError("confidence must be between 0 and 1.")

    z = z_two_sided(1 - confidence)
    raw = z * z * p * (1 - p) / (margin * margin)
    warnings: List[str] = []
    if margin >= p or margin >= 1 - p:
        warnings.append(
            "The margin of error is as large as the expected proportion, so the "
            "interval would reach 0 or 1. Consider a smaller margin."
        )

    result: Dict[str, Any] = {
        "method": "Cochran single proportion",
        "formula": "n = Z^2 * p(1-p) / d^2; n_adj = n / (1 + (n-1)/N)",
        "parameters": {"p": p, "margin": margin, "confidence": confidence,
                       "population": population, "fpc": fpc},
        "z": z,
        "n_inf": ceil_n(raw),
        "n_raw": raw,
        "n_adj": None,
        "warnings": warnings,
    }
    if fpc and population is not None:
        if population < 1:
            raise ValueError("population must be at least 1.")
        result["n_adj"] = ceil_n(raw / (1 + (raw - 1) / population))
    result["sample_size"] = result["n_adj"] if result["n_adj"] is not None else result["n_inf"]
    n_check = result["sample_size"]
    if n_check * p < 5 or n_check * (1 - p) < 5:
        warnings.append(
            "Fewer than 5 expected cases/non-cases; the normal approximation may be "
            "unreliable. Consider an exact (Clopper-Pearson) approach."
        )
    return result


def two_proportions(
    p1: float,
    p0: float,
    ratio: float = 1.0,
    power: float = 0.8,
    alpha: float = 0.05,
    continuity_correction: bool = False,
) -> Dict[str, Any]:
    """Fleiss two-proportion comparison (independent groups).

    ``ratio`` is the number of group-0 subjects per group-1 subject
    (controls per case, non-exposed per exposed, or group 2 per group 1).
    The continuity correction is Fleiss's corrected chi-square/Fisher
    approximation.
    """
    _check_prob(p1, "p1")
    _check_prob(p0, "p0")
    if p1 == p0:
        raise ValueError("The two proportions must differ.")
    _check_positive(ratio, "ratio")

    z_alpha = z_two_sided(alpha)
    z_beta = z_power(power)
    p_bar = (p1 + ratio * p0) / (1 + ratio)
    numerator = (
        z_alpha * math.sqrt((1 + 1 / ratio) * p_bar * (1 - p_bar))
        + z_beta * math.sqrt(p1 * (1 - p1) + p0 * (1 - p0) / ratio)
    ) ** 2
    raw = numerator / (p1 - p0) ** 2
    n1 = ceil_n(raw)
    n0 = ceil_n(n1 * ratio)

    result: Dict[str, Any] = {
        "method": "Fleiss two-proportion comparison",
        "formula": (
            "n1 = [Z(1-a/2)*sqrt((1+1/r)*pbar*(1-pbar)) "
            "+ Z(1-b)*sqrt(p1(1-p1)+p0(1-p0)/r)]^2 / (p1-p0)^2; n0 = r*n1"
        ),
        "parameters": {"p1": p1, "p0": p0, "ratio": ratio, "power": power,
                       "alpha": alpha, "continuity_correction": continuity_correction},
        "p_bar": p_bar,
        "n1_raw": raw,
        "n1": n1,
        "n0": n0,
        "total": n1 + n0,
        "n1_cc": None,
        "n0_cc": None,
        "total_cc": None,
        "warnings": [],
    }
    if continuity_correction:
        n1_cc = ceil_n(
            n1 / 4 * (1 + math.sqrt(1 + 2 * (ratio + 1) / (n1 * ratio * abs(p1 - p0)))) ** 2
        )
        n0_cc = ceil_n(n1_cc * ratio)
        result.update({"n1_cc": n1_cc, "n0_cc": n0_cc, "total_cc": n1_cc + n0_cc})

    check_n1 = result["n1_cc"] if result["n1_cc"] is not None else n1
    check_n0 = result["n0_cc"] if result["n0_cc"] is not None else n0
    expected = (check_n1 * p1, check_n1 * (1 - p1), check_n0 * p0, check_n0 * (1 - p0))
    if min(expected) < 5:
        result["warnings"].append(
            "Some expected cell counts are below 5; the normal approximation may be "
            "unreliable. Consider the continuity correction or an exact test."
        )
    return result


def case_control_from_or(
    odds_ratio: float,
    p0: float,
    ratio: float = 1.0,
    power: float = 0.8,
    alpha: float = 0.05,
    continuity_correction: bool = False,
) -> Dict[str, Any]:
    """Unmatched case-control study from an odds ratio."""
    _check_positive(odds_ratio, "odds ratio")
    if odds_ratio == 1:
        raise ValueError("The odds ratio must differ from 1.")
    _check_prob(p0, "P(exposure) in controls")

    p1 = odds_ratio * p0 / (1 + p0 * (odds_ratio - 1))
    if not 0 < p1 < 1:
        raise ValueError("The odds ratio and control exposure do not imply a valid case exposure.")
    result = two_proportions(p1, p0, ratio, power, alpha, continuity_correction)
    result["method"] = "Unmatched case-control (odds ratio)"
    result["parameters"].update({"odds_ratio": odds_ratio})
    result["odds_ratio"] = odds_ratio
    result["p1_from_or"] = p1
    return result


def cohort_from_rr(
    risk_ratio: float,
    p0: float,
    ratio: float = 1.0,
    power: float = 0.8,
    alpha: float = 0.05,
    continuity_correction: bool = False,
) -> Dict[str, Any]:
    """Two-group cohort/RCT from a risk ratio (group 1 = exposed)."""
    _check_positive(risk_ratio, "risk ratio")
    _check_prob(p0, "P(event) in the non-exposed group")

    p1 = risk_ratio * p0
    if not 0 < p1 < 1:
        raise ValueError("RR * P(event in non-exposed) must be below 1.")
    result = two_proportions(p1, p0, ratio, power, alpha, continuity_correction)
    result["method"] = "Two-proportion cohort (risk ratio)"
    result["parameters"].update({"risk_ratio": risk_ratio})
    result["risk_ratio"] = risk_ratio
    result["p1_from_rr"] = p1
    return result


# ------------------------------------------------- matched / paired binary data
def _solve_case_exposure(odds_ratio: float, p0: float, phi: float) -> float:
    """Solve for P(exposure | case) such that p10/p01 = OR (Dupont 1988)."""

    def f(w: float) -> float:
        q = 1 - w
        r = 1 - p0
        s = phi * math.sqrt(w * q * p0 * r)
        return w * r - s - odds_ratio * (q * p0 - s)

    lo, hi = 1e-12, 1 - 1e-12
    if f(lo) * f(hi) > 0:
        return float("nan")
    for _ in range(200):
        mid = (lo + hi) / 2
        if f(lo) * f(mid) <= 0:
            hi = mid
        else:
            lo = mid
    return (lo + hi) / 2


def matched_case_control(
    odds_ratio: float,
    p0: float,
    phi: float = 0.2,
    controls_per_case: int = 1,
    power: float = 0.8,
    alpha: float = 0.05,
) -> Dict[str, Any]:
    """Dupont (1988) 1:M matched case-control design.

    ``phi`` is the case-control correlation of exposure (use 0.2 if unknown).
    """
    _check_positive(odds_ratio, "odds ratio")
    if odds_ratio == 1:
        raise ValueError("The odds ratio must differ from 1.")
    _check_prob(p0, "P(exposure) in controls")
    if not (isinstance(phi, (int, float)) and 0 <= phi < 1):
        raise ValueError("phi must be between 0 (inclusive) and 1 (exclusive); use 0.2 if unknown.")
    if not (isinstance(controls_per_case, int) and 1 <= controls_per_case <= 20):
        raise ValueError("controls_per_case must be a whole number from 1 to 20.")

    z_alpha = z_two_sided(alpha)
    z_beta = z_power(power)
    p1 = _solve_case_exposure(odds_ratio, p0, phi)
    if not 0 < p1 < 1:
        raise ValueError("No valid exposure probability for cases; try a smaller correlation.")

    q1, q0 = 1 - p1, 1 - p0
    disc = phi * math.sqrt(p1 * q1 * p0 * q0)
    q = (p1 * p0 + disc) / p1
    v = (q1 * p0 - disc) / q1
    if not (0 <= q <= 1 and 0 <= v <= 1):
        raise ValueError("phi is too high for these exposure probabilities.")

    m_max = controls_per_case
    a_term = b_term = c_term = e_term = 0.0
    for m in range(1, m_max + 1):
        t_m = (
            p1 * math.comb(m_max, m - 1) * q ** (m - 1) * (1 - q) ** (m_max - m + 1)
            + q1 * math.comb(m_max, m) * v ** m * (1 - v) ** (m_max - m)
        )
        den = m * odds_ratio + m_max - m + 1
        a_term += m * t_m * odds_ratio / den
        b_term += m * t_m * odds_ratio * (m_max - m + 1) / den ** 2
        c_term += m * t_m / (m_max + 1)
        e_term += m * t_m * (m_max - m + 1) / (m_max + 1) ** 2

    raw = (z_alpha * math.sqrt(e_term) + z_beta * math.sqrt(b_term)) ** 2 / (a_term - c_term) ** 2
    n_cases = ceil_n(raw)
    return {
        "method": "Dupont matched case-control",
        "formula": "Dupont (1988) 1:M matched-pair formula with phi correlation",
        "parameters": {"odds_ratio": odds_ratio, "p0": p0, "phi": phi,
                       "controls_per_case": controls_per_case,
                       "power": power, "alpha": alpha},
        "p1": p1,
        "n_cases": n_cases,
        "n_controls": n_cases * controls_per_case,
        "total": n_cases * (controls_per_case + 1),
        "n_raw": raw,
        "warnings": [],
    }


def paired_cohort(
    p1: float,
    p0: float,
    phi: float = 0.2,
    power: float = 0.8,
    alpha: float = 0.05,
) -> Dict[str, Any]:
    """Dupont paired-cohort design for a binary outcome."""
    _check_prob(p1, "event rate in the exposed group")
    _check_prob(p0, "event rate in the control group")
    if p1 == p0:
        raise ValueError("The two event rates must differ.")
    if not (isinstance(phi, (int, float)) and 0 <= phi < 1):
        raise ValueError("phi must be between 0 (inclusive) and 1 (exclusive); use 0.2 if unknown.")

    z_alpha = z_two_sided(alpha)
    z_beta = z_power(power)
    disc = phi * math.sqrt(p1 * (1 - p1) * p0 * (1 - p0))
    p_y = p1 * (1 - p0) - disc
    p_x = p0 * (1 - p1) - disc
    if not (p_x > 0 and p_y > 0):
        raise ValueError("phi is too high for these event rates (no discordant pairs remain).")
    p_a = p_y / (p_x + p_y)
    raw = (0.5 * z_alpha + z_beta * math.sqrt(p_a * (1 - p_a))) ** 2 / (
        (p_a - 0.5) ** 2 * (p_x + p_y)
    )
    n_pairs = ceil_n(raw)
    return {
        "method": "Dupont paired cohort",
        "formula": (
            "p_y=P1(1-P0)-phi*sqrt(P1Q1P0Q0); p_x=P0(1-P1)-phi*sqrt(P1Q1P0Q0); "
            "p_a=p_y/(p_x+p_y); n_pairs=[0.5*Z(1-a/2)+Z(1-b)*sqrt(p_a(1-p_a))]^2"
            "/[(p_a-0.5)^2*(p_x+p_y)]"
        ),
        "parameters": {"p1": p1, "p0": p0, "phi": phi, "power": power, "alpha": alpha},
        "p_a": p_a,
        "discordant_prob": p_x + p_y,
        "n_pairs": n_pairs,
        "total": 2 * n_pairs,
        "n_raw": raw,
        "warnings": [],
    }


# --------------------------------------------------------------------- survival
def _event_probability(median: float, accrual: float, follow_up: float) -> float:
    """P(event) under exponential survival, uniform accrual, then follow-up."""
    lam = math.log(2) / median
    if accrual == 0:
        return 1 - math.exp(-lam * follow_up)
    return 1 - (
        math.exp(-lam * follow_up) - math.exp(-lam * (accrual + follow_up))
    ) / (lam * accrual)


def survival_time(
    median_experimental: float,
    median_control: float,
    accrual: float = 0.0,
    follow_up: float = 0.0,
    ratio: float = 1.0,
    power: float = 0.8,
    alpha: float = 0.05,
) -> Dict[str, Any]:
    """Schoenfeld log-rank design with accrual and follow-up.

    Assumes exponential survival and uniform accrual over ``accrual`` months,
    followed by ``follow_up`` months of additional follow-up.
    """
    _check_positive(median_experimental, "experimental median survival")
    _check_positive(median_control, "control median survival")
    if median_experimental == median_control:
        raise ValueError("The median survival times must differ (HR != 1).")
    if accrual < 0 or follow_up < 0 or accrual + follow_up <= 0:
        raise ValueError("accrual and follow_up must be 0 or more, and not both 0.")
    _check_positive(ratio, "ratio")

    z_alpha = z_two_sided(alpha)
    z_beta = z_power(power)
    hazard_ratio = median_control / median_experimental
    pi_exp = _event_probability(median_experimental, accrual, follow_up)
    pi_ctl = _event_probability(median_control, accrual, follow_up)

    n_exp_raw = (z_alpha + z_beta) ** 2 / math.log(hazard_ratio) ** 2 * (
        1 / pi_exp + 1 / (ratio * pi_ctl)
    )
    n_exp = ceil_n(n_exp_raw)
    n_ctl = ceil_n(n_exp * ratio)

    events_required = ceil_n(
        (1 + ratio) ** 2 / ratio * (z_alpha + z_beta) ** 2 / math.log(hazard_ratio) ** 2
    )
    events_expected = n_exp * pi_exp + n_ctl * pi_ctl

    warnings: List[str] = []
    if pi_exp >= 1 or pi_ctl >= 1:
        warnings.append("Event probability reached 1; check the accrual/follow-up assumptions.")

    return {
        "method": "Schoenfeld log-rank (exponential survival, uniform accrual)",
        "formula": (
            "n_E=(Z(1-a/2)+Z(1-b))^2/(ln HR)^2 * [1/pi_E + 1/(r*pi_C)]; "
            "d=(1+r)^2/r*(Z(1-a/2)+Z(1-b))^2/(ln HR)^2"
        ),
        "parameters": {"median_experimental": median_experimental,
                       "median_control": median_control, "accrual": accrual,
                       "follow_up": follow_up, "ratio": ratio,
                       "power": power, "alpha": alpha},
        "hazard_ratio": hazard_ratio,
        "pi_exp": pi_exp,
        "pi_ctl": pi_ctl,
        "n_exp": n_exp,
        "n_ctl": n_ctl,
        "n_per_group": n_exp,
        "total": n_exp + n_ctl,
        "events_required": events_required,
        "events_expected": events_expected,
        "warnings": warnings,
    }


def correlation(
    r: float,
    r0: float = 0.0,
    power: float = 0.8,
    alpha: float = 0.05,
) -> Dict[str, Any]:
    """Fisher-z sample size for a correlation coefficient."""
    if not (isinstance(r, (int, float)) and abs(r) < 1):
        raise ValueError("r must be between -1 and 1 (exclusive).")
    if not (isinstance(r0, (int, float)) and abs(r0) < 1):
        raise ValueError("r0 must be between -1 and 1 (exclusive).")
    if r == r0:
        raise ValueError("r must differ from r0.")

    z_alpha = z_two_sided(alpha)
    z_beta = z_power(power)
    effect = abs(math.atanh(r) - math.atanh(r0))
    raw = (z_alpha + z_beta) ** 2 / effect ** 2 + 3
    return {
        "method": "Fisher z correlation",
        "formula": "n = ((Z(1-a/2)+Z(1-b))/|atanh(r)-atanh(r0)|)^2 + 3",
        "parameters": {"r": r, "r0": r0, "power": power, "alpha": alpha},
        "n": ceil_n(raw),
        "n_raw": raw,
        "warnings": [],
    }


# ------------------------------------------------------------ superiority means
def superiority_means(
    mean1: float,
    mean2: float,
    sd1: float,
    sd2: Optional[float] = None,
    ratio: float = 1.0,
    power: float = 0.8,
    alpha: float = 0.05,
) -> Dict[str, Any]:
    """Two independent means (parallel superiority), Julious correction."""
    sd2 = sd1 if sd2 is None else sd2
    if mean1 == mean2:
        raise ValueError("The two means must differ.")
    _check_positive(sd1, "sd1")
    _check_positive(sd2, "sd2")
    _check_positive(ratio, "ratio")

    z_alpha = z_two_sided(alpha)
    z_beta = z_power(power)
    raw = (z_alpha + z_beta) ** 2 * (sd1 ** 2 + sd2 ** 2 / ratio) / (mean1 - mean2) ** 2 \
        + z_alpha ** 2 / (2 * (1 + ratio))
    n1 = ceil_n(raw)
    n2 = ceil_n(n1 * ratio)
    return {
        "method": "Two independent means (superiority, Julious correction)",
        "formula": (
            "n1=(Z(1-a/2)+Z(1-b))^2*(sd1^2+sd2^2/r)/(m1-m2)^2 "
            "+ Z(1-a/2)^2/(2(1+r)); n2=r*n1"
        ),
        "parameters": {"mean1": mean1, "mean2": mean2, "sd1": sd1, "sd2": sd2,
                       "ratio": ratio, "power": power, "alpha": alpha},
        "n1": n1,
        "n2": n2,
        "n_per_group": n1,
        "total": n1 + n2,
        "n_raw": raw,
        "warnings": [],
    }


def superiority_effect_size(
    d: float,
    ratio: float = 1.0,
    power: float = 0.8,
    alpha: float = 0.05,
) -> Dict[str, Any]:
    """Two independent means expressed as Cohen's d."""
    _check_positive(abs(d), "effect size d")
    _check_positive(ratio, "ratio")
    z_alpha = z_two_sided(alpha)
    z_beta = z_power(power)
    raw = (1 + ratio) / ratio * ((z_alpha + z_beta) / abs(d)) ** 2 \
        + z_alpha ** 2 / (2 * (1 + ratio))
    n1 = ceil_n(raw)
    n2 = ceil_n(n1 * ratio)
    return {
        "method": "Two independent means (Cohen's d, Julious correction)",
        "formula": "n1=((1+r)/r)*((Z(1-a/2)+Z(1-b))/d)^2 + Z(1-a/2)^2/(2(1+r)); n2=r*n1",
        "parameters": {"d": d, "ratio": ratio, "power": power, "alpha": alpha},
        "n1": n1,
        "n2": n2,
        "n_per_group": n1,
        "total": n1 + n2,
        "n_raw": raw,
        "warnings": [],
    }


# ------------------------------------------------------- non-inferiority / TOST
def noninferiority_binary(
    p_new: float,
    p_standard: float,
    margin: float,
    harmful: bool = True,
    ratio: float = 1.0,
    power: float = 0.8,
    alpha: float = 0.05,
) -> Dict[str, Any]:
    """Non-inferiority trial with a binary outcome (one-sided alpha).

    ``harmful=True`` means lower is better (e.g. major flares).  ``margin`` is
    the positive non-inferiority margin; ``alpha`` is one-sided.
    """
    _check_prob(p_new, "p_new")
    _check_prob(p_standard, "p_standard")
    _check_positive(margin, "non-inferiority margin")
    _check_positive(ratio, "ratio")

    delta = (p_standard - p_new) if harmful else (p_new - p_standard)
    effective = margin + delta
    if effective <= 0:
        raise ValueError(
            "The new treatment is expected to be worse than the margin allows; "
            "non-inferiority cannot be shown."
        )

    z_alpha = z_one_sided(alpha)
    z_beta = z_power(power)
    raw = (z_alpha + z_beta) ** 2 * (
        p_new * (1 - p_new) + p_standard * (1 - p_standard) / ratio
    ) / effective ** 2
    n_new = ceil_n(raw)
    n_std = ceil_n(n_new * ratio)
    return {
        "method": "Non-inferiority, binary (one-sided)",
        "formula": "n_new=(Z(1-a)+Z(1-b))^2*[p_n(1-p_n)+p_s(1-p_s)/r]/(M+delta)^2",
        "parameters": {"p_new": p_new, "p_standard": p_standard, "margin": margin,
                       "harmful": harmful, "ratio": ratio, "power": power, "alpha": alpha},
        "delta": delta,
        "effective_margin": effective,
        "n_new": n_new,
        "n_std": n_std,
        "n_per_group": n_new,
        "total": n_new + n_std,
        "n_raw": raw,
        "warnings": [],
    }


def noninferiority_means(
    diff: float,
    sd: float,
    margin: float,
    higher_better: bool = True,
    ratio: float = 1.0,
    power: float = 0.8,
    alpha: float = 0.05,
) -> Dict[str, Any]:
    """Non-inferiority trial with a continuous outcome (one-sided alpha).

    ``diff`` is new - standard.  ``higher_better`` says whether larger values
    are favourable; the expected deficit is derived from both.
    """
    _check_positive(sd, "sd")
    _check_positive(margin, "non-inferiority margin")
    _check_positive(ratio, "ratio")

    delta = diff if higher_better else -diff
    effective = margin + delta
    if effective <= 0:
        raise ValueError(
            "The new treatment is expected to be worse than the margin allows; "
            "non-inferiority cannot be shown."
        )

    z_alpha = z_one_sided(alpha)
    z_beta = z_power(power)
    raw = (z_alpha + z_beta) ** 2 * sd ** 2 * (1 + 1 / ratio) / effective ** 2
    n_new = ceil_n(raw)
    n_std = ceil_n(n_new * ratio)
    return {
        "method": "Non-inferiority, continuous (one-sided)",
        "formula": "n_new=(Z(1-a)+Z(1-b))^2*sd^2*(1+1/r)/(M+delta)^2",
        "parameters": {"diff": diff, "sd": sd, "margin": margin,
                       "higher_better": higher_better, "ratio": ratio,
                       "power": power, "alpha": alpha},
        "delta": delta,
        "effective_margin": effective,
        "n_new": n_new,
        "n_std": n_std,
        "n_per_group": n_new,
        "total": n_new + n_std,
        "n_raw": raw,
        "warnings": [],
    }


def _tost_power(se: float, diff: float, margin: float, z_alpha: float) -> float:
    return max(
        0.0,
        _NORMAL.cdf((margin - diff) / se - z_alpha)
        + _NORMAL.cdf((margin + diff) / se - z_alpha)
        - 1,
    )


def _smallest_n(power_fn, target: float, start: int = 2, max_n: int = 200000) -> int:
    """Smallest integer n whose power reaches ``target`` (doubling + bisection)."""
    lo = hi = max(1, start)
    while power_fn(hi) < target:
        lo, hi = hi, hi * 2
        if hi > max_n:
            raise ValueError("Required sample size is too large; check the effect size.")
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if power_fn(mid) >= target:
            hi = mid
        else:
            lo = mid
    return hi


def equivalence_means(
    diff: float,
    sd: float,
    margin: float,
    ratio: float = 1.0,
    power: float = 0.8,
    alpha: float = 0.05,
    design: str = "parallel",
) -> Dict[str, Any]:
    """TOST equivalence for means.  ``alpha`` is the level of each one-sided test."""
    _check_positive(sd, "sd")
    _check_positive(margin, "equivalence margin")
    if abs(diff) >= margin:
        raise ValueError("The expected difference must be smaller than the equivalence margin.")

    z_alpha = z_one_sided(alpha)
    if design == "crossover":
        if ratio != 1:
            raise ValueError("Crossover designs require ratio=1.")
        total = _smallest_n(
            lambda n: _tost_power(math.sqrt(2 * sd ** 2 / n), diff, margin, z_alpha),
            power, start=2,
        )
        total = total if total % 2 == 0 else total + 1
        return {
            "method": "TOST equivalence, continuous crossover",
            "formula": "SE=sqrt(2*sd^2/N); power=Phi((M-d)/SE-Za)+Phi((M+d)/SE-Za)-1",
            "parameters": {"diff": diff, "sd": sd, "margin": margin,
                           "ratio": ratio, "power": power, "alpha": alpha,
                           "design": design},
            "total": total,
            "n1": total // 2,
            "n2": total // 2,
            "per_sequence": total // 2,
            "n_per_group": total // 2,
            "achieved_power": _tost_power(math.sqrt(2 * sd ** 2 / total), diff, margin, z_alpha),
            "warnings": [],
        }
    if design != "parallel":
        raise ValueError("design must be 'parallel' or 'crossover'.")
    _check_positive(ratio, "ratio")
    n1 = _smallest_n(
        lambda n: _tost_power(sd * math.sqrt(1 / n + 1 / (ratio * n)), diff, margin, z_alpha),
        power, start=2,
    )
    n2 = ceil_n(n1 * ratio)
    return {
        "method": "TOST equivalence, continuous parallel",
        "formula": "SE=sd*sqrt(1/n1+1/n2); power=Phi((M-d)/SE-Za)+Phi((M+d)/SE-Za)-1",
        "parameters": {"diff": diff, "sd": sd, "margin": margin, "ratio": ratio,
                       "power": power, "alpha": alpha, "design": design},
        "n1": n1,
        "n2": n2,
        "n_per_group": n1,
        "total": n1 + n2,
        "achieved_power": _tost_power(
            sd * math.sqrt(1 / n1 + 1 / (ratio * n1)), diff, margin, z_alpha
        ),
        "warnings": [],
    }


def equivalence_binary(
    p1: float,
    p2: float,
    margin: float,
    ratio: float = 1.0,
    power: float = 0.8,
    alpha: float = 0.05,
    design: str = "parallel",
) -> Dict[str, Any]:
    """TOST equivalence for two proportions."""
    _check_prob(p1, "p1")
    _check_prob(p2, "p2")
    _check_positive(margin, "equivalence margin")
    diff = p1 - p2
    if abs(diff) >= margin:
        raise ValueError("The expected difference must be smaller than the equivalence margin.")

    z_alpha = z_one_sided(alpha)
    if design == "crossover":
        if ratio != 1:
            raise ValueError("Crossover designs require ratio=1.")
        total = _smallest_n(
            lambda n: _tost_power(
                math.sqrt((p1 * (1 - p1) + p2 * (1 - p2)) / n), diff, margin, z_alpha
            ),
            power, start=2,
        )
        total = total if total % 2 == 0 else total + 1
        return {
            "method": "TOST equivalence, binary crossover",
            "formula": "SE=sqrt((p1q1+p2q2)/N); power=Phi((M-d)/SE-Za)+Phi((M+d)/SE-Za)-1",
            "parameters": {"p1": p1, "p2": p2, "margin": margin, "ratio": ratio,
                           "power": power, "alpha": alpha, "design": design},
            "total": total,
            "n1": total // 2,
            "n2": total // 2,
            "per_sequence": total // 2,
            "n_per_group": total // 2,
            "achieved_power": _tost_power(
                math.sqrt((p1 * (1 - p1) + p2 * (1 - p2)) / total), diff, margin, z_alpha
            ),
            "warnings": [],
        }
    if design != "parallel":
        raise ValueError("design must be 'parallel' or 'crossover'.")
    _check_positive(ratio, "ratio")
    n1 = _smallest_n(
        lambda n: _tost_power(
            math.sqrt(p1 * (1 - p1) / n + p2 * (1 - p2) / (ratio * n)),
            diff, margin, z_alpha,
        ),
        power, start=2,
    )
    n2 = ceil_n(n1 * ratio)
    return {
        "method": "TOST equivalence, binary parallel",
        "formula": "SE=sqrt(p1q1/n1+p2q2/n2); power=Phi((M-d)/SE-Za)+Phi((M+d)/SE-Za)-1",
        "parameters": {"p1": p1, "p2": p2, "margin": margin, "ratio": ratio,
                       "power": power, "alpha": alpha, "design": design},
        "n1": n1,
        "n2": n2,
        "n_per_group": n1,
        "total": n1 + n2,
        "achieved_power": _tost_power(
            math.sqrt(p1 * (1 - p1) / n1 + p2 * (1 - p2) / (ratio * n1)),
            diff, margin, z_alpha,
        ),
        "warnings": [],
    }


# --------------------------------------------------------- one-sample / paired
def single_mean(sd: float, margin: float, confidence: float = 0.95) -> Dict[str, Any]:
    """Sample size to estimate a mean with a given margin of error."""
    _check_positive(sd, "sd")
    _check_positive(margin, "margin of error")
    if not 0 < confidence < 1:
        raise ValueError("confidence must be between 0 and 1.")
    z = z_two_sided(1 - confidence)
    raw = (z * sd / margin) ** 2
    return {
        "method": "Single mean (confidence interval)",
        "formula": "n = (Z(1-a/2)*sd/d)^2",
        "parameters": {"sd": sd, "margin": margin, "confidence": confidence},
        "n": ceil_n(raw),
        "n_raw": raw,
        "warnings": [],
    }


def paired_mean(
    mean_diff: float,
    sd_diff: float,
    power: float = 0.8,
    alpha: float = 0.05,
) -> Dict[str, Any]:
    """Paired/one-sample t test (Julious correction)."""
    if mean_diff == 0:
        raise ValueError("The mean difference must be non-zero.")
    _check_positive(sd_diff, "SD of the difference")
    d = abs(mean_diff) / sd_diff
    z_alpha = z_two_sided(alpha)
    z_beta = z_power(power)
    raw = (z_alpha + z_beta) ** 2 / d ** 2 + z_alpha ** 2 / 2
    return {
        "method": "Paired/one-sample mean (Julious correction)",
        "formula": "n = (Z(1-a/2)+Z(1-b))^2/d^2 + Z(1-a/2)^2/2",
        "parameters": {"mean_diff": mean_diff, "sd_diff": sd_diff,
                       "power": power, "alpha": alpha},
        "n": ceil_n(raw),
        "n_per_group": ceil_n(raw),
        "n_raw": raw,
        "warnings": [],
    }


def mcnemar(
    p_before: float,
    p_after: float,
    power: float = 0.8,
    alpha: float = 0.05,
) -> Dict[str, Any]:
    """McNemar paired proportions (Connor 1987)."""
    _check_prob(p_before, "p_before")
    _check_prob(p_after, "p_after")
    if p_before == p_after:
        raise ValueError("The two proportions must differ.")

    z_alpha = z_two_sided(alpha)
    z_beta = z_power(power)
    psi = p_before * (1 - p_after) / (p_after * (1 - p_before))
    pi_disc = p_before * (1 - p_after) + p_after * (1 - p_before)
    raw = (
        z_alpha * (psi + 1)
        + z_beta * math.sqrt((psi + 1) ** 2 - (psi - 1) ** 2 * pi_disc)
    ) ** 2 / ((psi - 1) ** 2 * pi_disc)
    n_pairs = ceil_n(raw)
    return {
        "method": "McNemar paired proportions (Connor 1987)",
        "formula": (
            "psi=pA(1-pB)/(pB(1-pA)); n=[Za(psi+1)+Zb*sqrt((psi+1)^2-(psi-1)^2*pi_d)]^2"
            "/((psi-1)^2*pi_d)"
        ),
        "parameters": {"p_before": p_before, "p_after": p_after,
                       "power": power, "alpha": alpha},
        "psi": psi,
        "discordant_prob": pi_disc,
        "n_pairs": n_pairs,
        "total": 2 * n_pairs,
        "n_raw": raw,
        "warnings": [],
    }


# ---------------------------------------------------------- diagnostic accuracy
def diagnostic_accuracy(
    value: float,
    prevalence: float,
    margin: float,
    alpha: float = 0.05,
    metric: str = "sensitivity",
) -> Dict[str, Any]:
    """Buderer (1996) sample size for sensitivity or specificity."""
    _check_prob(value, "sensitivity/specificity")
    _check_prob(prevalence, "prevalence")
    _check_prob(margin, "margin of error")
    if metric not in ("sensitivity", "specificity"):
        raise ValueError("metric must be 'sensitivity' or 'specificity'.")

    z = z_two_sided(alpha)
    need = z * z * value * (1 - value) / margin ** 2
    denominator = prevalence if metric == "sensitivity" else 1 - prevalence
    total = ceil_n(need / denominator)
    return {
        "method": f"Diagnostic accuracy ({metric}, Buderer)",
        "formula": "n = Z^2*p(1-p)/(d^2*prevalence) (sensitivity) or /(d^2*(1-prevalence))",
        "parameters": {"value": value, "prevalence": prevalence, "margin": margin,
                       "alpha": alpha, "metric": metric},
        "n_group": ceil_n(need),
        "n": total,
        "sample_size": total,
        "n_raw": need / denominator,
        "warnings": [],
    }


def auc(
    expected_auc: float,
    null_auc: float = 0.5,
    neg_pos_ratio: float = 1.0,
    power: float = 0.8,
    alpha: float = 0.05,
) -> Dict[str, Any]:
    """Hanley-McNeil AUC sample size (as in MedCalc)."""
    if not (isinstance(expected_auc, (int, float)) and 0 < expected_auc < 1):
        raise ValueError("expected_auc must be between 0 and 1.")
    if not (isinstance(null_auc, (int, float)) and 0 < null_auc < 1):
        raise ValueError("null_auc must be between 0 and 1.")
    if expected_auc == null_auc:
        raise ValueError("The expected AUC must differ from the null value.")
    _check_positive(neg_pos_ratio, "neg_pos_ratio")

    def variance(a: float) -> float:
        q1 = a / (2 - a)
        q2 = 2 * a * a / (1 + a)
        return (q2 - a * a) + (q1 - a * a) / neg_pos_ratio

    z_alpha = z_two_sided(alpha)
    z_beta = z_power(power)
    raw = (
        z_alpha * math.sqrt(variance(null_auc))
        + z_beta * math.sqrt(variance(expected_auc))
    ) ** 2 / (expected_auc - null_auc) ** 2
    n_pos = ceil_n(raw)
    n_neg = ceil_n(n_pos * neg_pos_ratio)
    return {
        "method": "AUC (Hanley-McNeil variance)",
        "formula": (
            "V(A)=(Q2-A^2)+(Q1-A^2)/R; Q1=A/(2-A); Q2=2A^2/(1+A); "
            "n_pos=[Za*sqrt(V(A0))+Zb*sqrt(V(A1))]^2/(A1-A0)^2; n_neg=R*n_pos"
        ),
        "parameters": {"expected_auc": expected_auc, "null_auc": null_auc,
                       "neg_pos_ratio": neg_pos_ratio, "power": power, "alpha": alpha},
        "n_pos": n_pos,
        "n_neg": n_neg,
        "n_per_group": n_pos,
        "total": n_pos + n_neg,
        "n_raw": raw,
        "warnings": [],
    }


# --------------------------------------------------------- >2 groups (control)
def anova_control(
    effect_size_d: float,
    num_groups: int,
    power: float = 0.8,
    alpha: float = 0.05,
) -> Dict[str, Any]:
    """g groups vs a control, square-root allocation (SampSize rule).

    Each treatment-vs-control comparison gets the requested power; alpha is
    not adjusted for multiplicity.
    """
    _check_positive(abs(effect_size_d), "effect size d")
    if not (isinstance(num_groups, int) and 2 <= num_groups <= 20):
        raise ValueError("num_groups must be a whole number from 2 to 20.")

    z_alpha = z_two_sided(alpha)
    z_beta = z_power(power)
    root = math.sqrt(num_groups - 1)
    n_control = ceil_n(
        (1 + root) * (z_alpha + z_beta) ** 2 / effect_size_d ** 2
        + z_alpha ** 2 * root / (2 * (1 + root))
    )
    n_treatment = ceil_n(n_control / root)
    return {
        "method": "Treatments vs control (square-root allocation)",
        "formula": (
            "n_ctrl=(1+sqrt(g-1))*(Z(1-a/2)+Z(1-b))^2/d^2 "
            "+Z(1-a/2)^2*sqrt(g-1)/(2(1+sqrt(g-1))); n_treat=n_ctrl/sqrt(g-1)"
        ),
        "parameters": {"effect_size_d": effect_size_d, "num_groups": num_groups,
                       "power": power, "alpha": alpha},
        "n_control": n_control,
        "n_treatment": n_treatment,
        "n_per_group": n_treatment,
        "total": n_control + (num_groups - 1) * n_treatment,
        "warnings": ["Alpha is not adjusted for the g-1 comparisons."],
    }
