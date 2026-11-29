"""Advanced sample-size engine.

The t-test and one-way ANOVA routines use the exact noncentral t / noncentral F
distributions (the same reference standard as G*Power and R), rather than the
plain normal approximation.  Closed-form designs delegate to
``calculators.exact_methods`` so there is a single source of truth.
"""
import math

import numpy as np
from scipy import stats

try:  # package import
    from . import exact_methods as exact
except ImportError:  # direct script-style import
    import exact_methods as exact


def _paired_t_power(d: float, n: int, alpha: float) -> float:
    """Exact power of a one-sample/paired two-sided t test."""
    df = n - 1
    ncp = d * math.sqrt(n)
    tcrit = stats.t.ppf(1 - alpha / 2, df)
    return float(1 - stats.nct.cdf(tcrit, df, ncp) + stats.nct.cdf(-tcrit, df, ncp))


def _two_sample_t_power(d: float, n1: int, n2: int, alpha: float) -> float:
    """Exact power of a two-sample pooled two-sided t test."""
    df = n1 + n2 - 2
    ncp = d * math.sqrt(n1 * n2 / (n1 + n2))
    tcrit = stats.t.ppf(1 - alpha / 2, df)
    return float(1 - stats.nct.cdf(tcrit, df, ncp) + stats.nct.cdf(-tcrit, df, ncp))


def _anova_power(f: float, n_per_group: int, k: int, alpha: float) -> float:
    """Exact power of a one-way fixed-effects ANOVA (noncentral F)."""
    df1, df2 = k - 1, k * (n_per_group - 1)
    ncp = f ** 2 * n_per_group * k
    fcrit = stats.f.ppf(1 - alpha, df1, df2)
    return float(1 - stats.ncf.cdf(fcrit, df1, df2, ncp))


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


class SampleSizeCalculator:
    # ---------------------------------------------------------- t tests / ANOVA
    def ttest_independent(self, effect_size, alpha=0.05, power=0.8, ratio=1.0):
        """Two-sample independent t test, exact noncentral-t solution.

        Returns ``n1``, ``n2`` and ``total``.  ``ratio`` is group 2 per group 1.
        """
        if effect_size == 0:
            raise ValueError("Effect size must be non-zero.")
        if not 0 < alpha < 1:
            raise ValueError("alpha must be between 0 and 1.")
        if not 0 < power < 1:
            raise ValueError("power must be between 0 and 1.")
        if ratio <= 0:
            raise ValueError("ratio must be greater than 0.")

        d = abs(effect_size)

        def power_for(n1: int) -> float:
            return _two_sample_t_power(d, n1, math.ceil(n1 * ratio), alpha)

        n1 = _smallest_n(power_for, power)
        n2 = math.ceil(n1 * ratio)
        return {
            "n1": n1,
            "n2": n2,
            "n_per_group": n1,
            "total": n1 + n2,
            "effect_size": d,
            "ratio": ratio,
            "alpha": alpha,
            "power": power,
            "achieved_power": round(_two_sample_t_power(d, n1, n2, alpha), 4),
            "method": "Two-sample t test (exact noncentral t)",
            "note": "Exact noncentral-t solution; matches G*Power / R pwr.t2n.test.",
        }

    def ttest_paired(self, effect_size, alpha=0.05, power=0.8):
        """Paired/one-sample t test, exact noncentral-t solution."""
        if effect_size == 0:
            raise ValueError("Effect size must be non-zero.")
        if not 0 < alpha < 1:
            raise ValueError("alpha must be between 0 and 1.")
        if not 0 < power < 1:
            raise ValueError("power must be between 0 and 1.")

        d = abs(effect_size)
        n = _smallest_n(lambda candidate: _paired_t_power(d, candidate, alpha), power)
        return {
            "n": n,
            "n_per_group": n,
            "effect_size": d,
            "alpha": alpha,
            "power": power,
            "achieved_power": round(_paired_t_power(d, n, alpha), 4),
            "method": "Paired/one-sample t test (exact noncentral t)",
            "note": "Exact noncentral-t solution; matches G*Power / R pwr.t.test.",
        }

    def chisquare(self, p1, p2, alpha=0.05, power=0.8, ratio=1.0,
                  continuity_correction=False):
        """Two-proportion comparison (Fleiss), with optional continuity correction."""
        result = exact.two_proportions(p1, p2, ratio, power, alpha, continuity_correction)
        return {
            "n1": result["n1"],
            "n_per_group": result["n1"],
            "n2": result["n0"],
            "total": result["total"],
            "n1_cc": result["n1_cc"],
            "n2_cc": result["n0_cc"],
            "total_cc": result["total_cc"],
            "method": result["method"],
            "formula": result["formula"],
            "parameters": result["parameters"],
        }

    def anova(self, f, k, alpha=0.05, power=0.8):
        """One-way fixed-effects ANOVA, exact noncentral-F solution (G*Power)."""
        if f <= 0:
            raise ValueError("Cohen's f must be greater than 0.")
        if not isinstance(k, int) or not 2 <= k <= 20:
            raise ValueError("The number of groups must be a whole number from 2 to 20.")
        if not 0 < alpha < 1 or not 0 < power < 1:
            raise ValueError("alpha and power must be between 0 and 1.")

        n_per_group = _smallest_n(
            lambda n: _anova_power(f, n, k, alpha), power
        )
        return {
            "n_per_group": n_per_group,
            "total": n_per_group * k,
            "k": k,
            "f": f,
            "alpha": alpha,
            "power": power,
            "achieved_power": round(_anova_power(f, n_per_group, k, alpha), 4),
            "method": "One-way ANOVA (exact noncentral F)",
            "note": "Exact noncentral-F solution; matches G*Power and R pwr.anova.test.",
        }

    # --------------------------------------------------------------- survival
    def survival_logrank(self, hazard_ratio, alpha=0.05, power=0.8, p_event=0.5,
                         ratio=1.0):
        """Schoenfeld log-rank events and sample size (equal or unequal allocation).

        ``p_event`` is the probability that a recruited subject is observed to
        have an event.  The total number of events depends only on the hazard
        ratio, alpha and power; the sample size is ``events / p_event``.
        """
        if hazard_ratio <= 0 or hazard_ratio == 1:
            raise ValueError("Hazard ratio must be greater than 0 and different from 1.")
        if not 0 < p_event <= 1:
            raise ValueError("p_event must be between 0 and 1.")
        if ratio <= 0:
            raise ValueError("ratio must be greater than 0.")
        if not 0 < alpha < 1 or not 0 < power < 1:
            raise ValueError("alpha and power must be between 0 and 1.")

        z_alpha = stats.norm.ppf(1 - alpha / 2)
        z_beta = stats.norm.ppf(power)
        events_raw = (1 + ratio) ** 2 / ratio * (z_alpha + z_beta) ** 2 / math.log(hazard_ratio) ** 2
        total_events = math.ceil(events_raw)

        total_n_raw = total_events / p_event
        n_exp = math.ceil(total_n_raw / (1 + ratio))
        n_ctl = math.ceil(total_n_raw * ratio / (1 + ratio))
        total_n = n_exp + n_ctl

        return {
            "events_per_group": math.ceil(total_events / 2) if ratio == 1 else None,
            "total_events": total_events,
            "events_required": total_events,
            "n_exp": n_exp,
            "n_control": n_ctl,
            "n_per_group": n_exp,
            "total_n": total_n,
            "hazard_ratio": hazard_ratio,
            "p_event": p_event,
            "ratio": ratio,
            "method": "Schoenfeld log-rank",
            "note": (
                "Schoenfeld total events d = (1+r)^2/r * (z(1-a/2)+z(1-b))^2 / ln(HR)^2; "
                "N = ceil(d / p_event).  For accrual/follow-up event probabilities use "
                "survival_time()."
            ),
        }

    def survival_time(self, median_experimental, median_control, **kwargs):
        """Schoenfeld design with accrual/follow-up (exponential survival)."""
        return exact.survival_time(median_experimental, median_control, **kwargs)

    # -------------------------------------------------------- non-inferiority
    def noninferiority(self, delta, sigma, alpha=0.025, power=0.8, margin=0):
        """Non-inferiority, continuous outcome (one-sided alpha).

        ``delta`` is the expected difference in the *favourable* direction
        (new - standard when higher is better; standard - new when lower is
        better).  ``margin`` is the positive non-inferiority margin.  The
        effective distance to the margin is ``margin + delta``.
        """
        if sigma <= 0:
            raise ValueError("sigma must be greater than 0.")
        if margin <= 0:
            raise ValueError("margin must be greater than 0.")
        if margin + delta <= 0:
            raise ValueError(
                "The expected deficit is larger than the margin; non-inferiority cannot be shown."
            )
        if not 0 < alpha < 1 or not 0 < power < 1:
            raise ValueError("alpha and power must be between 0 and 1.")

        z_alpha = stats.norm.ppf(1 - alpha)  # one-sided
        z_beta = stats.norm.ppf(power)
        effective = margin + delta
        n_per_group = math.ceil(
            (z_alpha + z_beta) ** 2 * 2 * sigma ** 2 / effective ** 2
        )
        return {
            "n_per_group": n_per_group,
            "total": n_per_group * 2,
            "delta": delta,
            "margin": margin,
            "effective_margin": effective,
            "method": "Non-inferiority, continuous (one-sided)",
            "note": "n = (z(1-a)+z(1-b))^2 * 2*sigma^2 / (margin + delta)^2, one-sided alpha.",
        }

    # ------------------------------------------------ exact-method convenience
    def matched_case_control(self, odds_ratio, p0, **kwargs):
        """Dupont (1988) 1:M matched case-control design."""
        return exact.matched_case_control(odds_ratio, p0, **kwargs)

    def paired_cohort(self, p1, p0, **kwargs):
        """Dupont paired-cohort design for a binary outcome."""
        return exact.paired_cohort(p1, p0, **kwargs)

    def correlation(self, r, r0=0.0, **kwargs):
        """Fisher-z sample size for a correlation coefficient."""
        return exact.correlation(r, r0, **kwargs)

    def equivalence(self, diff, sd, margin, **kwargs):
        """TOST equivalence for means (parallel or crossover)."""
        return exact.equivalence_means(diff, sd, margin, **kwargs)

    def equivalence_binary(self, p1, p2, margin, **kwargs):
        """TOST equivalence for two proportions (parallel or crossover)."""
        return exact.equivalence_binary(p1, p2, margin, **kwargs)

    def noninferiority_binary(self, p_new, p_standard, margin, harmful=True, **kwargs):
        """Non-inferiority trial with a binary outcome (one-sided alpha)."""
        return exact.noninferiority_binary(p_new, p_standard, margin, harmful, **kwargs)

    def noninferiority_means(self, diff, sd, margin, higher_better=True, **kwargs):
        """Non-inferiority trial with a continuous outcome (one-sided alpha)."""
        return exact.noninferiority_means(diff, sd, margin, higher_better, **kwargs)

    def single_mean(self, sd, margin, confidence=0.95):
        """Sample size to estimate a mean with a given margin of error."""
        return exact.single_mean(sd, margin, confidence)

    def auc(self, expected_auc, null_auc=0.5, **kwargs):
        """Hanley-McNeil AUC sample size."""
        return exact.auc(expected_auc, null_auc, **kwargs)

    def adjust_for_dropout(self, n, dropout_rate=0.2):
        adjusted = int(np.ceil(n / (1 - dropout_rate)))
        return {"original": n, "dropout_rate": dropout_rate, "adjusted": adjusted}

    # ------------------------------------------------------------ RM-ANOVA
    def rm_anova_power(self, f, ng, nm, n_total, corr=0.5, epsilon=1.0, alpha=0.05):
        df1 = (ng - 1) * (nm - 1) * epsilon
        df2 = (n_total - ng) * (nm - 1) * epsilon
        ncp = f**2 * n_total * nm * epsilon / (ng * (1 - corr))
        f_crit = stats.f.ppf(1 - alpha, df1, df2)
        power = 1 - stats.ncf.cdf(f_crit, df1, df2, ncp)
        return power

    def rm_anova(self, f, ng, nm, power=0.8, corr=0.5, epsilon=1.0, alpha=0.05, n_per_group_min=3):
        ng = int(ng)
        nm = int(nm)
        if ng < 2:
            raise ValueError("Number of groups must be >= 2")
        if nm < 2:
            raise ValueError("Number of measurements must be >= 2")
        low = ng * n_per_group_min
        high = ng * 2000
        while low < high:
            mid = (low + high) // 2
            p = self.rm_anova_power(f, ng, nm, mid, corr, epsilon, alpha)
            if p >= power:
                high = mid
            else:
                low = mid + 1
        n_total = low
        n_per_group = n_total // ng
        realized_power = self.rm_anova_power(f, ng, nm, n_total, corr, epsilon, alpha)
        return {
            "total_n": n_total,
            "n_per_group": n_per_group,
            "effect_size_f": f,
            "num_groups": ng,
            "num_measurements": nm,
            "correlation": corr,
            "sphericity_correction": epsilon,
            "alpha": alpha,
            "target_power": power,
            "realized_power": round(realized_power, 4),
            "notes": "Test: Within-between interaction. RM-ANOVA using non-central F distribution (G*Power method)."
        }

    def power_curve(self, effect_sizes, test_func, **kwargs):
        results = []
        for es in effect_sizes:
            result = test_func(es, **kwargs)
            results.append((es, result))
        return results
