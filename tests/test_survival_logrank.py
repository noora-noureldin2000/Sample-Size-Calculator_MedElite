import math

import pytest
from scipy import stats

from calculators.advanced_sample_size import SampleSizeCalculator


def _schoenfeld_total_events(hazard_ratio, alpha, power):
    z_alpha = stats.norm.ppf(1 - alpha / 2)
    z_beta = stats.norm.ppf(power)
    # Schoenfeld formula for 1:1 allocation: Var(log HR) ~ 4 / E_total.
    return 4 * (z_alpha + z_beta) ** 2 / (math.log(hazard_ratio) ** 2)


def _logrank_power_from_events(hazard_ratio, total_events, alpha):
    z_alpha = stats.norm.ppf(1 - alpha / 2)
    ncp = abs(math.log(hazard_ratio)) * math.sqrt(total_events) / 2
    return stats.norm.sf(z_alpha - ncp) + stats.norm.cdf(-z_alpha - ncp)


@pytest.mark.parametrize(
    "hazard_ratio,alpha,power,p_event",
    [
        (0.7, 0.05, 0.8, 0.5),
        (0.7, 0.05, 0.8, 0.8),
        (0.7, 0.05, 0.8, 0.2),
        (1.4, 0.05, 0.9, 0.6),
    ],
)
def test_survival_logrank_matches_schoenfeld_formula(hazard_ratio, alpha, power, p_event):
    calc = SampleSizeCalculator()
    result = calc.survival_logrank(hazard_ratio, alpha=alpha, power=power, p_event=p_event)

    e_total_exact = _schoenfeld_total_events(hazard_ratio, alpha, power)
    e_per_group_exact = e_total_exact / 2

    assert result["total_events"] == math.ceil(e_total_exact)
    assert result["events_per_group"] == math.ceil(e_per_group_exact)
    assert result["n_per_group"] == math.ceil(e_per_group_exact / p_event)
    assert result["total_n"] == 2 * result["n_per_group"]


def test_survival_logrank_achieves_target_power_from_enrolled_subjects():
    calc = SampleSizeCalculator()
    for p_event in (0.2, 0.5, 0.8):
        result = calc.survival_logrank(0.7, alpha=0.05, power=0.8, p_event=p_event)
        e_total_exact = _schoenfeld_total_events(0.7, 0.05, 0.8)
        expected_events_per_group = result["n_per_group"] * p_event
        expected_total_events = result["total_n"] * p_event

        assert expected_events_per_group >= e_total_exact / 2
        achieved_power = _logrank_power_from_events(0.7, expected_total_events, 0.05)
        assert achieved_power >= 0.8


def test_survival_logrank_required_events_do_not_depend_on_event_rate():
    calc = SampleSizeCalculator()
    low_rate = calc.survival_logrank(0.7, alpha=0.05, power=0.8, p_event=0.2)
    high_rate = calc.survival_logrank(0.7, alpha=0.05, power=0.8, p_event=0.8)

    assert low_rate["total_events"] == high_rate["total_events"]
    assert low_rate["events_per_group"] == high_rate["events_per_group"]
    assert low_rate["n_per_group"] > high_rate["n_per_group"]
