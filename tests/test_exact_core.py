"""Regression tests for the exact scientific core.

Two layers are pinned here:

1. ``calculators.exact_methods`` against values read from the live
   https://sampsize.evidencia.ai calculator (the reverse-engineering audit).
2. The repo's public engines against the exact noncentral t / noncentral F /
   Schoenfeld references, so the t-test, ANOVA, survival and non-inferiority
   fixes cannot silently regress.

Run with: ``python -m pytest tests -q``
"""
import math

import pytest
from scipy import stats

from calculators import exact_methods as ex
from calculators.advanced_sample_size import SampleSizeCalculator as Adv
from calculators.clinical_sample_size import calculate_sample_size as clinical
from calculators.sample_size_calculator import SampleSizeCalculator as Core


# --------------------------------------------------------------------------
# 1. Evidencia parity (values read from the live page, defaults + edited inputs)
# --------------------------------------------------------------------------
EVIDENCIA_CASES = [
    ("S1 single proportion + FPC", lambda: ex.single_proportion(0.151, 0.05, 0.95, 7439)["n_adj"], 192),
    ("S1 uncorrected", lambda: ex.single_proportion(0.151, 0.05, 0.95, 7439)["n_inf"], 197),
    ("S2 case-control", lambda: ex.two_proportions(0.766, 0.20, 1, 0.90, 0.05)["n1"], 15),
    ("S2 continuity correction", lambda: ex.two_proportions(0.766, 0.20, 1, 0.90, 0.05, True)["n1_cc"], 19),
    ("S3 cohort", lambda: ex.two_proportions(0.18, 0.049, 1, 0.90, 0.05)["n1"], 123),
    ("S3 continuity correction", lambda: ex.two_proportions(0.18, 0.049, 1, 0.90, 0.05, True)["n1_cc"], 138),
    ("S3 unequal allocation", lambda: ex.two_proportions(0.2, 0.1, 2, 0.90, 0.05)["n1"], 195),
    ("S3 unequal allocation control arm", lambda: ex.two_proportions(0.2, 0.1, 2, 0.90, 0.05)["n0"], 390),
    ("S4 matched case-control", lambda: ex.matched_case_control(2.68, 0.336, 0.2, 1, 0.90, 0.05)["n_cases"], 112),
    ("S5 paired cohort", lambda: ex.paired_cohort(0.51, 0.47, 0.2, 0.80, 0.05)["n_pairs"], 1961),
    ("S6 survival", lambda: ex.survival_time(8.8, 6.9, 2, 12, 1, 0.90, 0.05)["n_exp"], 522),
    ("S6 survival events", lambda: ex.survival_time(8.8, 6.9, 2, 12, 1, 0.90, 0.05)["events_required"], 711),
    ("S6 edited inputs", lambda: ex.survival_time(10, 5, 1, 2, 1, 0.90, 0.05)["n_exp"], 213),
    ("S7 correlation", lambda: ex.correlation(0.46, 0, 0.90, 0.05)["n"], 46),
    ("S8 superiority means", lambda: ex.superiority_means(20.3, 11.4, 14.5, 14.5, 1, 0.90, 0.05)["n1"], 57),
    ("S8 effect size d=0.8, 90%", lambda: ex.superiority_effect_size(0.8, 1, 0.90, 0.05)["n1"], 34),
    ("S8 binary .3/.5, 90%", lambda: ex.two_proportions(0.3, 0.5, 1, 0.90, 0.05)["n1"], 124),
    ("S9 non-inferiority binary", lambda: ex.noninferiority_binary(0.17, 0.14, 0.20, True, 1, 0.90, 0.05)["n_new"], 78),
    ("S10 equivalence", lambda: ex.equivalence_means(0, 10, 5, 1, 0.90, 0.05)["n1"], 87),
    ("SS1 single mean", lambda: ex.single_mean(10, 2, 0.95)["n"], 97),
    ("SS2 paired mean", lambda: ex.paired_mean(5, 10, 0.80, 0.05)["n"], 34),
    ("SS3 McNemar", lambda: ex.mcnemar(0.30, 0.50, 0.80, 0.05)["n_pairs"], 96),
    ("SS5 treatments vs control", lambda: ex.anova_control(0.4, 3, 0.80, 0.05)["n_control"], 120),
    ("SS6 diagnostic accuracy", lambda: ex.diagnostic_accuracy(0.90, 0.10, 0.05, 0.05)["n"], 1383),
    ("SS7 AUC", lambda: ex.auc(0.80, 0.50, 1, 0.80, 0.05)["n_pos"], 13),
]


@pytest.mark.parametrize("name,fn,expected", EVIDENCIA_CASES, ids=[c[0] for c in EVIDENCIA_CASES])
def test_evidencia_parity(name, fn, expected):
    assert fn() == expected


# --------------------------------------------------------------------------
# 2. Exact-distribution helpers used as references
# --------------------------------------------------------------------------
def exact_two_sample_t_n(d, alpha=0.05, power=0.8):
    for n in range(2, 20000):
        df = 2 * n - 2
        ncp = d * math.sqrt(n / 2)
        tcrit = stats.t.ppf(1 - alpha / 2, df)
        if 1 - stats.nct.cdf(tcrit, df, ncp) + stats.nct.cdf(-tcrit, df, ncp) >= power:
            return n
    raise AssertionError("not reached")


def exact_paired_t_n(d, alpha=0.05, power=0.8):
    for n in range(2, 20000):
        df = n - 1
        ncp = d * math.sqrt(n)
        tcrit = stats.t.ppf(1 - alpha / 2, df)
        if 1 - stats.nct.cdf(tcrit, df, ncp) + stats.nct.cdf(-tcrit, df, ncp) >= power:
            return n
    raise AssertionError("not reached")


def exact_anova_n(f, k=3, alpha=0.05, power=0.8):
    for n in range(2, 20000):
        df1, df2 = k - 1, k * (n - 1)
        ncp = f ** 2 * n * k
        fcrit = stats.f.ppf(1 - alpha, df1, df2)
        if 1 - stats.ncf.cdf(fcrit, df1, df2, ncp) >= power:
            return n
    raise AssertionError("not reached")


# --------------------------------------------------------------------------
# 3. Repo engines vs the exact references
# --------------------------------------------------------------------------
@pytest.mark.parametrize("d", [0.2, 0.5, 0.8, 1.0])
def test_core_two_sample_t_is_exact(d):
    core = Core()
    got = core.power_analysis("two_sample_t_test", cohens_d=d)["sample_size_per_group"]
    assert got == exact_two_sample_t_n(d)


@pytest.mark.parametrize("d", [0.2, 0.5, 0.8, 1.0])
def test_core_paired_t_is_exact(d):
    core = Core()
    got = core.power_analysis("one_sample_t_test", cohens_d=d)["sample_size"]
    assert got == exact_paired_t_n(d)


@pytest.mark.parametrize("d", [0.2, 0.5, 0.8, 1.0])
def test_advanced_t_tests_are_exact(d):
    adv = Adv()
    assert adv.ttest_independent(d)["n1"] == exact_two_sample_t_n(d)
    assert adv.ttest_paired(d)["n"] == exact_paired_t_n(d)


@pytest.mark.parametrize("f", [0.25, 0.40, 0.50])
def test_advanced_anova_is_exact(f):
    adv = Adv()
    got = adv.anova(f, 3)["n_per_group"]
    assert got == exact_anova_n(f, 3)


def test_fleiss_proportions_and_continuity_correction():
    core = Core()
    base = core.power_analysis("two_sample_proportion", p1=0.766, p2=0.20, power=0.90)
    assert base["sample_size_per_group"] == 15
    assert base["sample_size"] == 30

    cc = core.power_analysis(
        "two_sample_proportion", p1=0.766, p2=0.20, power=0.90,
        continuity_correction=True,
    )
    assert cc["sample_size_per_group_cc"] == 19
    assert cc["sample_size_cc"] == 38


def test_unequal_allocation():
    core = Core()
    res = core.power_analysis("two_sample_t_test", cohens_d=0.5, ratio=2)
    assert res["sample_size_per_group"] == 48
    assert res["sample_size_group2"] == 96
    assert res["sample_size"] == 144

    prop = core.power_analysis("two_sample_proportion", p1=0.2, p2=0.1, power=0.9, ratio=2)
    assert prop["sample_size_per_group"] == 195
    assert prop["sample_size_control"] == 390


def test_survival_logrank_is_schoenfeld():
    adv = Adv()
    res = adv.survival_logrank(0.5, 0.05, 0.8, p_event=0.5)
    assert res["total_events"] == 66
    assert res["n_per_group"] == 66
    assert res["total_n"] == 132

    res30 = adv.survival_logrank(0.5, 0.05, 0.8, p_event=0.3)
    assert res30["total_events"] == 66
    assert res30["total_n"] == 220


def test_non_inferiority_deficit_sign():
    adv = Adv()
    equal = adv.noninferiority(0, 10, margin=5)
    assert equal["n_per_group"] == 63

    worse = adv.noninferiority(-2, 10, margin=5)
    assert worse["effective_margin"] == 3
    assert worse["n_per_group"] == 175


def test_clinical_alpha_and_power_are_respected():
    base = clinical("cohort", p1=0.15, p2=0.05, dropout_rate=0)["theoretical_per_group"]
    alpha01 = clinical("cohort", p1=0.15, p2=0.05, alpha=0.01, dropout_rate=0)["theoretical_per_group"]
    power95 = clinical("cohort", p1=0.15, p2=0.05, power=0.95, dropout_rate=0)["theoretical_per_group"]

    assert base == 141
    assert alpha01 == 209
    assert power95 == 231
    assert alpha01 > base and power95 > base


def test_single_proportion_and_fpc():
    core = Core()
    assert core.cochran(p=0.151, e=0.05)["sample_size"] == 197
    assert core.finite_correction(197, 7439)["sample_size"] == 192
    assert core.single_proportion(0.151, 0.05, population=7439)["n_adj"] == 192


def test_new_design_methods_are_wired():
    core = Core()
    assert core.case_control(2.68, 0.336, power=0.90)["n1"] == 89
    assert core.cohort(1.085, 0.47, power=0.80)["n1"] == 2457
    assert core.matched_case_control(2.68, 0.336, power=0.90)["n_cases"] == 112
    assert core.paired_cohort(0.51, 0.47)["n_pairs"] == 1961
    assert core.correlation(0.46, power=0.90)["n"] == 46
    assert core.survival_time(8.8, 6.9, accrual=2, follow_up=12, power=0.90)["n_exp"] == 522
    assert core.equivalence_means(0, 10, 5, power=0.90)["n1"] == 87
    assert core.equivalence_binary(0.70, 0.70, 0.10, power=0.90)["n1"] == 455
    assert core.noninferiority_means(0, 10, 5, power=0.90)["n_new"] == 69
    assert core.mcnemar(0.30, 0.50)["n_pairs"] == 96
    assert core.diagnostic_accuracy(0.90, 0.10, 0.05)["n"] == 1383
    assert core.auc(0.80)["n_pos"] == 13
    assert core.anova_control(0.4, 3)["n_control"] == 120


def test_invalid_inputs_raise():
    with pytest.raises(ValueError):
        ex.two_proportions(0.5, 0.5)
    with pytest.raises(ValueError):
        ex.matched_case_control(1.0, 0.3)
    with pytest.raises(ValueError):
        ex.equivalence_means(1.0, 1.0, 1.0)
    with pytest.raises(ValueError):
        Adv().noninferiority(-6, 10, margin=5)
    with pytest.raises(ValueError):
        ex.survival_time(10, 10)
