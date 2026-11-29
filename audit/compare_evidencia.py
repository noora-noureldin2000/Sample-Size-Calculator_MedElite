"""Reverse-engineering audit: sampsize.evidencia.ai vs this repository.

The `ev_*` functions are a line-by-line Python port of the minified React bundle
served at https://sampsize.evidencia.ai/assets/index-Bm4JY5qe.js
(helpers ue/z_alpha/z_beta + Hd, nr, $d, mc, Wd, Vd, Qd, qd, gc, Zd, bd, Gd, Kd,
Yd, Xd, Jd, ep, tp, np, rp).  They are checked against the values the live page
renders for every default scenario (see DEFAULT_CASES below).

The production port now lives in ``calculators/exact_methods.py``; this script
is kept as the independent reverse-engineering reference and as a post-fix
regression check.  The repo engines are compared with the exact
distribution-based answer (noncentral t / noncentral F / Schoenfeld), which is
what G*Power, R and StatsDirect compute.
"""
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from calculators.advanced_sample_size import SampleSizeCalculator as Adv  # noqa: E402
from calculators.clinical_sample_size import calculate_sample_size as clinical  # noqa: E402
from calculators.sample_size_calculator import SampleSizeCalculator as Repo  # noqa: E402

adv, repo = Adv(), Repo()

# ----------------------------------------------------------------- Evidencia port
ue = lambda x: math.ceil(x - 1e-9)
z_two = lambda a: stats.norm.ppf(1 - a / 2)
z_one = lambda a: stats.norm.ppf(1 - a)
z_pow = lambda p: stats.norm.ppf(p)


def ev_s1(p, d, conf, N=None, fpc=True):
    z = z_two(1 - conf)
    raw = z * z * p * (1 - p) / (d * d)
    out = {"z": z, "n_inf": ue(raw), "n_adj": None}
    if fpc and N is not None:
        out["n_adj"] = ue(raw / (1 + (raw - 1) / N))
    return out


def ev_two_prop(p1, p0, r=1.0, power=0.8, alpha=0.05):
    za, zb = z_two(alpha), z_pow(power)
    pbar = (p1 + r * p0) / (1 + r)
    n1 = (za * math.sqrt((1 + 1 / r) * pbar * (1 - pbar))
          + zb * math.sqrt(p1 * (1 - p1) + p0 * (1 - p0) / r)) ** 2 / (p1 - p0) ** 2
    n1c = ue(n1)
    ncc = ue(n1c / 4 * (1 + math.sqrt(1 + 2 * (r + 1) / (n1c * r * abs(p1 - p0)))) ** 2)
    return {"n1": n1c, "n0": ue(n1c * r), "n1cc": ncc, "n0cc": ue(ncc * r)}


def ev_p1_from_or(OR, p0):
    return OR * p0 / (1 + p0 * (OR - 1))


def _solve_p1(OR, p0, phi):
    def h(w):
        q, p = 1 - w, 1 - p0
        s = phi * math.sqrt(w * q * p0 * p)
        return w * p - s - OR * (q * p0 - s)
    lo, hi = 1e-12, 1 - 1e-12
    if h(lo) * h(hi) > 0:
        return float("nan")
    for _ in range(200):
        mid = (lo + hi) / 2
        if h(lo) * h(mid) <= 0:
            hi = mid
        else:
            lo = mid
    return (lo + hi) / 2


def _comb(n, k):
    return math.comb(n, k)


def ev_matched_cc(OR, p0, phi, M, power=0.8, alpha=0.05):
    za, zb = z_two(alpha), z_pow(power)
    p1 = _solve_p1(OR, p0, phi)
    q1, q0 = 1 - p1, 1 - p0
    D = phi * math.sqrt(p1 * q1 * p0 * q0)
    q = (p1 * p0 + D) / p1
    v = (q1 * p0 - D) / q1
    A = B = C = E = 0.0
    for m in range(1, M + 1):
        t = (p1 * _comb(M, m - 1) * q ** (m - 1) * (1 - q) ** (M - m + 1)
             + q1 * _comb(M, m) * v ** m * (1 - v) ** (M - m))
        den = m * OR + M - m + 1
        A += m * t * OR / den
        B += m * t * OR * (M - m + 1) / den ** 2
        C += m * t / (M + 1)
        E += m * t * (M - m + 1) / (M + 1) ** 2
    raw = (za * math.sqrt(E) + zb * math.sqrt(B)) ** 2 / (A - C) ** 2
    n = ue(raw)
    return {"n_cases": n, "n_controls": n * M, "p1": p1}


def ev_paired_cohort(p1, p0, phi, power=0.8, alpha=0.05):
    za, zb = z_two(alpha), z_pow(power)
    D = phi * math.sqrt(p1 * (1 - p1) * p0 * (1 - p0))
    py = p1 * (1 - p0) - D
    px = p0 * (1 - p1) - D
    pa = py / (px + py)
    raw = (0.5 * za + zb * math.sqrt(pa * (1 - pa))) ** 2 / ((pa - 0.5) ** 2 * (px + py))
    return {"n_pairs": ue(raw), "discordant": px + py}


def _pi_event(med, accrual, follow):
    lam = math.log(2) / med
    if accrual == 0:
        return 1 - math.exp(-lam * follow)
    return 1 - (math.exp(-lam * follow) - math.exp(-lam * (accrual + follow))) / (lam * accrual)


def ev_survival(medE, medC, accrual, follow, r=1.0, power=0.8, alpha=0.05):
    za, zb = z_two(alpha), z_pow(power)
    hr = medC / medE
    piE, piC = _pi_event(medE, accrual, follow), _pi_event(medC, accrual, follow)
    nE = (za + zb) ** 2 / math.log(hr) ** 2 * (1 / piE + 1 / (r * piC))
    events = (1 + r) ** 2 / r * (za + zb) ** 2 / math.log(hr) ** 2
    return {"nE": ue(nE), "nC": ue(ue(nE) * r), "events": ue(events),
            "piE": piE, "piC": piC, "hr": hr}


def ev_correlation(r1, r0=0.0, power=0.8, alpha=0.05):
    za, zb = z_two(alpha), z_pow(power)
    d = abs(math.atanh(r1) - math.atanh(r0))
    return {"n": ue((za + zb) ** 2 / d ** 2 + 3)}


def ev_sup_mean(m1, m2, s1, s2, r=1.0, power=0.8, alpha=0.05):
    za, zb = z_two(alpha), z_pow(power)
    raw = (za + zb) ** 2 * (s1 ** 2 + s2 ** 2 / r) / (m1 - m2) ** 2 + za ** 2 / (2 * (1 + r))
    n1 = ue(raw)
    return {"n1": n1, "n2": ue(n1 * r)}


def ev_sup_d(d, r=1.0, power=0.8, alpha=0.05):
    za, zb = z_two(alpha), z_pow(power)
    raw = (1 + r) / r * ((za + zb) / d) ** 2 + za ** 2 / (2 * (1 + r))
    n1 = ue(raw)
    return {"n1": n1, "n2": ue(n1 * r)}


def ev_ni_bin(p_new, p_std, margin, r=1.0, power=0.8, alpha=0.05):
    za, zb = z_one(alpha), z_pow(power)
    deficit = p_new - p_std
    raw = (za + zb) ** 2 * (p_new * (1 - p_new) + p_std * (1 - p_std) / r) / (margin - deficit) ** 2
    n1 = ue(raw)
    return {"n_new": n1, "n_std": ue(n1 * r), "deficit": deficit}


def ev_ni_mean(diff, sd, margin, r=1.0, power=0.8, alpha=0.05, higher_better=False):
    za, zb = z_one(alpha), z_pow(power)
    deficit = -diff if higher_better else diff
    raw = (za + zb) ** 2 * sd ** 2 * (1 + 1 / r) / (margin - deficit) ** 2
    n1 = ue(raw)
    return {"n_new": n1, "n_std": ue(n1 * r), "deficit": deficit}


def _tost_power(se, diff, margin, alpha):
    return max(0.0, stats.norm.cdf((margin - diff) / se - z_one(alpha))
               + stats.norm.cdf((margin + diff) / se - z_one(alpha)) - 1)


def _solve(power_fn, target, start=2):
    lo, hi = start, start
    while power_fn(hi) < target:
        lo, hi = hi, hi * 2
        if hi > 1e8:
            return None
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if power_fn(mid) >= target:
            hi = mid
        else:
            lo = mid
    return hi


def ev_equiv_mean(diff, sd, margin, r=1.0, power=0.8, alpha=0.05):
    n = _solve(lambda n: _tost_power(sd * math.sqrt(1 / n + 1 / (r * n)), diff, margin, alpha), power)
    return {"n1": ue(n), "n2": ue(n * r)}


def ev_single_mean(sd, d, conf):
    return {"n": ue((z_two(1 - conf) * sd / d) ** 2)}


def ev_paired_mean(mdiff, sddiff, power=0.8, alpha=0.05):
    za, zb = z_two(alpha), z_pow(power)
    d = mdiff / sddiff
    return {"n": ue((za + zb) ** 2 / d ** 2 + za ** 2 / 2)}


def ev_mcnemar(pA, pB, power=0.8, alpha=0.05):
    za, zb = z_two(alpha), z_pow(power)
    psi = pA * (1 - pB) / (pB * (1 - pA))
    pd = pA * (1 - pB) + pB * (1 - pA)
    raw = (za * (psi + 1) + zb * math.sqrt((psi + 1) ** 2 - (psi - 1) ** 2 * pd)) ** 2 \
        / ((psi - 1) ** 2 * pd)
    return {"n_pairs": ue(raw), "discordant": pd}


def ev_anova_control(d, g, power=0.8, alpha=0.05):
    za, zb = z_two(alpha), z_pow(power)
    s = math.sqrt(g - 1)
    n_ctrl = ue((1 + s) * (za + zb) ** 2 / d ** 2 + za ** 2 * s / (2 * (1 + s)))
    return {"n_control": n_ctrl, "n_treat": ue(n_ctrl / s)}


def ev_dx(p, prev, d, alpha=0.05, metric="sensitivity"):
    z = z_two(alpha)
    need = z * z * p * (1 - p) / (d * d)
    denom = prev if metric == "sensitivity" else 1 - prev
    return {"n": ue(need / denom), "n_group": ue(need)}


def _sc(auc, R):
    a = auc / (2 - auc)
    return 2 * auc * auc / (1 + auc) - auc * auc + (a - auc * auc) / R


def ev_auc(auc1, auc0, R, power=0.8, alpha=0.05):
    za, zb = z_two(alpha), z_pow(power)
    raw = (za * math.sqrt(_sc(auc0, R)) + zb * math.sqrt(_sc(auc1, R))) ** 2 / (auc1 - auc0) ** 2
    return {"n_pos": ue(raw), "n_neg": ue(ue(raw) * R)}


# ------------------------------------------------------------------- exact refs
def t2_power(d, n, alpha=0.05):
    df = 2 * n - 2
    ncp = d * math.sqrt(n / 2)
    tcrit = stats.t.ppf(1 - alpha / 2, df)
    return 1 - stats.nct.cdf(tcrit, df, ncp) + stats.nct.cdf(-tcrit, df, ncp)


def t2_n(d, alpha=0.05, power=0.8):
    return next(n for n in range(2, 100000) if t2_power(d, n, alpha) >= power)


def t1_power(d, n, alpha=0.05):
    df = n - 1
    ncp = d * math.sqrt(n)
    tcrit = stats.t.ppf(1 - alpha / 2, df)
    return 1 - stats.nct.cdf(tcrit, df, ncp) + stats.nct.cdf(-tcrit, df, ncp)


def t1_n(d, alpha=0.05, power=0.8):
    return next(n for n in range(2, 100000) if t1_power(d, n, alpha) >= power)


def anova_power(f, n, g, alpha=0.05):
    df1, df2 = g - 1, g * (n - 1)
    ncp = f ** 2 * n * g
    return 1 - stats.ncf.cdf(stats.f.ppf(1 - alpha, df1, df2), df1, df2, ncp)


def anova_n(f, g, alpha=0.05, power=0.8):
    return next(n for n in range(2, 100000) if anova_power(f, n, g, alpha) >= power)


# ------------------------------------------------------------------- verification
DEFAULTS = [
    ("S1 single proportion", ev_s1(0.151, 0.05, 0.95, 7439)["n_adj"], 192),
    ("S2 case-control", ev_two_prop(0.766, 0.20, 1, 0.90, 0.05)["n1"], 15),
    ("S2 continuity", ev_two_prop(0.766, 0.20, 1, 0.90, 0.05)["n1cc"], 19),
    ("S3 cohort", ev_two_prop(0.18, 0.049, 1, 0.90, 0.05)["n1"], 123),
    ("S3 continuity", ev_two_prop(0.18, 0.049, 1, 0.90, 0.05)["n1cc"], 138),
    ("S4 matched CC", ev_matched_cc(2.68, 0.336, 0.2, 1, 0.90, 0.05)["n_cases"], 112),
    ("S5 paired cohort", ev_paired_cohort(0.51, 0.47, 0.2, 0.80, 0.05)["n_pairs"], 1961),
    ("S6 survival", ev_survival(8.8, 6.9, 2, 12, 1, 0.90, 0.05)["nE"], 522),
    ("S7 correlation", ev_correlation(0.46, 0, 0.90, 0.05)["n"], 46),
    ("S8 superiority", ev_sup_mean(20.3, 11.4, 14.5, 14.5, 1, 0.90, 0.05)["n1"], 57),
    ("S9 NI binary", ev_ni_bin(0.17, 0.14, 0.20, 1, 0.90, 0.05)["n_new"], 78),
    ("S10 equivalence", ev_equiv_mean(0, 10, 5, 1, 0.90, 0.05)["n1"], 87),
    ("SS1 single mean", ev_single_mean(10, 2, 0.95)["n"], 97),
    ("SS2 paired", ev_paired_mean(5, 10, 0.80, 0.05)["n"], 34),
    ("SS3 McNemar", ev_mcnemar(0.30, 0.50, 0.80, 0.05)["n_pairs"], 96),
    ("SS5 3 groups", ev_anova_control(0.4, 3, 0.80, 0.05)["n_control"], 120),
    ("SS6 dx accuracy", ev_dx(0.90, 0.10, 0.05, 0.05)["n"], 1383),
    ("SS7 AUC", ev_auc(0.80, 0.50, 1, 0.80, 0.05)["n_pos"], 13),
]

ALT = [
    # (label, ported value, value read from the live page after editing inputs)
    ("S1 alt p=.30 d=.04 N=7439", ev_s1(0.30, 0.04, 0.95, 7439)["n_adj"], 473),
    ("S1 alt FPC raw", ev_s1(0.30, 0.04, 0.95, 7439)["n_inf"], 505),
    ("S3 alt .2/.1 r=2", ev_two_prop(0.2, 0.1, 2, 0.90, 0.05)["n1"], 195),
    ("S3 alt control arm", ev_two_prop(0.2, 0.1, 2, 0.90, 0.05)["n0"], 390),
    ("S3 alt CC", ev_two_prop(0.2, 0.1, 2, 0.90, 0.05)["n1cc"], 210),
    ("S8 alt d=.8 power .90", ev_sup_d(0.8, 1, 0.90, 0.05)["n1"], 34),
    ("S8 alt binary .3/.5", ev_two_prop(0.3, 0.5, 1, 0.90, 0.05)["n1"], 124),
    ("S6 alt 10/5 A=1 F=2", ev_survival(10, 5, 1, 2, 1, 0.90, 0.05)["nE"], 213),
    ("S6 alt events", ev_survival(10, 5, 1, 2, 1, 0.90, 0.05)["events"], 88),
    # SS5 one-way ANOVA mode was validated directly against scipy below
    ("SS5 ANOVA f=.25 (site 53/group)", anova_n(0.25, 3), 53),
    ("SS5 ANOVA f=.40 (site 22/group)", anova_n(0.40, 3), 22),
]

print("=== Port check against live site outputs ===")
port_ok = True
for name, got, want in DEFAULTS + ALT:
    ok = got == want
    port_ok &= ok
    print(f"  {'OK ' if ok else 'MISMATCH'} {name:<30} port={got:<6} site={want}")
print("ALL PORT VALUES MATCH SITE:", port_ok)

# ------------------------------------------------------------------- comparisons
CASES = []


def add(family, repo_val, ev_val, exact_val, note=""):
    CASES.append({"family": family, "repo": repo_val, "evidencia": ev_val,
                  "exact": exact_val, "note": note})


# two-sample t-test
for d in (0.2, 0.5, 0.8, 1.0):
    r = repo.power_analysis("two_sample_t_test", cohens_d=d)["sample_size_per_group"]
    add(f"two-sample t, d={d}", r, ev_sup_d(d)["n1"], t2_n(d))

# paired t-test
for d in (0.2, 0.5, 0.8, 1.0):
    r = repo.power_analysis("one_sample_t_test", cohens_d=d)["sample_size"]
    add(f"paired t, d={d}", r, ev_paired_mean(d, 1)["n"], t1_n(d))

# single proportion (infinite population)
for p, e in ((0.5, 0.05), (0.151, 0.05), (0.2, 0.03)):
    r = repo.cochran(p=p, e=e)["sample_size"]
    add(f"single prop p={p} e={e}", r, ev_s1(p, e, 0.95)["n_inf"],
        ue(z_two(0.05) ** 2 * p * (1 - p) / e ** 2))

# single proportion with FPC
r = repo.finite_correction(repo.cochran(p=0.151, e=0.05)["sample_size"], 7439)["sample_size"]
add("single prop + FPC (p=.151,N=7439)", r, ev_s1(0.151, 0.05, 0.95, 7439)["n_adj"], 192)

# two proportions
for p1, p0, pw in ((0.766, 0.20, 0.90), (0.18, 0.049, 0.90), (0.6, 0.4, 0.80)):
    r = repo.power_analysis("two_sample_proportion", p1=p1, p2=p0, power=pw)["sample_size_per_group"]
    add(f"two prop {p1} vs {p0}", r, ev_two_prop(p1, p0, 1, pw, 0.05)["n1"], None,
        "exact = Fleiss closed form (same formula)")

# diagnostic accuracy
r = clinical("diagnostic", sensitivity=0.90, specificity=0.90, prevalence=0.10,
             precision=0.05, dropout_rate=0.0)["theoretical"]
add("dx accuracy sens .90 prev .10", r, ev_dx(0.90, 0.10, 0.05)["n"], None,
    "exact = Buderer formula (same formula)")

# survival (Schoenfeld, 1:1, 80% power, HR=0.5 => 4*(z_a+z_b)^2/log(HR)^2 events)
hr = 0.5
events = 4 * (z_two(0.05) + z_pow(0.8)) ** 2 / math.log(hr) ** 2
repo_surv = adv.survival_logrank(hr, 0.05, 0.8, 0.5)
add("survival HR=0.5 (total events)", repo_surv["total_events"], None, ue(events),
    "Schoenfeld total events")
add("survival HR=0.5 (total N)", repo_surv["total_n"], None,
    ue(ue(events) / 0.5), "N when 50% of subjects have an event")

# ANOVA, 3 groups (Evidencia one-way F mode, values read from the live page;
# its 'treatments vs control' mode is a different design and is not comparable)
EV_ANOVA = {0.25: 53, 0.40: 22, 0.50: 14}
for f in (0.25, 0.40, 0.50):
    r = adv.anova(f=f, k=3, alpha=0.05, power=0.80)["n_per_group"]
    add(f"ANOVA 3 groups f={f}", r, EV_ANOVA[f], anova_n(f, 3),
        "Evidencia one-way F mode; exact = noncentral F")

# rules of thumb / repo-only methods present in both
for p1, p2 in ((0.15, 0.05),):
    r = clinical("cohort", p1=p1, p2=p2, dropout_rate=0.0)["theoretical_per_group"]
    add(f"cohort {p1} vs {p2}", r, ev_two_prop(p1, p2, 1, 0.80, 0.05)["n1"], None)

print("\n=== Repo vs Evidencia vs exact ===")
for c in CASES:
    print(f"  {c['family']:<34} repo={str(c['repo']):>5}  evid={str(c['evidencia']):>5}  exact={str(c['exact']):>5}  {c['note']}")

# -------------------------------------------------------------- post-fix checks
POST_FIX = {
    "two_sample_t_at_own_n": {
        d: {"repo_n": repo.power_analysis("two_sample_t_test", cohens_d=d)["sample_size_per_group"],
            "exact_n": t2_n(d),
            "achieved_power": round(t2_power(d, repo.power_analysis(
                "two_sample_t_test", cohens_d=d)["sample_size_per_group"]), 4)}
        for d in (0.2, 0.5, 0.8, 1.0)},
    "paired_t_at_own_n": {
        d: {"repo_n": repo.power_analysis("one_sample_t_test", cohens_d=d)["sample_size"],
            "exact_n": t1_n(d),
            "achieved_power": round(t1_power(d, repo.power_analysis(
                "one_sample_t_test", cohens_d=d)["sample_size"]), 4)}
        for d in (0.2, 0.5, 0.8, 1.0)},
    "anova_at_own_n": {
        f: {"repo_n_per_group": adv.anova(f=f, k=3)["n_per_group"],
            "exact_n_per_group": anova_n(f, 3),
            "achieved_power_with_3_groups": round(anova_power(
                f, adv.anova(f=f, k=3)["n_per_group"], 3), 4)}
        for f in (0.25, 0.40, 0.50)},
    "survival_logrank_HR0.5": {
        "p_event_0.5": adv.survival_logrank(0.5, 0.05, 0.8, 0.5),
        "p_event_0.3": adv.survival_logrank(0.5, 0.05, 0.8, 0.3),
        "schoenfeld_total_events": ue(4 * (z_two(0.05) + z_pow(0.8)) ** 2 / math.log(0.5) ** 2),
        "schoenfeld_total_n_when_50pct_events": ue(ue(
            4 * (z_two(0.05) + z_pow(0.8)) ** 2 / math.log(0.5) ** 2) / 0.5),
    },
    "noninferiority_delta_handling": {
        "delta_0_margin_5": adv.noninferiority(0, 10, 0.025, 0.8, 5),
        "delta_minus2_margin_5": adv.noninferiority(-2, 10, 0.025, 0.8, 5),
        "correct_n_per_group_for_deficit_2_margin_5": ue(
            (z_one(0.025) + z_pow(0.8)) ** 2 * 2 * 100 / (5 - 2) ** 2),
    },
    "clinical_alpha_and_power": {
        "cohort_alpha_0.05": clinical("cohort", p1=0.15, p2=0.05, alpha=0.05,
                                      dropout_rate=0)["theoretical_per_group"],
        "cohort_alpha_0.01": clinical("cohort", p1=0.15, p2=0.05, alpha=0.01,
                                      dropout_rate=0)["theoretical_per_group"],
        "cohort_power_0.95": clinical("cohort", p1=0.15, p2=0.05, power=0.95,
                                      dropout_rate=0)["theoretical_per_group"],
        "evidencia_fleiss_alpha_0.01": ev_two_prop(0.15, 0.05, 1, 0.8, 0.01)["n1"],
    },
}

CHECKS = {
    "port_matches_site": port_ok,
    "t_tests_match_exact": all(v["repo_n"] == v["exact_n"]
                              for v in POST_FIX["two_sample_t_at_own_n"].values())
                          and all(v["repo_n"] == v["exact_n"]
                                  for v in POST_FIX["paired_t_at_own_n"].values()),
    "anova_matches_exact": all(v["repo_n_per_group"] == v["exact_n_per_group"]
                               for v in POST_FIX["anova_at_own_n"].values()),
    "survival_matches_schoenfeld": (
        POST_FIX["survival_logrank_HR0.5"]["p_event_0.5"]["total_events"]
        == POST_FIX["survival_logrank_HR0.5"]["schoenfeld_total_events"]
    ),
    "noninferiority_matches_exact": (
        POST_FIX["noninferiority_delta_handling"]["delta_minus2_margin_5"]["n_per_group"]
        == POST_FIX["noninferiority_delta_handling"]["correct_n_per_group_for_deficit_2_margin_5"]
    ),
    "clinical_alpha_respected": (
        POST_FIX["clinical_alpha_and_power"]["cohort_alpha_0.01"]
        == POST_FIX["clinical_alpha_and_power"]["evidencia_fleiss_alpha_0.01"]
    ),
}

# --------------------------------------------------------------------- output
OUT = {"port_matches_site": port_ok, "port_check": [
    {"case": n, "port": g, "site": w, "match": g == w} for n, g, w in DEFAULTS + ALT],
    "comparison": CASES, "post_fix": POST_FIX, "checks": CHECKS}

print("\n=== Post-fix checks ===")
for key, value in CHECKS.items():
    print(f"  {'PASS' if value else 'FAIL'} {key}")
if not all(CHECKS.values()):
    raise SystemExit(1)
dest = ROOT / "audit" / "evidencia_comparison_results.json"
dest.write_text(json.dumps(OUT, indent=2, ensure_ascii=False), encoding="utf-8")
print("\nSaved:", dest)
