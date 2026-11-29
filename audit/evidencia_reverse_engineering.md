# Reverse-engineering audit: `sampsize.evidencia.ai` vs this repository

**Question:** Is the Evidencia sample-size tool more accurate than, or the same as, the
calculators in this repo?

**Short answer:** For every design *both* tools implement it is **more accurate or exactly
the same**, never worse. It is the same for single proportions, two proportions and
diagnostic accuracy; it is more accurate for t-tests, one-way ANOVA and survival, where the
repo uses normal approximations or has a factor-of-two bug. It also covers eight designs the
repo does not have. The repo remains broader in *heuristic* methods (rules of thumb, EPV,
pilot, SEM, resource equation) and in literature mining / power curves, which Evidencia does
not do at all.

Reproduction: `python audit/compare_evidencia.py` → `audit/evidencia_comparison_results.json`.
The port of the site's JavaScript reproduces **29/29** values read from the live page,
including values recalculated after editing the inputs.

---

## 1. What the tool is

| Property | Finding |
|---|---|
| Stack | React 18 single-page app, one 207 KB bundle (`/assets/index-Bm4JY5qe.js`) |
| Backend | **None.** Two network requests total (document + bundle); all maths is client-side JavaScript |
| Scope | 10 scenarios (S1–S10) + 7 special situations (SS1–SS7) + 2 guide pages |
| Provenance | Companion to the *Negida Handbook of Clinical Research*, Part IV; text says outputs were checked against StatsDirect, SampSize, MedCalc and R |
| Outputs | Point estimate(s), some achieved power, inline warnings, formula and book-page reference for every scenario |
| Not present | dropout/attrition adjustment, multiplicity adjustment, API/CLI, tests, literature search, power curves |

The formulas were recovered from the minified bundle (functions `Hd, nr, $d, mc, Wd, Vd, Qd,
qd, gc, Zd, bd, Gd, Kd, Yd, Xd, Jd, ep, tp, np, rp`, with helpers `ue, lt, ll, ht`). All are
closed-form normal / noncentral-F approximations; there is no hidden R or WASM engine.

---

## 2. Formula inventory and what the repo has

| Evidencia scenario | Method (validated) | Standard reference | Repo equivalent |
|---|---|---|---|
| S1 Single proportion (+FPC) | `n = Z²p(1−p)/d²`, `n/(1+(n−1)/N)` | Cochran; FPC | `cochran`, `finite_correction` — **identical** |
| S2 Case-control | Fleiss two-proportion, OR→p₁, optional continuity correction | Fleiss 1981 / StatsDirect | `power_analysis("two_sample_proportion")` (r=1, no CC) — same base formula |
| S3 Two proportions (cohort/RCT) | Same Fleiss formula, RR→p₁, allocation ratio r | Fleiss 1981 | same, no r / no CC |
| S4 Matched case-control | Dupont 1988, 1:M, φ correlation | Dupont, *Biometrics* 1988 | **absent** |
| S5 Paired cohort | Dupont paired-binary formula | StatsDirect paired cohort | **absent** |
| S6 Survival | Schoenfeld events + exponential event probability with accrual A and follow-up F | Schoenfeld 1983 | `survival_logrank` — **implemented incorrectly, see §4** |
| S7 Correlation | Fisher z: `((Zα/2+Zβ)/atanh(r))²+3` | SampSize / Guenther | **absent** |
| S8 Superiority | Means/SD and Cohen's d, parallel + crossover; adds `Z²α/2/(2(1+r))`; binary = Fleiss | Julious 2004 | `ttest_independent` (normal approx, no correction); `two_sample_proportion` |
| S9 Non-inferiority | One-sided alpha, explicit deficit δ, binary + continuous, crossover | Julious 2004, Chow 2008 | `noninferiority` (ambiguity, see §4) |
| S10 Equivalence | TOST power solved iteratively, continuous + binary, crossover | Julious 2004 | **absent** |
| SS1 Single mean | `(Zσ/d)²` | CI precision | `confidence_interval("mean")` — identical |
| SS2 Pre/post continuous | Paired t with `+Z²/2` correction | Julious 2004 | `one_sample_t_test` (no correction) |
| SS3 Pre/post categorical | McNemar / Connor 1987 | Connor 1987 | **absent** |
| SS4 3-group | Guidance page (pairwise or SS5) | — | — |
| SS5 >2 groups | (a) treatments-vs-control √(g−1) rule; (b) one-way ANOVA via noncentral F | SampSize / Cohen 1988 | `anova` (wrong for g>2) |
| SS6 Dx accuracy | Buderer: `Z²p(1−p)/(d²·prev)` | Buderer 1996 | `diagnostic_accuracy` — **identical** |
| SS7 AUC | Hanley–McNeil variance, `n_pos`, `n_neg=RN` | Hanley & McNeil 1982 / MedCalc | **absent** |

Repo-only methods not covered by Evidencia: Yamane, Krejcie–Morgan, Green's regression rules,
EPV/logistic, factor analysis, SEM, pilot studies, resource equation, RM-ANOVA, visualization,
PubMed/literature mining, dropout adjustment.

---

## 3. Head-to-head numbers (pre-fix snapshot)

Repo = this repository **before the fixes in §7**; Exact = noncentral t / noncentral F /
Schoenfeld, i.e. what G*Power and R compute. Evidencia values are from the live page.

| Case | Repo | Evidencia | Exact | Winner |
|---|---:|---:|---:|---|
| Two-sample t, d=0.2, 80%, 5% | 393 | 394 | 394 | Evidencia |
| Two-sample t, d=0.5 | 63 | 64 | 64 | Evidencia |
| Two-sample t, d=0.8 | 25 | 26 | 26 | Evidencia |
| Two-sample t, d=1.0 | 16 | 17 | 17 | Evidencia |
| Paired t, d=0.2 | 197 | 199 | 199 | Evidencia |
| Paired t, d=0.5 | 32 | 34 | 34 | Evidencia |
| Paired t, d=0.8 | 13 | 15 | 15 | Evidencia |
| Paired t, d=1.0 | 8 | 10 | 10 | Evidencia |
| Single proportion p=.5, d=.05 | 385 | 385 | 385 | tie |
| Single proportion p=.151, d=.05, N=7439 | 192 | 192 | 192 | tie |
| Two proportions .766 vs .20, 90% | 15/group | 15/group | Fleiss | tie (Evidencia adds CC=19) |
| Two proportions .18 vs .049, 90% | 123/group | 123/group | Fleiss | tie (Evidencia adds CC=138) |
| Diagnostic accuracy .90/.10, d=.05 | 1383 | 1383 | Buderer | tie |
| Survival HR=0.5, 80%, total events | **33** | (Schoenfeld 66) | 66 | Evidencia |
| ANOVA 3 groups, f=0.25 | 198/group | 53/group | 53 | Evidencia |
| ANOVA 3 groups, f=0.40 | 78/group | 22/group | 22 | Evidencia |
| ANOVA 3 groups, f=0.50 | 50/group | 14/group | 14 | Evidencia |

The repo's t-test shortfall means its own recommendations deliver less than the requested
power: 79.5% (not 80%) at d=0.5, 79.2% at d=0.8, and 75.4% / 68.1% for the paired test at
d=0.8 / 1.0. Evidencia matches the exact power in every tested case.

---

## 4. Defects found in the repo while benchmarking (all fixed — see §7)

1. **Survival event count is half of Schoenfeld** —
   `calculators/advanced_sample_size.py:35-47`.
   `events = (zα+zβ)²/(p_event·log²HR)`. With 1:1 allocation the required total is
   `4(zα+zβ)²/log²HR`; the code computes `2(zα+zβ)²/log²HR`. At HR=0.5, 80% power it reports
   **33 total events instead of 66**, and its `events_per_group=17` is also wrong.
   `n_per_group` happens to equal the *total* event count (66), so `total_n=131` looks right
   at p_event=0.5 by coincidence; at p_event=0.3 it returns N=364 versus the correct 220.
2. **One-way ANOVA uses the two-group normal formula with a one-sided z** —
   `advanced_sample_size.py:49-54`. For k=3, f=0.4 it returns 78/group; exact noncentral F
   needs 22/group, so it is ~3.5× too large (achieved power ≈ 99.99% instead of 80%).
3. **t-tests omit the t/noncentral correction** —
   `sample_size_calculator.py:134,180` and `advanced_sample_size.py:10,20`. Results are 1–2
   participants short for two-sample tests and up to 2 short for paired/one-sample tests.
4. **Clinical module ignores alpha and power settings** —
   `calculators/clinical_sample_size.py:14-31,118-124`. `get_z_value(0.01)` falls through to
   the default `1.96`; a cohort at alpha=0.01 returns 140/group instead of 205. The `power`
   kwarg is never read (only `beta`), so `power=0.95` changes nothing.
5. **Non-inferiority sign convention is dangerous** —
   `advanced_sample_size.py:56-61`. `(delta − margin)²` is correct when `delta=0`
   (63/group), but an expected 2-unit deficit with margin 5 gives `(−2−5)²=49` → 33/group,
   whereas the correct effective margin is `5−2=3` → 175/group. Evidencia makes the deficit
   explicit (`M − δ`).
6. **Fleiss allocation ratio and continuity correction are missing** from
   `two_sample_proportion`; Evidencia exposes both (and the 19/19, 138/138 corrected values
   that StatsDirect reports).

These are formula issues, not code crashes. The repo's `rm_anova`, `finite_correction`,
`krejcie_morgan`, `yamane` and rule-of-thumb methods were not contradicted by this audit.

---

## 5. Where Evidencia is weaker or simply different

- **No attrition/dropout adjustment.** The repo's clinical module and `adjust_for_dropout`
  are a real advantage for protocol planning.
- **No multiplicity adjustment.** SS5 explicitly says alpha is not adjusted for the g−1
  comparisons; only a warning is shown.
- **No heuristic designs** (Green, EPV, factor analysis, SEM, pilot, resource equation,
  Krejcie–Morgan, Yamane) and no literature mining, full-text extraction, or power curves.
- **Educational scope.** It computes the specific Handbook worked examples; it is not a
  validated software package with a test suite or versioned API.
- **Known ±1 differences** that it discloses itself: correlation gives 46 where G*Power gives
  45 and StatsDirect 47; exact t and ANOVA methods can differ by one from textbook closed
  forms. These are rounding/method differences, not errors.
- **Assumption-laden survival input.** Exponential survival and uniform accrual are assumed;
  the repo's simpler log-rank call assumes nothing about accrual (but is wrong, see §4).
- **Rounding** uses `ceil(x−1e−9)`, so borderline values (exact integers) are handled
  sensibly, but any tool comparison at an integer boundary can differ by one.

---

## 6. Verdict and recommendation

- **Accuracy:** Evidencia ≥ repo on every shared design. Tie on single proportion, two
  proportions (Fleiss), diagnostic accuracy, and non-inferiority at δ=0 when the same
  one-sided alpha is selected. Clear win on t-tests, ANOVA and survival. No shared design
  where the repo is more accurate.
- **Coverage:** Evidencia adds matched case-control, paired cohort, correlation, equivalence,
  McNemar, AUC, and survival with accrual/follow-up. The repo adds the heuristic and
  literature layers.
- **Do not replace the repo** — port the missing exact formulas into it and fix the five
  defects. Highest-value changes, in order:
  1. Fix the survival log-rank event count and labels.
  2. Replace `advanced.anova` with a noncentral-F solve (mirroring `rm_anova_power`).
  3. Add the `+Z²α/2/(2(1+r))` correction or iterate the noncentral t for t-tests.
  4. Add Fleiss allocation ratio + continuity correction.
  5. Add Dupont matched CC, Dupont paired cohort, TOST equivalence, Fisher-z correlation,
     McNemar, AUC, and single-mean modules.
  6. Fix the clinical z lookup and the ignored `power` argument; make the NI deficit sign
     explicit.
- **If the goal is to match the site exactly**, `audit/compare_evidencia.py` is a complete,
  verified reference implementation of its 17 calculators (29/29 live-page values matched).

---

## 7. Resolution (implemented)

The recommendation above has been carried out in this repository:

| Change | Where | Verification |
|---|---|---|
| Verified port of all 17 Evidencia calculators | `calculators/exact_methods.py` | `tests/test_exact_core.py` — 25 live values |
| Survival event count fixed (Schoenfeld) | `advanced_sample_size.py` | HR=0.5 → 66 events, N=132 (was 33/131) |
| One-way ANOVA exact noncentral F | `advanced_sample_size.py` | f=0.40, 3 groups → 22/group (was 78) |
| t-tests exact noncentral t (advanced) and Julious correction (stdlib) | `advanced_sample_size.py`, `sample_size_calculator.py` | d=0.5 → 64/group (was 63); paired → 34 (was 32) |
| Fleiss allocation ratio + continuity correction | `sample_size_calculator.py` | .766 vs .20, 90% → 15 + 15; corrected 19 + 19 |
| Dupont matched CC, Dupont paired cohort, Fisher-z correlation, TOST equivalence, McNemar, AUC, single mean, survival with accrual | `exact_methods.py` + wrappers | Evidencia values 112, 1961, 46, 87, 96, 13, 97, 522 |
| Clinical alpha/power bugs fixed | `clinical_sample_size.py` | alpha=0.01 → 209/group (was 140); power=0.95 → 231 |
| NI deficit sign made explicit | `advanced_sample_size.py` | 2-unit deficit, margin 5 → 175/group (was 33) |

The `POST_FIX` block of `audit/compare_evidencia.py` now asserts all six checks and exits
non-zero on regression. Run `python -m pytest tests -q` and
`python audit/compare_evidencia.py` to reproduce the tables above.
