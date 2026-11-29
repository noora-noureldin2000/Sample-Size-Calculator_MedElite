---
name: sample-size-calculator
description: Advanced sample size estimation for medical research. Outlines the 9 primary calculation methods (Cochran's, Yamane's, Power Analysis, Krejcie-Morgan, Confidence Interval, Rules of Thumb, Pilot Study, FPC, Resource Equation), providing selection workflows, mathematical definitions, and reporting templates.
license: MIT

---

# Advanced Sample Size Calculator Skill Guide

This skill guide outlines the theoretical concepts, selection rules, mathematical definitions, and reporting templates for the **9 primary methods of sample size calculation** in medical and clinical research.

---

## 1. When to Use & Method Selection Flowchart

Use this skill when designing a study protocol, writing the methods section of a thesis or manuscript, or validating the feasibility of a clinical trial.

To select the correct sample size calculation method, follow this clinical decision workflow:

```mermaid
graph TD
    A["What is the primary study objective?"] --> B["Estimation (Confidence Intervals/Proportions)"]
    A --> C["Hypothesis Testing (Comparing Groups)"]
    A --> D["Multivariate Modeling (Regression/SEM/Factor Analysis)"]
    A --> E["Preclinical/Exploratory (Animal/Lab Research)"]

    B --> B1["Is the source population size (N) known?"]
    B1 -- "No (Infinite/Large)" --> Cochran["1. Cochran's Formula<br/>(Estimation of proportion)"]
    B1 -- "Yes (Finite)" --> CI_Finite["5. Confidence Interval Method<br/>(With Finite Correction)"]
    B1 -- "Yes, but variance is unknown" --> Yamane["2. Yamane's Formula<br/>(Slovin's survey baseline)"]

    C --> C1["Do you have estimates of SD, effect size, or proportions?"]
    C1 -- "Yes" --> Power["3. Statistical Power Analysis<br/>(t-tests, proportion differences)"]
    C1 -- "No, planning pilot study first" --> Pilot["7. Pilot Study Method<br/>(Flat rules or percentage of main)"]

    D --> D1["What type of model is planned?"]
    D1 -- "Multiple Linear Regression" --> RotLinear["6. Rules of Thumb<br/>(Green's Rules / predictor ratios)"]
    D1 -- "Logistic Regression" --> RotLogistic["6. Rules of Thumb<br/>(Events Per Variable rule)"]
    D1 -- "Factor Analysis / PCA" --> RotFactor["6. Rules of Thumb<br/>(Comrey & Lee scale / item ratios)"]
    D1 -- "Structural Equation Modeling" --> RotSEM["6. Rules of Thumb<br/>(Bentler & Chou parameter ratio)"]

    E --> E1["Are parameters (SD/effect size) known?"]
    E1 -- "No" --> Resource["9. Resource-Based Method<br/>(ANOVA Error Degrees of Freedom)"]
    E1 -- "Yes" --> Power

    %% Finite Correction Overlay
    Cochran --> FPC_Check{"Is sample fraction n0/N > 0.05?"}
    Power --> FPC_Check
    FPC_Check -- "Yes" --> FPC["8. Finite Population Correction (FPC)<br/>(Reduces sample size to save resources)"]
    FPC_Check -- "No" --> Proceed["Proceed with n0"]
```

---

## 2. Summary of the 9 Methodologies

### 1. Cochran's Formula
- **Objective**: Estimating a population proportion in a large/infinite population.
- **Formula**: $n_0 = \frac{Z^2 \cdot p(1-p)}{e^2}$
- **Default**: $p=0.50$ (maximum variance/most conservative), $Z=1.96$ (95% confidence).

### 2. Yamane's Formula (or Slovin's Formula)
- **Objective**: Simplified sample size calculation for a finite population when no prior parameter estimates or variance are available.
- **Formula**: $n = \frac{N}{1 + N \cdot e^2}$
- **Usage**: Typically used in descriptive surveys.

### 3. Statistical Power Analysis
- **Objective**: Determining sample size for hypothesis testing to control both false positives ($\alpha$) and false negatives ($\beta$).
- **Common tests**:
  - Two-arm independent t-test (exact noncentral-t equivalent): $n_1 = \frac{1+r}{r}\cdot\frac{(Z_{\alpha/2} + Z_{\beta})^2}{d^2} + \frac{Z_{\alpha/2}^2}{2(1+r)}$, with $n_2 = r\,n_1$ (where $d$ is Cohen's $d$; for $r=1$ this adds $Z_{\alpha/2}^2/4$ to the usual formula).
  - Paired/one-sample t-test: $n = \frac{(Z_{\alpha/2} + Z_{\beta})^2}{d^2} + \frac{Z_{\alpha/2}^2}{2}$.
  - Two-arm comparison of proportions (Fleiss): $n_1 = \frac{\left(Z_{\alpha/2}\sqrt{(1+1/r)\bar{p}(1-\bar{p})} + Z_{\beta}\sqrt{p_1(1-p_1) + p_0(1-p_0)/r}\right)^2}{(p_1 - p_0)^2}$, with $\bar{p} = (p_1 + r\,p_0)/(1+r)$ and $n_0 = r\,n_1$. Add the Fleiss continuity correction when the analysis will use a corrected chi-square or Fisher's exact test.
  - One-way ANOVA (>2 groups): solve the exact noncentral-F equation for the smallest $n$ per group; the plain two-group normal formula is not valid for $g>2$.

### 4. Krejcie-Morgan Table / Formula
- **Objective**: Determining sample size for a finite population based on chi-square distribution of proportions.
- **Formula**: $n = \frac{\chi^2 \cdot N \cdot P(1-P)}{e^2(N-1) + \chi^2 \cdot P(1-P)}$
- **Parameters**: $\chi^2 = 3.841$ for 95% confidence level.

### 5. Confidence Interval Method (Precision-Based)
- **Objective**: Estimating population means or proportions with a specified precision (margin of error).
- **Mean estimation formula**: $n = \left(\frac{Z \cdot \sigma}{E}\right)^2$

### 6. Rules of Thumb
- **Objective**: Sizing sample for complex multivariable statistical modeling:
  - **Multiple Linear Regression**: Green's rule ($N \ge 50 + 8k$ for overall fit, $N \ge 104 + k$ for individual predictors) or 15 subjects per predictor.
  - **Logistic Regression**: Events Per Variable rule ($N = \frac{\text{EPV} \cdot k}{\text{prevalence}}$, typically $\text{EPV}=10$ or $15$).
  - **Factor Analysis**: Comrey & Lee scale ($100 = \text{poor}$, $300 = \text{good}$, $500 = \text{very good}$) or subject-to-variable ratios.
  - **SEM**: Bentler & Chou ratio (5:1 to 10:1 per parameter, $N \ge 200$ minimum).

### 7. Pilot Study Method
- **Objective**: Preliminary feasibility assessment.
- **Rules**: Julious flat rule ($n=12$ per group), Lancaster flat rule ($N=30$ total), or $10-20\%$ of the calculated main study sample size.

### 8. Finite Population Correction (FPC)
- **Objective**: Correcting an initial sample size $n_0$ (derived for infinite population) when sampling from a relatively small finite population $N$.
- **Formula**: $n = \frac{n_0}{1 + \frac{n_0 - 1}{N}}$ (typically applied if $n_0/N > 0.05$).

### 9. Resource-Based (Resource Equation) Method
- **Objective**: Sizing exploratory laboratory or animal studies when power parameters are completely unavailable.
- **Formula**: $E = N - B - T$ (where $E$ is error degrees of freedom, targeting $10 \le E \le 20$).

---

## 2b. Exact / Reference Methods (Evidencia Scientific Core)

The 9 methods above are complemented by `calculators/exact_methods.py`, which implements the
published formulas used by the Evidencia / Negida Handbook calculator. The parity values and
key engine outputs are pinned by `tests/test_exact_core.py`.

| Design | Method / formula | Entry point |
|---|---|---|
| Single proportion (+FPC) | $n = Z^2p(1-p)/d^2$; $n/(1+(n-1)/N)$ | `single_proportion`, `cochran` |
| Unmatched case-control | Fleiss; $p_1 = OR\cdot p_0/(1+p_0(OR-1))$ | `case_control` |
| Two proportions / cohort | Fleiss with ratio $r$ and optional continuity correction | `power_analysis("two_sample_proportion")`, `cohort` |
| Matched case-control | Dupont (1988) 1:M, correlation $\phi$ | `matched_case_control` |
| Paired cohort | Dupont paired binary, correlation $\phi$ | `paired_cohort` |
| Survival | Schoenfeld events; exponential survival with accrual/follow-up | `survival_logrank`, `survival_time` |
| Correlation | Fisher z: $n = ((Z_{\alpha/2}+Z_{\beta})/|\operatorname{atanh}r|)^2 + 3$ | `correlation` |
| Superiority (means) | Julious/Guenther correction (exact noncentral t in the advanced engine) | `superiority_means`, `ttest_independent` |
| Non-inferiority | One-sided alpha; effective margin $M+\delta$ | `noninferiority*` |
| Equivalence | TOST power, parallel or crossover | `equivalence_means`, `equivalence_binary` |
| Single mean | $n = (Z\sigma/d)^2$ | `single_mean` |
| Pre/post continuous | Paired t correction | `paired_mean` |
| Pre/post categorical | McNemar (Connor 1987) | `mcnemar` |
| >2 groups | Exact noncentral-F ANOVA, or treatments-vs-control rule | `anova`, `anova_control` |
| Diagnostic accuracy | Buderer (1996) | `diagnostic_accuracy` |
| AUC | Hanley–McNeil (1982) | `auc` |

---

## 3. Python Integration & CLI Invocation

The system uses a **deterministic Python calculator**. Call it from the calculators directory:

```bash
# Quick usage from Python
from calculators.sample_size_calculator import SampleSizeCalculator
calc = SampleSizeCalculator()
result = calc.cochran(p=0.5, e=0.05, confidence=0.95)
print(result["sample_size"])
```

---

## 4. Reporting Templates for Medical Manuscripts

### Template A: Statistical Power Analysis (RCT / Comparative Study)
> "A formal sample size calculation was performed to determine the study cohort size required to detect a clinically significant difference in [outcome variable] between the treatment and control groups. Based on prior literature, the expected pooled standard deviation was assumed to be [SD], and the minimum clinically important difference was set to [Difference], representing an effect size of Cohen's $d = [d]$. Assuming a two-sided significance level ($\alpha$) of 5% and a statistical power of 80% ($Z_{\beta} = 0.84$), a sample size of [N_per_group] participants per group was calculated. Adjusting for an anticipated attrition/dropout rate of [Dropout]%, we planned to recruit a total of [N_total] participants ([N_adjusted] per arm)."

### Template B: Cochran's / Precision Proportion (Epidemiological Survey)
> "To estimate the prevalence of [disease/attribute] with appropriate precision in the target population, we determined the sample size using Cochran's formula: $n_0 = (Z^2 \cdot p \cdot (1-p)) / e^2$. Assuming an expected proportion ($p$) of [Prevalence]% (representing maximum variance of 0.50), a confidence level of 95% ($Z = 1.96$), and a margin of error ($e$) of [Error]%, the minimum required sample size was calculated as [n0] participants. [If FPC applied]: Given the finite population of [N] registry patients, the finite population correction (FPC) was applied, reducing the minimum sample size to [n_final] participants."

### Template C: Resource Equation Method (Preclinical / Animal Trial)
> "As prior standard deviations and effect sizes for [experimental outcome] were not available in the literature, a resource equation method was employed to determine the cohort size. Based on a design containing [Groups] treatment groups ($T = [groups - 1]$ degrees of freedom) and a randomized block design ($B = [blocks - 1]$ degrees of freedom), we targeted an error degrees of freedom ($E$) of 10 to 20 to ensure statistical validity while minimizing animal use. A group size of [n] animals per arm (Total $N = [N]$) was selected, yielding a realized error degrees of freedom of $E = [E]$, which complies with Institutional Animal Care and Use Committee (IACUC) guidelines."
