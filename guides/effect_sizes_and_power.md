# Effect Size and Power Analysis

This document provides guidelines for calculating, interpreting, and reporting effect sizes, as well as guidance on power analysis for research planning.

## Why Effect Size Matters

1. Statistical Significance ≠ Practical Significance
2. Sample Size Dependency
3. Interpretative Value
4. Meta-analysis
5. Power Analysis

**Golden Rule**: Always report effect sizes alongside p-values.

---

## Effect Sizes by Analysis Type

### T-tests and Mean Differences

#### Cohen's d (Standardized Mean Difference)

**Formula**:
- Independent groups: d = (M₁ - M₂) / SD_pooled
- Paired groups: d = M_diff / SD_diff

**Interpretation** (Cohen, 1988):
- Small: |d| = 0.20
- Medium: |d| = 0.50
- Large: |d| = 0.80

**Python Calculation**:
```python
import pingouin as pg
import numpy as np

result = pg.ttest(group1, group2, correction=False)
cohens_d = result['cohen-d'].values[0]

mean_diff = np.mean(group1) - np.mean(group2)
pooled_std = np.sqrt((np.var(group1, ddof=1) + np.var(group2, ddof=1)) / 2)
cohens_d = mean_diff / pooled_std
```

---

#### Hedges' g (Bias-corrected d)

**Reason for use**: Cohen's d has a slight upward bias in small samples (n < 20).

**Formula**: g = d × correction_factor, where correction_factor = 1 - 3/(4df - 1)

---

#### Glass's Δ (Delta)

**When to use**: When one group is a control group with known variability.
**Formula**: Δ = (M₁ - M₂) / SD_control

---

### Analysis of Variance (ANOVA)

#### Eta-squared (η²)
- Small: η² = 0.01
- Medium: η² = 0.06
- Large: η² = 0.14

#### Cohen's f
- Small: f = 0.10
- Medium: f = 0.25
- Large: f = 0.40

---

### Correlation Analysis

#### Pearson's r / Spearman's ρ
- Small: |r| = 0.10
- Medium: |r| = 0.30
- Large: |r| = 0.50

---

### Regression Analysis

#### R² (Coefficient of Determination)
- Small: R² = 0.02
- Medium: R² = 0.13
- Large: R² = 0.26

#### f² (Cohen's f-squared in Regression)
- Small: f² = 0.02
- Medium: f² = 0.15
- Large: f² = 0.35

---

### Categorical Data Analysis

#### Cramér's V
- Small: V = 0.07
- Medium: V = 0.21
- Large: V = 0.35

---

## Power Analysis

### Concepts

**Statistical Power**: The probability of detecting an effect if it exists (1 - β).

**Conventional Standards**:
- Power = 0.80 (80% chance of detecting the effect)
- α = 0.05 (5% Type I error rate)

**Four Interrelated Parameters** (given any 3, the 4th can be solved):
1. Sample size (n)
2. Effect size (d, f, etc.)
3. Significance level (α)
4. Power (1 - β)

---

### A Priori Power Analysis (Research Planning)

```python
from statsmodels.stats.power import (
    tt_ind_solve_power,
    FTestAnovaPower,
    NormalIndPower
)

n_required = tt_ind_solve_power(
    effect_size=0.5,
    alpha=0.05,
    power=0.80,
    ratio=1.0,
    alternative='two-sided'
)

anova_power = FTestAnovaPower()
n_per_group = anova_power.solve_power(
    effect_size=0.25,
    ngroups=3,
    alpha=0.05,
    power=0.80
)
```

### Post Hoc Power Analysis (After Study)

Post hoc power is controversial and generally not recommended. Better alternatives:
- Report confidence intervals for effect sizes
- Conduct sensitivity analysis
- Report the minimum detectable effect size

---

## Quick Reference Table

| Analysis Type | Effect Size Metric | Small | Medium | Large |
|---------------|--------------------|-------|--------|-------|
| T-test | Cohen's d | 0.20 | 0.50 | 0.80 |
| ANOVA | η², ω² | 0.01 | 0.06 | 0.14 |
| ANOVA | Cohen's f | 0.10 | 0.25 | 0.40 |
| Correlation | r, ρ | 0.10 | 0.30 | 0.50 |
| Regression | R² | 0.02 | 0.13 | 0.26 |
| Regression | f² | 0.02 | 0.15 | 0.35 |
| Chi-square | Cramér's V | 0.07 | 0.21 | 0.35 |
| Chi-square (2x2) | φ | 0.10 | 0.30 | 0.50 |

## Resources

- Cohen, J. (1988). *Statistical Power Analysis for the Behavioral Sciences* (2nd ed.)
- Lakens, D. (2013). Calculating and reporting effect sizes
