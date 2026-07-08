---
name: sample-size-power-calculator
description: Advanced sample size and power calculations for complex study designs including survival analysis, clustered designs, and multiple comparisons.
license: MIT
author: AIPOCH
---

# Sample Size & Power Calculator (Advanced)

Advanced sample size and power calculations for complex study designs including survival analysis, clustered designs, and multiple comparisons.

## When to Use

- Use this skill when the task needs advanced sample size and power calculations for complex study designs including survival analysis, clustered designs, and multiple comparisons.
- Use this skill for academic writing tasks that require explicit assumptions, bounded scope, and a reproducible output format.

## Dependencies

- `Python`: 3.10+
- `numpy`
- `scipy`

## Test Types

- t-test (paired/independent)
- Chi-square test
- Log-rank test (survival)
- ANOVA
- Non-inferiority trials

## Parameters

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `effect_size` | float | Yes | Cohen's d, hazard ratio, etc. |
| `alpha` | float | No | Significance level (default: 0.05) |
| `power` | float | No | Desired power (default: 0.8) |

## Output

- Required sample size
- Power curve data
- Sensitivity analysis
- Dropout-adjusted N
