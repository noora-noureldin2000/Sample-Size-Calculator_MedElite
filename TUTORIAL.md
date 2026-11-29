# Sample Size Calculation Tutorial for Beginners

## What You Will Learn

This tutorial teaches you how to calculate sample size for your medical research **step by step** — with **zero statistics background required**. You will use this repo's calculator through an AI agent (Claude/OpenCode).

---

## Part 1: The 3 Numbers You Must Have

Before any software can calculate sample size, **you** must provide 3 numbers. You find these by reading 1–2 published papers similar to your proposed study.

### Number 1 — The Primary Outcome

The **one most important measurement** in your study. Examples:
- Binary (yes/no): "Live birth at 12 months", "30-day mortality", "infection present"
- Continuous (a number): "Blood pressure (mmHg)", "Pain score (0–10)", "Tumor size (cm)"

> **Rule**: Pick ONE primary outcome. Do not pick 5. Your sample size is calculated for this one outcome only.

### Number 2 — The Baseline / Control Value

What does the **control group** typically score? From a similar published study:
- If binary (e.g., success rate): `Baseline = 35%` (e.g., 35% of women on clomiphene have a live birth)
- If continuous (e.g., blood pressure): `Baseline Mean = 140 mmHg`, `Baseline SD = 20 mmHg`

### Number 3 — The Expected Effect (The Difference)

How much better do you expect your treatment to be?
- If binary: "We expect tamoxifen to achieve 50% live birth vs 35% with clomiphene"
- If continuous: "We expect our drug to lower blood pressure by 10 mmHg more than placebo"

**The difference = Your value − Baseline value**
- Binary example: `50% − 35% = 15% absolute difference`
- Continuous example: `10 mmHg difference`

### Where to Get These Numbers?

| Source | What to look for |
|--------|-----------------|
| Published paper on the same treatment | Use their reported outcome rates or means |
| Published paper on a similar population | Use their baseline values |
| Pilot study (your own data) | Use your preliminary results |
| Meta-analysis | Use the pooled effect size |
| **Auto-extract from PubMed** | Use this repo's `literature/` module — searches PubMed and extracts baseline values, SDs, effect sizes automatically |
| If truly nothing exists | Use a "clinically meaningful difference" — what difference would be large enough to change practice? |

> **Warning**: Do NOT guess these numbers. Fabricated inputs produce worthless sample sizes.

---

## Part 2: Using This Repo with AI (Step-by-Step)

Copy and paste the prompt below into OpenCode or Claude, then answer the questions **one at a time**:

---

### Prompt to Copy

```
You are a biostatistics consultant helping me calculate and write the sample size section for my research proposal or thesis.

TASK: Guide me through calculating sample size step-by-step, then write the final paragraph for my Methods section.

PROCESS:
1. Ask me these questions ONE AT A TIME (wait for my answer before moving to the next):
   - What is your PRIMARY OUTCOME (the one most important measurement)?
   - Is this outcome BINARY (yes/no, success/failure) or CONTINUOUS (a number like time, weight, score)?
   - What is the BASELINE value in your control group?  (% for binary, mean for continuous)
   - [If continuous] What is the STANDARD DEVIATION (SD)?
   - What is your EXPECTED value in your treatment group?
   - What TYPE OF STUDY is this? (animal study, clinical trial, survey, etc.)
   - What is your expected DROPOUT/ATTRITION rate? (If unsure, suggest 10-15% for animal studies, 15-20% for clinical trials)
   - Where did you get these numbers from? (pilot data, published paper, meta-analysis?)

2. After I answer all questions:
   - Calculate the ABSOLUTE DIFFERENCE between groups
   - Calculate the EFFECT SIZE (Cohen's d for continuous, absolute risk difference for binary)
   - Use the calculators from D:\Sample Size Calculator_MedElite to compute the sample size
   - Apply the attrition formula: Final N = Calculated N ÷ (1 - Attrition %)
   - Round UP to the nearest whole number

3. Write the complete sample size paragraph using this template:
   "Sample size was calculated to detect a [X]% difference in [primary outcome] between groups ([effect size]), assuming [baseline rate/mean] in the control group, [SD if continuous], two-sided alpha of 0.05, and 80% power. This required [N] participants per group ([total N] total). This effect size was based on [source/justification]. Accounting for [X]% anticipated attrition, we planned to enroll [final N] participants per group ([final total N] total)."

4. Show me:
   - The calculation steps with the attrition formula displayed
   - The final paragraph ready to copy into my thesis
   - Any warnings if my numbers seem unusual

START NOW by asking me the first question.
```

### What Happens Next

The AI will ask you 5–8 simple questions, one at a time. Answer each based on the published papers you found. At the end, it will:
1. Import this repo's calculator
2. Run the correct formula automatically
3. Apply the dropout adjustment
4. Write a ready-to-copy paragraph for your thesis

### Example Interaction

**AI**: What is your PRIMARY OUTCOME?

**You**: Live birth rate at 12 months.

**AI**: Is this outcome BINARY or CONTINUOUS?

**You**: Binary (yes/no — either the woman had a live birth or she didn't).

**AI**: What is the BASELINE value in your control group?

**You**: 20% — from a 2022 study on clomiphene in a similar population.

... and so on until the AI produces your final paragraph.

---

## Part 3: Understanding the Calculator Methods

This repo has 4 calculators. The AI will pick the right one automatically, but here is when each is used:

### Calculator 1: `sample_size_calculator.py` (9 methods, no install needed)

| Method | When to Use |
|--------|-------------|
| **Cochran's Formula** | Survey to estimate a proportion (e.g., "what % of doctors prescribe X?") |
| **Yamane's Formula** | Survey with small known population (e.g., all 500 nurses in one hospital) |
| **Power Analysis (t-test)** | Comparing two groups on a continuous outcome (e.g., drug vs placebo for blood pressure) |
| **Power Analysis (proportions)** | Comparing two groups on a yes/no outcome (e.g., survival rates) |
| **Krejcie-Morgan** | Survey with finite population + need a table-ready sample size |
| **Confidence Interval Method** | Estimating a mean or proportion to a desired precision |
| **Rules of Thumb** | Regression, factor analysis, or SEM studies |
| **Pilot Study Method** | Feasibility study before a main trial |
| **Finite Population Correction** | Adjusting sample size when sampling from a small population |
| **Resource Equation Method** | Animal/lab studies with no prior data |

### Calculator 2: `clinical_sample_size.py` (no install needed)

| Method | When to Use |
|--------|-------------|
| Diagnostic accuracy | Studies of a new test's sensitivity/specificity |
| Cohort / RCT (binary) | Two groups, yes/no outcome |
| Cohort / RCT (continuous) | Two groups, measured outcome |
| Single-arm trial | One group vs historical control |
| Prognosis model (EPV) | Building a predictive model |

### Calculator 3: `advanced_sample_size.py` (needs pip install numpy scipy)

| Method | When to Use |
|--------|-------------|
| Independent t-test | Two independent groups, continuous outcome |
| Paired t-test | Same subjects measured twice (pre/post) |
| Chi-square | Two groups, proportions (equivalent to binary power analysis) |
| Survival (log-rank) | Time-to-event data (e.g., death, recurrence) |
| ANOVA | 3+ groups, continuous outcome |
| Non-inferiority | Proving new treatment is "not worse" than standard |
| **RM-ANOVA** | Repeated measurements over time (NEW — added July 2026) |

### Calculator 4: `exact_methods.py` (no install needed — the Evidencia / Handbook core)

| Method | When to Use |
|--------|-------------|
| Unmatched case-control (`case_control`) | Case-control study with an expected odds ratio |
| Matched case-control (`matched_case_control`) | Individually matched cases and controls (Dupont) |
| Paired cohort (`paired_cohort`) | Matched/paired cohort with a binary outcome |
| Survival with accrual (`survival_time`) | Time-to-event trial with accrual and follow-up windows |
| Correlation (`correlation`) | Estimating or testing a correlation coefficient |
| Equivalence (`equivalence_means`, `equivalence_binary`) | TOST equivalence trial |
| McNemar (`mcnemar`) | Single-arm pre/post binary outcome |
| Diagnostic AUC (`auc`) | Biomarker study using the area under the ROC curve |
| Single mean (`single_mean`) | Descriptive study estimating a mean to a precision |
| Treatments vs control (`anova_control`) | Several treatment arms compared with one control |

All formulas, references and the exact values are listed in `README.md` and pinned by
`tests/test_exact_core.py`.

---

## Part 4: How to Report Sample Size in Your Thesis

This is the paragraph that goes in your **Methods** section. The AI will write it for you, but here is the standard format:

### Template for Binary Outcome (Two Groups)

> "Sample size was calculated to detect a **15 percentage-point** difference in **live birth rate at 12 months** between the tamoxifen and clomiphene groups, assuming **20%** in the control group and **35%** in the treatment group, a two-sided alpha of **0.05**, and **80%** power. Using the Fleiss two-sample proportion formula, this required **138** participants per group (**276** total). The 15-point difference was based on a previous phase II trial by Smith et al. (2023) that reported a 35% live birth rate with tamoxifen vs 20% with clomiphene. Accounting for **20%** anticipated attrition, we planned to enroll **173** participants per group (**346** total)."

### Template for Continuous Outcome (Two Groups)

> "Sample size was calculated to detect a **10 mg/dL** difference in **LDL cholesterol** between the treatment and placebo groups, assuming a baseline mean of **160 mg/dL** (SD **30 mg/dL**) in the control group (effect size = Cohen's **d = 0.33**), a two-sided alpha of **0.05**, and **80%** power. Using the two-sample t-test formula with the Julious/Guenther correction (equivalent to the exact noncentral-t result), this required **146** participants per group (**292** total). The standard deviation was derived from a prior study by Jones et al. (2022). Accounting for **15%** anticipated attrition, we planned to enroll **172** participants per group (**344** total)."

### Checklist Before Finalizing

- [ ] The **baseline value** has a citation (a real published paper)
- [ ] The **expected difference** is justified (not a wish)
- [ ] **Alpha = 0.05** (standard for medical research)
- [ ] **Power = 80%** (standard for medical research)
- [ ] **Attrition rate** is reasonable for your study type
  - Animal studies: 10–15%
  - Clinical trials: 15–20%
  - Surveys: 20–30%
  - Long-term follow-up: 20–40%
- [ ] The final N is **rounded up**
- [ ] The attrition formula is correct: `Final = Calculated ÷ (1 − dropout)`

---

## Part 5: Glossary (Plain English)

| Term | What It Means |
|------|---------------|
| **Alpha (α)** | The chance you'll claim a difference exists when it doesn't. Set to 5% (0.05) by convention. |
| **Power (1−β)** | The chance you'll detect a true difference. Set to 80% (0.80) by convention. |
| **Effect size** | How big the difference is, standardized so different studies can be compared. |
| **Cohen's d** | Effect size for continuous outcomes. d = 0.2 (small), 0.5 (medium), 0.8 (large). |
| **Attrition / Dropout** | The % of participants who will leave before the study ends. You must recruit extra to account for this. |
| **Two-sided test** | Standard approach — you're checking if A is BETTER or WORSE than B. |
| **N per group** | The number of participants in EACH group (e.g., 100 drug + 100 placebo = 200 total). |
| **Baseline** | The value in the control / untreated group. |
| **Primary outcome** | The ONE measurement your sample size is calculated for. |

---

## Part 6: Common Mistakes to Avoid

1. **Do not calculate sample size for 5 outcomes.** Pick one primary outcome. Only that one counts.
2. **Do not guess the effect size.** Use published data or a pilot study. Guessing = useless result.
3. **Do not forget attrition.** If 20% drop out and you only recruited 100 people, you end up with 80. Your study may be underpowered.
4. **Do not round down.** Always round UP the sample size. 63.2 → 64 per group.
5. **Do not fabricate citations.** If a reviewer asks "where did you get 35%?", you need a real paper to point to.

---

## Part 7: Power Curves — Visualizing Your Analysis

Power curves show **how power changes** as sample size or effect size varies. They are often required in research protocols and grant applications to demonstrate that your sample size decision is robust.

### The 3 Plot Types

This repo can generate three publication-ready plots:

| Plot | Function | What It Shows |
|------|----------|---------------|
| **Power vs. Sample Size** | `power_vs_sample_size()` | For a fixed effect size (e.g., d = 0.5), how power increases as you add more participants. Three curves for small/medium/large effects. |
| **Power vs. Effect Size** | `power_vs_effect_size()` | For a fixed sample size (e.g., n = 50/group), how power changes as the true effect size grows. |
| **Sample Size vs. Effect Size** | `sample_size_vs_effect_size()` | How many participants you need per group at different effect sizes, for 80% and 90% power. |

### How to Generate Them

```python
# Install first: pip install numpy scipy matplotlib

from calculators.visualization import (
    power_vs_sample_size,
    power_vs_effect_size,
    sample_size_vs_effect_size
)

# 1. Power vs. Sample Size (three effect sizes)
fig1 = power_vs_sample_size(
    effect_sizes=(0.2, 0.5, 0.8),   # small, medium, large
    n_max=400,
    filename="fig_power_vs_n.png",
    dpi=300
)

# 2. Power vs. Effect Size (three sample sizes)
fig2 = power_vs_effect_size(
    sample_sizes=(20, 50, 100),
    filename="fig_power_vs_es.png",
    dpi=300
)

# 3. Required N vs. Effect Size (80% and 90% power)
fig3 = sample_size_vs_effect_size(
    power_levels=(0.80, 0.90),
    filename="fig_n_vs_es.png",
    dpi=300
)
```

All plots include:
- A horizontal dashed line at **80% power** (the standard threshold)
- Clean APA-friendly formatting (grayscale-safe colors, serif-agnostic fonts)
- 300 DPI output suitable for journal submission

### How to Interpret Your Plot

Using **Power vs. Sample Size** (plot type 1):

```
  Power
  1.0 |                                    ┌── Large (d = 0.8)
      |                               ┌────┤
  0.8 |───────────────────────────●────┤    ├── Target (80%)
      |                      ┌────┤    └────┤
  0.6 |                 ┌────┤    └─────────┤── Medium (d = 0.5)
      |            ┌────┤    └──────────────┤
  0.4 |       ┌────┤    └──────────────────┤
      |  ┌────┤    └───────────────────────┤── Small (d = 0.2)
  0.2 |──┤    └────────────────────────────┤
      +──┴────┴────┴────┴────┴────┴────┴────┴──
        0    50   100  150  200  250  300  350  400
                  Sample Size per Group
```

- Find your expected effect size curve (e.g., medium d = 0.5)
- Find where it crosses the 80% power line
- Read down to find the required sample size per group

### How to Report Power Curves in APA Style

#### In a Research Protocol (Methods Section)

Add this paragraph after your sample size calculation:

> "A power curve analysis was conducted to evaluate the sensitivity of the required sample size to variations in the assumed effect size. Figure 1 displays statistical power as a function of sample size per group for small (d = 0.20), medium (d = 0.50), and large (d = 0.80) effect sizes, based on a two-sided independent t-test with α = .05. The horizontal dashed line denotes the target power of 80%. Based on our assumed medium effect size (d = 0.50), a minimum of 64 participants per group was required, consistent with the primary sample size calculation. Under less optimistic assumptions (d = 0.20), the required sample size would exceed 393 participants per group, confirming feasibility of the current target."

#### Figure Caption (APA 7th)

> *Figure 1*. Statistical power as a function of sample size per group for three effect sizes (Cohen's d). The dotted horizontal line indicates 80% power. Calculations based on a two-sided independent t-test with α = .05.

#### In a Grant Application

> "We performed a sensitivity analysis using power curves to demonstrate that our study is adequately powered across a clinically plausible range of effect sizes. As shown in the accompanying figure, a sample size of 64 participants per group provides at least 80% power to detect a medium effect (d = 0.50) and over 99% power to detect a large effect (d = 0.80). Even under a conservative small-effect scenario (d = 0.20), the study retains adequate power for exploratory secondary analyses."

### Full Example Workflow

```python
import matplotlib.pyplot as plt
from calculators.visualization import power_vs_sample_size

fig = power_vs_sample_size(
    effect_sizes=(0.2, 0.5, 0.8),
    n_max=400,
    filename="power_curve_figure.png",
    dpi=300
)
plt.close(fig)  # prevents duplicate display in notebooks
```

The saved `power_curve_figure.png` is ready to import into Word, LaTeX, or your protocol document.

---

```
┌─────────────────────────────────────────────────────────────┐
│  SAMPLE SIZE CHEAT SHEET                                     │
│                                                             │
│  YOU NEED:                                                   │
│  □  Primary outcome (one only)                               │
│  □  Baseline value (from a published paper)                   │
│  □  Expected difference (your hypothesis)                     │
│  □  SD (if continuous outcome, from published paper)          │
│  □  Dropout rate (10-20% depending on study type)            │
│                                                             │
│  THE AI WILL:                                                │
│  □  Ask you questions one at a time                          │
│  □  Run the correct formula from the calculator              │
│  □  Apply the attrition adjustment                           │
│  □  Write the final paragraph for your thesis                │
│                                                             │
│  FINAL CHECKLIST:                                            │
│  □  Alpha = 0.05 (two-sided)                                 │
│  □  Power = 80%                                              │
│  □  N rounded UP                                             │
│  □  Attrition formula: Final = Calculated ÷ (1 - dropout)   │
│  □  Citation exists for baseline numbers                     │
└─────────────────────────────────────────────────────────────┘
```

---

## Exercise: Try It Yourself

Use the prompt in Part 2 with these hypothetical answers:

1. Primary outcome: **HbA1c reduction at 6 months** (continuous)
2. Baseline mean (control): **8.5%**, SD: **1.2%**
3. Expected mean in treatment group: **7.5%**
4. Study type: **RCT, two groups**
5. Dropout: **15%**
6. Source: **Published paper: Diabetes Care 2023, 46(2):345-352**

Run the AI prompt and see if you get ~16 per group before attrition, ~19 per group after.

---

## Part 8: Literature Mining — Let the Repo Find Baseline Values for You

Having trouble finding baseline values from published papers? The `literature/` module can **search PubMed**, **extract numbers from abstracts**, and return structured data ready to plug into any calculator.

### How It Works (3 Layers)

```
Step 1: Check Reference Database
    └─ Pre-populated values for common designs:
       (hypertension, diabetes, mortality, animal studies, survey)
       → Returns immediately, no API key needed

Step 2: Search PubMed + LLM Extraction  (if no match in DB)
    └─ Searches PubMed by keyword
    └─ Feeds abstracts to OpenAI / Anthropic
    └─ Returns extracted: baseline mean, SD, effect size
    └─ Requires: NCBI API key + optional LLM key

Step 3: Heuristic Fallback  (if no LLM key set)
    └─ Regex-based number extraction from abstracts
    └─ Less accurate but requires zero API keys
```

### One-Line Usage

```python
from literature.literature_miner import find_study_parameters

result = find_study_parameters(
    primary_outcome="systolic blood pressure",
    study_design="RCT",
    population="hypertension",
    intervention="ACE inhibitor"
)

best = result["best_estimate"]
print(f"Control: {best['control_value']} ± {best['control_sd']}")
print(f"Source: {best['source']} — {best['citation']}")
```

### Setup (5 Minutes)

1. Get a free NCBI API key: https://ncbi.nlm.nih.gov/account/settings/
2. Copy `.env.example` to `.env` and paste your key
3. (Optional) Add `OPENAI_API_KEY` or `ANTHROPIC_API_KEY` for LLM extraction
4. Install dependencies: `pip install -r requirements.txt`

### When to Use Each Source

| Source | Best For | API Keys Needed |
|--------|----------|-----------------|
| Reference DB | Common designs (HTN, DM, mortality, animal) | None |
| PubMed + LLM | Niche or specific populations | NCBI + OpenAI/Anthropic |
| Heuristic | Quick scan when no LLM available | NCBI only |

### Example: Full Pipeline

```python
from literature.literature_miner import find_study_parameters
from calculators.advanced_sample_size import SampleSizeCalculator

# Step 1: Find baseline values
result = find_study_parameters(
    primary_outcome="HbA1c",
    study_design="RCT",
    population="type 2 diabetes",
    intervention="SGLT2 inhibitor"
)

best = result["best_estimate"]

# Step 2: Use in calculator
adv = SampleSizeCalculator()
n = adv.ttest_independent(
    effect_size=best.get("effect_size") or 0.8,
)
print(f"Need {n['n_per_group']} per group based on {best['citation']}")
```

---

*This repo: Sample Size Calculator_MedElite. Tutorial v1.2, July 2026.*
