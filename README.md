# Sample Size Calculator for Medical Research

Standalone repository of sample size calculation engines extracted from Mega Medical Writer. Contains **deterministic Python calculators** covering 9 primary methodologies plus clinical-study and advanced designs.

## Repository Structure

```
├── calculators/
│   ├── exact_methods.py              # Exact/reference scientific core (Fleiss, Dupont,
│   │                                  # Schoenfeld, Fisher z, Buderer, McNemar, AUC,
│   │                                  # TOST, non-inferiority, single/paired means)
│   ├── sample_size_calculator.py     # 9-method engine (Cochran, Yamane, Power Analysis,
│   │                                  # Krejcie-Morgan, CI, Rules of Thumb, Pilot,
│   │                                  # Finite Correction, Resource Equation)
│   ├── clinical_sample_size.py       # Clinical study designs (diagnostic accuracy,
│   │                                  # cohort two-arm, RCT, single-arm, prognosis EPV)
│   ├── advanced_sample_size.py       # Exact t / noncentral-F ANOVA, survival, RM-ANOVA,
│   │                                  # non-inferiority, plus core-design wrappers
│   └── visualization.py              # Power curve plots (matplotlib, APA-style)
├── tests/
│   └── test_exact_core.py            # Evidencia parity + exact-reference regression tests
├── literature/
│   ├── pubmed_client.py              # PubMed search + abstract fetch via Bio.Entrez
│   ├── llm_extractor.py              # LLM (OpenAI/Anthropic) extraction of baseline values
│   ├── reference_db.py               # Pre-populated reference values for common designs
│   ├── literature_miner.py           # Orchestrator: search → extract → return StudyParams
│   └── __init__.py
├── guides/
│   ├── power_analysis_guide.md       # Comprehensive power analysis guide (381 lines)
│   ├── effect_sizes_and_power.md     # Effect size & power reference (581 lines)
│   └── sample-size-power-calculator/
│       └── SKILL.md                  # Advanced calculator AI skill guide
├── references/
│   └── sample-size-and-power-planning-assistant/
│       ├── SKILL.md                  # Power planning AI skill guide
│       ├── assumption-quality-audit.md
│       ├── design-family-selection-rules.md
│       ├── fallback-scenario-planning.md
│       ├── hard-rules.md
│       └── input-clarification-thresholds.md
├── SKILL.md                          # Main methodology guide (9 methods)
├── TUTORIAL.md                       # Beginner tutorial with AI prompts & visualization guide
├── requirements.txt                  # numpy, scipy, matplotlib, biopython, openai, anthropic
├── .env.example                      # API key template for NCBI and LLM providers
└── README.md
```

## Quick Start

```python
# 9-Method Calculator (no dependencies needed)
from calculators.sample_size_calculator import SampleSizeCalculator

calc = SampleSizeCalculator()

# Cochran's formula
result = calc.cochran(p=0.5, e=0.05, confidence=0.95)
print(f"Sample size: {result['sample_size']}")

# Power analysis for two-sample t-test (64 per group, exact noncentral-t equivalent)
result = calc.power_analysis("two_sample_t_test", cohens_d=0.5)
print(f"Total N: {result['sample_size']}, Per group: {result['sample_size_per_group']}")

# Exact/reference designs (Evidencia / Negida Handbook scientific core)
result = calc.case_control(odds_ratio=2.68, p0=0.336, power=0.90)
result = calc.matched_case_control(odds_ratio=2.68, p0=0.336, phi=0.2, power=0.90)
result = calc.paired_cohort(p1=0.51, p0=0.47, phi=0.2)
result = calc.survival_time(median_experimental=8.8, median_control=6.9,
                            accrual=2, follow_up=12, power=0.90)
result = calc.correlation(r=0.46, power=0.90)
result = calc.noninferiority_binary(p_new=0.17, p_standard=0.14, margin=0.20, power=0.90)
result = calc.equivalence_means(diff=0, sd=10, margin=5, power=0.90)
result = calc.mcnemar(p_before=0.30, p_after=0.50)
result = calc.auc(expected_auc=0.80)

# Rules of thumb for logistic regression
result = calc.rules_of_thumb("logistic_regression", num_predictors=5, prevalence=0.15, epv=10)

# Clinical study calculator (no dependencies needed)
from calculators.clinical_sample_size import calculate_sample_size
result = calculate_sample_size("diagnostic", sensitivity=0.85, specificity=0.90, prevalence=0.3)

# Advanced calculator (needs numpy, scipy)
from calculators.advanced_sample_size import SampleSizeCalculator as AdvancedCalc
adv = AdvancedCalc()
result = adv.ttest_independent(effect_size=0.5)

# Repeated measures ANOVA
result = adv.rm_anova(f=0.25, ng=2, nm=5, corr=0.5)
print(f"RM-ANOVA: {result['total_n']} total, {result['n_per_group']} per group")
```

## Installation

```bash
pip install -r requirements.txt   # Needed for advanced module + visualization
```

For the 9-method engine and clinical calculator no dependencies are required (standard library only).
`calculators/exact_methods.py` is also standard-library only; `advanced_sample_size.py` needs
NumPy/SciPy for the exact noncentral-t and noncentral-F distributions.

## Scientific Core (Exact / Reference Methods)

The repo now implements the same scientific core as the Evidencia / Negida Handbook
sample-size calculator (`https://sampsize.evidencia.ai`), which was reverse-engineered and
verified in `audit/evidencia_reverse_engineering.md`. The Evidencia parity values and the
key engine outputs are pinned by `tests/test_exact_core.py`.

| Design | Method | Reference | Entry point |
|---|---|---|---|
| Single proportion (+FPC) | Cochran | Cochran | `single_proportion`, `cochran`, `finite_correction` |
| Two proportions / cohort / RCT | Fleiss, allocation ratio, optional continuity correction | Fleiss 1981 | `power_analysis("two_sample_proportion")`, `cohort` |
| Unmatched case-control | Fleiss via OR→p₁ | Fleiss 1981 | `case_control` |
| Matched case-control | Dupont 1:M | Dupont 1988 | `matched_case_control` |
| Paired cohort | Dupont paired binary | Dupont / StatsDirect | `paired_cohort` |
| Survival | Schoenfeld events + accrual/follow-up | Schoenfeld 1983 | `survival_logrank`, `survival_time` |
| Correlation | Fisher z with +3 | SampSize / Guenther | `correlation` |
| Superiority (means) | Exact noncentral t; Julious/Guenther closed form | Julious 2004 | `ttest_independent`, `power_analysis`, `superiority_means` |
| Superiority (proportions) | Fleiss | Fleiss 1981 | `power_analysis`, `chisquare` |
| Non-inferiority | One-sided alpha, explicit deficit | Julious 2004; Chow 2008 | `noninferiority`, `noninferiority_binary`, `noninferiority_means` |
| Equivalence | TOST power (parallel/crossover) | Julious 2004 | `equivalence_means`, `equivalence_binary` |
| Single mean | CI precision | — | `single_mean`, `confidence_interval("mean")` |
| Pre/post continuous | Paired t correction | Julious 2004 | `paired_mean`, `power_analysis("one_sample_t_test")` |
| Pre/post categorical | McNemar | Connor 1987 | `mcnemar` |
| >2 groups | Noncentral-F ANOVA or treatments-vs-control | Cohen 1988; SampSize | `anova`, `anova_control` |
| Diagnostic accuracy | Buderer | Buderer 1996 | `diagnostic_accuracy` |
| AUC | Hanley–McNeil | Hanley & McNeil 1982 | `auc` |

Accuracy fixes included in this core:

- Two-sample and paired t-tests now use the exact noncentral t when SciPy is installed, with
  the Julious/Guenther correction as a no-dependency fallback (63→64 and 32→34 per group at
  d=0.5, 80% power).
- One-way ANOVA now uses the exact noncentral F (3 groups, f=0.40: 78→22 per group).
- Survival now reports Schoenfeld events (HR=0.5: 33→66 total events) and the correct N.
- Non-inferiority uses the explicit effective margin `M + delta` (a 2-unit deficit with
  margin 5 now gives 175/group instead of 33).
- The clinical module uses exact normal quantiles and honours `alpha` and `power`.

The exact methods return the theoretical sample size (as Evidencia does). Apply the existing
dropout wrapper for attrition: `adv.adjust_for_dropout(n, dropout_rate)` or the clinical
module's `dropout_rate` argument.

## Testing

```bash
pip install pytest
python -m pytest tests -q
```

The suite checks 25 live Evidencia values, the exact noncentral-t/F and Schoenfeld
references, the five fixes, and the new design methods. The independent
reverse-engineering harness can be re-run with `python audit/compare_evidencia.py`.

## Tutorial

A complete beginner-friendly guide is available in `TUTORIAL.md`. It covers:

- **Part 1-2**: Step-by-step sample size calculation with AI prompts
- **Part 3**: When to use each calculator method
- **Part 4**: Thesis-ready reporting templates
- **Part 5-6**: Glossary, common mistakes, cheat sheet
- **Part 7**: Power curve visualization with APA-style reporting templates
- **Part 8**: Literature mining + full-text deep scan

## Power Curves

Generate APA-style publication-ready power curves:

```python
from calculators.visualization import power_vs_sample_size

fig = power_vs_sample_size(effect_sizes=(0.2, 0.5, 0.8),
                           n_max=400,
                           filename="power_curve.png",
                           dpi=300)
```

Three plot types available: Power vs. Sample Size, Power vs. Effect Size, and Required N vs. Effect Size. See `TUTORIAL.md` Part 7 for full usage and APA reporting templates.

## Literature Mining — Auto-Extract Baseline Values

Search PubMed and extract baseline values, SDs, and effect sizes from published abstracts to use as inputs to your sample size calculation:

```bash
pip install -r requirements.txt   # Includes biopython, openai, anthropic
```

```python
# One-call orchestrator
from literature.literature_miner import find_study_parameters

result = find_study_parameters(
    primary_outcome="HbA1c",
    study_design="RCT",
    population="type 2 diabetes",
    intervention="metformin",
)

# Use the best estimate found
best = result["best_estimate"]
print(best["control_value"], best["control_sd"])
```

Three data sources, tried in priority order:
1. **Reference database** (`reference_db.py`) — pre-populated values for hypertension, diabetes, mortality, animal studies, surveys
2. **PubMed search + LLM extraction** (`pubmed_client.py` + `llm_extractor.py`) — searches PubMed for matching studies, extracts values via OpenAI/Anthropic/Gemini (falls back to heuristic regex)
3. **Heuristic fallback** — regex-based number extraction without API keys

### Deep Scan Mode — Full-Text Fetching

With `deep_scan=True`, the module fetches full-text HTML/XML of verified open-access articles, parses Methods sections, extracts tables, and runs LLM extraction on the full article (not just the abstract):

```python
result = find_study_parameters(
    primary_outcome="HbA1c",
    study_design="RCT",
    deep_scan=True,
)

# Full-text extraction yields richer data:
best = result["best_estimate"]
print(best.get("software_used"))       # e.g., "G*Power"
print(best.get("power_value"))         # e.g., 80
print(best.get("sample_size_method"))  # e.g., "Two-sample t-test"

# Methods summaries from parsed full text:
for m in result["methods_summaries"]:
    print(m["citation"], m["sample_size_stated"], m["software_used"])
```

Three backends, tried in priority:
1. **NCBI PMC OA API** — E-utilities NXML with section-aware parsing (tables, methods, results)
2. **Europe PMC API** — JSON full text with abstract + methods + results sections
3. **Direct HTTP** via `requests` + `BeautifulSoup` — PMC/PubMed HTML fallback

Set API keys in `.env` (see `.env.example`). Requires `requests`, `beautifulsoup4`, `lxml`.

## Usage with AI Agents

The `SKILL.md` files in the root and subdirectories serve as instructions for AI agents (Claude, etc.) on methodology selection, calculation workflows, and reporting formats. The `references/` directory contains power-planning guidance with assumption quality auditing for protocol-stage planning.

## License

The calculators in this repository are derived from MIT-licensed sources.
