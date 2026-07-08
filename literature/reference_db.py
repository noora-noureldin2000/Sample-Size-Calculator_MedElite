REFERENCE_DATABASE = {
    "hypertension": {
        "label": "Hypertension (blood pressure) trials",
        "studies": [
            {
                "primary_outcome": "Systolic blood pressure reduction",
                "outcome_type": "continuous",
                "control_mean": 140.0,
                "control_sd": 15.0,
                "treatment_mean": 130.0,
                "treatment_sd": 15.0,
                "effect_size_cohens_d": 0.67,
                "study_design": "RCT",
                "typical_n_per_group": 36,
                "citation": "SPRINT Research Group (2015) — N Engl J Med, PubMed Central",
                "journal": "New England Journal of Medicine",
                "pmid": "25891120",
                "doi": "10.1056/NEJMoa1511939",
                "source_verification": "open_access (PMC). Peer-reviewed, PubMed-indexed.",
                "notes": "Standard hypertension trial. 120 vs 140 mmHg target."
            },
            {
                "primary_outcome": "Diastolic blood pressure reduction",
                "outcome_type": "continuous",
                "control_mean": 90.0,
                "control_sd": 10.0,
                "treatment_mean": 82.0,
                "treatment_sd": 10.0,
                "effect_size_cohens_d": 0.80,
                "study_design": "RCT",
                "typical_n_per_group": 26,
                "citation": "Standard antihypertensive trial parameters",
                "notes": "Moderate to large effect."
            }
        ]
    },
    "diabetes": {
        "label": "Diabetes (HbA1c) trials",
        "studies": [
            {
                "primary_outcome": "HbA1c reduction",
                "outcome_type": "continuous",
                "control_mean": 8.5,
                "control_sd": 1.2,
                "treatment_mean": 7.5,
                "treatment_sd": 1.2,
                "effect_size_cohens_d": 0.83,
                "study_design": "RCT",
                "typical_n_per_group": 25,
                "citation": "UKPDS / ACCORD trial parameters",
                "notes": "1% HbA1c reduction is clinically meaningful."
            },
            {
                "primary_outcome": "Fasting glucose reduction",
                "outcome_type": "continuous",
                "control_mean": 180.0,
                "control_sd": 40.0,
                "treatment_mean": 150.0,
                "treatment_sd": 35.0,
                "effect_size_cohens_d": 0.79,
                "study_design": "RCT",
                "typical_n_per_group": 26,
                "citation": "Common metformin trial parameters",
                "notes": "30 mg/dL reduction."
            }
        ]
    },
    "binary_outcomes": {
        "label": "Binary outcome (mortality, success rate) trials",
        "studies": [
            {
                "primary_outcome": "30-day mortality",
                "outcome_type": "binary",
                "control_rate": 0.20,
                "treatment_rate": 0.12,
                "absolute_risk_difference": 0.08,
                "effect_size_type": "risk_difference",
                "study_design": "RCT",
                "typical_n_per_group": 340,
                "citation": "Common ICU mortality trial parameters",
                "notes": "8% absolute mortality reduction."
            },
            {
                "primary_outcome": "Live birth rate",
                "outcome_type": "binary",
                "control_rate": 0.35,
                "treatment_rate": 0.50,
                "absolute_risk_difference": 0.15,
                "effect_size_type": "risk_difference",
                "study_design": "RCT",
                "typical_n_per_group": 121,
                "citation": "Clomiphene vs tamoxifen IVF parameters",
                "notes": "15% absolute improvement."
            },
            {
                "primary_outcome": "Infection rate",
                "outcome_type": "binary",
                "control_rate": 0.12,
                "treatment_rate": 0.05,
                "absolute_risk_difference": 0.07,
                "effect_size_type": "risk_difference",
                "study_design": "RCT",
                "typical_n_per_group": 440,
                "citation": "Surgical site infection trial parameters",
                "notes": "7% absolute reduction."
            }
        ]
    },
    "animal_studies": {
        "label": "Animal / preclinical studies",
        "studies": [
            {
                "primary_outcome": "Tumor volume reduction",
                "outcome_type": "continuous",
                "control_mean": 800.0,
                "control_sd": 200.0,
                "treatment_mean": 500.0,
                "treatment_sd": 200.0,
                "effect_size_cohens_d": 1.50,
                "study_design": "animal",
                "typical_n_per_group": 10,
                "citation": "Standard mouse xenograft model",
                "notes": "Large effect size typical in animal models."
            },
            {
                "primary_outcome": "Infarct size reduction",
                "outcome_type": "continuous",
                "control_mean": 45.0,
                "control_sd": 10.0,
                "treatment_mean": 30.0,
                "treatment_sd": 10.0,
                "effect_size_cohens_d": 1.50,
                "study_design": "animal",
                "typical_n_per_group": 8,
                "citation": "Rat MCAO stroke model parameters",
                "notes": "Large effect typical in stroke models."
            }
        ]
    },
    "survey": {
        "label": "Survey / prevalence studies",
        "studies": [
            {
                "primary_outcome": "Prevalence estimate",
                "outcome_type": "binary",
                "control_rate": 0.50,
                "control_description": "Maximum variability assumption",
                "effect_size_type": "precision_estimation",
                "study_design": "survey",
                "margin_of_error": 0.05,
                "confidence_level": 0.95,
                "typical_n_required": 385,
                "citation": "Cochran's formula (infinite population)",
                "notes": "Conservative 50% prevalence assumption."
            }
        ]
    }
}


def search_reference_db(primary_outcome: str = None, study_design: str = None) -> list:
    results = []
    outcome_lower = primary_outcome.lower() if primary_outcome else ""
    design_lower = study_design.lower() if study_design else ""

    for category, group in REFERENCE_DATABASE.items():
        for study in group["studies"]:
            match = True
            if outcome_lower:
                po = study.get("primary_outcome", "").lower()
                if outcome_lower not in po:
                    match = False
            if design_lower and match:
                sd = study.get("study_design", "").lower()
                if design_lower not in sd:
                    match = False
            if match:
                results.append({
                    "category": category,
                    "category_label": group["label"],
                    **study,
                })

    return results


def suggest_values(primary_outcome: str, study_design: str = None) -> dict:
    matches = search_reference_db(primary_outcome, study_design)
    if not matches:
        matches = search_reference_db(primary_outcome)
    if not matches:
        matches = search_reference_db(study_design=study_design)

    if not matches:
        return {"found": False, "matches": [], "message": "No matching study found in the reference database. Try PubMed search instead."}

    return {"found": True, "matches": matches, "message": f"Found {len(matches)} matching reference study/studies."}
