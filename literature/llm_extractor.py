import os
import json
import re
from typing import Dict, Optional, List


EXTRACTION_PROMPT = """You are a biostatistical data extraction specialist. Given a medical research abstract below, extract the following fields as a JSON object. Return ONLY valid JSON, no other text.

Fields to extract:
1. "primary_outcome": the single most important outcome measured (string)
2. "outcome_type": "binary" or "continuous"
3. "control_group_value": the numeric value in the control/placebo group (number or null)
4. "control_group_description": what the control group was (string)
5. "treatment_group_value": the numeric value in the treatment/intervention group (number or null)
6. "treatment_group_description": what the treatment was (string)
7. "effect_size": Cohen's d if continuous, absolute risk difference if binary (number or null)
8. "effect_size_type": "cohens_d", "risk_difference", "odds_ratio", "hazard_ratio", or null
9. "standard_deviation": reported SD if continuous outcome (number or null)
10. "sample_size_per_group": reported sample size per arm (number or null)
11. "total_sample_size": reported total N (number or null)
12. "study_design": "RCT", "cohort", "case-control", "cross-sectional", "meta-analysis", "survey", "animal", or null
13. "p_value": reported p-value for primary comparison (string or null)
14. "confidence_interval": reported CI for the primary comparison (string or null)
15. "citation_note": brief note on source of these numbers (string)

Rules:
- If a value is not reported or can't be determined, set it to null.
- For binary outcomes, control_group_value and treatment_group_value should be percentages (0-100) or proportions (0-1).
- For continuous outcomes, include the mean values and SD if reported.
- Be precise: extract the exact numbers reported, do not approximate.
- If multiple outcomes are reported, extract data for the PRIMARY outcome only.

Abstract:
{abstract}
"""


def extract_from_abstract(abstract: str, provider: str = "auto",
                          api_key: Optional[str] = None) -> Dict:
    if not abstract or len(abstract.strip()) < 50:
        return {"error": "Abstract too short or empty", "primary_outcome": None}

    if provider == "auto":
        if os.getenv("OPENAI_API_KEY"):
            provider = "openai"
        elif os.getenv("ANTHROPIC_API_KEY"):
            provider = "anthropic"
        elif os.getenv("GEMINI_API_KEY") or os.getenv("GOOGLE_API_KEY"):
            provider = "gemini"
        else:
            return _parse_heuristic(abstract)

    if provider == "openai":
        return _extract_openai(abstract, api_key)
    elif provider == "anthropic":
        return _extract_anthropic(abstract, api_key)
    elif provider == "gemini":
        return _extract_gemini(abstract, api_key)
    else:
        return _parse_heuristic(abstract)


def _extract_openai(abstract: str, api_key: Optional[str] = None) -> Dict:
    try:
        from openai import OpenAI
    except ImportError:
        return _parse_heuristic(abstract)

    key = api_key or os.getenv("OPENAI_API_KEY")
    if not key:
        return _parse_heuristic(abstract)

    client = OpenAI(api_key=key)
    try:
        resp = client.chat.completions.create(
            model="gpt-4o-mini",
            messages=[
                {"role": "system", "content": "You extract structured data from medical abstracts. Return only JSON."},
                {"role": "user", "content": EXTRACTION_PROMPT.format(abstract=abstract)},
            ],
            temperature=0.0,
            response_format={"type": "json_object"},
        )
        return json.loads(resp.choices[0].message.content)
    except Exception:
        return _parse_heuristic(abstract)


def _extract_anthropic(abstract: str, api_key: Optional[str] = None) -> Dict:
    try:
        from anthropic import Anthropic
    except ImportError:
        return _parse_heuristic(abstract)

    key = api_key or os.getenv("ANTHROPIC_API_KEY")
    if not key:
        return _parse_heuristic(abstract)

    client = Anthropic(api_key=key)
    try:
        resp = client.messages.create(
            model="claude-3-haiku-20240307",
            max_tokens=1000,
            temperature=0.0,
            system="You extract structured data from medical abstracts. Return only valid JSON.",
            messages=[{"role": "user", "content": EXTRACTION_PROMPT.format(abstract=abstract)}],
        )
        text = resp.content[0].text
        json_match = re.search(r"\{.*\}", text, re.DOTALL)
        if json_match:
            return json.loads(json_match.group())
        return _parse_heuristic(abstract)
    except Exception:
        return _parse_heuristic(abstract)


def _extract_gemini(abstract: str, api_key: Optional[str] = None) -> Dict:
    try:
        import google.generativeai as genai
    except ImportError:
        return _parse_heuristic(abstract)

    key = api_key or os.getenv("GEMINI_API_KEY") or os.getenv("GOOGLE_API_KEY")
    if not key:
        return _parse_heuristic(abstract)

    genai.configure(api_key=key)
    model = genai.GenerativeModel(
        "gemini-2.0-flash",
        system_instruction="You extract structured data from medical abstracts. Return only valid JSON.",
        generation_config={"temperature": 0.0, "response_mime_type": "application/json"},
    )
    try:
        resp = model.generate_content(EXTRACTION_PROMPT.format(abstract=abstract))
        return json.loads(resp.text)
    except Exception:
        return _parse_heuristic(abstract)


def _parse_heuristic(abstract: str) -> Dict:
    abstract_lower = abstract.lower()
    result = {
        "primary_outcome": None,
        "outcome_type": None,
        "control_group_value": None,
        "control_group_description": None,
        "treatment_group_value": None,
        "treatment_group_description": None,
        "effect_size": None,
        "effect_size_type": None,
        "standard_deviation": None,
        "sample_size_per_group": None,
        "total_sample_size": None,
        "study_design": None,
        "p_value": None,
        "confidence_interval": None,
        "citation_note": "Heuristic extraction — values may be incomplete",
        "extraction_method": "heuristic",
    }

    if any(w in abstract_lower for w in ["randomized", "rct", "randomised"]):
        result["study_design"] = "RCT"
    elif any(w in abstract_lower for w in ["cohort", "prospective", "retrospective"]):
        result["study_design"] = "cohort"
    elif "case-control" in abstract_lower:
        result["study_design"] = "case-control"
    elif "meta-analysis" in abstract_lower:
        result["study_design"] = "meta-analysis"

    sd_matches = re.findall(r"(?:SD|standard deviation)\s*[=:≈]?\s*(\d+\.?\d*)", abstract, re.IGNORECASE)
    if sd_matches:
        result["standard_deviation"] = float(sd_matches[0])

    n_matches = re.findall(r"(?:n\s*=|N\s*=|n\s*=\s*|total of|enrolled|included)\s*(\d{2,4})", abstract, re.IGNORECASE)
    if n_matches:
        nums = [int(x) for x in n_matches if int(x) > 10]
        if nums:
            result["total_sample_size"] = max(nums)

    p_matches = re.findall(r"[pP]\s*[<>=]\s*0\.\d+", abstract)
    if p_matches:
        result["p_value"] = p_matches[0]

    ci_matches = re.findall(r"(?:95%\s*CI|confidence interval)\s*[:\[]\s*([\d\.]+\s*[-–to]+\s*[\d\.]+)", abstract, re.IGNORECASE)
    if ci_matches:
        result["confidence_interval"] = ci_matches[0]

    return result


def extract_from_abstracts(abstracts: List[str], provider: str = "auto") -> List[Dict]:
    return [extract_from_abstract(a, provider) for a in abstracts]
