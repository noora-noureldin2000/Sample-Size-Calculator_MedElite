import re
from typing import Dict, List

SECTION_KEYWORDS = {
    "methods": ["method", "methodology", "study design", "study population", "participants",
                "sample", "statistical analysis", "power", "randomization", "intervention",
                "data collection", "outcome measures", "inclusion", "exclusion"],
    "results": ["result", "outcome", "findings", "baseline", "demographic"],
    "discussion": ["discussion", "conclusion", "interpretation"],
    "abstract": ["abstract", "background", "objective"],
}


def parse_full_text(full_text: str) -> Dict:
    lines = full_text.split("\n")
    sections = {"abstract": "", "methods": "", "results": "", "discussion": "", "other": ""}
    current_section = "other"
    section_map = {}
    for i, line in enumerate(lines):
        line_lower = line.strip().lower()
        matched = False
        for sec_name, keywords in SECTION_KEYWORDS.items():
            if any(line_lower.startswith(kw) or line_lower.strip("# ") == kw for kw in keywords):
                if len(line.strip("# ")) < 60:
                    current_section = sec_name
                    matched = True
                    section_map[i] = sec_name
                    break
        if not matched:
            sections[current_section] += line + "\n"

    tables = _extract_tables(full_text)
    methods_summary = _extract_methods_info(sections["methods"])

    return {
        "sections": {k: v.strip() for k, v in sections.items()},
        "section_map": section_map,
        "tables": tables,
        "methods_summary": methods_summary,
        "word_count": len(full_text.split()),
        "has_sample_size_section": bool(re.search(
            r"sample size|power analysis|sample size calculation|power calculation",
            full_text, re.IGNORECASE,
        )),
    }


def _extract_tables(text: str) -> List[Dict]:
    tables = []
    table_patterns = [
        r"(?:Table\s*\d+[\.:].*?)(?:\n\n|\Z)",
        r"(\|.*\|(?:\n\|.*\|)+)",
    ]
    for pattern in table_patterns:
        matches = re.findall(pattern, text, re.DOTALL)
        for m in matches:
            rows = [r.strip() for r in m.strip().split("\n") if r.strip()]
            if len(rows) >= 2 and "|" in rows[0]:
                header = rows[0]
                data_rows = rows[1:]
                headers = [c.strip() for c in header.split("|") if c.strip()]
                parsed_rows = []
                for row in data_rows:
                    cells = [c.strip() for c in row.split("|") if c.strip()]
                    if cells:
                        parsed_rows.append(cells)
                tables.append({
                    "type": "markdown_table",
                    "headers": headers,
                    "rows": parsed_rows,
                })
    return tables


def _extract_methods_info(methods_text: str) -> Dict:
    info = {
        "sample_size_stated": None,
        "power_value": None,
        "alpha_value": None,
        "effect_size": None,
        "software_used": None,
        "analysis_method": None,
    }

    n_matches = re.findall(
        r"sample size[^.]*?(\d{2,5})[^.]*?(?:per group|participants?|subjects?|patients?)",
        methods_text, re.IGNORECASE,
    )
    if n_matches:
        info["sample_size_stated"] = max(int(x) for x in n_matches)

    power_match = re.search(r"(?:power|1\s*-\s*\beta)\s*(?:of|was|is|=|:)\s*(\d{1,3}(?:\.\d+)?)%?", methods_text, re.IGNORECASE)
    if power_match:
        info["power_value"] = float(power_match.group(1))

    alpha_match = re.search(r"(?:alpha|α|significance level)\s*(?:of|was|is|=|:)\s*(\d\.?\d*)", methods_text, re.IGNORECASE)
    if alpha_match:
        info["alpha_value"] = float(alpha_match.group(1))

    es_match = re.search(
        r"(?:effect size|cohen[`']s\s*d)\s*(?:of|was|is|=|:)\s*(\d\.?\d*)",
        methods_text, re.IGNORECASE,
    )
    if es_match:
        info["effect_size"] = float(es_match.group(1))

    software_patterns = [
        r"(G[`']?Power|PASS|nQuery|SAS|SPSS|Stata|R\s*version|Python|JMP|MedCalc|GPower)",
    ]
    for pat in software_patterns:
        sw_match = re.search(pat, methods_text, re.IGNORECASE)
        if sw_match:
            info["software_used"] = sw_match.group(1)
            break

    analysis_patterns = [
        r"(t[- ]test|ANOVA|chi[- ]square|log[- ]rank|regression|Mann[- ]Whitney|Wilcoxon|Kruskal[- ]Wallis)",
    ]
    for pat in analysis_patterns:
        am_match = re.search(pat, methods_text, re.IGNORECASE)
        if am_match:
            info["analysis_method"] = am_match.group(1)
            break

    return info
