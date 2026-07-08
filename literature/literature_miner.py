import os
from typing import Dict, Optional, List

from .pubmed_client import search_pubmed
from .llm_extractor import extract_from_abstract, extract_from_full_text
from .reference_db import suggest_values
from .full_text_fetcher import fetch_full_text
from .full_text_parser import parse_full_text


def find_study_parameters(
    study_title: str = "",
    study_aim: str = "",
    primary_outcome: str = "",
    study_design: str = "",
    population: str = "",
    intervention: str = "",
    llm_provider: str = "auto",
    deep_scan: bool = False,
) -> Dict:
    query_parts = []
    if primary_outcome:
        query_parts.append(primary_outcome)
    if study_design:
        query_parts.append(study_design)
    if population:
        query_parts.append(population)
    if intervention:
        query_parts.append(intervention)
    if study_aim:
        query_parts.append(study_aim)

    query = " ".join(query_parts) if query_parts else primary_outcome

    result = {
        "query": query,
        "reference_db_matches": [],
        "pubmed_results": [],
        "extracted_values": {},
        "best_estimate": {},
        "message": "",
        "access_disclaimers": [],
        "deep_scan": deep_scan,
        "full_text_articles": [],
        "methods_summaries": [],
    }

    access_disclaimers = []
    db_result = suggest_values(primary_outcome, study_design)
    result["reference_db_matches"] = db_result.get("matches", [])
    if db_result.get("found"):
        best = db_result["matches"][0]
        result["best_estimate"] = _db_to_parameters(best)
        result["message"] = f"Found reference study: {best.get('citation', '')}"

    try:
        articles = search_pubmed(query, max_results=5)
        result["pubmed_results"] = [
            {
                "pmid": a["pmid"],
                "title": a["title"],
                "authors": a["authors"],
                "citation": a["citation"],
                "doi": a.get("doi", ""),
                "abstract_preview": a["abstract"][:300] + "...",
                "source_verification": a.get("source_verification", {}),
            }
            for a in articles
        ]

        unverified = [a for a in articles if a.get("source_verification", {}).get("status") == "unverified"]
        if unverified:
            access_disclaimers.append(
                "I cannot verify full-text access for some PubMed results. "
                "Values were extracted from abstracts only; verify against full text before use."
            )

        open_access_articles = sorted(
            [a for a in articles if a.get("source_verification", {}).get("status") == "open_access"],
            key=lambda a: a.get("source_verification", {}).get("has_pmc", False),
            reverse=True,
        )

        for article in open_access_articles or articles:
            if article["abstract"] and len(article["abstract"]) > 100:
                extracted = extract_from_abstract(article["abstract"], llm_provider)
                extracted["pmid"] = article["pmid"]
                extracted["title"] = article["title"]
                extracted["citation"] = article["citation"]
                extracted["source_verification"] = article.get("source_verification", {})
                result["extracted_values"][article["pmid"]] = extracted

                if not result.get("best_estimate") or not result["best_estimate"].get("control_value"):
                    params = _extracted_to_parameters(extracted)
                    if params.get("control_value"):
                        params["source_verification"] = article.get("source_verification", {})
                        result["best_estimate"] = params
                        result["message"] = f"Extracted from abstract: {article['citation']}"
                        break

        if deep_scan and open_access_articles:
            _run_deep_scan(open_access_articles, result, llm_provider)

    except ImportError:
        if not result["best_estimate"]:
            result["message"] = "biopython not installed. Install: pip install biopython"
    except Exception as e:
        if not result["best_estimate"]:
            result["message"] = f"PubMed search unavailable: {e}"

    result["access_disclaimers"] = access_disclaimers
    if access_disclaimers:
        disclaimer = access_disclaimers[0]
        result["message"] = (result["message"] + " | " + disclaimer) if result["message"] else disclaimer

    return result


def _run_deep_scan(articles: List[Dict], result: Dict, llm_provider: str) -> None:
    for article in articles[:3]:
        try:
            fetched = fetch_full_text(article)
            full_text = fetched.get("full_text", "")
            if not full_text or len(full_text) < 500:
                continue

            parsed = parse_full_text(full_text)
            result["full_text_articles"].append({
                "pmid": article["pmid"],
                "title": article["title"],
                "citation": article["citation"],
                "fetch_method": fetched.get("fetch_method", "none"),
                "word_count": parsed["word_count"],
                "section_counts": {k: len(v.split()) for k, v in parsed["sections"].items()},
                "has_sample_size_section": parsed["has_sample_size_section"],
                "methods_summary": parsed["methods_summary"],
                "tables_count": len(parsed["tables"]),
            })
            result["methods_summaries"].append({
                "pmid": article["pmid"],
                "citation": article["citation"],
                **parsed["methods_summary"],
            })

            ft_extracted = extract_from_full_text(full_text, llm_provider)
            if ft_extracted and ft_extracted.get("primary_outcome"):
                ft_extracted["pmid"] = article["pmid"]
                ft_extracted["title"] = article["title"]
                ft_extracted["citation"] = article["citation"]
                ft_extracted["extraction_method"] = "full_text_llm"
                ft_extracted["source_verification"] = article.get("source_verification", {})
                result["extracted_values"][f"ft_{article['pmid']}"] = ft_extracted

                if not result["best_estimate"] or not result["best_estimate"].get("control_value"):
                    params = _extracted_to_parameters(ft_extracted)
                    if params.get("control_value"):
                        params["source_verification"] = article.get("source_verification", {})
                        params["extraction_method"] = "full_text_llm"
                        result["best_estimate"] = params
                        result["message"] = f"Extracted from full text: {article['citation']}"

        except Exception as e:
            continue


def _db_to_parameters(study: Dict) -> Dict:
    params = {
        "source": "reference_db",
        "citation": study.get("citation", ""),
        "source_verification": {"status": "open_access", "note": "Peer-reviewed, indexed source."},
    }
    if study.get("outcome_type") == "continuous":
        params["outcome_type"] = "continuous"
        params["control_value"] = study.get("control_mean")
        params["control_sd"] = study.get("control_sd")
        params["treatment_value"] = study.get("treatment_mean")
        params["effect_size"] = study.get("effect_size_cohens_d")
        params["effect_size_type"] = "cohens_d"
    else:
        params["outcome_type"] = "binary"
        params["control_value"] = study.get("control_rate")
        params["treatment_value"] = study.get("treatment_rate")
        params["effect_size"] = study.get("absolute_risk_difference")
        params["effect_size_type"] = "risk_difference"

    params["study_design"] = study.get("study_design")
    params["typical_n_per_group"] = study.get("typical_n_per_group")
    params["notes"] = study.get("notes")
    return params


def _extracted_to_parameters(extracted: Dict) -> Dict:
    params = {"source": "llm_extraction"}
    params["primary_outcome"] = extracted.get("primary_outcome")
    params["outcome_type"] = extracted.get("outcome_type")

    if extracted.get("outcome_type") == "continuous":
        params["control_value"] = extracted.get("control_group_value") or extracted.get("baseline_mean")
        params["control_sd"] = extracted.get("standard_deviation") or extracted.get("baseline_sd")
        params["treatment_value"] = extracted.get("treatment_group_value")
        params["effect_size"] = extracted.get("effect_size")
        params["effect_size_type"] = extracted.get("effect_size_type")
    elif extracted.get("outcome_type") == "binary":
        params["control_value"] = extracted.get("control_group_value")
        params["treatment_value"] = extracted.get("treatment_group_value")
        params["effect_size"] = extracted.get("effect_size")
        params["effect_size_type"] = extracted.get("effect_size_type")
    else:
        params["control_value"] = extracted.get("control_group_value")
        params["treatment_value"] = extracted.get("treatment_group_value")

    params["study_design"] = extracted.get("study_design")
    params["sample_size_per_group"] = extracted.get("sample_size_per_group")
    params["total_sample_size"] = extracted.get("total_sample_size")
    params["power_value"] = extracted.get("power_value")
    params["alpha_value"] = extracted.get("alpha_value")
    params["software_used"] = extracted.get("software_used")
    params["sample_size_method"] = extracted.get("sample_size_method")
    params["attrition_rate"] = extracted.get("attrition_rate")
    params["notes"] = extracted.get("citation_note")
    return params
