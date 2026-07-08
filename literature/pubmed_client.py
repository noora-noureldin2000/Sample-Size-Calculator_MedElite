import os
import json
import time
from typing import List, Dict, Optional

PUBMED_TOOL = "SampleSizeCalculator_MedElite"
PUBMED_EMAIL = os.getenv("PUBMED_EMAIL", "research@example.com")

# Open-access publishers / repositories considered verifiable
OA_JOURNAL_INDICATORS = [
    "bmj", "bmc", "mdpi", "plos", "wiley", "elsevier", "frontiers",
    "springer", "nature", "science", "doaj", "oxford", "sage",
    "taylor & francis", "wolters kluwer" "nejm", "jama", "thelancet",
]

OA_ACCESSIBLE_DOMAINS = [
    ".gov", ".edu", ".ac.", "ncbi.nlm.nih.gov", "europepmc.org",
    "pubmed.ncbi.nlm.nih.gov",
]


def _verify_access(article: Dict) -> Dict:
    medline = article.get("MedlineCitation", {})
    art = medline.get("Article", {})
    journal = art.get("Journal", {})
    journal_title = str(journal.get("Title", "")).lower()
    publisher = str(journal.get("JournalIssue", {}).get("Publisher", {})).lower()

    pubmed_data = article.get("PubmedData", {})
    article_ids = pubmed_data.get("ArticleIdList", [])
    id_map = {}
    for aid in article_ids:
        id_map[aid.attributes.get("IdType", "")] = str(aid)
    has_pmc = "pmc" in id_map
    doi = id_map.get("doi", "")

    is_known_oa = any(ind in publisher or ind in journal_title for ind in OA_JOURNAL_INDICATORS)
    is_gov_edu = any(d in publisher for d in OA_ACCESSIBLE_DOMAINS)

    if has_pmc or is_known_oa or is_gov_edu:
        status = "open_access"
        note = "Full text likely accessible (open-access source or PMC)."
    elif doi:
        status = "unverified"
        note = "I cannot verify full-text access. DOI available for manual check."
    else:
        status = "unverified"
        note = "I cannot verify full-text access."

    return {"status": status, "note": note, "has_pmc": has_pmc, "doi": doi}


def search_pubmed(query: str, max_results: int = 10, api_key: Optional[str] = None) -> List[Dict]:
    try:
        from Bio import Entrez
    except ImportError:
        raise ImportError("biopython is required. Install: pip install biopython")

    key = api_key or os.getenv("NCBI_API_KEY")
    Entrez.email = os.getenv("PUBMED_EMAIL", PUBMED_EMAIL)
    Entrez.tool = PUBMED_TOOL
    if key:
        Entrez.api_key = key

    handle = Entrez.esearch(db="pubmed", term=query, retmax=max_results, sort="relevance")
    record = Entrez.read(handle)
    handle.close()
    id_list = record["IdList"]

    if not id_list:
        return []

    time.sleep(0.4)
    handle = Entrez.efetch(db="pubmed", id=",".join(id_list), rettype="xml", retmode="xml")
    records = Entrez.read(handle)
    handle.close()

    results = []
    for article in records.get("PubmedArticle", []):
        medline = article["MedlineCitation"]
        art = medline["Article"]
        title = str(art.get("Title", ""))
        abstract_parts = art.get("Abstract", {}).get("AbstractText", [])
        abstract = " ".join(str(part) for part in abstract_parts) if abstract_parts else ""

        authors_list = art.get("AuthorList", [])
        author_names = []
        for a in authors_list[:5]:
            last = a.get("LastName", "")
            fore = a.get("ForeName", "")
            if last:
                author_names.append(f"{last} {fore}".strip())
        first_author = author_names[0] if author_names else "Unknown"
        year = ""
        for item in art.get("Journal", {}).get("JournalIssue", {}).get("PubDate", {}).values():
            if str(item).isdigit():
                year = str(item)
                break

        verification = _verify_access(article)
        pubmed_data = article.get("PubmedData", {})
        article_ids = pubmed_data.get("ArticleIdList", [])
        id_map = {}
        for aid in article_ids:
            id_map[aid.attributes.get("IdType", "")] = str(aid)
        doi = id_map.get("doi", "")

        results.append({
            "pmid": str(medline["PMID"]),
            "title": title,
            "authors": author_names,
            "first_author": first_author,
            "year": year,
            "abstract": abstract,
            "citation": f"{first_author} et al. ({year})" if year else first_author,
            "doi": doi,
            "source_verification": verification,
        })

    return results


def fetch_abstracts(pmids: List[str], api_key: Optional[str] = None) -> List[Dict]:
    try:
        from Bio import Entrez
    except ImportError:
        raise ImportError("biopython is required. Install: pip install biopython")

    key = api_key or os.getenv("NCBI_API_KEY")
    Entrez.email = os.getenv("PUBMED_EMAIL", PUBMED_EMAIL)
    Entrez.tool = PUBMED_TOOL
    if key:
        Entrez.api_key = key

    handle = Entrez.efetch(db="pubmed", id=",".join(pmids), rettype="xml", retmode="xml")
    records = Entrez.read(handle)
    handle.close()

    results = []
    for article in records.get("PubmedArticle", []):
        medline = article["MedlineCitation"]
        art = medline["Article"]
        pmid = str(medline["PMID"])
        abstract_parts = art.get("Abstract", {}).get("AbstractText", [])
        abstract = " ".join(str(part) for part in abstract_parts) if abstract_parts else ""

        verification = _verify_access(article)
        results.append({"pmid": pmid, "abstract": abstract, "source_verification": verification})

    return results
