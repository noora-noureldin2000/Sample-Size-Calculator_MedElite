import os
import time
import logging
from typing import Dict, Optional, List
from urllib.parse import quote

logger = logging.getLogger(__name__)

# NCBI rate-limiting: 3/sec without key, 10/sec with key
NCBI_DELAY = 0.34


def _get_api_key():
    return os.getenv("NCBI_API_KEY")


def fetch_full_text(article: Dict) -> Dict:
    has_pmc = article.get("source_verification", {}).get("has_pmc", False)
    pmc_id = None
    if has_pmc:
        pmid = article.get("pmid", "")
        pmc_id = _resolve_pmc_id(pmid)

    if pmc_id:
        text = _fetch_ncbi_pmc(pmc_id)
        if text:
            return dict(article, full_text=text, fetch_method="ncbi_pmc_api")
        text = _fetch_europe_pmc(article.get("pmid", ""))
        if text:
            return dict(article, full_text=text, fetch_method="europe_pmc_api")
        text = _fetch_pmc_html(pmc_id)
        if text:
            return dict(article, full_text=text, fetch_method="pmc_html")

    text = _fetch_europe_pmid(article.get("pmid", ""))
    if text:
        return dict(article, full_text=text, fetch_method="europe_pmc_api")

    text = _fetch_pubmed_html(article.get("pmid", ""))
    if text:
        return dict(article, full_text=text, fetch_method="pubmed_html")

    return dict(article, full_text="", fetch_method="none")


def _resolve_pmc_id(pmid: str) -> Optional[str]:
    try:
        from Bio import Entrez
    except ImportError:
        return None
    Entrez.email = os.getenv("PUBMED_EMAIL", "research@example.com")
    key = _get_api_key()
    if key:
        Entrez.api_key = key
    try:
        handle = Entrez.esummary(db="pubmed", id=pmid)
        record = Entrez.read(handle)
        handle.close()
        time.sleep(NCBI_DELAY)
        pmc = record[0].get("PMCId", "")
        return f"PMC{pmc}" if pmc else None
    except Exception:
        return None


def _fetch_ncbi_pmc(pmc_id: str) -> str:
    try:
        import requests
    except ImportError:
        return ""
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
    params = {"db": "pmc", "id": pmc_id, "rettype": "xml", "retmode": "xml"}
    key = _get_api_key()
    if key:
        params["api_key"] = key
    try:
        resp = requests.get(url, params=params, timeout=30)
        resp.raise_for_status()
        return _parse_nxml_to_text(resp.text)
    except Exception as e:
        logger.warning("NCBI PMC fetch failed for %s: %s", pmc_id, e)
        return ""


def _fetch_europe_pmc(pmid: str) -> str:
    try:
        import requests
    except ImportError:
        return ""
    try:
        resp = requests.get(
            f"https://www.ebi.ac.uk/europepmc/api/search?query=(pmid:{pmid})&format=json",
            timeout=15,
        )
        resp.raise_for_status()
        data = resp.json()
        result = data.get("resultList", {}).get("result", [])
        if result:
            sections = []
            for r in result:
                ft = r.get("fullText", r.get("abstractText", ""))
                if ft:
                    sections.append(ft)
            return "\n\n".join(sections) if sections else ""
        return ""
    except Exception as e:
        logger.warning("Europe PMC fetch failed for %s: %s", pmid, e)
        return ""


def _fetch_europe_pmid(pmid: str) -> str:
    try:
        import requests
    except ImportError:
        return ""
    try:
        resp = requests.get(
            f"https://www.ebi.ac.uk/europepmc/api/search?query=(pmid:{pmid})&resulttype=core&format=json",
            timeout=15,
        )
        resp.raise_for_status()
        data = resp.json()
        result = data.get("resultList", {}).get("result", [])
        if result:
            full_text = result[0].get("fullText", "")
            if full_text:
                return full_text
            abstract = result[0].get("abstractText", "")
            methods = result[0].get("methods", "")
            sections = []
            if abstract:
                sections.append(f"Abstract: {abstract}")
            if methods:
                sections.append(f"Methods: {methods}")
            return "\n\n".join(sections) if sections else ""
        return ""
    except Exception as e:
        logger.warning("Europe PMC (PMID) fetch failed for %s: %s", pmid, e)
        return ""


def _fetch_pmc_html(pmc_id: str) -> str:
    try:
        import requests
        from bs4 import BeautifulSoup
    except ImportError:
        return ""
    url = f"https://www.ncbi.nlm.nih.gov/pmc/articles/{pmc_id}/"
    try:
        resp = requests.get(url, headers={"User-Agent": "Mozilla/5.0"}, timeout=20)
        resp.raise_for_status()
        soup = BeautifulSoup(resp.text, "html.parser")
        for tag in soup(["script", "style", "nav", "footer", "header"]):
            tag.decompose()
        main = soup.find("div", class_="c-article-body") or soup.find("div", id="mc") or soup.find("article")
        if main:
            text = main.get_text(separator="\n", strip=True)
        else:
            text = soup.get_text(separator="\n", strip=True)
        return _clean_text(text)
    except Exception as e:
        logger.warning("PMC HTML fetch failed for %s: %s", pmc_id, e)
        return ""


def _fetch_pubmed_html(pmid: str) -> str:
    try:
        import requests
        from bs4 import BeautifulSoup
    except ImportError:
        return ""
    url = f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/"
    try:
        resp = requests.get(url, headers={"User-Agent": "Mozilla/5.0"}, timeout=20)
        resp.raise_for_status()
        soup = BeautifulSoup(resp.text, "html.parser")
        for tag in soup(["script", "style", "nav", "footer", "header"]):
            tag.decompose()
        main = soup.find("div", class_="abstract-content") or soup.find("main") or soup.find("article")
        text = main.get_text(separator="\n", strip=True) if main else ""
        return _clean_text(text)
    except Exception as e:
        logger.warning("PubMed HTML fetch failed for %s: %s", pmid, e)
        return ""


def _parse_nxml_to_text(nxml: str) -> str:
    try:
        from bs4 import BeautifulSoup
    except ImportError:
        return ""
    soup = BeautifulSoup(nxml, "xml")
    sections = []

    title = soup.find("article-title")
    if title:
        sections.append(f"# {title.get_text(strip=True)}")

    abstract = soup.find("abstract")
    if abstract:
        abstract_texts = []
        for p in abstract.find_all("p"):
            t = p.get_text(strip=True)
            if t:
                abstract_texts.append(t)
        sections.append("## Abstract\n" + "\n".join(abstract_texts))

    for sec in soup.find_all("sec"):
        sec_title = sec.find("title")
        sec_title_text = sec_title.get_text(strip=True) if sec_title else "Section"
        paragraphs = []
        for p in sec.find_all("p"):
            t = p.get_text(strip=True)
            if t:
                paragraphs.append(t)
        tables = []
        for table in sec.find_all("table"):
            rows = []
            for tr in table.find_all("tr"):
                cells = [td.get_text(strip=True) for td in tr.find_all(["th", "td"])]
                if cells:
                    rows.append(" | ".join(cells))
            if rows:
                tables.append("Table:\n" + "\n".join(rows))
        sec_text = "\n".join(paragraphs)
        if tables:
            sec_text += "\n" + "\n".join(tables)
        if sec_text.strip():
            sections.append(f"## {sec_title_text}\n{sec_text}")

    result = "\n\n".join(sections)
    return _clean_text(result)


def _clean_text(text: str) -> str:
    import unicodedata
    text = unicodedata.normalize("NFKD", text)
    text = text.replace("\u201c", '"').replace("\u201d", '"')
    text = text.replace("\u2018", "'").replace("\u2019", "'")
    text = text.replace("\u2013", "-").replace("\u2014", "--")
    text = text.replace("\u00a0", " ")
    lines = []
    for line in text.split("\n"):
        line = " ".join(line.split())
        if line.strip():
            lines.append(line.strip())
        else:
            lines.append("")
    return "\n".join(lines)
