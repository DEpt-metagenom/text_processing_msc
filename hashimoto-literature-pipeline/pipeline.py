
"""
Hashimoto Literature Pipeline
================================

Automated scientific literature processing using:
- PubMed / NCBI Entrez
- Python text preprocessing
- Ollama local LLM
- Qwen 2.5:3B
- JSON validation
- CSV and Markdown reporting

Research topic:
Molecular and genetic background of Hashimoto's thyroiditis.
"""

import argparse
import csv
import json
import os
import re
import sys
import time

from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from dotenv import load_dotenv

import requests
from Bio import Entrez

load_dotenv()

# ============================================================
# 1. CONFIGURATION
# ============================================================

BASE_DIR = Path(__file__).resolve().parent

DATA_DIR = BASE_DIR / "data"
OUT_DIR = BASE_DIR / "out"

DEFAULT_MODEL = "qwen2.5:3b"

DEFAULT_OLLAMA_HOST = os.getenv(
    "OLLAMA_HOST",
    "http://127.0.0.1:11434"
)

SEARCH_QUERY = (
    '("Hashimoto Disease"[MeSH Terms] '
    'OR "Hashimoto thyroiditis"[Title/Abstract] '
    'OR "Hashimoto\'s thyroiditis"[Title/Abstract])'
)

TOPICS = [
    "genetic susceptibility and inheritance",
    "HLA-associated genes",
    "immunological mechanisms",
    "T-cell and B-cell mechanisms",
    "molecular pathogenesis",
    "autoimmune pathways",
    "environmental risk factors",
    "diagnostics and biomarkers",
    "treatment and management",
    "nutrition and dietary factors",
    "comorbidities",
    "epidemiology",
    "other"
]

EVIDENCE_LEVELS = [
    "systematic review or meta-analysis",
    "randomized controlled trial",
    "observational study",
    "case report or case series",
    "narrative review",
    "guideline or consensus statement",
    "unclear"
]

REQUIRED_KEYS = [
    "summary",
    "main_topic",
    "study_type",
    "population",
    "key_findings",
    "limitations",
    "keywords",
    "evidence_level",
    "confidence"
]


# ============================================================
# 2. TEXT PREPROCESSING
# ============================================================

def clean_text(text):
    """Remove HTML tags, special characters and extra whitespace."""

    if text is None:
        return ""

    text = str(text)

    replacements = {
        "&lt;": "<",
        "&gt;": ">",
        "&amp;": "&",
        "&quot;": '"',
        "&#39;": "'",
        "&nbsp;": " "
    }

    for old, new in replacements.items():
        text = text.replace(old, new)

    text = re.sub(r"<[^>]+>", " ", text)

    text = re.sub(
        r"[\x00-\x08\x0b\x0c\x0e-\x1f]",
        " ",
        text
    )

    text = re.sub(r"\s+", " ", text)

    return text.strip()


# ============================================================
# 3. PUBMED DATA COLLECTION
# ============================================================


def download_articles(limit, email, api_key=None):

    print("\n[1/5] PUBMED DATA COLLECTION")

    Entrez.email = email

    if api_key:
        Entrez.api_key = api_key

    # Search PubMed.
    with Entrez.esearch(
        db="pubmed",
        term=SEARCH_QUERY,
        retmax=limit,
        sort="relevance"
    ) as handle:

        search_data = Entrez.read(handle)

    ids = search_data.get("IdList", [])

    if not ids:
        raise RuntimeError(
            "No PubMed records were found."
        )

    print(f"Records found: {len(ids)}")

    articles = []

    # Download records in batches.
    for start in range(0, len(ids), 100):

        batch = ids[start:start + 100]

        with Entrez.efetch(
            db="pubmed",
            id=",".join(batch),
            retmode="xml"
        ) as handle:

            records = Entrez.read(handle)

        # Biopython returns a dictionary-like XML structure.
        # Extract the PubmedArticle list explicitly.
        if isinstance(records, dict):
            record_list = records.get("PubmedArticle", [])
        else:
            record_list = records

        if not record_list:
            print("Warning: No PubmedArticle records in response.")
            continue

        for record in record_list:

            citation = record["MedlineCitation"]
            article = citation["Article"]

            pmid = str(citation["PMID"])

            title = clean_text(
                article.get("ArticleTitle", "")
            )

            journal = clean_text(
                article.get("Journal", {}).get("Title", "")
            )

            pub_date = (
                article.get("Journal", {})
                .get("JournalIssue", {})
                .get("PubDate", {})
            )

            year = clean_text(
                pub_date.get("Year")
                or pub_date.get("MedlineDate")
                or "unknown"
            )

            # Extract abstract sections.
            abstract_sections = (
                article.get("Abstract", {})
                .get("AbstractText", [])
            )

            abstract_parts = []

            for section in abstract_sections:

                label = ""

                try:
                    label = (
                        section.attributes.get("Label")
                        or section.attributes.get("NlmCategory")
                        or ""
                    )
                except (AttributeError, TypeError):
                    pass

                content = clean_text(section)

                if content:
                    if label:
                        abstract_parts.append(
                            f"{label}: {content}"
                        )
                    else:
                        abstract_parts.append(content)

            abstract = " ".join(abstract_parts)

            # Extract authors.
            authors = []

            for author in article.get("AuthorList", []):

                last = clean_text(
                    author.get("LastName", "")
                )

                initials = clean_text(
                    author.get("Initials", "")
                )

                if last:
                    authors.append(
                        f"{last} {initials}".strip()
                    )

                elif author.get("CollectiveName"):
                    authors.append(
                        clean_text(author["CollectiveName"])
                    )

            # Extract DOI.
            doi = ""

            for item in article.get("ELocationID", []):

                try:
                    if item.attributes.get("EIdType") == "doi":
                        doi = clean_text(item)
                        break
                except (AttributeError, TypeError):
                    continue

            articles.append({
                "pmid": pmid,
                "title": title,
                "authors": "; ".join(authors[:8]),
                "year": year,
                "journal": journal,
                "doi": doi,
                "abstract": abstract
            })

        time.sleep(0.35 if not api_key else 0.12)

    # Remove duplicate records using PMID.
    unique_articles = {
        article["pmid"]: article
        for article in articles
    }

    result = list(unique_articles.values())

    print(f"Downloaded unique records: {len(result)}")

    return result



# ============================================================
# 4. OLLAMA CONNECTION
# ============================================================

def check_ollama(host, model):

    print("\n[2/5] OLLAMA CONNECTION")

    try:

        response = requests.get(
            f"{host}/api/tags",
            timeout=15
        )

        response.raise_for_status()

        installed_models = [
            item["name"]
            for item in response.json().get("models", [])
        ]

        model_available = any(
            name == model or name.startswith(model + ":")
            for name in installed_models
        )

        if not model_available:

            raise RuntimeError(
                f"Model not found: {model}. "
                f"Run: ollama pull {model}"
            )

        print(f"Ollama server: {host}")
        print(f"Selected model: {model}")

    except requests.RequestException as error:

        raise RuntimeError(
            f"Could not connect to Ollama at {host}. "
            "Check whether the Ollama server is running."
        ) from error


# ============================================================
# 5. PROMPT GENERATION
# ============================================================

def create_prompt(article):

    return f"""
You are a scientific literature analysis assistant.

Analyze the following scientific publication about
Hashimoto's thyroiditis.

RESEARCH FOCUS:
- Genetic susceptibility
- HLA-associated genes
- Immune system dysfunction
- T-cell and B-cell mechanisms
- Molecular pathogenesis
- Autoimmune pathways
- Environmental risk factors

INSTRUCTIONS:

1. Use only information explicitly supported by the abstract.
2. Do not invent scientific findings.
3. Do not provide medical advice.
4. If information is unavailable, write "not reported".
5. Write all values in English.
6. Return only valid JSON.
7. Distinguish reported findings from interpretations.

Return exactly this JSON structure:

{{
    "summary": "A concise scientific summary",
    "main_topic": "One permitted research category",
    "study_type": "Type of study",
    "population": "Study population",
    "key_findings": ["Finding 1", "Finding 2"],
    "limitations": ["Limitation 1"],
    "keywords": ["keyword 1", "keyword 2"],
    "evidence_level": "Evidence category",
    "confidence": "low, medium or high"
}}

PERMITTED RESEARCH CATEGORIES:

{", ".join(TOPICS)}

PERMITTED EVIDENCE CATEGORIES:

{", ".join(EVIDENCE_LEVELS)}

PUBLICATION INFORMATION:

PMID: {article['pmid']}
Title: {article['title']}
Year: {article['year']}
Journal: {article['journal']}

ABSTRACT:

{article['abstract']}
""".strip()


# ============================================================
# 6. JSON VALIDATION
# ============================================================

def validate_json(raw):

    result = json.loads(raw)

    if not isinstance(result, dict):
        raise ValueError(
            "The model response is not a JSON object."
        )

    for key in REQUIRED_KEYS:

        if key not in result:
            raise ValueError(
                f"Missing JSON field: {key}"
            )

    string_fields = [
        "summary",
        "main_topic",
        "study_type",
        "population",
        "evidence_level",
        "confidence"
    ]

    for key in string_fields:

        if not isinstance(result[key], str):
            raise ValueError(
                f"Invalid data type for: {key}"
            )

        result[key] = clean_text(result[key])

    list_fields = [
        "key_findings",
        "limitations",
        "keywords"
    ]

    for key in list_fields:

        if not isinstance(result[key], list):
            raise ValueError(
                f"Field {key} must be a list."
            )

        if not all(
            isinstance(value, str)
            for value in result[key]
        ):
            raise ValueError(
                f"All elements in {key} must be strings."
            )

        result[key] = [
            clean_text(value)
            for value in result[key]
            if clean_text(value)
        ]

    if result["main_topic"] not in TOPICS:
        result["main_topic"] = "other"

    if result["evidence_level"] not in EVIDENCE_LEVELS:
        result["evidence_level"] = "unclear"

    if result["confidence"] not in [
        "low", "medium", "high"
    ]:
        result["confidence"] = "low"

    return result


# ============================================================
# 7. LOCAL LLM ANALYSIS
# ============================================================

def analyze_article(
    article,
    host,
    model,
    retries,
    timeout
):

    prompt = create_prompt(article)

    last_error = "Unknown processing error"
    raw_response = ""

    for attempt in range(retries + 1):

        try:

            response = requests.post(
                f"{host}/api/generate",
                json={
                    "model": model,
                    "prompt": prompt,
                    "stream": False,
                    "format": "json",
                    "options": {
                        "temperature": 0.1
                    }
                },
                timeout=timeout
            )

            response.raise_for_status()

            payload = response.json()

            raw_response = payload.get(
                "response", ""
            )

            result = validate_json(raw_response)

            return result, raw_response, None

        except (
            requests.RequestException,
            json.JSONDecodeError,
            ValueError,
            TypeError,
            KeyError
        ) as error:

            last_error = str(error)

            print(f"Processing error: {last_error}")

            if attempt < retries:

                print(
                    f"Retrying: {attempt + 1}/{retries}"
                )

                time.sleep(2)

    return None, raw_response, last_error


# ============================================================
# 8. BATCH PROCESSING
# ============================================================

def process_articles(
    articles,
    host,
    model,
    retries,
    timeout
):

    print("\n[3/5] LOCAL LLM PROCESSING")

    results = []
    raw_responses = []

    for index, article in enumerate(
        articles,
        start=1
    ):

        print(
            f"\n[{index}/{len(articles)}] "
            f"PMID: {article['pmid']}"
        )

        if not article["abstract"]:

            print("Abstract not available.")

            analysis = {
                "summary": "Abstract not available.",
                "main_topic": "other",
                "study_type": "not reported",
                "population": "not reported",
                "key_findings": [],
                "limitations": [
                    "No abstract was available in PubMed."
                ],
                "keywords": [
                    "Hashimoto's thyroiditis"
                ],
                "evidence_level": "unclear",
                "confidence": "low"
            }

            status = "no_abstract"
            raw = ""
            error = None

        else:

            analysis, raw, error = analyze_article(
                article,
                host,
                model,
                retries,
                timeout
            )

            if analysis is None:

                status = "validation_error"

                analysis = {
                    "summary": "The model response could not be processed.",
                    "main_topic": "other",
                    "study_type": "not reported",
                    "population": "not reported",
                    "key_findings": [],
                    "limitations": [
                        "JSON validation failed."
                    ],
                    "keywords": [
                        "Hashimoto's thyroiditis"
                    ],
                    "evidence_level": "unclear",
                    "confidence": "low"
                }

            else:

                status = "ok"

        results.append({
            **article,
            **analysis,
            "analysis_status": status
        })

        raw_responses.append({
            "pmid": article["pmid"],
            "raw_response": raw,
            "error": error
        })

    return results, raw_responses


# ============================================================
# 9. OUTPUT SAVING
# ============================================================

def save_json(path, data):

    with path.open(
        "w",
        encoding="utf-8"
    ) as file:

        json.dump(
            data,
            file,
            ensure_ascii=False,
            indent=2
        )


def save_results(
    articles,
    results,
    raw_responses,
    model
):

    print("\n[4/5] SAVING RESULTS")

    DATA_DIR.mkdir(
        parents=True,
        exist_ok=True
    )

    OUT_DIR.mkdir(
        parents=True,
        exist_ok=True
    )

    save_json(
        DATA_DIR / "pubmed_records.json",
        articles
    )

    save_json(
        OUT_DIR / "results.json",
        results
    )

    save_json(
        OUT_DIR / "raw_responses.json",
        raw_responses
    )

    fields = [
        "pmid",
        "title",
        "authors",
        "year",
        "journal",
        "doi",
        "summary",
        "main_topic",
        "study_type",
        "population",
        "key_findings",
        "limitations",
        "keywords",
        "evidence_level",
        "confidence",
        "analysis_status"
    ]

    with (
        OUT_DIR / "results.csv"
    ).open(
        "w",
        newline="",
        encoding="utf-8-sig"
    ) as file:

        writer = csv.DictWriter(
            file,
            fieldnames=fields,
            extrasaction="ignore"
        )

        writer.writeheader()

        for row in results:

            row = row.copy()

            for key in [
                "key_findings",
                "limitations",
                "keywords"
            ]:

                row[key] = " | ".join(
                    row.get(key, [])
                )

            writer.writerow(row)

    generate_report(
        results,
        model
    )


# ============================================================
# 10. AUTOMATED LITERATURE REPORT
# ============================================================

def generate_report(results, model):

    topics = Counter(
        row["main_topic"]
        for row in results
    )

    evidence = Counter(
        row["evidence_level"]
        for row in results
    )

    keywords = Counter(
        keyword
        for row in results
        for keyword in row["keywords"]
    )

    years = Counter(
        row["year"]
        for row in results
    )

    successful = sum(
        row["analysis_status"] == "ok"
        for row in results
    )

    no_abstract = sum(
        row["analysis_status"] == "no_abstract"
        for row in results
    )

    failed = sum(
        row["analysis_status"] == "validation_error"
        for row in results
    )

    lines = [
        "# Hashimoto's Thyroiditis: Literature Analysis",
        "",
        f"Generated: {datetime.now(timezone.utc).isoformat()}",
        f"Model: {model}",
        f"Processed records: {len(results)}",
        f"Successful analyses: {successful}",
        f"Records without abstracts: {no_abstract}",
        f"Failed analyses: {failed}",
        "",
        "## Research Topic Distribution",
        "",
        "| Topic | Count |",
        "|---|---:|"
    ]

    for topic, count in topics.most_common():

        lines.append(
            f"| {topic} | {count} |"
        )

    lines += [
        "",
        "## Evidence Level Distribution",
        "",
        "| Evidence level | Count |",
        "|---|---:|"
    ]

    for level, count in evidence.most_common():

        lines.append(
            f"| {level} | {count} |"
        )

    lines += [
        "",
        "## Publication Years",
        "",
        "| Year | Count |",
        "|---|---:|"
    ]

    for year, count in sorted(
        years.items(),
        reverse=True
    ):

        lines.append(
            f"| {year} | {count} |"
        )

    lines += [
        "",
        "## Most Frequent Keywords",
        ""
    ]

    for keyword, count in keywords.most_common(20):

        lines.append(
            f"- {keyword}: {count}"
        )

    lines += [
        "",
        "## Individual Publication Analyses",
        ""
    ]

    for row in results:

        lines += [
            f"### {row['title']}",
            "",
            f"- PMID: {row['pmid']}",
            f"- Authors: {row['authors'] or 'not reported'}",
            f"- Year: {row['year']}",
            f"- Journal: {row['journal']}",
            f"- DOI: {row['doi'] or 'not reported'}",
            f"- Main topic: {row['main_topic']}",
            f"- Study type: {row['study_type']}",
            f"- Evidence level: {row['evidence_level']}",
            f"- Processing status: {row['analysis_status']}",
            "",
            row["summary"],
            "",
            "**Key findings:**"
        ]

        for finding in row["key_findings"]:

            lines.append(f"- {finding}")

        lines.append("")

        lines.append("**Limitations:**")

        for limitation in row["limitations"]:

            lines.append(f"- {limitation}")

        lines.append("")

    lines += [
        "---",
        "",
        "## Methodological Note",
        "",
        "This report was generated using PubMed records "
        "and available abstracts processed by a local "
        "large language model. It does not represent "
        "a full-text systematic review. Model-generated "
        "information should be checked against the "
        "original publications. Evidence classifications "
        "are automated and require human verification.",
        ""
    ]

    report_path = OUT_DIR / "report.md"

    report_path.write_text(
        "\n".join(lines),
        encoding="utf-8"
    )


# ============================================================
# 11. MAIN ENTRY POINT
# ============================================================

def main():

    parser = argparse.ArgumentParser(
        description=(
            "Automated Hashimoto's thyroiditis "
            "literature analysis pipeline."
        )
    )

    parser.add_argument(
        "--limit",
        type=int,
        default=50,
        help="Number of PubMed records (20-100)."
    )

    parser.add_argument(
        "--email",
        default=os.getenv("ENTREZ_EMAIL"),
        help="NCBI contact email address."
    )

    parser.add_argument(
        "--api-key",
        default=os.getenv("NCBI_API_KEY"),
        help="Optional NCBI API key."
    )

    parser.add_argument(
        "--model",
        default=DEFAULT_MODEL,
        help="Ollama model name."
    )

    parser.add_argument(
        "--ollama-host",
        default=DEFAULT_OLLAMA_HOST,
        help="Ollama API URL."
    )

    parser.add_argument(
        "--retries",
        type=int,
        default=2,
        help="Number of retry attempts."
    )

    parser.add_argument(
        "--timeout",
        type=int,
        default=240,
        help="Request timeout in seconds."
    )

    args = parser.parse_args()

    if not 20 <= args.limit <= 100:
        parser.error(
            "The record limit must be between 20 and 100."
        )

    if args.retries < 0:
        parser.error(
            "Retries cannot be negative."
        )

    if args.timeout <= 0:
        parser.error(
            "Timeout must be a positive number."
        )

    if not args.email or "@" not in args.email:
        parser.error(
            "Provide a valid NCBI email address using "
            "--email or ENTREZ_EMAIL."
        )

    host = args.ollama_host.rstrip("/")

    print("=" * 60)
    print("HASHIMOTO LITERATURE PIPELINE")
    print("=" * 60)

    print(f"Record limit: {args.limit}")
    print(f"Model: {args.model}")
    print(f"Ollama host: {host}")

    try:

        articles = download_articles(
            args.limit,
            args.email,
            args.api_key
        )

        print("\nTEXT PREPROCESSING")

        articles = [
            article
            for article in articles
            if article["title"]
        ]

        if not articles:
            raise RuntimeError(
                "No processable records remain."
            )

        print(
            f"Prepared records: {len(articles)}"
        )

        check_ollama(
            host,
            args.model
        )

        results, raw_responses = process_articles(
            articles,
            host,
            args.model,
            args.retries,
            args.timeout
        )

        save_results(
            articles,
            results,
            raw_responses,
            args.model
        )

        print("\n[5/5] PIPELINE COMPLETED")

        print(
            f"Processed records: {len(results)}"
        )

        print(
            f"Output directory: {OUT_DIR}"
        )

        return 0

    except Exception as error:

        print(
            f"\nERROR: {error}",
            file=sys.stderr
        )

        return 1


if __name__ == "__main__":
    sys.exit(main())
