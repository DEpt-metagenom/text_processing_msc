import requests
import json
import csv
import re
import time
import xml.etree.ElementTree as ET
from pathlib import Path
from collections import Counter
from bs4 import BeautifulSoup
import ollama


# Projekt beállításai
PROJECT_NAME = "MSI és vastagbélrák"
MODEL_NAME = "qwen2.5:3b"
MAX_DOCUMENTS = 50
MAX_RETRIES = 3

SEARCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
FETCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

SEARCH_TERM = (
    '"microsatellite instability"[Title/Abstract] '
    'AND (colorectal[Title/Abstract] OR colon[Title/Abstract] '
    'OR rectal[Title/Abstract]) AND hasabstract'
)

BASE_DIR = Path(__file__).parent
OUT_DIR = BASE_DIR / "out"
RAW_DIR = OUT_DIR / "raw"

OUT_DIR.mkdir(exist_ok=True)
RAW_DIR.mkdir(exist_ok=True)

CACHE_FILE = RAW_DIR / "pubmed_records.json"


def clean_text(text):
    """HTML-elemek eltávolítása és szöveg normalizálása."""
    text = BeautifulSoup(text, "html.parser").get_text(" ", strip=True)
    text = re.sub(r"\s+", " ", text)
    return text.strip()


def check_ollama():
    """Ollama kapcsolat ellenőrzése."""
    try:
        ollama.list()
        print("Az Ollama elérhető!")
        return True
    except Exception as error:
        print(f"Ollama hiba: {error}")
        return False


def load_saved_documents():
    """Korábban letöltött PubMed-adatok betöltése."""
    if not CACHE_FILE.exists():
        return []

    try:
        with open(CACHE_FILE, "r", encoding="utf-8") as file:
            documents = json.load(file)

        if not isinstance(documents, list):
            return []

        documents = [
            doc for doc in documents
            if isinstance(doc, dict)
            and doc.get("pmid")
            and doc.get("title")
            and doc.get("abstract")
        ]

        return documents

    except (json.JSONDecodeError, OSError) as error:
        print(f"A korábbi adatfájl nem olvasható: {error}")
        return []


def save_pubmed_documents(documents):
    """A letöltött PubMed-adatok mentése JSON-fájlba."""
    with open(CACHE_FILE, "w", encoding="utf-8") as file:
        json.dump(documents, file, ensure_ascii=False, indent=2)


def fetch_pubmed():
    """Absztraktok letöltése a PubMedről, tartalék adatbetöltéssel."""

    print("\nPubMed keresés indítása...")

    try:
        params = {
            "db": "pubmed",
            "term": SEARCH_TERM,
            "retmax": MAX_DOCUMENTS,
            "retmode": "xml",
            "sort": "relevance"
        }

        response = requests.get(
            SEARCH_URL,
            params=params,
            timeout=30
        )
        response.raise_for_status()

        root = ET.fromstring(response.content)

        pmids = [
            element.text
            for element in root.findall(".//Id")
            if element.text
        ]

        print(f"Talált közlemények: {len(pmids)}")

        if not pmids:
            raise ValueError("A PubMed nem adott vissza találatokat.")

        time.sleep(0.4)

        fetch_params = {
            "db": "pubmed",
            "id": ",".join(pmids),
            "retmode": "xml"
        }

        response = requests.get(
            FETCH_URL,
            params=fetch_params,
            timeout=60
        )
        response.raise_for_status()

        root = ET.fromstring(response.content)
        documents = []

        for article in root.findall(".//PubmedArticle"):
            pmid = article.findtext(".//PMID", default="")

            title_element = article.find(".//ArticleTitle")
            title = (
                "".join(title_element.itertext())
                if title_element is not None else ""
            )

            abstract_parts = []

            for element in article.findall(".//Abstract/AbstractText"):
                label = element.get("Label", "")
                content = clean_text("".join(element.itertext()))

                if content:
                    abstract_parts.append(
                        f"{label}: {content}" if label else content
                    )

            abstract = " ".join(abstract_parts)
            journal = article.findtext(".//Journal/Title", default="")

            if abstract:
                documents.append({
                    "pmid": pmid,
                    "title": clean_text(title),
                    "journal": clean_text(journal),
                    "abstract": abstract
                })

        if not documents:
            raise ValueError("A PubMed nem adott vissza absztraktokat.")

        save_pubmed_documents(documents)

        print(f"Sikeresen letöltött absztraktok: {len(documents)}")
        print(f"Nyers adatok mentve: {CACHE_FILE}")

        with open(
            OUT_DIR / "pubmed_abstracts.csv",
            "w",
            newline="",
            encoding="utf-8-sig"
        ) as file:
            writer = csv.DictWriter(
                file,
                fieldnames=["pmid", "title", "journal", "abstract"]
            )
            writer.writeheader()
            writer.writerows(documents)

        return documents

    except (requests.RequestException, ET.ParseError, ValueError) as error:
        print(f"\nA PubMed jelenleg nem érhető el: {error}")
        print("Megpróbálom betölteni a korábban mentett adatokat...")

        documents = load_saved_documents()

        if documents:
            print(
                f"Sikeresen betöltött korábbi absztraktok: "
                f"{len(documents)}"
            )
            print("A program a mentett adatokkal folytatja.")
            return documents

        print("Nem található használható korábbi adatfájl.")
        return []


def validate_result(data):
    """A modell JSON-válaszának ellenőrzése."""

    required_fields = {
        "topic",
        "cancer_type",
        "biomarkers",
        "main_finding"
    }

    if not isinstance(data, dict):
        raise ValueError("A válasz nem JSON objektum.")

    if set(data.keys()) != required_fields:
        raise ValueError("A JSON mezői nem megfelelőek.")

    for field in ["topic", "cancer_type", "main_finding"]:
        if data[field] is not None and not isinstance(data[field], str):
            raise ValueError(
                f"A(z) {field} mezőnek szövegnek vagy null-nak kell lennie."
            )

    if not isinstance(data["biomarkers"], list):
        raise ValueError("A biomarkers mezőnek listának kell lennie.")

    if not all(isinstance(item, str) for item in data["biomarkers"]):
        raise ValueError("A biomarkers lista csak szövegeket tartalmazhat.")

    return data


def analyze_abstract(document):
    """Egy absztrakt elemzése és a JSON-válasz ellenőrzése."""

    prompt = f"""
You are a scientific text analysis assistant.

Analyze the following scientific abstract.

Return ONLY one valid JSON object with exactly these four fields:
- topic: the main topic of the abstract
- cancer_type: the cancer type discussed
- biomarkers: a list of biomarkers explicitly mentioned
- main_finding: the main finding of the study

Rules:
- Use English.
- Do not invent information.
- If topic, cancer_type or main_finding is missing, use null.
- If no biomarkers are mentioned, use an empty list: []
- The biomarkers field must ALWAYS be a list, never null.
- Return JSON only, without explanations.

Title: {document['title']}

Abstract: {document['abstract']}
"""

    raw_responses = []
    last_error = None

    for attempt in range(1, MAX_RETRIES + 1):
        print(f"  Modell elemzése: {attempt}/{MAX_RETRIES}. próbálkozás")

        try:
            response = ollama.chat(
                model=MODEL_NAME,
                messages=[
                    {"role": "user", "content": prompt}
                ],
                format="json",
                options={"temperature": 0}
            )

            raw_text = response.message.content

            raw_responses.append(
                f"--- {attempt}. próbálkozás ---\n{raw_text}\n"
            )

            data = json.loads(raw_text)
            validated_data = validate_result(data)

            print("  A JSON-válasz sikeresen ellenőrizve!")
            return validated_data, raw_responses, None

        except json.JSONDecodeError as error:
            last_error = f"Hibás JSON: {error}"
            print(f"  {last_error}")

        except ValueError as error:
            last_error = str(error)
            print(f"  Hibás adatszerkezet: {last_error}")

        except Exception as error:
            last_error = f"Ollama vagy egyéb hiba: {error}"
            print(f"  {last_error}")

        raw_responses.append(
            f"--- {attempt}. próbálkozás hibája ---\n{last_error}\n"
        )

        prompt = f"""
Your previous response did not pass validation.

Validation error: {last_error}

Analyze the same scientific abstract again.

Return ONLY one valid JSON object with exactly these fields:
- topic
- cancer_type
- biomarkers
- main_finding

Rules:
- Use English.
- Do not invent information.
- topic, cancer_type and main_finding must be strings or null.
- biomarkers MUST ALWAYS be a list of strings.
- If no biomarkers are mentioned, use [].
- Never use null for biomarkers.
- Return JSON only, without explanations.

Title: {document['title']}

Abstract: {document['abstract']}
"""

        if attempt < MAX_RETRIES:
            time.sleep(1)

    return None, raw_responses, last_error


def save_raw_responses(pmid, raw_responses):
    """A modell nyers válaszainak mentése."""
    raw_file = RAW_DIR / f"response_{pmid}.txt"

    with open(raw_file, "w", encoding="utf-8") as file:
        file.write("\n".join(raw_responses))


def save_analysis(pmid, result):
    """Az ellenőrzött JSON mentése."""
    json_file = RAW_DIR / f"analysis_{pmid}.json"

    with open(json_file, "w", encoding="utf-8") as file:
        json.dump(result, file, ensure_ascii=False, indent=2)


def save_results(results):
    """Az összes elemzés mentése egy CSV-fájlba."""

    output_file = OUT_DIR / "analysis_results.csv"

    fieldnames = [
        "pmid",
        "title",
        "topic",
        "cancer_type",
        "biomarkers",
        "main_finding",
        "status"
    ]

    with open(
        output_file,
        "w",
        newline="",
        encoding="utf-8-sig"
    ) as file:
        writer = csv.DictWriter(file, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(results)

    print(f"Eredmények mentve: {output_file}")


def create_summary(results):
    """Egyszerű gyakorisági összesítés készítése."""

    topic_counts = Counter()
    cancer_counts = Counter()
    biomarker_counts = Counter()

    for result in results:
        if result["status"] != "success":
            continue

        if result["topic"]:
            topic_counts[result["topic"]] += 1

        if result["cancer_type"]:
            cancer_counts[result["cancer_type"]] += 1

        for biomarker in json.loads(result["biomarkers"]):
            biomarker_counts[biomarker] += 1

    summary_file = OUT_DIR / "summary.csv"

    with open(
        summary_file,
        "w",
        newline="",
        encoding="utf-8-sig"
    ) as file:
        writer = csv.DictWriter(
            file,
            fieldnames=["category", "value", "count"]
        )
        writer.writeheader()

        for value, count in topic_counts.most_common():
            writer.writerow({
                "category": "topic",
                "value": value,
                "count": count
            })

        for value, count in cancer_counts.most_common():
            writer.writerow({
                "category": "cancer_type",
                "value": value,
                "count": count
            })

        for value, count in biomarker_counts.most_common():
            writer.writerow({
                "category": "biomarker",
                "value": value,
                "count": count
            })

    print(f"Összesítés mentve: {summary_file}")


def main():
    print(f"Projekt: {PROJECT_NAME}")
    print("Ollama kapcsolat ellenőrzése...")

    if not check_ollama():
        return

    documents = fetch_pubmed()

    if not documents:
        print("Nincs feldolgozható absztrakt.")
        return

    print(f"\nElindul az {len(documents)} absztrakt elemzése...")

    results = []
    successful = 0
    failed = 0

    for index, document in enumerate(documents, start=1):
        print(f"\n[{index}/{len(documents)}] PMID: {document['pmid']}")
        print(f"Cím: {document['title'][:100]}")

        result, raw_responses, error = analyze_abstract(document)

        save_raw_responses(document["pmid"], raw_responses)

        if result is not None:
            save_analysis(document["pmid"], result)

            results.append({
                "pmid": document["pmid"],
                "title": document["title"],
                "topic": result["topic"],
                "cancer_type": result["cancer_type"],
                "biomarkers": json.dumps(
                    result["biomarkers"],
                    ensure_ascii=False
                ),
                "main_finding": result["main_finding"],
                "status": "success"
            })

            successful += 1

        else:
            results.append({
                "pmid": document["pmid"],
                "title": document["title"],
                "topic": None,
                "cancer_type": None,
                "biomarkers": "[]",
                "main_finding": None,
                "status": f"failed: {error}"
            })

            failed += 1
            print(f"  Az elemzés sikertelen: {error}")

        # Minden közlemény után mentjük az addigi eredményeket.
        save_results(results)

    create_summary(results)

    print("\n" + "=" * 45)
    print("FELDOLGOZÁS BEFEJEZŐDÖTT")
    print("=" * 45)
    print(f"Összes dokumentum: {len(documents)}")
    print(f"Sikeres elemzés: {successful}")
    print(f"Sikertelen elemzés: {failed}")
    print(f"Eredmények mappája: {OUT_DIR}")


if __name__ == "__main__":
    main()
