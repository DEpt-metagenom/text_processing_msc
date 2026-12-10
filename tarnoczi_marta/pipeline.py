
import os
import re
import json
import csv
import unicodedata
import ollama
from collections import Counter
from pathlib import Path
from Bio import Entrez
from bs4 import BeautifulSoup


# Beállítások
BASE_DIR = Path(__file__).resolve().parent
OUT_DIR = BASE_DIR / "out"

Entrez.email = os.environ["NCBI_EMAIL"]

QUERY = (
    '(gut microbiome OR gut microbiota OR gut-brain axis) '
    'AND (mental health OR depression OR anxiety) '
    'AND hasabstract AND english[Language]'
)

MAX_DOCS = 30
MODEL = "qwen2.5:3b"
MAX_RETRIES = 3
PERFORMANCE = []

# Szövegtisztítás
def clean_text(text):
    text = BeautifulSoup(str(text), "html.parser").get_text(" ")
    text = unicodedata.normalize("NFC", text)
    text = re.sub(r"\s+", " ", text)
    return text.strip()


# PubMed-adatgyűjtés
def collect_documents():
    print("Keresés a PubMed adatbázisban...")

    with Entrez.esearch(
        db="pubmed",
        term=QUERY,
        retmax=MAX_DOCS,
        sort="relevance"
    ) as handle:
        results = Entrez.read(handle)

    ids = results["IdList"]

    print(f"Talált publikációk: {len(ids)}")

    if not ids:
        raise RuntimeError("Nem található megfelelő publikáció.")

    with Entrez.efetch(
        db="pubmed",
        id=",".join(ids),
        retmode="xml"
    ) as handle:
        records = Entrez.read(handle)

    documents = []

    for record in records["PubmedArticle"]:
        citation = record["MedlineCitation"]
        article = citation["Article"]

        pmid = str(citation["PMID"])
        title = clean_text(article["ArticleTitle"])

        abstract_parts = article.get(
            "Abstract", {}
        ).get("AbstractText", [])

        abstract = clean_text(
            " ".join(str(part) for part in abstract_parts)
        )

        if abstract:
            documents.append({
                "doc_id": pmid,
                "title": title,
                "abstract": abstract
            })

    return documents


# Dokumentumok mentése
def save_documents(documents):
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    output_file = OUT_DIR / "documents.json"

    with open(output_file, "w", encoding="utf-8") as file:
        json.dump(
            documents,
            file,
            ensure_ascii=False,
            indent=4
        )

    print(f"Mentett dokumentumok: {len(documents)}")
    print(f"Kimenet: {output_file.name}")



# Prompt elkészítése
def build_prompt(document):
    return f"""
You are a biomedical text analysis assistant.

Analyze the following scientific abstract about
the gut microbiome and mental health.

Extract information only from the provided text.
Do not invent information.
Do not use external knowledge.
Do not interpret associations as causal relationships.

Return only a valid JSON object with these fields:

{{
    "mental_health_conditions": [],
    "microorganisms": [],
    "biological_mechanisms": [],
    "study_type": "",
    "main_finding": "",
    "evidence_direction": ""
}}

Rules:
- Use English.
- Include only explicitly mentioned information.
- Use empty lists if no relevant entities are mentioned.

Mental health conditions:
- Include psychiatric and neurodevelopmental disorders.
- Exclude neurological disorders such as Parkinson's
  disease, migraine and epilepsy.

Microorganisms:
- Include only explicitly named microbial taxa.
- Do not include general terms such as microbiome,
  microbiota, probiotics or bacteria.
- Do not include metabolites, hormones or molecules.

Biological mechanisms:
- Extract biological processes and pathways that
  connect the gut microbiota and the nervous system.
- Use the exact terminology from the abstract.
- Every extracted mechanism must be explicitly
  supported by the abstract.
- Do not infer or add mechanisms from prior knowledge.
- Return an empty list if no mechanism is described.

Study type:
- Identify the study type from the abstract.
- Use "Review" when the article explicitly reviews
  or summarizes existing research.
- Use "Unknown" if the study type cannot be identified.

Main finding:
- Summarize the main finding specifically about
  the relationship between gut microbiota and
  mental health.
- Keep the main finding concise.
- Preserve the uncertainty of the original text.
- Do not present hypotheses as established facts.

Evidence direction:
- Use exactly one of the following categories:
  Association, Causal evidence, No association, Unclear.
- Do not claim causal evidence unless explicitly supported.

Title:
{document["title"]}

Abstract:
{document["abstract"]}
"""


# JSON-válasz ellenőrzése
def validate_response(response):
    data = json.loads(response)

    if not isinstance(data, dict):
        raise ValueError("A válasz nem JSON objektum.")

    list_fields = [
        "mental_health_conditions",
        "microorganisms",
        "biological_mechanisms"
    ]

    string_fields = [
        "study_type",
        "main_finding",
        "evidence_direction"
    ]

    for field in list_fields:
        if field not in data:
            raise ValueError(f"Hiányzó mező: {field}")

        if not isinstance(data[field], list):
            raise ValueError(f"Nem lista: {field}")

        if not all(isinstance(item, str) for item in data[field]):
            raise ValueError(f"Hibás listaelemek: {field}")

    for field in string_fields:
        if field not in data:
            raise ValueError(f"Hiányzó mező: {field}")

        if not isinstance(data[field], str):
            raise ValueError(f"Nem szöveg: {field}")

    allowed_directions = [
        "Association",
        "Causal evidence",
        "No association",
        "Unclear"
    ]

    if data["evidence_direction"] not in allowed_directions:
        raise ValueError("Érvénytelen evidence_direction.")

    return data

# Dokumentum feldolgozása nyelvi modellel
def analyze_document(document):
    prompt = build_prompt(document)

    raw_dir = OUT_DIR / "raw_responses"
    raw_dir.mkdir(parents=True, exist_ok=True)

    for attempt in range(1, MAX_RETRIES + 1):
        print(
            f"PMID: {document['doc_id']} "
            f"- próbálkozás: {attempt}"
        )

        try:
            response = ollama.generate(
                model=MODEL,
                prompt=prompt,
                format="json",
                options={"temperature": 0}
            )

            raw_response = response["response"]

            raw_file = raw_dir / (
                f"{document['doc_id']}_attempt_{attempt}.txt"
            )

            raw_file.write_text(
                raw_response,
                encoding="utf-8"
            )



            total_seconds = (response.get("total_duration") or 0) / 1e9
            eval_seconds = (response.get("eval_duration") or 0) / 1e9
            output_tokens = response.get("eval_count") or 0

            PERFORMANCE.append({
                "doc_id": document["doc_id"],
                "model": MODEL,
                "chars": len(document["abstract"]),
                "prompt_tokens": response.get("prompt_eval_count") or 0,                
                "output_tokens": output_tokens,
                "seconds": round(total_seconds, 3),
                "tokens_per_sec": round(
                    output_tokens / eval_seconds, 2
                ) if eval_seconds > 0 else 0,
                "ok_json": False            
            })
            result = validate_response(raw_response)
            result["doc_id"] = document["doc_id"]
            PERFORMANCE[-1]["ok_json"] = True
            print("Sikeres feldolgozás.")
            return result

        except Exception as error:
            print(f"Hiba: {error}")
            if "503" in str(error) or "shutting down" in str(error).lower():
                print("Az Ollama szerver nem elérhető.")
                print("A feldolgozás később folytatható.")
                save_performance()
                raise SystemExit(1)

            prompt = build_prompt(document) + (
                f"\nPrevious attempt failed: {error}. "
                "Return valid JSON with all required fields "
                "and correct data types."
            )

    print("Sikertelen feldolgozás.")
    return None


# Eredmények összesítése
def aggregate_results(results):
    fields = [
        "mental_health_conditions",
        "microorganisms",
        "biological_mechanisms",
        "study_type",
        "evidence_direction"
    ]

    output_file = OUT_DIR / "summary.csv"

    with open(
        output_file,
        "w",
        encoding="utf-8",
        newline=""
    ) as file:
        writer = csv.writer(file)
        writer.writerow(["category", "term", "count"])

        for field in fields:
            counter = Counter()

            for result in results:
                values = result[field]

                if isinstance(values, str):
                    values = [values]

                normalized = {
                    value.strip().lower()
                    for value in values
                    if value.strip()
                }

                counter.update(normalized)

            for term, count in counter.most_common():
                writer.writerow([field, term, count])

    print(f"Összesítés elkészült: {output_file.name}")

# Teljesítményadatok mentése
def save_performance():
    output_file = OUT_DIR / "performance.csv"

    fieldnames = [
        "doc_id",
        "model",
        "chars",
        "prompt_tokens",
        "output_tokens",
        "seconds",
        "tokens_per_sec",
        "ok_json"
    ]

    with open(
        output_file,
        "w",
        encoding="utf-8",
        newline=""
    ) as file:
        writer = csv.DictWriter(
            file,
            fieldnames=fieldnames
        )

        writer.writeheader()
        writer.writerows(PERFORMANCE)

    print(f"Teljesítménymérés mentve: {output_file.name}")

# A pipeline indítása
def main():
    performance_file = OUT_DIR / "performance.csv"

    if performance_file.exists():
        with open(performance_file, "r", encoding="utf-8") as file:
            PERFORMANCE.extend(csv.DictReader(file))

    documents_file = OUT_DIR / "documents.json"

    if documents_file.exists():
        with open(documents_file, "r", encoding="utf-8") as file:
            documents = json.load(file)
        print(f"Korábban letöltött dokumentumok: {len(documents)}")
    else:
        documents = collect_documents()
        save_documents(documents)

    results_file = OUT_DIR / "results.json"

    if results_file.exists():
        with open(results_file, "r", encoding="utf-8") as file:
            results = json.load(file)
    else:
        results = []

    processed_ids = {result["doc_id"] for result in results}

    for document in documents:
        if document["doc_id"] in processed_ids:
            print(f"Már feldolgozva: {document['doc_id']}")
            continue

        result = analyze_document(document)

        if result is not None:
            results.append(result)

            with open(results_file, "w", encoding="utf-8") as file:
                json.dump(results, file, ensure_ascii=False, indent=4)

            print(f"Mentett elemzések: {len(results)}/{len(documents)}")

        save_performance()

    print(f"Sikeres elemzések: {len(results)}/{len(documents)}")
    print(f"Kimenet: {results_file.name}")

    aggregate_results(results)
    save_performance()


if __name__ == "__main__":
    main()