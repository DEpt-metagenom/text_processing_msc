from Bio import Entrez
import os
import json
import csv
import ollama
from bs4 import BeautifulSoup
import re

# PubMed beállítások
Entrez.email = os.getenv ("NCBI_EMAIL", "your_email@example.com")

SEARCH_TERM =(
    '("sleep deprivation" OR "sleep loss" OR "sleep restriction") '
    'AND (cognition OR memory OR attention OR "cognitive performance")'
)

MAX_RESULTS = 30
PROCESSED_DIR = os.path.join("fabian_luca", "data", "processed")
OUTPUT_DIR = os.path.join("fabian_luca", "out")
os.makedirs(OUTPUT_DIR, exist_ok=True)
os.makedirs(PROCESSED_DIR, exist_ok=True)

RAW_DIR = os.path.join("fabian_luca", "data", "raw")
os.makedirs(RAW_DIR, exist_ok=True)

def clean_text(text):
    soup = BeautifulSoup(text, "html.parser")
    text = soup.get_text(separator=" ")

    text = re.sub(r'\s+', ' ', text)

    return text.strip()

def analyze_with_llm(text):
    prompt = f"""
    Analyze this scientific abstract about sleep deprivation
    and cognitive abilities.

    Return ONLY a valid JSON object with exactly these fields:
    {{
        "main_topic": "",
        "cognitive_domain": "",
        "effect": "",
        "effect_direction": ""
    }}

    Rules:
    - Use only information supported by the abstract.
    - Do not interpret an improvement in sleep-related measures as an improvement in cognitive performance.
    - Do not invent results.
    - If information is missing, write "not specified".
    - Return JSON only, without markdown.
    - effect_direction must be exactly one of: Negative, Positive, Mixed, No effect, Not specified.
    - Distinguish cognitive performance outcomes from sleep physiology outcomes.
    - Do not classify increased fatigue, sleepiness, or sleep homeostasis as improved cognitive performance.
    - effect_direction must describe the effect of sleep deprivation itself on cognitive performance, not the effect of caffeine, naps, or other countermeasures.
    - If the abstract only reports the effect of a countermeasure and does not clearly report the independent effect of sleep deprivation, use "Not specified".
    - If the abstract describes the benefits of normal sleep, do not classify the effect as Positive. Sleep disruption or sleep loss generally has the opposite effect on the cognitive processes described.
    - If the abstract discusses methods to improve sleep or memory, do not classify these interventions as positive effects of sleep deprivation.
    - If sleep deprivation has different effects across cognitive domains, consider using "Mixed".
    - Do not classify the overall effect as Positive just because some cognitive outcomes show small or nonsignificant effects.
    - A negative effect in one or more domains and no significant effect in others should generally be classified as Negative.

    Abstract:
    {text}
    """

    required_fields = [
        "main_topic",
        "cognitive_domain",
        "effect",
        "effect_direction"
    ]

    for attempt in range(2):
        try:
            response = ollama.generate(
                model="qwen2.5:1.5b",
                prompt=prompt,
                format="json"
            )

            parsed_output = json.loads(response["response"])

            if not isinstance(parsed_output, dict):
                raise ValueError("Invalid JSON structure")

            if not all(field in parsed_output for field in required_fields):
                raise ValueError("Missing required fields")

            return parsed_output, response["response"]

        except Exception as error:
            print(f"Analysis attempt {attempt + 1} failed: {error}")

    return ({
        "main_topic": "Invalid response",
        "cognitive_domain": "Invalid response",
        "effect": "Invalid response",
        "effect_direction": "Invalid response"
    }, "Invalid response")
    
def collect_data():
    print("Searching PubMed...")

    handle = Entrez.esearch(
        db="pubmed",
        term=SEARCH_TERM,
        retmax=MAX_RESULTS,
        sort="relevance"
    )

    record = Entrez.read(handle)
    handle.close()

    pmids = record["IdList"]

    print(f"Found {len(pmids)} articles.")

    if not pmids:
        print("No articles found.")
        return

    # Download articles separately
    for pmid in pmids:
        handle = Entrez.efetch(
            db="pubmed",
            id=pmid,
            retmode="xml"
        )

        records = Entrez.read(handle)
        handle.close()

        article = records["PubmedArticle"][0]["MedlineCitation"]["Article"]

        title = str(article.get("ArticleTitle", ""))
        abstract_parts = article.get("Abstract", {}).get("AbstractText", [])
        abstract = " ".join(str(part) for part in abstract_parts)

        text = clean_text(title + " " + abstract)

        if text:
            output_file = os.path.join(PROCESSED_DIR, f"{pmid}.txt")
            with open(output_file, "w", encoding="utf-8") as file:
                file.write(text)

    # Analyze articles with the local LLM
    results = []
    raw_results = []

    for pmid in pmids:
        filename = f"{pmid}.txt"
        file_path = os.path.join(PROCESSED_DIR, filename)

        if not os.path.exists(file_path):
            continue

        with open(file_path, "r", encoding="utf-8") as file:
            article_text = file.read()

        print(f"Analyzing {filename}...")

        result, raw_output = analyze_with_llm(article_text)

        raw_results.append({
            "pmid": pmid,
            "raw_output": raw_output
        })

        results.append({
            "pmid": pmid,
            "analysis": result
        })

        print(result)
    
    # Save JSON results
    json_file = os.path.join(OUTPUT_DIR, "results.json")

    with open(json_file, "w", encoding="utf-8") as file:
        json.dump(results, file, indent=4, ensure_ascii=False)

    print(f"JSON results saved to {json_file}")
    raw_file = os.path.join(OUTPUT_DIR, "raw_results.json")

    with open(raw_file, "w", encoding="utf-8") as file:
        json.dump(raw_results, file, indent=4, ensure_ascii=False)

    print(f"Raw results saved to {raw_file}")
    csv_file = os.path.join(OUTPUT_DIR, "results.csv")

    with open(csv_file, "w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(
            file,
            fieldnames=[
                "pmid",
                "main_topic",
                "cognitive_domain",
                "effect",
                "effect_direction"
            ]
        )

        writer.writeheader()

        for item in results:
            row = {"pmid": item["pmid"]}
            row.update(item["analysis"])
            writer.writerow(row)
  
    print(f"CSV results saved to {csv_file}")
           # Aggregate results
    from collections import Counter

    effect_categories = Counter()
    cognitive_domains = Counter()

    for item in results:
        direction = item["analysis"]["effect_direction"].lower()

        if "negative" in direction or "decreased" in direction or "impaired" in direction:
            effect_categories["Negative"] += 1
        elif "positive" in direction or "improved" in direction or "increased" in direction:
            effect_categories["Positive"] += 1
        else:
            effect_categories["Mixed or Other"] += 1

        domains = item["analysis"]["cognitive_domain"].split(",")

        for domain in domains:
            cognitive_domains[domain.strip().lower()] += 1

    print("\nEffect categories:")
    print(effect_categories.most_common())

    print("\nMost frequent cognitive domains:")
    print(cognitive_domains.most_common(10))
if __name__ == "__main__":
    collect_data()