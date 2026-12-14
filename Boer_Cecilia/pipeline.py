import argparse
import csv
import html
import json
import os
import re
import statistics
import time
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path
from bs4 import BeautifulSoup
import ollama
import requests

DEFAULT_MODEL = os.getenv("OLLAMA_MODEL", "llama3.2:latest")
DATA_DIR = Path("data")
OUT_DIR = Path("out")
RAW_LLM_DIR = OUT_DIR / "raw_responses"
MAX_RETRIES = 3

ALLOWED_STUDY_TYPES = {
    "clinical_trial",
    "observational_cohort",
    "case_report",
    "review_meta_analysis",
    "other",
}
ALLOWED_COVID_IMPACTS = {
    "increased_risk",
    "no_significant_association",
    "protective_or_neutral",
    "unclear",
}

PUBMED_SEARCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
PUBMED_FETCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
SEARCH_QUERY = '("COVID-19"[Title/Abstract]) AND ("myocarditis"[Title/Abstract] OR "arrhythmia"[Title/Abstract] OR "heart failure"[Title/Abstract] OR "cardiovascular"[Title/Abstract]) AND hasabstract'


def fetch_pubmed_data(limit: int = 25, force_download: bool = False) -> Path:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    xml_path = DATA_DIR / "pubmed_covid_cardio.xml"
    if xml_path.exists() and not force_download:
        print(f"Helyi korpusz betöltése: {xml_path}")
        return xml_path

    print(f"PubMed keresés indítása ({limit} cikk letöltése)...")
    search_params = {"db": "pubmed", "term": SEARCH_QUERY, "retmax": limit, "retmode": "json", "sort": "relevance"}
    search_resp = requests.get(PUBMED_SEARCH_URL, params=search_params, timeout=30)
    search_resp.raise_for_status()
    pmids = search_resp.json()["esearchresult"]["idlist"]
    print(f"Talált cikkek száma: {len(pmids)}")
    time.sleep(0.5)

    fetch_params = {"db": "pubmed", "id": ",".join(pmids), "retmode": "xml"}
    fetch_resp = requests.get(PUBMED_FETCH_URL, params=fetch_params, timeout=30)
    fetch_resp.raise_for_status()

    xml_path.write_text(fetch_resp.text, encoding="utf-8")
    print(f"Nyers XML elmentve ide: {xml_path}")
    return xml_path


def parse_and_clean_corpus(xml_path: Path, limit: int = 25) -> list[dict]:
    tree = ET.parse(xml_path)
    root = tree.getroot()
    documents = []

    for article in root.findall(".//PubmedArticle"):
        pmid_el = article.find(".//PMID")
        title_el = article.find(".//ArticleTitle")
        abstract_parts = article.findall(".//AbstractText")
        if pmid_el is None or not abstract_parts:
            continue

        pmid = pmid_el.text.strip()
        raw_title = "".join(title_el.itertext()) if title_el is not None else ""
        raw_abstract = " ".join("".join(part.itertext()) for part in abstract_parts)

        full_raw = f"Title: {raw_title}\nAbstract: {raw_abstract}"
        unescaped = html.unescape(full_raw)
        soup = BeautifulSoup(unescaped, "html.parser")
        cleaned = re.sub(r"\s+", " ", soup.get_text(separator=" ")).strip()
        cleaned = cleaned[:2500]

        documents.append({
            "doc_id": f"PMID_{pmid}",
            "title": re.sub(r"\s+", " ", raw_title).strip(),
            "text": cleaned,
        })
        if len(documents) >= limit:
            break
    return documents


def build_prompt(text: str) -> str:
    return f"""Analyze this PubMed abstract about COVID-19 and cardiology. Return ONLY a valid JSON object with these exact 5 keys:

1. "study_type": MUST be strictly one of:
   - "clinical_trial": interventional randomized or non-randomized clinical trial
   - "observational_cohort": retrospective/prospective cohort, registry, cross-sectional, or case-control study with patient data
   - "case_report": report of 1 to a few individual patient cases
   - "review_meta_analysis": ONLY if the paper itself is a systematic review, narrative review, or meta-analysis (do NOT use this just because the word "review" appears in passing)
   - "other": animal/in vitro study, editorial, guideline, or unclear

2. "cardiac_conditions": list of strings naming heart/vascular conditions mentioned (e.g. ["myocarditis", "arrhythmia"]), or [] if none.

3. "sample_size": integer number of enrolled patients/subjects in THIS study, or null if not explicitly stated (do NOT guess from cited studies or years; for reviews/animal studies usually null).

4. "covid_impact": MUST be strictly one of:
   - "increased_risk": COVID-19 or SARS-CoV-2 infection increases cardiovascular risk/severity
   - "no_significant_association": no significant cardiac effect found
   - "protective_or_neutral": neutral or protective association
   - "unclear": mechanism/management focus without clear risk direction

5. "key_finding_hu": 1 concise, grammatically complete sentence in Hungarian summarizing the main cardiac finding.

Abstract:
\"\"\"{text}\"\"\"
"""


def validate_extracted_data(data: object) -> tuple[bool, str]:
    if not isinstance(data, dict):
        return False, "Nem JSON objektum"

    required_keys = {"study_type", "cardiac_conditions", "sample_size", "covid_impact", "key_finding_hu"}
    missing = required_keys - set(data.keys())
    if missing:
        return False, f"Hiányzó kulcsok: {sorted(missing)}"

    if data["study_type"] not in ALLOWED_STUDY_TYPES:
        return False, f"Érvénytelen study_type: {data['study_type']!r}"

    if data["covid_impact"] not in ALLOWED_COVID_IMPACTS:
        return False, f"Érvénytelen covid_impact: {data['covid_impact']!r}"

    if not isinstance(data["cardiac_conditions"], list) or not all(
        isinstance(item, str) for item in data["cardiac_conditions"]
    ):
        return False, "A cardiac_conditions nem szöveges lista"

    sample = data["sample_size"]
    if sample is not None and (not isinstance(sample, int) or isinstance(sample, bool) or sample < 0):
        return False, f"Érvénytelen sample_size: {sample!r}"

    finding = data["key_finding_hu"]
    if not isinstance(finding, str) or len(finding.strip()) < 5:
        return False, "Hiányzó vagy túl rövid key_finding_hu"

    return True, "OK"


def extract_with_ollama(doc_id: str, text: str, model_name: str) -> tuple[dict | None, dict]:
    client = ollama.Client(timeout=150.0)
    prompt = build_prompt(text)
    perf = {
        "doc_id": doc_id,
        "model": model_name,
        "chars": len(text),
        "attempts": 0,
        "prompt_tokens": 0,
        "output_tokens": 0,
        "seconds": 0.0,
        "tokens_per_sec": 0.0,
        "ok_json": False,
    }

    for attempt in range(1, MAX_RETRIES + 1):
        perf["attempts"] = attempt
        try:
            response = client.generate(
                model=model_name,
                prompt=prompt,
                format="json",
                options={"temperature": 0.1, "num_predict": 500},
            )
            raw_output = response.get("response", "")
        except Exception as e:
            print(f"  [!] {doc_id}: Időtúllépés vagy hiba ({attempt}/{MAX_RETRIES}. próba): {e}")
            time.sleep(1.0)
            continue

        safe_model = model_name.replace(":", "_")
        raw_file = RAW_LLM_DIR / f"{doc_id}_{safe_model}_try{attempt}.txt"
        raw_file.write_text(raw_output, encoding="utf-8")

        p_tokens = response.get("prompt_eval_count", 0)
        e_tokens = response.get("eval_count", 0)
        tot_sec = response.get("total_duration", 0) / 1e9
        eval_sec = response.get("eval_duration", 0) / 1e9
        tps = round(e_tokens / eval_sec, 2) if eval_sec > 0 else 0.0

        perf.update({
            "prompt_tokens": p_tokens,
            "output_tokens": e_tokens,
            "seconds": round(tot_sec, 2),
            "tokens_per_sec": tps,
        })

        try:
            data = json.loads(raw_output)
            is_valid, reason = validate_extracted_data(data)
            if is_valid:
                perf["ok_json"] = True
                return data, perf
            print(f"  [!] {doc_id}: Validációs hiba ({attempt}/{MAX_RETRIES}. próba) – {reason}")
        except json.JSONDecodeError as e:
            print(f"  [!] {doc_id}: JSON szintaxishiba ({attempt}/{MAX_RETRIES}. próba) – {e}")

        time.sleep(0.5)

    return None, perf


def generate_summary(results: list[dict], perf_rows: list[dict], failed_docs: list[str], model_name: str) -> str:
    study_types = Counter(r["study_type"] for r in results)
    impacts = Counter(r["covid_impact"] for r in results)
    conditions = Counter(c.lower().strip() for r in results for c in r["cardiac_conditions"])
    valid_samples = [
        r["sample_size"]
        for r in results
        if isinstance(r.get("sample_size"), int) and not isinstance(r.get("sample_size"), bool) and r["sample_size"] > 0
    ]
    avg_tps = round(sum(p["tokens_per_sec"] for p in perf_rows) / len(perf_rows), 2) if perf_rows else 0

    if valid_samples:
        median_sample = statistics.median(valid_samples)
        min_sample = min(valid_samples)
        max_sample = max(valid_samples)
        sample_stat_str = f"medián: {median_sample} fő (min: {min_sample}, max: {max_sample} fő; {len(valid_samples)} cikk alapján)"
    else:
        sample_stat_str = "N/A"

    lines = [
        "# COVID-19 és kardiológiai szakirodalom – Összesítő jelentés\n",
        f"- **Modell:** `{model_name}`",
        f"- **Sikeresen feldolgozott absztraktok:** {len(results)} / {len(perf_rows)}",
        f"- **Átlagos generálási sebesség:** {avg_tps} token/mp",
        f"- **Közölt mintanagyságok:** {sample_stat_str}\n",
        "## Tanulmánytípusok megoszlása",
    ]
    for st, count in study_types.most_common():
        lines.append(f"- **{st}**: {count} db")

    lines.append("\n## COVID-19 kardiovaszkuláris hatása")
    for imp, count in impacts.most_common():
        lines.append(f"- **{imp}**: {count} db")

    lines.append("\n## Leggyakrabban vizsgált kardiológiai állapotok (Top 10)")
    for cond, count in conditions.most_common(10):
        lines.append(f"- **{cond}**: {count} említés")

    lines.append("\n## Kimaradt / sikertelen dokumentumok")
    if failed_docs:
        for doc_id in failed_docs:
            lines.append(f"- `{doc_id}`")
    else:
        lines.append("- Nincs kimaradt dokumentum (minden absztrakt sikeresen feldolgozva).")

    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--model", default=DEFAULT_MODEL)
    parser.add_argument("--limit", type=int, default=25)
    parser.add_argument("--refresh", action="store_true")
    args = parser.parse_args()

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    RAW_LLM_DIR.mkdir(parents=True, exist_ok=True)

    xml_path = fetch_pubmed_data(limit=args.limit, force_download=args.refresh)
    docs = parse_and_clean_corpus(xml_path, limit=args.limit)
    print(f"Tisztított dokumentumok: {len(docs)}. Elemzés indul ({args.model})...\n")

    results = []
    perf_rows = []
    failed_docs = []

    for idx, doc in enumerate(docs, 1):
        print(f"[{idx}/{len(docs)}] Feldolgozás: {doc['doc_id']}...", flush=True)
        extracted, perf = extract_with_ollama(doc["doc_id"], doc["text"], args.model)
        perf_rows.append(perf)
        if extracted:
            results.append({"doc_id": doc["doc_id"], "title": doc["title"], **extracted})
        else:
            failed_docs.append(doc["doc_id"])

    (OUT_DIR / "results.json").write_text(json.dumps(results, ensure_ascii=False, indent=2), encoding="utf-8")

    if results:
        fieldnames = ["doc_id", "title", "study_type", "cardiac_conditions", "sample_size", "covid_impact", "key_finding_hu"]
        with open(OUT_DIR / "results.csv", "w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=fieldnames)
            writer.writeheader()
            for r in results:
                row = r.copy()
                row["cardiac_conditions"] = "; ".join(row["cardiac_conditions"])
                writer.writerow(row)

    with open(OUT_DIR / "performance.csv", "w", newline="", encoding="utf-8") as f:
        p_fields = [
            "doc_id", "model", "chars", "attempts", "prompt_tokens",
            "output_tokens", "seconds", "tokens_per_sec", "ok_json",
        ]
        writer = csv.DictWriter(f, fieldnames=p_fields)
        writer.writeheader()
        writer.writerows(perf_rows)

    summary_text = generate_summary(results, perf_rows, failed_docs, args.model)
    (OUT_DIR / "summary.md").write_text(summary_text, encoding="utf-8")
    print("\n" + summary_text)
    print(f"\nKész! Eredmények az '{OUT_DIR}/' mappában.")


if __name__ == "__main__":
    main()
