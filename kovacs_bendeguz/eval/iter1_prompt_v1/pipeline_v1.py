#!/usr/bin/env python3
"""Antibiotikum-rezisztencia PubMed absztraktok feldolgozása helyi LLM-mel (Ollama).

Lépések:
  1. adatgyűjtés  – PubMed keresés és absztraktok letöltése (Biopython Entrez)
  2. tisztítás    – HTML/XML maradványok, entitások, Unicode, szóközök
  3. kinyerés     – strukturált JSON kérés a helyi modelltől
  4. ellenőrzés   – JSON séma ellenőrzése, hiba esetén újrapróbálkozás
  5. összesítés   – results.csv, summary.md, performance.csv

Futtatás:  python pipeline.py            (alapbeállításokkal)
           python pipeline.py --help     (kapcsolók)

A már letöltött absztraktokat és a kész eredményeket nem dolgozza fel újra
(megszakítás után folytatható). Teljesen új futáshoz: --fresh.
"""

import argparse
import csv
import html
import json
import os
import re
import shutil
import sys
import time
import unicodedata
from collections import Counter
from pathlib import Path

import ollama
from Bio import Entrez

HERE = Path(__file__).resolve().parent

DEFAULT_QUERY = (
    '"drug resistance, bacterial"[MeSH Terms] AND "humans"[MeSH Terms] '
    'AND hasabstract AND english[lang] AND 2023:2025[dp]'
)

STUDY_TYPES = [
    "clinical",        # betegek, klinikai izolátumok
    "surveillance",    # epidemiológiai felmérés, prevalencia
    "laboratory",      # in vitro, molekuláris mechanizmus
    "genomic",         # WGS, genomikai összehasonlítás
    "review",          # áttekintő cikk, metaanalízis
    "other",
]

LIST_FIELDS = [
    "pathogens",
    "antibiotics",
    "antibiotic_classes",
    "resistance_genes",
    "mechanisms",
    "countries",
]

PROMPT_TEMPLATE = """You are an expert in clinical microbiology. Extract information from the PubMed abstract below.

Return ONLY a JSON object with exactly these keys:
- "pathogens": list of bacterial species names explicitly mentioned (full binomial name, e.g. "Klebsiella pneumoniae"; no genus-only or group names unless only those are given)
- "antibiotics": list of individual antibiotic drug names mentioned (e.g. "meropenem", "colistin")
- "antibiotic_classes": list of antibiotic classes (e.g. "carbapenems", "polymyxins", "fluoroquinolones")
- "resistance_genes": list of resistance gene names exactly as written (e.g. "blaKPC-2", "mcr-1", "mecA"); empty list if none are named
- "mechanisms": list of resistance mechanisms in a few words (e.g. "carbapenemase production", "efflux pump", "target modification")
- "study_type": one of {study_types}
- "countries": list of countries where the study or samples come from; empty list if not stated
- "key_finding": one sentence summarizing the main result

Rules:
- Use only information that is stated in the abstract. Do not guess. Use an empty list when something is not mentioned.
- All list items are short strings. Do not put explanations into lists.

TITLE: {title}

ABSTRACT: {abstract}
"""

RETRY_HINT = """

Your previous answer was rejected: {error}
Answer again with a single valid JSON object that follows the rules exactly."""


# --------------------------------------------------------------------------- #
# 1. adatgyűjtés
# --------------------------------------------------------------------------- #
def fetch_abstracts(query, max_docs, abstract_dir):
    """PubMed keresés, a hiányzó absztraktok letöltése egy-egy JSON fájlba."""
    abstract_dir.mkdir(parents=True, exist_ok=True)
    handle = Entrez.esearch(db="pubmed", term=query, retmax=max_docs, sort="relevance")
    pmids = Entrez.read(handle)["IdList"]
    handle.close()
    print(f"[fetch] {len(pmids)} találat a keresésre")

    missing = [p for p in pmids if not (abstract_dir / f"{p}.json").exists()]
    if missing:
        print(f"[fetch] {len(missing)} absztrakt letöltése...")
        handle = Entrez.efetch(db="pubmed", id=",".join(missing), retmode="xml")
        records = Entrez.read(handle)
        handle.close()
        for art in records["PubmedArticle"]:
            doc = parse_record(art)
            if doc["abstract"]:
                (abstract_dir / f"{doc['pmid']}.json").write_text(
                    json.dumps(doc, ensure_ascii=False, indent=2), encoding="utf-8"
                )
    return [p for p in pmids if (abstract_dir / f"{p}.json").exists()]


def parse_record(art):
    cit = art["MedlineCitation"]
    a = cit["Article"]
    parts = []
    for sec in a.get("Abstract", {}).get("AbstractText", []):
        label = sec.attributes.get("Label") if hasattr(sec, "attributes") else None
        parts.append(f"{label}: {sec}" if label else str(sec))
    date = a["Journal"]["JournalIssue"]["PubDate"]
    return {
        "pmid": str(cit["PMID"]),
        "title": str(a.get("ArticleTitle", "")),
        "journal": str(a["Journal"].get("Title", "")),
        "year": str(date.get("Year", date.get("MedlineDate", ""))[:4]),
        "abstract": " ".join(parts),
    }


# --------------------------------------------------------------------------- #
# 2. tisztítás
# --------------------------------------------------------------------------- #
TAG_RE = re.compile(r"<[^>]+>")
WS_RE = re.compile(r"\s+")


def clean(text):
    text = html.unescape(text)                  # &lt; &amp; &#946; ...
    text = TAG_RE.sub("", text)                 # <i>, <sup> stb. maradványok
    text = unicodedata.normalize("NFKC", text)  # egységes Unicode (pl. ligatúrák, szélességek)
    text = text.replace(" ", " ").replace(" ", " ")
    return WS_RE.sub(" ", text).strip()


# --------------------------------------------------------------------------- #
# 3–4. kinyerés + ellenőrzés
# --------------------------------------------------------------------------- #
def validate(raw):
    """Visszaadja a normalizált dict-et, vagy ValueError-t dob a hiba leírásával."""
    try:
        data = json.loads(raw)
    except json.JSONDecodeError as e:
        raise ValueError(f"invalid JSON ({e.msg})")
    if not isinstance(data, dict):
        raise ValueError("the answer must be a JSON object")

    missing = [k for k in LIST_FIELDS + ["study_type", "key_finding"] if k not in data]
    if missing:
        raise ValueError(f"missing keys: {', '.join(missing)}")

    out = {}
    for k in LIST_FIELDS:
        v = data[k]
        if v is None:
            v = []
        if isinstance(v, str):
            v = [v] if v.strip() else []
        if not isinstance(v, list) or not all(isinstance(x, str) for x in v):
            raise ValueError(f'"{k}" must be a list of strings')
        # duplikátumok és üres/„none” elemek kiszűrése, sorrend megtartásával
        seen, items = set(), []
        for x in (clean(x) for x in v):
            if x and x.lower() not in {"none", "n/a", "not mentioned", "unknown"} and x.lower() not in seen:
                seen.add(x.lower())
                items.append(x)
        out[k] = items

    st = str(data["study_type"]).strip().lower()
    if st not in STUDY_TYPES:
        raise ValueError(f'"study_type" must be one of {STUDY_TYPES}, got "{data["study_type"]}"')
    out["study_type"] = st

    if not isinstance(data["key_finding"], str) or not data["key_finding"].strip():
        raise ValueError('"key_finding" must be a non-empty string')
    out["key_finding"] = clean(data["key_finding"])
    return out


def extract(doc, model, raw_dir, max_tries):
    """LLM hívás újrapróbálkozással. Visszaad: (eredmény vagy None, teljesítmény sorok)."""
    base_prompt = PROMPT_TEMPLATE.format(
        study_types=", ".join(f'"{s}"' for s in STUDY_TYPES),
        title=doc["title"],
        abstract=doc["abstract"],
    )
    prompt, perf_rows = base_prompt, []
    for attempt in range(1, max_tries + 1):
        t0 = time.time()
        r = ollama.generate(
            model=model, prompt=prompt, format="json",
            options={"temperature": 0, "seed": 42},
        )
        seconds = time.time() - t0
        raw = r["response"]
        (raw_dir / f"{doc['pmid']}_try{attempt}.txt").write_text(raw, encoding="utf-8")

        eval_count = r.get("eval_count") or 0
        eval_ns = r.get("eval_duration") or 0
        perf = {
            "doc_id": doc["pmid"],
            "model": model,
            "chars": len(doc["abstract"]),
            "prompt_tokens": r.get("prompt_eval_count") or 0,
            "output_tokens": eval_count,
            "seconds": round(seconds, 2),
            "tokens_per_sec": round(eval_count / (eval_ns / 1e9), 1) if eval_ns else "",
            "attempt": attempt,
            "ok_json": False,
            "error": "",
        }
        perf_rows.append(perf)
        try:
            result = validate(raw)
            perf["ok_json"] = True
            return result, perf_rows
        except ValueError as e:
            perf["error"] = str(e)
            print(f"  ! {doc['pmid']} {attempt}. próba hibás: {e}")
            prompt = base_prompt + RETRY_HINT.format(error=e)
    return None, perf_rows


# --------------------------------------------------------------------------- #
# 5. összesítés
# --------------------------------------------------------------------------- #
def gene_family(g):
    """blaKPC-2 -> KPC, blaNDM-1 -> NDM, mcr-1 -> MCR, mecA -> MEC"""
    g = g.replace("bla", "", 1) if g.lower().startswith("bla") else g
    m = re.match(r"[A-Za-z]+", g)
    return m.group(0).upper() if m else g.upper()


def norm_species(s):
    words = s.split()
    if len(words) >= 2:
        return f"{words[0].capitalize()} {' '.join(words[1:]).lower()}"
    return s


def summarize(docs, results, out_dir, top_n=15):
    rows = []
    for pmid, res in results.items():
        d = docs[pmid]
        row = {"pmid": pmid, "year": d["year"], "journal": d["journal"], "title": d["title"]}
        for k in LIST_FIELDS:
            row[k] = "; ".join(res[k])
        row["study_type"] = res["study_type"]
        row["key_finding"] = res["key_finding"]
        rows.append(row)

    with open(out_dir / "results.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()) if rows else ["pmid"])
        w.writeheader()
        w.writerows(rows)
    (out_dir / "results.json").write_text(
        json.dumps(results, ensure_ascii=False, indent=2), encoding="utf-8"
    )

    counters = {
        "Kórokozók": Counter(norm_species(p) for r in results.values() for p in r["pathogens"]),
        "Antibiotikum-osztályok": Counter(c.lower() for r in results.values() for c in r["antibiotic_classes"]),
        "Antibiotikumok": Counter(a.lower() for r in results.values() for a in r["antibiotics"]),
        "Rezisztenciagén-családok": Counter(
            fam for r in results.values() for fam in {gene_family(g) for g in r["resistance_genes"]}
        ),
        "Mechanizmusok": Counter(m.lower() for r in results.values() for m in r["mechanisms"]),
        "Vizsgálattípus": Counter(r["study_type"] for r in results.values()),
        "Országok": Counter(c for r in results.values() for c in r["countries"]),
    }

    lines = [
        "# Összesítés",
        "",
        f"Feldolgozott absztraktok: {len(results)} / {len(docs)}",
        "",
        "A számok azt mutatják, hány absztraktban szerepel az adott elem.",
    ]
    for title, c in counters.items():
        lines += ["", f"## {title}", "", "| elem | absztrakt |", "|---|---|"]
        lines += [f"| {k} | {v} |" for k, v in c.most_common(top_n)]
    (out_dir / "summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    return counters


def write_performance(perf_rows, out_dir):
    if not perf_rows:
        return
    with open(out_dir / "performance.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(perf_rows[0].keys()))
        w.writeheader()
        w.writerows(perf_rows)


# --------------------------------------------------------------------------- #
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--query", default=DEFAULT_QUERY, help="PubMed keresőkifejezés")
    ap.add_argument("--max", type=int, default=50, help="letöltendő absztraktok száma (alap: 50)")
    ap.add_argument("--model", default=os.environ.get("OLLAMA_MODEL", "qwen2.5:3b"),
                    help="Ollama modell (alap: OLLAMA_MODEL vagy qwen2.5:3b)")
    ap.add_argument("--email", default=os.environ.get("NCBI_EMAIL"),
                    help="e-mail cím az NCBI-nak (alap: NCBI_EMAIL környezeti változó)")
    ap.add_argument("--out", type=Path, default=HERE / "out", help="kimeneti mappa")
    ap.add_argument("--tries", type=int, default=3, help="próbálkozások száma dokumentumonként")
    ap.add_argument("--fresh", action="store_true", help="korábbi eredmények törlése, teljesen új futás")
    args = ap.parse_args()

    if args.email:
        Entrez.email = args.email
    else:
        print("Figyelem: az NCBI kéri, hogy add meg az e-mail címed: export NCBI_EMAIL=... (vagy --email)")
    if os.environ.get("NCBI_API_KEY"):
        Entrez.api_key = os.environ["NCBI_API_KEY"]

    try:
        ollama.show(args.model)
    except Exception as e:
        sys.exit(f"Hiba: a(z) {args.model} modell nem érhető el ({e}).\n"
                 f"Fut az Ollama? Letöltötted a modellt? -> ollama pull {args.model}")

    out = args.out
    if args.fresh and out.exists():
        shutil.rmtree(out)
    abstract_dir, raw_dir, res_dir = out / "abstracts", out / "raw_responses", out / "results"
    for d in (abstract_dir, raw_dir, res_dir):
        d.mkdir(parents=True, exist_ok=True)

    # 1. adatgyűjtés
    pmids = fetch_abstracts(args.query, args.max, abstract_dir)

    # 2. tisztítás
    docs = {}
    for p in pmids:
        d = json.loads((abstract_dir / f"{p}.json").read_text(encoding="utf-8"))
        d["title"], d["abstract"] = clean(d["title"]), clean(d["abstract"])
        docs[p] = d
    print(f"[clean] {len(docs)} absztrakt megtisztítva")

    # 3–4. kinyerés + ellenőrzés
    perf_file = out / "performance.csv"
    perf_rows = []
    if perf_file.exists():
        with open(perf_file, encoding="utf-8") as f:
            perf_rows = list(csv.DictReader(f))

    results, failed = {}, []
    for i, (p, doc) in enumerate(docs.items(), 1):
        res_path = res_dir / f"{p}.json"
        if res_path.exists():
            results[p] = json.loads(res_path.read_text(encoding="utf-8"))
            continue
        print(f"[llm] {i}/{len(docs)} PMID {p}")
        res, perf = extract(doc, args.model, raw_dir, args.tries)
        perf_rows.extend(perf)
        if res is not None:
            results[p] = res
            res_path.write_text(json.dumps(res, ensure_ascii=False, indent=2), encoding="utf-8")
        else:
            failed.append(p)
        write_performance(perf_rows, out)  # menet közben is mentjük

    # 5. összesítés
    counters = summarize(docs, results, out)
    print(f"\n[done] sikeres: {len(results)}/{len(docs)}, sikertelen: {len(failed)} {failed or ''}")
    for title in ("Kórokozók", "Antibiotikum-osztályok", "Rezisztenciagén-családok"):
        print(f"  {title}: " + ", ".join(f"{k} ({v})" for k, v in counters[title].most_common(5)))
    print(f"Kimenetek: {out}")


if __name__ == "__main__":
    main()
