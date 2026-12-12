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

# v3: izolátumokon végzett, rezisztenciagéneket vizsgáló eredeti közlemények.
# (Az első, MeSH-alapú keresés sok szerkesztőségi cikket és TB-diagnosztikát hozott, alig génnel.)
# Rögzített dátumtartomány, hogy a találati lista ne változzon időben.
DEFAULT_QUERY = (
    '(carbapenemase[tiab] OR "extended-spectrum beta-lactamase"[tiab] OR mcr-1[tiab] '
    'OR "resistance genes"[tiab]) AND isolates[tiab] '
    'AND ("2024/01/01"[dp] : "2025/06/30"[dp]) AND hasabstract AND english[lang] NOT review[pt]'
)

# v3: "environmental" kategória (a modell az állati/környezeti mintákat is "clinical"-nak nevezte)
STUDY_TYPES = {
    "clinical": "isolates or data from human patients in hospitals or clinics",
    "environmental": "isolates from animals, food, wastewater, rivers or other environmental samples",
    "laboratory": "in vitro experiments on mechanisms or new treatments, without surveillance data",
    "review": "review, meta-analysis or commentary",
    "other": "anything else, or not about bacterial antibiotic resistance",
}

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
- "key_finding": one sentence summarizing the main result
- "pathogens": list of bacterial species names written in the abstract, as plain species names (genus + species), without phenotype words such as "resistant" or "MDR"
- "antibiotics": list of individual antibiotic drug names written in the abstract (drugs only: no gene names, no drug classes)
- "antibiotic_classes": list of antibiotic drug classes, written in plural lowercase (e.g. "carbapenems"); not enzyme classes
- "resistance_genes": list of resistance gene names copied exactly as written in the abstract, one gene per item (also genes written as enzyme names, e.g. a named carbapenemase variant); empty list if the abstract names no gene
- "mechanisms": list of resistance mechanisms in a few words
- "study_type": exactly one of these values, chosen by where the isolates come from:
{study_types}
- "countries": list of countries where the study or samples come from; empty list if not stated

Rules:
- Use only information that is stated in the abstract. Do not guess. Use an empty list when something is not mentioned.
- Never copy examples from these instructions; every gene, drug and species must appear in the abstract text.
- If the abstract is not about bacterial antibiotic resistance, set "study_type" to "other" and use empty lists.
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
def fetch_abstracts(query, max_docs, abstract_dir, pmid_file):
    """PubMed keresés, a hiányzó absztraktok letöltése egy-egy JSON fájlba.
    A PMID-lista a pmid_file-ba kerül, és ha az létezik, nem keresünk újra:
    a PubMed relevancia szerinti rendezése két futás között más listát adhat."""
    abstract_dir.mkdir(parents=True, exist_ok=True)
    if pmid_file.exists():
        pmids = pmid_file.read_text().split()[:max_docs]
        print(f"[fetch] {len(pmids)} PMID a {pmid_file.name} fájlból")
    else:
        handle = Entrez.esearch(db="pubmed", term=query, retmax=max_docs, sort="relevance")
        pmids = sorted(Entrez.read(handle)["IdList"])
        handle.close()
        pmid_file.write_text("\n".join(pmids) + "\n")
        print(f"[fetch] {len(pmids)} találat a keresésre -> {pmid_file.name}")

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
        raise ValueError(f'"study_type" must be one of {list(STUDY_TYPES)}, got "{data["study_type"]}"')
    out["study_type"] = st

    if not isinstance(data["key_finding"], str) or not data["key_finding"].strip():
        raise ValueError('"key_finding" must be a non-empty string')
    out["key_finding"] = clean(data["key_finding"])
    return out


PHENOTYPE_RE = re.compile(
    r"^((multi)?drug[- ]resistant|multi-?drug[- ]resistant|mdr|xdr|pdr|"
    r"[a-z]+-resistant|[a-z]+[- ]resistant|hypervirulent)\s+", re.I)


def norm_species(s):
    """'vancomycin-resistant Enterococcus faecium' -> 'Enterococcus faecium'"""
    s = s.strip()
    while PHENOTYPE_RE.match(s):
        s = PHENOTYPE_RE.sub("", s, count=1)
    words = s.split()
    if len(words) >= 2:
        return f"{words[0].capitalize()} {' '.join(words[1:]).lower()}"
    return s


COMMON_SPECIES = {f"{g[0]}. {sp}": f"{g} {sp}" for g, sp in [
    ("Escherichia", "coli"), ("Klebsiella", "pneumoniae"), ("Pseudomonas", "aeruginosa"),
    ("Acinetobacter", "baumannii"), ("Staphylococcus", "aureus"), ("Enterococcus", "faecium"),
    ("Enterococcus", "faecalis"), ("Salmonella", "enterica"), ("Proteus", "mirabilis"),
]}


def expand_abbrev(name, doc):
    """'E. coli' -> 'Escherichia coli', ha a teljes név szerepel a címben/absztraktban."""
    m = re.match(r"^([A-Z])\.\s*([a-z]+)$", name)
    if not m:
        return name
    full = re.search(rf"\b({m.group(1)}[a-z]+)\s+{m.group(2)}\b", doc["title"] + " " + doc["abstract"])
    if full:
        return f"{full.group(1)} {m.group(2)}"
    return COMMON_SPECIES.get(name, name)  # pl. csak "E. coli" szerepel a szövegben


def _squash(t):
    return re.sub(r"[^a-z0-9]", "", t.lower())


def in_text(item, text_sq):
    """Szerepel-e az elem a szövegben (kis/nagybetű, kötőjel, szóköz nélkül).
    Génnél a bla előtag és a rövidített nemzetségnév (K. pneumoniae) is elfogadott."""
    sq = _squash(item)
    if not sq:
        return False
    if sq in text_sq or (sq.startswith("bla") and sq[3:] in text_sq):
        return True
    words = item.split()
    if len(words) >= 2:  # Klebsiella pneumoniae -> K. pneumoniae vagy csak a fajnév
        return _squash(words[0][0] + " ".join(words[1:])) in text_sq
    return False


GROUNDED_FIELDS = ["pathogens", "antibiotics", "resistance_genes"]

COUNTRY_ALIASES = {
    "usa": "United States", "us": "United States", "u.s.": "United States",
    "united states of america": "United States", "uk": "United Kingdom",
    "england": "United Kingdom", "prc": "China", "people's republic of china": "China",
    "korea": "South Korea", "republic of korea": "South Korea",
}


def norm_country(c):
    c = c.strip()
    return COUNTRY_ALIASES.get(c.lower(), c.title() if c.islower() else c)


DRUG_CLASS_RE = re.compile(
    r"(lactams?|penems|penicillins|cephalosporins|quinolones|glycosides|polymyxins|"
    r"tetracyclines|macrolides|sulfonamides|glycopeptides)$", re.I)
GENE_LIKE_RE = re.compile(r"^(bla\S+|[a-z]{3}[A-Z]\S*|[A-Za-z]{2,4}-\d+(\.\d+)?)$")
NOT_A_CLASS_RE = re.compile(r"^(class [a-d]|esbls?|ampc|pampc|carbapenemases?)$", re.I)


DRUG_NAME_RE = re.compile(r"^[a-z][a-z/ -]{3,}$")   # pl. "meropenem", "ceftazidime/avibactam"


def gene_key(g):
    """Összehasonlító kulcs: 'blaNDM-1', 'bla NDM-1', 'NDM-1' -> 'ndm1'"""
    k = _squash(g)
    return k[3:] if k.startswith("bla") else k


def tidy_lists(result):
    """v3: a modell által rossz listába tett elemek helyre rakása. Visszaadja a kidobott elemeket is."""
    dropped = {}
    # gének: összevontak szétbontása ("blaKPC-2+blaCTX-M-15"), " gene" utótag, mondatszerű elemek ki
    genes, keys = [], set()
    for g in result["resistance_genes"]:
        for x in re.split(r"\s*[+;]\s*|\s+and\s+", g):
            x = re.sub(r"\s+genes?$", "", x.strip(), flags=re.I)
            x = re.sub(r"^bla\s+", "bla", x)
            if not x:
                continue
            if len(x.split()) > 2:
                dropped.setdefault("resistance_genes", []).append(x)
            elif gene_key(x) not in keys:
                keys.add(gene_key(x)); genes.append(x)
    # antibiotikumok: csak gyógyszernév formájú elem marad; osztály -> osztályok közé
    drugs = []
    for a in result["antibiotics"]:
        a = re.sub(r"\s+\(.*?\)$", "", a).strip()      # "ceftazidime/avibactam (CZA)" -> zárójel nélkül
        al = a.lower()
        if NOT_A_CLASS_RE.match(a) or gene_key(a) in keys:
            continue
        if DRUG_CLASS_RE.search(al):
            result["antibiotic_classes"].append(al)
        elif DRUG_NAME_RE.match(al):
            drugs.append(al)
        else:
            dropped.setdefault("antibiotics", []).append(a)
    result["resistance_genes"] = genes
    result["antibiotics"] = list(dict.fromkeys(drugs))
    result["antibiotic_classes"] = list(dict.fromkeys(
        c.lower().replace("ß", "beta").replace("β", "beta") for c in result["antibiotic_classes"]
        if not NOT_A_CLASS_RE.match(c) and DRUG_CLASS_RE.search(c)))
    return result, dropped


def ground(result, doc):
    """A szövegben nem szereplő gének/antibiotikumok/kórokozók kiszűrése.
    A kiszűrt elemek a "dropped" kulcsba kerülnek (értékeléshez)."""
    result, dropped = tidy_lists(result)
    text_sq = _squash(doc["title"] + " " + doc["abstract"])
    result["pathogens"] = list(dict.fromkeys(
        expand_abbrev(norm_species(p), doc) for p in result["pathogens"]))
    result["countries"] = list(dict.fromkeys(norm_country(c) for c in result["countries"]))
    for k in GROUNDED_FIELDS:
        keep = [x for x in result[k] if in_text(x, text_sq)]
        bad = [x for x in result[k] if x not in keep]
        if bad:
            dropped.setdefault(k, []).extend(bad)
        result[k] = keep
    result["dropped"] = dropped
    return result


SOURCE_PROMPT = """Read the abstract and answer: where were the bacterial samples or isolates of this study collected from?

Return ONLY a JSON object with two keys, "source" and "evidence" (a short quote from the abstract).
"source" must be exactly one of these three words:
  "patients": human patients, hospitals, clinical specimens
  "non_human": animals, meat or other food, wastewater, rivers, soil, hospital surfaces or other environment
  "none": no samples (review, modelling, in vitro only)

TITLE: {title}

ABSTRACT: {abstract}
"""


def classify_source(doc, model, raw_dir):
    """v3: a vizsgálattípus külön, egyszerű kérdéssel (a nagy promptban a modell mindenre "clinical"-t mondott)."""
    # num_predict: JSON-módban a kis modell néha végtelen szóközsort generál -> korlát
    r = ollama.generate(model=model, prompt=SOURCE_PROMPT.format(**doc), format="json",
                        options={"temperature": 0, "seed": 42, "num_predict": 200})
    (raw_dir / f"{doc['pmid']}_source.txt").write_text(r["response"], encoding="utf-8")
    try:
        data = json.loads(r["response"])
        answer = str(data.get("source") or data.get("value") or "").lower()
    except (json.JSONDecodeError, AttributeError):
        return None
    if answer in ("patients", "non_human", "none"):
        return answer
    # szabad szöveges válasz besorolása kulcsszavak alapján
    if re.search(r"animal|food|meat|poultry|chicken|pig|cattle|water|river|soil|environment|surface|bat", answer):
        return "non_human"
    if re.search(r"patient|human|hospital|clinical|victim|child", answer):
        return "patients"
    return None


def extract(doc, model, raw_dir, max_tries):
    """LLM hívás újrapróbálkozással. Visszaad: (eredmény vagy None, teljesítmény sorok)."""
    base_prompt = PROMPT_TEMPLATE.format(
        study_types="\n".join(f'  "{k}": {v}' for k, v in STUDY_TYPES.items()),
        title=doc["title"],
        abstract=doc["abstract"],
    )
    prompt, perf_rows = base_prompt, []
    for attempt in range(1, max_tries + 1):
        t0 = time.time()
        r = ollama.generate(
            model=model, prompt=prompt, format="json",
            options={"temperature": 0, "seed": 42, "num_predict": 1500},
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
            "dropped_items": 0,
            "error": "",
        }
        perf_rows.append(perf)
        try:
            result = ground(validate(raw), doc)
            source = classify_source(doc, model, raw_dir)
            result["sample_source"] = source
            if source == "non_human" and result["study_type"] == "clinical":
                result["study_type"] = "environmental"
            perf["ok_json"] = True
            perf["dropped_items"] = sum(len(v) for v in result["dropped"].values())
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


def summarize(docs, results, out_dir, top_n=15):
    rows = []
    for pmid, res in results.items():
        d = docs[pmid]
        row = {"pmid": pmid, "year": d["year"], "journal": d["journal"], "title": d["title"]}
        for k in LIST_FIELDS:
            row[k] = "; ".join(res[k])
        row["study_type"] = res["study_type"]
        row["sample_source"] = res.get("sample_source", "")
        row["key_finding"] = res["key_finding"]
        row["dropped"] = json.dumps(res.get("dropped", {}), ensure_ascii=False)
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
        "Antibiotikum-osztályok": Counter(
            c.lower().replace("β", "beta") for r in results.values() for c in set(r["antibiotic_classes"])
        ),
        "Antibiotikumok": Counter(a.lower() for r in results.values() for a in r["antibiotics"]),
        "Rezisztenciagén-családok": Counter(
            fam for r in results.values() for fam in {gene_family(g) for g in r["resistance_genes"]}
        ),
        "Mechanizmusok": Counter(m.lower() for r in results.values() for m in r["mechanisms"]),
        "Vizsgálattípus": Counter(r["study_type"] for r in results.values()),
        "Kiszűrt (szövegben nem szereplő) elemek": Counter(
            f"{k}: {x}" for r in results.values() for k, v in r.get("dropped", {}).items() for x in v
        ),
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
    ap.add_argument("--pmids", type=Path, default=HERE / "pmids.txt",
                    help="rögzített PMID-lista (ha nem létezik, a keresés eredményével jön létre)")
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
    pmids = fetch_abstracts(args.query, args.max, abstract_dir, args.pmids)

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
