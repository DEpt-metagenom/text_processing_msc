
# Hashimoto Literature Pipeline

## Project Overview

This project implements an automated scientific literature processing pipeline focused on the molecular and genetic background of Hashimoto's thyroiditis.

The system collects scientific publications from PubMed and processes their abstracts using a locally running Large Language Model (LLM).

## Research Objectives

The project focuses on:

- Genetic susceptibility and inheritance
- HLA-associated genes
- Immunological mechanisms
- T-cell and B-cell mechanisms
- Molecular pathogenesis
- Autoimmune pathways
- Environmental risk factors

## Technologies

| Technology | Purpose |
|---|---|
| Python 3 | Main programming language |
| Biopython | PubMed data collection |
| NCBI Entrez API | Scientific literature retrieval |
| Ollama | Local LLM execution |
| Qwen 2.5:3B | Abstract analysis |
| JSON | Structured output |
| CSV | Tabular results |
| Markdown | Automated reporting |

## Project Structure

```text
hashimoto-literature-pipeline/
├── pipeline.py
├── requirements.txt
├── README.md
├── .gitignore
├── data/
│   └── pubmed_records.json
└── out/
    ├── results.json
    ├── results.csv
    ├── raw_responses.json
    └── report.md
```

## Installation

### 1. Install Python dependencies

```bash
pip install -r requirements.txt
```

### 2. Install Ollama

Download Ollama from:

https://ollama.com/

### 3. Download the model

```bash
ollama pull qwen2.5:3b
```

### 4. Start Ollama

```bash
ollama serve
```

## Configuration

Set your NCBI contact email:

```bash
export ENTREZ_EMAIL="your.email@example.com"
```

## Running the Pipeline

Run the complete pipeline with 20 publications:

```bash
python pipeline.py --limit 20
```

For 50 publications:

```bash
python pipeline.py --limit 50
```

The pipeline supports between 20 and 100 records.

## Output Files

The pipeline generates:

- `pubmed_records.json`: downloaded PubMed records.
- `results.json`: structured LLM analysis.
- `results.csv`: tabular analysis results.
- `raw_responses.json`: original model responses.
- `report.md`: automated literature report.

## Data Processing Workflow

1. PubMed data collection.
2. Text cleaning and normalization.
3. Duplicate removal.
4. Local LLM analysis using Ollama.
5. JSON validation.
6. Automatic retries for invalid responses.
7. CSV and JSON generation.
8. Automated literature reporting.

## Reproducibility

The project uses configurable command-line arguments and a local LLM.

The model, record limit, Ollama API address, retry count and timeout can be configured.

## Limitations

The analysis is based on PubMed abstracts rather than complete full-text publications.

LLM-generated summaries and classifications require verification against the original scientific publications.

This project is intended for educational and research purposes and does not provide medical advice.

## Author

Bence Elek

## Model

Qwen 2.5:3B via Ollama


## Experimental Results

The pipeline was tested using 20 PubMed records.

Test environment:
- Operating system: Windows 11 (target environment)
- Development environment: GitHub Codespaces
- Python: 3.12
- Local LLM: Qwen 2.5:3B
- LLM runtime: Ollama

Test results:
- Downloaded records: 20
- Successfully analyzed records: 17
- Records without abstracts: 3
- JSON validation failures: 0

The three records without abstracts were retained in the
dataset but were not sent for LLM analysis.

The successful analysis rate among records with
available abstracts was 100%.

## Prompt Engineering and Error Evaluation

The prompt was designed to improve the reliability
of scientific abstract analysis.

The following three potential failure cases were
considered during prompt development:

### Case 1: Unsupported scientific conclusions

Problem:
A language model may generate scientific claims that
are not explicitly supported by the abstract.

Improvement:
The prompt was modified to require the model to use
only information explicitly supported by the abstract
and not invent scientific findings.

### Case 2: Missing information

Problem:
The model may guess information about the study
population, study type or limitations when these
details are not available.

Improvement:
The prompt explicitly instructs the model to return
"not reported" when information is unavailable.

### Case 3: Invalid JSON output

Problem:
The model may return additional explanations or
incorrectly structured JSON.

Improvement:
The prompt was modified to request only valid JSON.
The pipeline also validates the response structure
and retries when validation fails.

Note: These are documented failure scenarios and
prompt safeguards. They should not be interpreted
as three independently observed model failures.

## Reproducibility

To reproduce the experiment:

1. Install Python and the required dependencies.
2. Install Ollama.
3. Download Qwen 2.5:3B.
4. Configure the NCBI contact email.
## $env:ENTREZ_EMAIL="your.email@example.com"
5. Start the Ollama server.
## ollama serve > /tmp/ollama.log 2>&1 &
6. Run the pipeline:

```bash
python pipeline.py --limit 20
```

The pipeline automatically downloads, preprocesses,
analyzes and saves the selected PubMed records.
