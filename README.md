# ProBufEx Code

This repository contains the code used to build ProBufEx, an LLM-assisted database for extracting protein expression conditions and buffer compositions from PDB-associated literature. The pipeline converts article text into structured JSON records linked to UniProt IDs, then aggregates those records into files used by the ProBufEx web database.

Public web database: https://www.probufex.org/

## What Is Included

- `extract_name_markdown_sglang.py` - first-stage LLM extraction of target protein names and UniProt IDs from article text.
- `Extraction_mistral24B_buffer_sglang_segments*.py` - buffer extraction from markdown/text article segments, including PDF, HTML, reference-article, supplement, and error-fix variants.
- `Extraction_mistral24B_expression_condtion_sglang_segments*.py` - recombinant protein expression-condition extraction.
- `Extraction_mistral24B_buffer_sglang_findBuffer_ref.py` - identification of cited/reference articles containing missing buffer methods.
- `pdb_xml_download.py` - downloader for RCSB PDB XML records.
- `web server generation/` - scripts that aggregate extracted JSON files into keyword, buffer-function, concentration, provenance, SQLite, and embedding resources for the web server.

The manuscript describes the full ProBufEx dataset as 947,153 buffer entries and 92,717 expression-condition records across 35,690 UniProt-linked proteins.

## Requirements

The extraction workflow was run with:

- Python 3.10 or later
- SGLang v0.4.7 serving `Mistral-Small-3.1-24B-Instruct` through an OpenAI-compatible endpoint at `http://localhost:30000/v1/completions`
- MinerU v1.3.6 for PDF-to-markdown conversion before running these scripts
- Python packages: `requests`, `FlagEmbedding`, `python-Levenshtein`, `lxml`, `torch`, `vllm`, and standard-library modules used by the scripts
- A local reranker checkpoint; the scripts currently point to a fine-tuned `FlagReranker` checkpoint and should be updated to the local checkpoint path before execution

Install the main Python dependencies with:

```bash
pip install requests FlagEmbedding python-Levenshtein lxml torch vllm sglang
```

Start the local LLM server before running extraction:

```bash
python -m sglang.launch_server --model-path /path/to/Mistral-Small-3.1-24B-Instruct --port 30000
```

## Inputs

The scripts expect article text that has already been converted from PDF or HTML into segmented `.txt` files. Each `.txt` file should contain a Python-style list of text segments, matching the format produced by the authors' MinerU-based preprocessing workflow.

Large PDB/UniProt mapping tables and full generated database artifacts are not included in this public code release to keep the GitHub repository lightweight. The extraction scripts still require those files or equivalent locally generated inputs.

Before running, update the hard-coded path constants in each script for:

- article segment directories
- reranker score JSON files
- target-name JSON output directories
- buffer or expression output directories
- PDB/UniProt mapping files
- web-server output directories

For the root extraction scripts, make `web server generation/json_analysis_util.py` importable, for example:

```bash
export PYTHONPATH="$PWD/web server generation:$PYTHONPATH"
```

## Pipeline

1. Download or prepare PDB metadata:

```bash
python pdb_xml_download.py
```

2. Convert source PDFs or HTML files to markdown/text with MinerU, then split each article into text segments.

3. Identify target proteins and UniProt IDs:

```bash
python extract_name_markdown_sglang.py
```

4. Extract buffer records:

```bash
python "Extraction_mistral24B_buffer_sglang_segments_fix.py"
python "Extraction_mistral24B_buffer_sglang_segments (Html).py"
python "Extraction_mistral24B_buffer_sglang_segments (Ref).py"
python "Extraction_mistral24B_buffer_sglang_segments_supp.py"
```

5. Extract expression-condition records:

```bash
python "Extraction_mistral24B_expression_condtion_sglang_segments.py"
python "Extraction_mistral24B_expression_condtion_sglang_segments (html).py"
python "Extraction_mistral24B_expression_condtion_sglang_segments (ref).py"
```

6. Generate web/database resources:

```bash
cd "web server generation"
python step1_uniprot_keyword_extract.py
python Func2D1_multicore-buffer-keyword-function-dict-generate.py
python Func2D2_multicore-buffer-keyword-function-conc-dict-generate.py
python Func2D3_multicore-buffer-function-freq-dict-generate.py
python Func2D4_multicore-keyword_bufferFunction_freq_dict-generate.py
python Func2D5_multicore-uniprot-keyword-mapping-dict-generate.py
python Func2D6_multicore-buffer-keyword-function-provenance-sqlite-generate.py
python get_embedding_qwen3.py
```

## Outputs

The extraction scripts write one JSON file per article, usually named with suffixes such as:

- `_target.json` for target protein and UniProt ID identification
- `_buffer_extract.json` for buffer records
- `_buffer_extract.txt` for the selected article context used as LLM input

The web-generation scripts create aggregated JSON and SQLite files, including:

- keyword to buffer-function chemical sets
- keyword to buffer-function concentration frequencies
- buffer-function chemical frequency dictionaries
- UniProt to keyword mappings
- provenance records linking DOI, UniProt ID, keyword, function, chemicals, and source entry indexes

## Notes

The article full texts, copyrighted PDFs, local model checkpoints, and full generated ProBufEx database files are not bundled here. To reproduce the complete database, users must provide the article corpus, reranker score files, model checkpoints, and local path settings used by their computing environment.
