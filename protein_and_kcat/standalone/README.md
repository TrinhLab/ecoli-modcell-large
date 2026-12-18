# Standalone reaction → protein sequence retrieval

Share this entire `standalone/` folder. It does **not** depend on the ModCell project tree.

Given a reaction CSV, the script queries BiGG, Rhea→UniProt, EC→UniProt, and (optionally) PMID→NCBI, then writes protein amino-acid sequences to an output CSV.

---

## Requirements

- Python 3.9+ (3.12 tested)
- Internet access (BiGG, UniProt, NCBI)
- Packages:

```bash
pip install -r requirements.txt
```

| Package    | Needed for                          |
|------------|-------------------------------------|
| pandas     | CSV I/O                             |
| requests   | BiGG / UniProt HTTP                 |
| biopython  | NCBI Entrez / FASTA                 |
| openpyxl   | Optional `manual_curation/*.xlsx`   |

Set an NCBI email (required for NCBI/PMID calls):

```bash
export NCBI_EMAIL=you@university.edu
# or pass --ncbi-email you@university.edu
```

---

## Quick start

```bash
cd standalone

python retrieve_reaction_proteins.py \
  --input example_input.csv \
  --output results/proteins.csv \
  --ncbi-email you@university.edu
```

Example input is included: `example_input.csv`.

---

## Input CSV

**Required:** one ID column (any of these names):

- `id`, `reaction_id`, or `bigg_id`

**Optional columns** (improve hit rate):

| Column       | Used for                                      |
|--------------|-----------------------------------------------|
| `bigg_id`    | BiGG query (falls back to `id` if empty)      |
| `rhea_id`    | Rhea → UniProt                                |
| `ec_number`  | EC → UniProt (supports `1.2.3.4`, lists, `/`) |
| `kegg_id`    | BKMS enrichment (if BKMS file provided)       |
| `pmid`       | Literature → NCBI proteins                    |
| `name`       | Passed through / logged                       |
| `rxn_str`    | Not required for sequence retrieval           |

Minimal example:

```csv
id,bigg_id,ec_number,rhea_id,pmid
IBTCOAT,IBTCOAT,3.1.2.20,40800,
PGI,PGI,5.3.1.9,16113,
```

---

## Output CSV

Default: `output/retrieval_raw.csv` (override with `--output`).

Main columns:

| Column             | Meaning                                      |
|--------------------|----------------------------------------------|
| `reaction_id`      | Your table reaction id                       |
| `protein_sequence` | Amino-acid sequence                          |
| `sequence_length`  | Length (0 = no sequence found)               |
| `gene_ids_used`    | Gene / UniProt id                            |
| `organism`         | Source organism                              |
| `source`           | `BiGG`, `Rhea`, `EC`, `PMID`, `manual_curation`, `Not found`, … |
| `model_id`         | BiGG model or database label                 |
| `gpr_original`     | BiGG gene–reaction rule when available       |

Also writes `retrieval_missing_protein.csv` next to the output for reactions with no usable sequence.

---

## CLI options

```text
python retrieve_reaction_proteins.py --help
```

| Flag                    | Description |
|-------------------------|-------------|
| `-i` / `--input`        | Input reaction CSV (**required**) |
| `-o` / `--output`       | Output CSV path |
| `--organism`            | Substring filter, e.g. `"Escherichia coli"` (default: all) |
| `--workers`             | Parallel jobs (default `2`; keep low — UniProt rate limits) |
| `--drop-exchange`       | Drop `EX_` / `EXT_` reactions |
| `--manual-curation-dir` | Folder of UniProt-export Excel files named `<reaction_id>*.xlsx` |
| `--bkms-tsv` / `--bkms-tar` | Optional BKMS table for EC/KEGG id enrichment |
| `--no-bkms`             | Skip BKMS even if files exist |
| `--ncbi-email`          | NCBI Entrez email |
| `--skip-self-test`      | Skip offline sanity checks at start |

---

## Optional extras

### Manual curation

Place UniProt-style Excel exports under `manual_curation/`. Filename must start with the reaction id, e.g. `IBTCOAT_uniprot.xlsx`. These rows are always merged with automatic hits.

### BKMS enrichment (optional)

If you have the BKMS reactions table:

```bash
mkdir -p data
# either:
#   data/Reactions_BKMS.tsv
# or:
#   data/Reactions_BKMS.tar.gz

python retrieve_reaction_proteins.py -i my.csv -o out.csv --bkms-tsv data/Reactions_BKMS.tsv
```

Without BKMS, retrieval still runs using BiGG / Rhea / EC / PMID from your CSV.

---

## What is searched (per reaction)

1. **BiGG** — universal reaction → model GPR → gene sequences (prefers iML1515 when present; stops after first BiGG model with sequence)
2. **Rhea → UniProt** — if `rhea_id` set (Swiss-Prot first, then TrEMBL if empty)
3. **EC → UniProt** — each EC token (Swiss-Prot first, then TrEMBL if empty)
4. **PMID → PubTator / NCBI** — if `pmid` set
5. **Manual Excel** — always merged when present
6. **Deduplicate** within each reaction by amino-acid sequence

Databases are always queried when IDs are present; results are merged (not “first hit wins” across DBs).

---

## Files in this folder

| File | Role |
|------|------|
| `retrieve_reaction_proteins.py` | CLI entry point |
| `protein_retriever_core.py` | Retrieval engine |
| `example_input.csv` | Tiny demo input |
| `requirements.txt` | Python dependencies |
| `README.md` | This file |

Do not share `__pycache__/`.

---

## Troubleshooting

- **No sequences / many “Not found”** — add `ec_number` and/or `rhea_id`; check spelling of BiGG ids.
- **HTTP 429 / UniProt errors** — lower `--workers` (try `1`) and re-run; the client already retries with backoff.
- **NCBI failures** — set a real `--ncbi-email`.
- **Slow** — UniProt is rate-limited (~1 req/s). Large EC families can return many proteins; that is expected.
