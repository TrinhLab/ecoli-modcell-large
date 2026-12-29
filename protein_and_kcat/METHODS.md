# Protein retrieval and kcat prediction methods

Pipeline location: `protein_and_kcat/`  
Entry points: `run_protein_pipeline.py` → `postfilter_huge_reaction_proteins.py` → `run_catpred.py` → `build_reaction_table_kcat.py`

Goal: for each reaction in `input/reaction_table_combined.csv`, retrieve enzyme amino-acid sequences and, for heterologous / non-iML1515 reactions, predict catalytic turnover (`kcat`, 1/s) with CatPred.

---

## 1. Scope and inputs

**Input:** `input/reaction_table_combined.csv` (reaction id, `rxn_str`, BiGG/Rhea/EC/KEGG/PMID identifiers).

**Filters:**

- Drop exchange reactions (`EX_` / `EXT_` on `id` or `bigg_id`).
- Retrieve proteins for all remaining reactions.
- **CatPred / kcat only** for reactions **not** present in the iML1515 parent model.
  - iML1515 reactions stay in protein tables with `notes` / flag `in_iML1515`.
  - Non-iML1515 reactions flagged `needs_kcat`.

**Organism filter:** none (`ORGANISM_FILTER = None`) so heterologous enzymes from any organism are allowed. BiGG still prefers iML1515 when the reaction exists there.

**Environments:**

- Protein pipeline: repository Python environment (see `../README.md`)
- CatPred inference: [CatPred](https://github.com/maranasgroup/CatPred) commit `fbb5ef0` with `catpred_args.patch` applied (`git apply catpred_args.patch`) and its own conda environment

---

## 2. Protein sequence search (exhaustive, all databases)

Implemented in `bigg_protein_retriever.py`, orchestrated by `run_protein_pipeline.py`.

Per reaction, identifiers are optionally enriched from **BKMS** (EC/KEGG → MetaCyc/SABIO/related ids; table cached as `output/Reactions_BKMS.tsv`). Then **every available database is queried**; hits are merged. Search does **not** stop after the first BiGG/Rhea/EC hit. Only BiGG model iteration may stop after the first model that returns a sequence (avoids exploding across many GEMs). Manual curation is always merged afterward.

### Step A — BiGG GPR → sequences

1. Query BiGG universal reaction API for the query id (`bigg_id` if set, else table `id`).
2. Rank models containing the reaction: **iML1515 first**, then others (organism filter applied if set).
3. For the first model with sequences (then continue to other DBs):
   - Read `gene_reaction_rule` (GPR).
   - Expand GPR to **DNF** (OR of AND-clauses = isozymes of multi-subunit complexes).
   - **Do not** concatenate subunit sequences at retrieval time; one row per gene.
   - Fetch AA sequence from BiGG gene API; if missing, fall back to **NCBI** (esearch gene → elink protein → FASTA).
4. Sources labeled `BiGG` or `NCBI`. Reactions in BiGG without GPR → `BiGG_no_GPR`.

### Step B — Rhea → UniProt

If Rhea id present: UniProt REST `rhea:<rhea_id>` (+ optional organism), **paginated** (page size 500). Always run even if BiGG already returned sequences.  
Policy: `reviewed:true` (Swiss-Prot) first; if that succeeds with 0 hits, fall back to `reviewed:false` (TrEMBL).  
Reliability: UniProt GETs are globally serialized (1 req/s), with long exponential retries on 429/5xx, cool-down after consecutive failures, JSON search + TSV stream fallback, query cache, and per-reaction retries. HTTP 5xx is never treated as an empty result.

### Step C — EC → UniProt

If EC tokens present: each EC token queried separately (`ec:<token>`), **paginated**. Always run even if BiGG/Rhea already returned sequences.  
Incomplete ECs (e.g. `1.1.1.-`) and MetaCyc-style tokens are kept and queried.  
Same reviewed-first policy as Rhea (`reviewed:true`, then `reviewed:false` only if empty).

### Step D — PMID → literature proteins

If PMID present: PubTator → NCBI gene/protein (up to 5 hits). Always run when PMID is set. Source: `PMID`.

### Step E — Manual curation

Always merge `manual_curation/*.xlsx` whose filename starts with the reaction id (UniProt-export style). Source: `manual_curation`. Manual files are never overwritten or removed by automatic retrieval.

### Deduplication

Within each reaction, drop duplicate proteins by **sequence** (case-insensitive), else by gene id. First occurrence wins (BiGG → Rhea → EC → PMID → manual unique sequences).

**Outputs:** `output/retrieval_raw.csv`, missing-protein log; then tables from `build_protein_tables.py`.

### Post-filter for huge reactions (no re-search)

Script: `postfilter_huge_reaction_proteins.py`. Requires `names.dmp` and `nodes.dmp` from the NCBI `taxdump.tar.gz` in `output/ncbi_taxdump/`.

For reactions with **>1000** proteins in `protein_reaction.csv`:
1. Keep **Bacteria + Fungi only** (local NCBI taxdump classification; drop other Eukaryota/Archaea/unresolved).
2. If still >1000: keep **first 500 bacteria + first 500 fungi** (file order).

Backups: `output/pre_euk_filter/`. Log: `output/huge_reaction_euk_filter_log.csv`.  
`retrieval_raw.csv` is left unchanged. Rebuilds `protein_reaction.csv`, `protein_table.csv`, `catpred_input_combined_reactants.csv`.

---

## 3. Protein / reaction tables and CatPred input

`build_protein_tables.py` builds:

| File | Content |
|------|---------|
| `reaction_gpr_table.csv` | One row/reaction: GPR, organism, BiGG model, source, `needs_kcat` |
| `protein_table.csv` | Unique gene → sequence |
| `protein_reaction.csv` | One row per (reaction, sequence); isozyme/complex metadata; `pdbpath` IDs (`P1`, `P2`, …) |
| `catpred_input_combined_reactants.csv` | CatPred rows for `needs_kcat` only |
| `heterologous_missing_protein.csv` | Heterologous reactions with no usable sequence |

### Substrate SMILES for CatPred

From `rxn_str`:

- Strip stoichiometric coefficients and compartment suffixes (`_c`, `_e`, …).
- Exclude cofactors / ions / metals (NAD(P), ATP/ADP, CoA, Pi, H₂O, metals, etc.).
- Map remaining metabolites to SMILES (`metabolite_table_combined_smiles.csv` / `smiles_table.csv`).
- Validate with **RDKit**; failures logged to `output/smiles_validation_log.csv`.
- CatPred `SMILES` = substrate SMILES joined by `.` (multi-reactant).
- Sequence length must be > 10 after cleaning; only standard 20 AA kept at CatPred prep.

iML1515 reactions are **not** sent to CatPred.

---

## 4. kcat prediction (CatPred)

Script: `run_catpred.py`. Set `CATPRED_DIR`, `CATPRED_PYTHON`, `CATPRED_CHECKPOINT_DIR`, `CATPRED_MODEL_CACHE` and `CATPRED_ESM_CACHE` first.

1. Prep input → `catpred_input_for_catpred.csv` (`SMILES`, `sequence`, `pdbpath`); sequences truncated to 2048 AA (ESM max).
2. Preflight: RDKit SMILES validity; each `pdbpath` maps to exactly one sequence.
3. Split into batches of **2048 rows** under `output/catpred_batches/`; run CatPred production **kcat** ensemble per batch (`demo_run.py --parameter kcat --use_gpu`) with the production checkpoints (`data/pretrained/production/kcat` from the CatPred data capsule).
4. ESM embedding cache uses scratch via `CATPRED_CACHE_PATH` (not `$HOME`, avoids quota write failures).
5. Merge batch outputs → `catpred_input_for_catpred_input_output.csv`.

**Citation / tool:** CatPred (deep learning kcat predictor; protein sequence + substrate SMILES).

---

## 5. Aggregation to reaction-level kcat

Script: `build_reaction_table_kcat.py` → `reaction_table_combined_kcat.csv`.

Inputs: `input/reaction_table_combined.csv`, `protein_reaction.csv`, `catpred_input_for_catpred_input_output.csv`.

### Scalar kcat and SD from ensemble

Let \(\overline{\log_{10} k_{\mathrm{cat}}}\) be the mean over `log10kcat_max_model_*`, and

\[
\sigma_{\log_{10}} = \sqrt{\texttt{log10kcat\_max\_mve\_uncal\_var}}
\]

(same scale as CatPred `SD_total`). Mean prediction on the linear scale:

\[
k_{\mathrm{mean}} = 10^{\,\overline{\log_{10} k_{\mathrm{cat}}}}
\]

**Point estimate (`kcat`, 1/s)** depends on `SD_MULTIPLIER` (currently **1**):

| `SD_MULTIPLIER` | `kcat` |
|-----------------|--------|
| `0` | CatPred column `Prediction_(s^(-1))` (ensemble mean on linear scale) |
| \(\neq 0\) | \(10^{\,\overline{\log_{10} k_{\mathrm{cat}}} + \texttt{SD\_MULTIPLIER}\,\sigma_{\log_{10}}}\) |

**Current choice (`SD_MULTIPLIER = 1`):** use ensemble mean **+ 1 predictive SD** on the \(\log_{10}\) scale. Rationale: CatPred is imperfect; underpredicted \(k_{\mathrm{cat}}\) overconstrains enzyme use in GECKO-style resource allocation. Mean + 1σ is a mild uncertainty-aware upper value (~68% one-sided under a normal assumption on \(\log_{10} k_{\mathrm{cat}}\)). More aggressive factors (e.g. 1.96) inflate linear \(k_{\mathrm{cat}}\) strongly because \(\sigma\) is uncalibrated (`mve_uncal_var`) and log-scaled; they are reserved for extreme sensitivity tests, not the main table.

**Uncertainty (`kcat_sd`, 1/s):** distance from the mean prediction to +1 SD on the log₁₀ scale, converted to linear units:

\[
k_{\mathrm{cat,\,sd}} = k_{\mathrm{mean}}\,\bigl(10^{\sigma_{\log_{10}}} - 1\bigr)
\]

Always computed from the ensemble mean / variance (independent of whether the point estimate used a multiplier).

**Flag (`sd_multiplier_applied`):** `True` iff `SD_MULTIPLIER ≠ 0`; `NA` for reactions without a filled kcat.

### Isozymes and complexes

- **OR (isozyme / single gene):** each sequence is a candidate; keep the candidate with **maximum** predicted kcat (and its `kcat_sd` and sequence).
- **AND (complex):** concatenate subunit sequences in `complex_genes` order; complex kcat = **max** subunit kcat; `kcat_sd` from the **same** max-kcat subunit; then OR across complexes by max kcat.
- Only `needs_kcat` rows contribute to Sequence / kcat / kcat_sd.
- Placeholder `uniprot_id` = `prot_<reaction_id>` (not necessarily a real UniProt accession).

### Output columns added

`uniprot_id`, `Sequence`, `kcat`, `kcat_sd`, `sd_multiplier_applied` (joined onto the reaction table).

---

## 6. Reproducibility checklist

1. `bash run_protein_pipeline.sh` (needs network: BiGG, UniProt, NCBI).
2. `python postfilter_huge_reaction_proteins.py`.
3. `python run_catpred.py` (GPU + catpred env).
4. `python build_reaction_table_kcat.py`.

Key parameters to log: iML1515 reaction-id source, `ORGANISM_FILTER`, CatPred checkpoint path, `SD_MULTIPLIER` (currently **1** → mean + 1 SD on log₁₀; **0** = ensemble mean only; **1.96** = approximate 95% upper bound for extreme sensitivity), BKMS cache path, conda envs.

---

## 7. Known gaps

- Heterologous reactions without sequence remain empty (`heterologous_missing_protein.csv`; e.g. ARSR, HHO34 as of last run).
- Reactions lacking valid substrate SMILES are skipped for CatPred.
- Native iML1515 enzyme kinetics are **not** predicted here (out of CatPred scope in this pipeline).
- Linear `kcat_sd` is a one-sided (+1 log₁₀-SD) conversion, not a full log-normal variance.