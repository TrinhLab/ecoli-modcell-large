#!/usr/bin/env python3
"""
End-to-end protein retrieval + table build.

Input: input/reaction_table_combined.csv
Filters:
  - Drop exchange reactions (id or bigg_id starts with EX_ or EXT_)
  - Retrieve proteins for all remaining reactions
  - CatPred / kcat input only for reactions NOT present in iML1515
    (iML1515 reactions are kept in protein tables with notes='in_iML1515')
  - EC fields may be lists / slash-comma separated / incomplete (e.g. 1.1.1.-);
    each token is queried individually on UniProt
  - Complementary proteins from protein_and_kcat/manual_curation/*.xlsx
    (filename starts with reaction id; multiple files allowed)

Usage:
  /path/to/gpy/bin/python run_protein_pipeline.py
"""

from __future__ import annotations

import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Set

import pandas as pd

KCAT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = KCAT_DIR.parent
INPUT_RXN = PROJECT_ROOT / "input" / "reaction_table_combined.csv"
OUT_RAW = KCAT_DIR / "output" / "retrieval_raw.csv"
MANUAL_CURATION_DIR = KCAT_DIR / "manual_curation"
# BiGG/NCBI can parallelize; UniProt is globally rate-limited inside retriever.
MAX_WORKERS = 2
# None = all organisms (heterologous pathway enzymes). BiGG still prefers iML1515 first.
ORGANISM_FILTER = None
IML_MODEL_ID = "iML1515"

sys.path.insert(0, str(KCAT_DIR))
from bigg_protein_retriever import (  # noqa: E402
    _self_test,
    get_all_reactions_with_proteins_parallel,
    load_bkms_table,
)
from build_protein_tables import (  # noqa: E402
    build_tables,
    load_smiles_map,
    write_tables,
)


def _is_exchange(reaction_id: str) -> bool:
    """True if reaction id is an exchange (EX_ / EXT_ prefix)."""
    rid = str(reaction_id or "").strip()
    return rid.startswith("EX_") or rid.startswith("EXT_")


def _effective_bigg_id(row: pd.Series) -> str:
    """BiGG query id for a table row. How: use bigg_id if set, else table id."""
    bigg = str(row.get("bigg_id", "") or "").strip()
    rid = str(row.get("id", "") or "").strip()
    if bigg and bigg.lower() != "nan":
        return bigg
    return rid


def load_iml1515_reaction_ids() -> Set[str]:
    """Load iML1515 reaction IDs from local CSV/JSON (no BiGG/cobra needed)."""
    candidates = [
        KCAT_DIR / "output" / "iML1515_reaction_ids.csv",
        PROJECT_ROOT / "parent-model-generation" / "reaction_list_iML1515.csv",
        PROJECT_ROOT / "parent-model-generation" / "iML1515.json",
    ]
    for path in candidates:
        if not path.exists():
            continue
        if path.suffix.lower() == ".csv":
            df = pd.read_csv(path)
            colmap = {c.lower(): c for c in df.columns}
            col = None
            for key in ("reaction_id", "id", "bigg_id", "rxn_id"):
                if key in colmap:
                    col = colmap[key]
                    break
            if col is None:
                col = df.columns[0]
            ids = set(df[col].astype(str).str.strip()) - {"", "nan"}
            print(f"Loaded {len(ids)} iML1515 IDs from {path}")
            return ids
        if path.suffix.lower() == ".json":
            import json

            data = json.loads(path.read_text())
            if isinstance(data, dict) and "reactions" in data:
                ids = {
                    str(r.get("id", "")).strip()
                    for r in data["reactions"]
                    if r.get("id")
                }
                print(f"Loaded {len(ids)} iML1515 IDs from {path}")
                # also write cache csv for next runs
                cache = KCAT_DIR / "output" / "iML1515_reaction_ids.csv"
                cache.parent.mkdir(parents=True, exist_ok=True)
                pd.DataFrame({"reaction_id": sorted(ids)}).to_csv(cache, index=False)
                return ids
    raise FileNotFoundError(
        "No local iML1515 reaction list found. Expected one of: "
        + ", ".join(str(p) for p in candidates)
    )


def main() -> None:
    print("=" * 72)
    print("Protein retrieval pipeline")
    print(f"UTC: {datetime.now(timezone.utc).isoformat()}")
    print(f"pandas: {pd.__version__}")
    print(f"input: {INPUT_RXN}")
    print(f"max_workers: {MAX_WORKERS}")
    print(f"organism_filter: {ORGANISM_FILTER}")
    print(f"kcat target: reactions NOT in {IML_MODEL_ID}")
    print(f"manual_curation: {MANUAL_CURATION_DIR}")
    print("BioCyc: skipped")
    print("=" * 72)

    _self_test()

    if not INPUT_RXN.exists():
        raise FileNotFoundError(f"Missing reaction table: {INPUT_RXN}")

    rxn_all = pd.read_csv(INPUT_RXN)
    if "id" not in rxn_all.columns:
        raise ValueError(f"{INPUT_RXN} must have column 'id'")

    # Drop exchanges on id or bigg_id
    ex_mask = rxn_all.apply(
        lambda r: _is_exchange(r.get("id", "")) or _is_exchange(r.get("bigg_id", "")),
        axis=1,
    )
    n_ex = int(ex_mask.sum())
    rxn = rxn_all.loc[~ex_mask].copy().reset_index(drop=True)
    print(f"Loaded {len(rxn_all)} reactions; dropped {n_ex} EX_/EXT_; keep {len(rxn)}")

    iml_ids = load_iml1515_reaction_ids()
    print(f"{IML_MODEL_ID} reactions: {len(iml_ids)}")

    rxn["query_id"] = rxn.apply(_effective_bigg_id, axis=1)
    rxn["in_iML1515"] = rxn["query_id"].isin(iml_ids) | rxn["id"].astype(str).isin(iml_ids)
    n_iml = int(rxn["in_iML1515"].sum())
    n_kcat = int((~rxn["in_iML1515"]).sum())
    print(f"in {IML_MODEL_ID}: {n_iml}; need kcat (not in model): {n_kcat}")

    # notes flag for downstream
    def _note(row: pd.Series) -> str:
        base = str(row.get("notes", "") or "").strip()
        if str(base).lower() in ("nan", "none"):
            base = ""
        tag = "in_iML1515" if row["in_iML1515"] else "needs_kcat"
        if base and tag in base:
            return base
        return f"{base}; {tag}".strip("; ") if base else tag

    rxn["notes"] = rxn.apply(_note, axis=1)

    reaction_ids = rxn["query_id"].tolist()
    # Manual Excel filenames use table `id` (and often equal query_id)
    manual_match_ids = [
        [str(row["id"]), str(row["query_id"])] for _, row in rxn.iterrows()
    ]
    rhea_ids = [str(x) if pd.notna(x) else "" for x in rxn.get("rhea_id", [""] * len(rxn))]
    ec_numbers = [
        str(x) if pd.notna(x) else "" for x in rxn.get("ec_number", [""] * len(rxn))
    ]
    kegg_ids = [str(x) if pd.notna(x) else "" for x in rxn.get("kegg_id", [""] * len(rxn))]
    pmids = [str(x) if pd.notna(x) else "" for x in rxn.get("pmid", [""] * len(rxn))]

    bkms = load_bkms_table()
    print(f"BKMS rows: {len(bkms)}")
    n_manual_files = (
        len(list(MANUAL_CURATION_DIR.glob("*.xlsx"))) + len(list(MANUAL_CURATION_DIR.glob("*.xls")))
        if MANUAL_CURATION_DIR.is_dir()
        else 0
    )
    print(f"manual_curation Excel files: {n_manual_files}")

    retrieval = get_all_reactions_with_proteins_parallel(
        reaction_ids=reaction_ids,
        rhea_ids=rhea_ids,
        ec_numbers=ec_numbers,
        kegg_ids=kegg_ids,
        pmids=pmids,
        output_file=str(OUT_RAW),
        organism_filter=ORGANISM_FILTER,
        max_workers=MAX_WORKERS,
        bkms_df=bkms,
        manual_curation_dir=MANUAL_CURATION_DIR,
        manual_match_ids=manual_match_ids,
    )

    # Map query_id / bigg_id back to table id
    id_by_query = {}
    for _, row in rxn.iterrows():
        rid = str(row["id"])
        id_by_query[rid] = rid
        id_by_query[str(row["query_id"])] = rid

    retrieval = retrieval.copy()
    retrieval["reaction_id"] = retrieval["reaction_id"].map(
        lambda x: id_by_query.get(str(x), str(x))
    )

    # Attach in_iML1515 for catpred filtering
    iml_by_id = dict(zip(rxn["id"].astype(str), rxn["in_iML1515"].astype(bool)))
    needs_kcat_ids = {i for i, flag in iml_by_id.items() if not flag}

    smi_map = load_smiles_map()
    print(f"SMILES map size: {len(smi_map)}")
    reaction_gpr, protein_table, protein_reaction, catpred_input = build_tables(
        retrieval,
        rxn,
        smi_map,
        needs_kcat_ids=needs_kcat_ids,
    )
    write_tables(
        reaction_gpr,
        protein_table,
        protein_reaction,
        catpred_input,
        KCAT_DIR,
        reaction_table=rxn,
    )
    print(f"CatPred rows (non-{IML_MODEL_ID} only): {len(catpred_input)}")
    print("Done.")


if __name__ == "__main__":
    main()
