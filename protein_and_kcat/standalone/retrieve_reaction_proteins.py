#!/usr/bin/env python3
"""
Standalone reaction -> protein sequence retrieval.

Share this folder (`standalone/`) with a collaborator. Give a reaction CSV as
`--input`; sequences are written to `--output`.

Dependencies: pandas, requests, biopython, openpyxl (only if using manual_curation/*.xlsx)
Optional: BKMS table under data/Reactions_BKMS.tsv (or --bkms-tsv / --bkms-tar)

Input CSV columns (case-insensitive aliases accepted):
  required: id  (or reaction_id / bigg_id)
  optional: bigg_id, rhea_id, ec_number, kegg_id, pmid, name, rxn_str, notes

Search per reaction (all sources merged; deduped by sequence):
  BiGG GPR -> AA, Rhea->UniProt, EC->UniProt, PMID->NCBI, optional manual Excel

Examples:
  python retrieve_reaction_proteins.py --input example_input.csv --output results/proteins.csv
  python retrieve_reaction_proteins.py -i my_rxns.csv -o out.csv --organism "Escherichia coli" --workers 2
  python retrieve_reaction_proteins.py -i my_rxns.csv -o out.csv --drop-exchange --ncbi-email you@univ.edu
"""

from __future__ import annotations

import argparse
import os
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Optional

import pandas as pd

STANDALONE_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(STANDALONE_DIR))

from protein_retriever_core import (  # noqa: E402
    RESULT_COLUMNS,
    _self_test,
    get_all_reactions_with_proteins_parallel,
    load_bkms_table,
)


COL_ALIASES = {
    "id": ("id", "reaction_id", "rxn_id"),
    "bigg_id": ("bigg_id", "bigg"),
    "rhea_id": ("rhea_id", "rhea"),
    "ec_number": ("ec_number", "ec", "ec_numbers"),
    "kegg_id": ("kegg_id", "kegg"),
    "pmid": ("pmid", "pubmed_id", "pubmed"),
    "name": ("name", "reaction_name"),
    "rxn_str": ("rxn_str", "reaction_string", "reaction"),
}


def _resolve_col(df: pd.DataFrame, logical: str) -> Optional[str]:
    """Map logical column name to actual CSV column (case-insensitive)."""
    lower = {c.lower(): c for c in df.columns}
    for alias in COL_ALIASES[logical]:
        if alias.lower() in lower:
            return lower[alias.lower()]
    return None


def _cell(series: pd.Series, col: Optional[str]) -> str:
    if col is None or col not in series.index:
        return ""
    val = series[col]
    if pd.isna(val):
        return ""
    s = str(val).strip()
    return "" if s.lower() in ("nan", "none") else s


def _is_exchange(reaction_id: str) -> bool:
    rid = str(reaction_id or "").strip()
    return rid.startswith("EX_") or rid.startswith("EXT_")


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Retrieve protein AA sequences for reactions listed in a CSV."
    )
    p.add_argument(
        "--input", "-i",
        required=True,
        type=Path,
        help="Input reaction CSV (must have id / reaction_id / bigg_id).",
    )
    p.add_argument(
        "--output", "-o",
        type=Path,
        default=STANDALONE_DIR / "output" / "retrieval_raw.csv",
        help="Output CSV path (default: output/retrieval_raw.csv).",
    )
    p.add_argument(
        "--organism",
        default=None,
        help='Optional organism filter substring, e.g. "Escherichia coli". Default: all.',
    )
    p.add_argument(
        "--workers",
        type=int,
        default=2,
        help="Parallel workers (UniProt is rate-limited; keep low). Default: 2.",
    )
    p.add_argument(
        "--drop-exchange",
        action="store_true",
        help="Drop reactions whose id/bigg_id starts with EX_ or EXT_.",
    )
    p.add_argument(
        "--manual-curation-dir",
        type=Path,
        default=STANDALONE_DIR / "manual_curation",
        help="Folder of UniProt-export Excel files named <reaction_id>*.xlsx.",
    )
    p.add_argument(
        "--bkms-tsv",
        type=Path,
        default=None,
        help="Optional BKMS Reactions TSV for EC/KEGG enrichment.",
    )
    p.add_argument(
        "--bkms-tar",
        type=Path,
        default=None,
        help="Optional BKMS tar.gz if TSV not present.",
    )
    p.add_argument(
        "--no-bkms",
        action="store_true",
        help="Skip BKMS enrichment even if data files exist.",
    )
    p.add_argument(
        "--ncbi-email",
        default=None,
        help="NCBI Entrez email (or set env NCBI_EMAIL). Required for PMID/NCBI fallback.",
    )
    p.add_argument(
        "--skip-self-test",
        action="store_true",
        help="Skip offline sanity checks at startup.",
    )
    return p.parse_args()


def main() -> None:
    args = parse_args()
    if args.ncbi_email:
        os.environ["NCBI_EMAIL"] = args.ncbi_email
        from Bio import Entrez

        Entrez.email = args.ncbi_email

    print("=" * 72)
    print("Standalone protein retrieval")
    print(f"UTC: {datetime.now(timezone.utc).isoformat()}")
    print(f"pandas: {pd.__version__}")
    print(f"input: {args.input}")
    print(f"output: {args.output}")
    print(f"workers: {args.workers}")
    print(f"organism_filter: {args.organism}")
    print("=" * 72)

    if not args.skip_self_test:
        _self_test()

    if not args.input.exists():
        raise FileNotFoundError(f"Input CSV not found: {args.input}")

    rxn_all = pd.read_csv(args.input)
    id_col = _resolve_col(rxn_all, "id")
    bigg_col = _resolve_col(rxn_all, "bigg_id")
    if id_col is None and bigg_col is None:
        raise ValueError(
            f"{args.input} must have a column named one of: "
            f"{COL_ALIASES['id']} or {COL_ALIASES['bigg_id']}"
        )
    # Prefer explicit id; else bigg_id as table id
    if id_col is None:
        id_col = bigg_col
        print(f"NOTE: using '{bigg_col}' as reaction id column")

    rhea_col = _resolve_col(rxn_all, "rhea_id")
    ec_col = _resolve_col(rxn_all, "ec_number")
    kegg_col = _resolve_col(rxn_all, "kegg_id")
    pmid_col = _resolve_col(rxn_all, "pmid")

    rxn = rxn_all.copy()
    if args.drop_exchange:
        ex_mask = rxn.apply(
            lambda r: _is_exchange(_cell(r, id_col)) or _is_exchange(_cell(r, bigg_col)),
            axis=1,
        )
        n_ex = int(ex_mask.sum())
        rxn = rxn.loc[~ex_mask].copy().reset_index(drop=True)
        print(f"Dropped {n_ex} EX_/EXT_ reactions; keep {len(rxn)}")
    else:
        print(f"Loaded {len(rxn)} reactions")

    if len(rxn) == 0:
        raise ValueError("No reactions left to query after filtering.")

    # Query BiGG with bigg_id if set, else table id
    query_ids = []
    table_ids = []
    for _, row in rxn.iterrows():
        tid = _cell(row, id_col)
        bigg = _cell(row, bigg_col)
        query_ids.append(bigg if bigg else tid)
        table_ids.append(tid if tid else bigg)

    rhea_ids = [_cell(row, rhea_col) for _, row in rxn.iterrows()]
    ec_numbers = [_cell(row, ec_col) for _, row in rxn.iterrows()]
    kegg_ids = [_cell(row, kegg_col) for _, row in rxn.iterrows()]
    pmids = [_cell(row, pmid_col) for _, row in rxn.iterrows()]
    manual_match_ids = [[tid, qid] for tid, qid in zip(table_ids, query_ids)]

    bkms_df = None
    if not args.no_bkms:
        try:
            bkms_df = load_bkms_table(tar_path=args.bkms_tar, cache_path=args.bkms_tsv)
            print(f"BKMS rows: {len(bkms_df)}")
        except FileNotFoundError as e:
            print(f"BKMS skipped ({e})")

    manual_dir = args.manual_curation_dir
    if manual_dir.is_dir():
        n_manual = len(list(manual_dir.glob("*.xlsx"))) + len(list(manual_dir.glob("*.xls")))
        print(f"manual_curation Excel files: {n_manual} in {manual_dir}")
    else:
        print(f"manual_curation dir missing ({manual_dir}); continuing without")
        manual_dir = None

    args.output.parent.mkdir(parents=True, exist_ok=True)
    retrieval = get_all_reactions_with_proteins_parallel(
        reaction_ids=query_ids,
        rhea_ids=rhea_ids,
        ec_numbers=ec_numbers,
        kegg_ids=kegg_ids,
        pmids=pmids,
        output_file=str(args.output),
        organism_filter=args.organism,
        max_workers=args.workers,
        bkms_df=bkms_df,
        manual_curation_dir=manual_dir,
        manual_match_ids=manual_match_ids,
    )

    # Map query ids back to table ids when they differ
    id_by_query = {}
    for tid, qid in zip(table_ids, query_ids):
        id_by_query[qid] = tid
        id_by_query[tid] = tid
    retrieval = retrieval.copy()
    retrieval["reaction_id"] = retrieval["reaction_id"].map(
        lambda x: id_by_query.get(str(x), str(x))
    )
    for c in RESULT_COLUMNS:
        if c not in retrieval.columns:
            retrieval[c] = ""
    retrieval = retrieval[RESULT_COLUMNS]
    retrieval.to_csv(args.output, index=False)

    n_with_seq = int((retrieval["sequence_length"].fillna(0).astype(int) > 0).sum())
    n_rxn = retrieval["reaction_id"].nunique()
    print(f"Done: {n_with_seq} sequence rows across {n_rxn} reactions -> {args.output}")


if __name__ == "__main__":
    main()
