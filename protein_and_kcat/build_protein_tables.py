"""
Build reaction_gpr_table, protein_table, protein_reaction, and CatPred input.

SMILES convention (CatPred-compatible):
  - substrate / product metabolite IDs: semicolon-separated ('; '; ')
  - substrate_smiles / product_smiles: same order, semicolon-separated
  - catpred SMILES column: substrate SMILES joined with '.' (multi-molecule)

Assumptions:
  - Coefficients stripped from rxn_str tokens.
  - Compartment suffixes (_c, _e, ...) stripped for SMILES lookup.
  - Cofactors / metals / ions excluded from substrate and product lists
    (same blocklist spirit as helper_kcat_retrieve._RPS_COFACTORS).
  - CatPred input uses remaining non-empty substrate SMILES joined by '.'.
  - SMILES must parse with RDKit; missing/invalid mets are logged to
    output/smiles_validation_log.csv.
"""

from __future__ import annotations

import re
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import pandas as pd
from rdkit import Chem
from rdkit import RDLogger

# Quiet RDKit parse noise; we log failures ourselves.
RDLogger.DisableLog("rdApp.*")

KCAT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = KCAT_DIR.parent
INPUT_DIR = PROJECT_ROOT / "input"

_ARROW_RE = re.compile(r"\s*(<=>|<->|<=|=>|->|-->|=)\s*")
_COEFF_RE = re.compile(r"^\s*(?:\(?\s*[-+]?\d*\.?\d+(?:/\d+)?\s*\)?\s+)?(.+?)\s*$")
_COMP_RE = re.compile(r"(_[a-zA-Z]\d*|\[[a-zA-Z]\d*\])$")
_METAL_RE = re.compile(r"^(mg|ca|zn|fe|cu|ni|mn|na|k|cl)\d*[+-]?\d*$")

# Cofactors / ions / metals ignored for substrate & product SMILES (CatPred).
_COFACTORS: set = {
    "h2o",
    "h",
    "h+",
    "oh",
    "oh-",
    "o2",
    "nad",
    "nadh",
    "nad+",
    "nadp",
    "nadph",
    "nadp+",
    "atp",
    "adp",
    "amp",
    "ump",
    "ctp",
    "gtp",
    "gdp",
    "gmp",
    "datp",
    "dadp",
    "damp",
    "dtp",
    "dgtp",
    "dgdp",
    "dgmp",
    "dutp",
    "dump",
    "coa",
    # note: accoa / aacoa are acyl-CoA pathway metabolites, NOT generic cofactors
    "fad",
    "fadh2",
    "fadh",
    "fmn",
    "fmnh2",
    "fmnh",
    "flxr",
    "flxso",  # flavodoxin red/ox
    "pi",
    "ppi",
    "hpo4",
    "h2po4",
    "po4",
    "hco3",
    "co2",
    "co3",
    "so3",
    "so4",
    "h2s",
    "hs",
    "nh3",
    "nh4",
    "no3",
    "no2",
    "no",
    "mg2+",
    "ca2+",
    "zn2+",
    "fe2+",
    "fe3+",
    "cu2+",
    "ni2+",
    "co2+",
    "mg",
    "ca",
    "zn",
    "fe",
    "cu",
    "ni",
    "mn",
    "na1",
    "k",
    "cl",
}


def _strip_compartment(met_id: str) -> str:
    """Remove BiGG compartment suffix (_c, _e, ...). How: regex strip trailing _[a-z]."""
    return _COMP_RE.sub("", str(met_id).strip())


def is_cofactor(met_id: str) -> bool:
    """True if compartment-stripped met is a cofactor/ion/metal to ignore."""
    norm = _strip_compartment(met_id).lower().strip()
    if norm in _COFACTORS:
        return True
    if _METAL_RE.fullmatch(norm):
        return True
    return False


def _parse_side(side_text: str) -> List[str]:
    """Parse one side of a reaction string into metabolite ids (coeffs dropped)."""
    mets: List[str] = []
    for part in side_text.split("+"):
        part = part.strip()
        if not part:
            continue
        m = _COEFF_RE.match(part)
        token = m.group(1).strip("()").strip() if m else part.strip("()").strip()
        if token:
            mets.append(_strip_compartment(token))
    return mets


def detect_arrow(rxn: str) -> Tuple[str, str, str]:
    """Split reaction into (lhs, arrow, rhs). How: first match of <=> / => / --> / etc."""
    m = _ARROW_RE.search(rxn)
    if not m:
        return "", "", ""
    return rxn[: m.start()].strip(), m.group(0).strip(), rxn[m.end() :].strip()


def parse_substrates_products(
    rxn_str: str, drop_cofactors: bool = True
) -> Tuple[List[str], List[str]]:
    """Forward-direction substrates/products (lhs/rhs). Empty if unparseable.

    If drop_cofactors, exclude cofactors/metals/ions from both sides.
    """
    if rxn_str is None or (isinstance(rxn_str, float) and pd.isna(rxn_str)):
        return [], []
    text = str(rxn_str).strip()
    if not text:
        return [], []
    lhs, arrow, rhs = detect_arrow(text)
    if not arrow:
        return [], []
    lhs_mets = _parse_side(lhs)
    rhs_mets = _parse_side(rhs)
    if arrow == "<=":
        subs, prods = rhs_mets, lhs_mets
    else:
        subs, prods = lhs_mets, rhs_mets
    if drop_cofactors:
        subs = [m for m in subs if not is_cofactor(m)]
        prods = [m for m in prods if not is_cofactor(m)]
    return subs, prods


def load_smiles_map(
    smiles_table: Path = KCAT_DIR / "smiles_table.csv",
    combined_smiles: Path = KCAT_DIR / "metabolite_table_combined_smiles.csv",
    require_rdkit: bool = True,
) -> Dict[str, str]:
    """Load met_id -> SMILES. If require_rdkit, drop strings RDKit cannot parse."""
    smi_map: Dict[str, str] = {}
    invalid_rows: List[dict] = []

    def _ingest(df: pd.DataFrame, source: str) -> None:
        id_col = next((c for c in ("id", "bigg_id", "met_id") if c in df.columns), None)
        smi_col = next(
            (c for c in ("smiles", "SMILES", "canonical_smiles") if c in df.columns),
            None,
        )
        if id_col is None or smi_col is None:
            return
        for _, row in df.iterrows():
            mid = str(row.get(id_col, "") or "").strip()
            smi = str(row.get(smi_col, "") or "").strip()
            if not mid or not smi or smi.lower() in ("", "nan", "none"):
                continue
            if require_rdkit and not rdkit_valid_smiles(smi):
                invalid_rows.append(
                    {
                        "met_id": mid,
                        "smiles": smi,
                        "status": "invalid_rdkit",
                        "source_file": source,
                    }
                )
                continue
            smi_map[mid] = smi
            smi_map[_strip_compartment(mid)] = smi

    for path in (combined_smiles, smiles_table):
        if path.exists():
            _ingest(pd.read_csv(path), path.name)

    if invalid_rows:
        print(
            f"RDKit rejected {len(invalid_rows)} SMILES entries from lookup tables "
            f"({len({r['met_id'] for r in invalid_rows})} unique met_ids):"
        )
        for r in sorted(invalid_rows, key=lambda x: x["met_id"]):
            print(f"  INVALID_RDKIT  met={r['met_id']}  source={r['source_file']}  smiles={r['smiles']!r}")

    return smi_map


def rdkit_valid_smiles(smi: str) -> bool:
    """True if RDKit can parse *smi* (supports multi-component via '.')."""
    if not smi or str(smi).strip().lower() in ("", "nan", "none"):
        return False
    mol = Chem.MolFromSmiles(str(smi).strip())
    return mol is not None


def ids_to_smiles(met_ids: List[str], smi_map: Dict[str, str]) -> List[str]:
    """Map met IDs to SMILES; empty string if missing or RDKit-invalid."""
    out: List[str] = []
    for mid in met_ids:
        smi = smi_map.get(mid) or smi_map.get(_strip_compartment(mid)) or ""
        if smi and not rdkit_valid_smiles(smi):
            smi = ""
        out.append(smi)
    return out


def join_semi(items: List[str]) -> str:
    """Join strings with '; ' for table cells."""
    return "; ".join(items)


def audit_smiles_for_protein_reaction(
    protein_reaction: pd.DataFrame,
    log_path: Optional[Path] = None,
) -> pd.DataFrame:
    """Log metabolites lacking a valid RDKit SMILES (missing or invalid).

    Returns a DataFrame with columns:
      met_id, side, status, smiles, reaction_ids, n_rows
    """
    records: Dict[Tuple[str, str, str], dict] = {}

    def _note(met_id: str, side: str, status: str, smiles: str, rid: str) -> None:
        key = (met_id, side, status)
        if key not in records:
            records[key] = {
                "met_id": met_id,
                "side": side,
                "status": status,
                "smiles": smiles,
                "reaction_ids": set(),
                "n_rows": 0,
            }
        records[key]["reaction_ids"].add(str(rid))
        records[key]["n_rows"] += 1

    for _, row in protein_reaction.iterrows():
        rid = row.get("id", "")
        for side, id_col, smi_col in (
            ("substrate", "substrate", "substrate_smiles"),
            ("product", "product", "product_smiles"),
        ):
            ids = [x.strip() for x in str(row.get(id_col, "") or "").split(";") if x.strip()]
            raw = str(row.get(smi_col, "") or "").strip()
            if not ids:
                continue
            if not raw or raw.lower() == "nan":
                smis = [""] * len(ids)
            else:
                smis = [x.strip() for x in raw.split(";")]
                if len(smis) < len(ids):
                    smis += [""] * (len(ids) - len(smis))
            for mid, smi in zip(ids, smis):
                if not smi:
                    _note(mid, side, "missing", "", rid)
                elif not rdkit_valid_smiles(smi):
                    _note(mid, side, "invalid_rdkit", smi, rid)

    rows = []
    for rec in records.values():
        rows.append(
            {
                "met_id": rec["met_id"],
                "side": rec["side"],
                "status": rec["status"],
                "smiles": rec["smiles"],
                "n_rows": rec["n_rows"],
                "reaction_ids": ";".join(sorted(rec["reaction_ids"])),
            }
        )
    audit = pd.DataFrame(
        rows,
        columns=["met_id", "side", "status", "smiles", "n_rows", "reaction_ids"],
    )
    if len(audit):
        audit = audit.sort_values(["status", "side", "met_id"]).reset_index(drop=True)

    print("=" * 72)
    print("SMILES audit (non-cofactor mets in protein_reaction)")
    if audit.empty:
        print("OK: every substrate/product has an RDKit-valid SMILES.")
    else:
        print(f"PROBLEMS: {len(audit)} met_id/side/status issues")
        for _, r in audit.iterrows():
            print(
                f"  {r['status']:14s}  side={r['side']:9s}  met={r['met_id']:20s}  "
                f"n_rows={r['n_rows']}  rxns={r['reaction_ids']}  smiles={r['smiles']!r}"
            )
    print("=" * 72)

    if log_path is not None:
        log_path.parent.mkdir(parents=True, exist_ok=True)
        audit.to_csv(log_path, index=False)
        print(f"Wrote SMILES audit log: {log_path}")

    return audit


def build_tables(
    retrieval_df: pd.DataFrame,
    reaction_table: pd.DataFrame,
    smi_map: Dict[str, str],
    needs_kcat_ids: Optional[set] = None,
) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Return reaction_gpr, protein_table, protein_reaction, catpred_input.

    Args:
        needs_kcat_ids: reaction table ids that need CatPred kcat (not in iML1515).
            If None, all protein_reaction rows with SMILES go to catpred_input.
    """
    rxn_meta = reaction_table.copy()
    if "id" not in rxn_meta.columns:
        raise ValueError("reaction_table must have column 'id'")
    needs_kcat_ids = set(needs_kcat_ids) if needs_kcat_ids is not None else None

    # --- reaction_gpr_table: one row per reaction_id (prefer BiGG rows with seq) ---
    gpr_rows = []
    for rid, grp in retrieval_df.groupby("reaction_id", sort=False):
        with_seq = grp[grp["sequence_length"].fillna(0).astype(int) > 0]
        use = with_seq if len(with_seq) else grp
        prefer = use[use["source"].isin(["BiGG", "NCBI"])]
        row0 = (prefer if len(prefer) else use).iloc[0]
        meta = rxn_meta.loc[rxn_meta["id"] == rid]
        rxn_str = (
            str(meta.iloc[0]["rxn_str"])
            if len(meta) and "rxn_str" in meta.columns
            else str(row0.get("reaction_string", "") or "")
        )
        notes = ""
        if len(meta) and "notes" in meta.columns:
            notes = str(meta.iloc[0].get("notes", "") or "")
            if notes.lower() in ("nan", "none"):
                notes = ""
        if str(row0.get("gpr_relation", "")) == "and":
            notes = (notes + "; multi-subunit complex").strip("; ")
        gpr_rows.append(
            {
                "id": rid,
                "rxn_str": rxn_str,
                "gpr": row0.get("gpr_original", "") or row0.get("gene_ids_used", ""),
                "organism": row0.get("organism", ""),
                "bigg_model": row0.get("model_id", ""),
                "source": row0.get("source", ""),
                "needs_kcat": (str(rid) in needs_kcat_ids) if needs_kcat_ids is not None else True,
                "notes": notes,
            }
        )
    reaction_gpr = pd.DataFrame(gpr_rows)

    # --- protein_table: unique gene -> sequence (also drop identical sequences) ---
    prot = retrieval_df[
        (retrieval_df["gene_ids_used"].astype(str).str.strip() != "")
        & (retrieval_df["sequence_length"].fillna(0).astype(int) > 0)
    ][["gene_ids_used", "protein_sequence"]].copy()
    prot["protein_sequence"] = prot["protein_sequence"].astype(str).str.strip().str.upper()
    prot = prot.drop_duplicates(subset=["gene_ids_used"]).drop_duplicates(
        subset=["protein_sequence"]
    )
    protein_table = prot.rename(
        columns={"gene_ids_used": "gene_id", "protein_sequence": "Sequence"}
    )

    # --- protein_reaction: one row per unique (reaction, sequence) ---
    combined_rows = []
    pdb_i = 1
    seen_rxn_seq: set = set()
    for _, row in retrieval_df.iterrows():
        seq = str(row.get("protein_sequence", "") or "").strip()
        if not seq or int(row.get("sequence_length", 0) or 0) <= 0:
            continue
        rid = row["reaction_id"]
        seq_key = (str(rid), seq.upper())
        if seq_key in seen_rxn_seq:
            continue
        seen_rxn_seq.add(seq_key)
        meta = rxn_meta.loc[rxn_meta["id"] == rid]
        rxn_str = (
            str(meta.iloc[0]["rxn_str"])
            if len(meta) and "rxn_str" in meta.columns
            else str(row.get("reaction_string", "") or "")
        )
        notes = ""
        if len(meta) and "notes" in meta.columns:
            notes = str(meta.iloc[0].get("notes", "") or "")
            if notes.lower() in ("nan", "none"):
                notes = ""
        needs_kcat = (str(rid) in needs_kcat_ids) if needs_kcat_ids is not None else True
        subs, prods = parse_substrates_products(rxn_str)
        sub_smi = ids_to_smiles(subs, smi_map)
        prod_smi = ids_to_smiles(prods, smi_map)
        pdbpath = f"P{pdb_i}"
        pdb_i += 1
        combined_rows.append(
            {
                "id": rid,
                "rxn_str": rxn_str,
                "substrate": join_semi(subs),
                "substrate_smiles": join_semi(sub_smi),
                "product": join_semi(prods),
                "product_smiles": join_semi(prod_smi),
                "Sequence": seq,
                "gene_locus": row.get("gene_ids_used", ""),
                "pdbpath": pdbpath,
                "organism": row.get("organism", ""),
                "source": row.get("source", ""),
                "isozyme_index": row.get("isozyme_index", ""),
                "complex_genes": row.get("complex_genes", ""),
                "needs_kcat": needs_kcat,
                "notes": notes,
            }
        )
    protein_reaction = pd.DataFrame(combined_rows)

    # --- catpred input: only needs_kcat rows; SMILES = '.' join ---
    # Require every substrate component to be present and RDKit-valid.
    cat_rows = []
    n_cat_skip = 0
    for _, r in protein_reaction.iterrows():
        if needs_kcat_ids is not None and not bool(r.get("needs_kcat", True)):
            continue
        ids = [p.strip() for p in str(r.get("substrate", "") or "").split(";") if p.strip()]
        parts = [p.strip() for p in str(r.get("substrate_smiles", "") or "").split(";")]
        if len(parts) < len(ids):
            parts += [""] * (len(ids) - len(parts))
        parts = parts[: len(ids)]
        if not ids or any(not p or not rdkit_valid_smiles(p) for p in parts):
            n_cat_skip += 1
            continue
        combined = ".".join(parts)
        if not rdkit_valid_smiles(combined):
            n_cat_skip += 1
            print(
                f"  CATPRED_SKIP  rdn={r.get('id')} pdb={r.get('pdbpath')} "
                f"combined_SMILES_invalid={combined!r}"
            )
            continue
        cat_rows.append(
            {
                "SMILES": combined,
                "sequence": r["Sequence"],
                "pdbpath": r["pdbpath"],
            }
        )
    if n_cat_skip:
        print(f"CatPred skipped {n_cat_skip} rows (missing/invalid substrate SMILES)")
    catpred_input = pd.DataFrame(cat_rows).drop_duplicates().reset_index(drop=True)
    return reaction_gpr, protein_table, protein_reaction, catpred_input


def log_heterologous_missing_protein(
    reaction_gpr: pd.DataFrame,
    protein_reaction: pd.DataFrame,
    reaction_table: Optional[pd.DataFrame] = None,
    out_path: Optional[Path] = None,
) -> pd.DataFrame:
    """Log heterologous (needs_kcat) reactions with no protein / sequence.

    Writes CSV with reason: Not found | BiGG_no_GPR | empty_gpr | no_sequence.
    Exchange reactions (EX_/EXT_) are never included in reaction_gpr from the
    pipeline, so they are not logged here.
    """
    if out_path is None:
        out_path = KCAT_DIR / "heterologous_missing_protein.csv"
    if reaction_gpr is None or len(reaction_gpr) == 0:
        empty = pd.DataFrame(
            columns=[
                "id",
                "name",
                "rxn_str",
                "ec_number",
                "rhea_id",
                "pmid",
                "gpr",
                "source",
                "organism",
                "needs_kcat",
                "reason",
                "notes",
            ]
        )
        out_path.parent.mkdir(parents=True, exist_ok=True)
        empty.to_csv(out_path, index=False)
        return empty

    gpr = reaction_gpr.copy()
    need = gpr["needs_kcat"].astype(bool) if "needs_kcat" in gpr.columns else pd.Series(True, index=gpr.index)
    ids_with_seq: set = set()
    if protein_reaction is not None and len(protein_reaction):
        seq = protein_reaction["Sequence"].fillna("").astype(str).str.strip()
        ids_with_seq = set(
            protein_reaction.loc[seq.ne("") & seq.str.lower().ne("nan"), "id"].astype(str)
        )

    rows = []
    for _, r in gpr.loc[need].iterrows():
        rid = str(r["id"])
        if rid.startswith(("EX_", "EXT_")):
            continue
        source = str(r.get("source", "") or "").strip()
        gpr_str = str(r.get("gpr", "") or "").strip()
        if gpr_str.lower() in ("nan", "none"):
            gpr_str = ""
        has_seq = rid in ids_with_seq
        if has_seq:
            continue
        if source == "Not found":
            reason = "Not found"
        elif source == "BiGG_no_GPR":
            reason = "BiGG_no_GPR"
        elif not gpr_str:
            reason = "empty_gpr"
        else:
            reason = "no_sequence"
        rows.append(
            {
                "id": rid,
                "rxn_str": r.get("rxn_str", ""),
                "gpr": gpr_str,
                "source": source,
                "organism": r.get("organism", ""),
                "needs_kcat": True,
                "reason": reason,
                "notes": r.get("notes", ""),
            }
        )
    miss = pd.DataFrame(rows)
    if reaction_table is not None and len(miss) and "id" in reaction_table.columns:
        meta_cols = [c for c in ("name", "ec_number", "rhea_id", "pmid", "kegg_id", "bigg_id") if c in reaction_table.columns]
        if meta_cols:
            miss = miss.merge(reaction_table[["id"] + meta_cols], on="id", how="left")
            # stable column order
            front = ["id", "name", "rxn_str", "ec_number", "rhea_id", "pmid", "kegg_id", "bigg_id"]
            front = [c for c in front if c in miss.columns]
            rest = [c for c in miss.columns if c not in front]
            miss = miss[front + rest]

    out_path.parent.mkdir(parents=True, exist_ok=True)
    miss.to_csv(out_path, index=False)
    print(f"heterologous_missing_protein: {len(miss)} rows -> {out_path}")
    return miss


def write_tables(
    reaction_gpr: pd.DataFrame,
    protein_table: pd.DataFrame,
    protein_reaction: pd.DataFrame,
    catpred_input: pd.DataFrame,
    out_dir: Path = KCAT_DIR,
    reaction_table: Optional[pd.DataFrame] = None,
) -> None:
    """Write pipeline CSVs under out_dir and log heterologous missing proteins."""
    out_dir.mkdir(parents=True, exist_ok=True)
    reaction_gpr.to_csv(out_dir / "reaction_gpr_table.csv", index=False)
    protein_table.to_csv(out_dir / "protein_table.csv", index=False)
    protein_reaction.to_csv(out_dir / "protein_reaction.csv", index=False)
    catpred_input.to_csv(out_dir / "catpred_input_combined_reactants.csv", index=False)
    print(f"reaction_gpr_table: {len(reaction_gpr)} rows")
    print(f"protein_table: {len(protein_table)} rows")
    print(f"protein_reaction: {len(protein_reaction)} rows")
    print(f"catpred_input_combined_reactants: {len(catpred_input)} rows")
    log_heterologous_missing_protein(
        reaction_gpr,
        protein_reaction,
        reaction_table=reaction_table,
        out_path=out_dir / "heterologous_missing_protein.csv",
    )

    def _complete(row) -> bool:
        ids = [x.strip() for x in str(row["substrate"]).split(";") if x.strip()]
        smis = [x.strip() for x in str(row["substrate_smiles"]).split(";")]
        if not ids:
            return False
        if len(smis) != len(ids):
            return False
        return all(s and rdkit_valid_smiles(s) for s in smis)

    if len(protein_reaction):
        n_ok = int(protein_reaction.apply(_complete, axis=1).sum())
        print(
            f"protein_reaction rows with full RDKit-valid substrate SMILES: "
            f"{n_ok}/{len(protein_reaction)}"
        )
    audit_smiles_for_protein_reaction(
        protein_reaction,
        log_path=out_dir / "output" / "smiles_validation_log.csv",
    )
