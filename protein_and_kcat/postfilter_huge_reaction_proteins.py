#!/usr/bin/env python3
"""Post-filter huge reaction protein sets without re-running retrieval.

For reactions with > HUGE_THRESHOLD proteins in protein_reaction.csv:
  1) Keep only Bacteria + Fungi (drop other Eukaryota / Archaea / unknown)
  2) If still > HUGE_THRESHOLD: keep first MAX_PER_KINGDOM bacteria
     and first MAX_PER_KINGDOM fungi (file order = retrieval order)

Writes backups under output/pre_euk_filter/, then updates:
  - protein_reaction.csv
  - protein_table.csv
  - catpred_input_combined_reactants.csv
  - heterologous_missing_protein.csv (recomputed)
Does NOT modify output/retrieval_raw.csv (raw archive).

Organism kingdom via local NCBI taxdump (names.dmp + nodes.dmp) — no API.
"""

from __future__ import annotations

import json
import re
import shutil
from datetime import datetime, timezone
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple

import pandas as pd

KCAT_DIR = Path(__file__).resolve().parent
PROTEIN_REACTION = KCAT_DIR / "protein_reaction.csv"
PROTEIN_TABLE = KCAT_DIR / "protein_table.csv"
REACTION_GPR = KCAT_DIR / "reaction_gpr_table.csv"
CATPRED_OUT = KCAT_DIR / "catpred_input_combined_reactants.csv"
BACKUP_DIR = KCAT_DIR / "output" / "pre_euk_filter"
ORG_CACHE = KCAT_DIR / "output" / "organism_kingdom_cache.json"
FILTER_LOG = KCAT_DIR / "output" / "huge_reaction_euk_filter_log.csv"
TAXDUMP_DIR = KCAT_DIR / "output" / "ncbi_taxdump"
NAMES_DMP = TAXDUMP_DIR / "names.dmp"
NODES_DMP = TAXDUMP_DIR / "nodes.dmp"

HUGE_THRESHOLD = 1000
MAX_PER_KINGDOM = 500
TAX_BACTERIA = 2
TAX_FUNGI = 4751
_PAREN_RE = re.compile(r"\s*\([^)]*\)\s*")


def _load_cache(path: Path) -> Dict[str, str]:
    if not path.exists():
        return {}
    return json.loads(path.read_text())


def _save_cache(path: Path, cache: Dict[str, str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(cache, indent=2, sort_keys=True))


def _load_ncbi_taxonomy(names_path: Path, nodes_path: Path) -> Tuple[Dict[str, int], Dict[int, int]]:
    """Load scientific-name->taxid and taxid->parent from NCBI taxdump."""
    if not names_path.exists() or not nodes_path.exists():
        raise FileNotFoundError(
            f"Missing NCBI taxdump under {TAXDUMP_DIR}. "
            "Expected names.dmp and nodes.dmp (from taxdump.tar.gz)."
        )
    print(f"Loading NCBI names from {names_path} ...")
    name_to_taxid: Dict[str, int] = {}
    with names_path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            parts = [p.strip() for p in line.rstrip("\t|\n").split("\t|\t")]
            if len(parts) < 4:
                continue
            # tax_id | name_txt | unique_name | name_class
            if parts[3] not in ("scientific name", "synonym", "equivalent name"):
                continue
            try:
                taxid = int(parts[0])
            except ValueError:
                continue
            key = parts[1].lower()
            # Prefer scientific name over synonym when both exist
            if parts[3] == "scientific name" or key not in name_to_taxid:
                name_to_taxid[key] = taxid
    print(f"  name keys: {len(name_to_taxid):,}")

    print(f"Loading NCBI nodes from {nodes_path} ...")
    parent: Dict[int, int] = {}
    with nodes_path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            parts = [p.strip() for p in line.rstrip("\t|\n").split("\t|\t")]
            if len(parts) < 2:
                continue
            try:
                taxid = int(parts[0])
                par = int(parts[1])
            except ValueError:
                continue
            parent[taxid] = par
    print(f"  nodes: {len(parent):,}")
    return name_to_taxid, parent


def _ancestor_kingdom(taxid: int, parent: Dict[int, int], memo: Dict[int, str]) -> str:
    """Walk parents: fungi (4751) or bacteria (2) -> label; else drop."""
    if taxid in memo:
        return memo[taxid]
    seen = []
    cur = taxid
    while cur not in (None, 0, 1) and cur not in memo:
        seen.append(cur)
        if cur == TAX_FUNGI:
            lab = "fungi"
            break
        if cur == TAX_BACTERIA:
            lab = "bacteria"
            break
        nxt = parent.get(cur)
        if nxt is None or nxt == cur:
            lab = "drop"
            break
        cur = nxt
    else:
        # hit memo or root
        lab = memo.get(cur, "drop") if cur in memo else "drop"
    for t in seen:
        memo[t] = lab
    return lab


def _organism_name_candidates(organism: str) -> List[str]:
    """Generate lookup keys for UniProt-style organism strings."""
    s = str(organism or "").strip()
    if not s or s.lower() in ("nan", "unknown", "none"):
        return []
    keys: List[str] = []
    raw = s
    no_paren = _PAREN_RE.sub(" ", raw).strip()
    no_paren = re.sub(r"\s+", " ", no_paren)
    for cand in (raw, no_paren):
        cl = cand.lower()
        if cl and cl not in keys:
            keys.append(cl)
    # genus + species
    toks = no_paren.split()
    if len(toks) >= 2:
        gs = f"{toks[0]} {toks[1]}".lower()
        if gs not in keys:
            keys.append(gs)
    if toks:
        genus = toks[0].lower()
        if genus not in keys:
            keys.append(genus)
    return keys


def classify_organisms(
    organisms: Iterable[str],
    cache: Dict[str, str],
    name_to_taxid: Dict[str, int],
    parent: Dict[int, int],
) -> Dict[str, str]:
    """Map organism string -> bacteria|fungi|drop using local NCBI taxdump."""
    unique = sorted({str(o).strip() for o in organisms if str(o).strip()})
    memo: Dict[int, str] = {TAX_BACTERIA: "bacteria", TAX_FUNGI: "fungi", 1: "drop"}
    out: Dict[str, str] = {}
    n_miss = 0
    for org in unique:
        if org in cache and cache[org] in ("bacteria", "fungi", "drop"):
            out[org] = cache[org]
            continue
        lab = "drop"
        for key in _organism_name_candidates(org):
            taxid = name_to_taxid.get(key)
            if taxid is None:
                continue
            lab = _ancestor_kingdom(taxid, parent, memo)
            if lab in ("bacteria", "fungi"):
                break
        if lab == "drop":
            n_miss += 1
        cache[org] = lab
        out[org] = lab
    _save_cache(ORG_CACHE, cache)
    n_b = sum(1 for v in out.values() if v == "bacteria")
    n_f = sum(1 for v in out.values() if v == "fungi")
    n_d = sum(1 for v in out.values() if v == "drop")
    print(
        f"Organism classification (local NCBI): {len(unique)} unique -> "
        f"bacteria={n_b}, fungi={n_f}, drop={n_d} (unresolved/non-target={n_miss})"
    )
    return out


def filter_huge_reaction_group(df: pd.DataFrame, kingdom_map: Dict[str, str]) -> Tuple[pd.DataFrame, dict]:
    """Apply bacteria/fungi keep + 500/500 cap to one reaction's rows (preserve order)."""
    n_before = len(df)
    kingdoms = df["organism"].astype(str).str.strip().map(lambda o: kingdom_map.get(o, "drop"))
    kept = df.assign(_kingdom=kingdoms)
    kept = kept[kept["_kingdom"].isin(["bacteria", "fungi"])].copy()
    n_after_euk = len(kept)
    n_bact = int((kept["_kingdom"] == "bacteria").sum())
    n_fungi = int((kept["_kingdom"] == "fungi").sum())

    if len(kept) > HUGE_THRESHOLD:
        bact = kept[kept["_kingdom"] == "bacteria"].head(MAX_PER_KINGDOM)
        fungi = kept[kept["_kingdom"] == "fungi"].head(MAX_PER_KINGDOM)
        # Preserve original relative order of selected rows
        selected_idx = list(bact.index) + list(fungi.index)
        selected_idx = sorted(selected_idx, key=lambda i: df.index.get_loc(i))
        kept = kept.loc[selected_idx]

    kept = kept.drop(columns=["_kingdom"])
    stats = {
        "n_before": n_before,
        "n_after_drop_euk": n_after_euk,
        "n_bacteria_available": n_bact,
        "n_fungi_available": n_fungi,
        "n_after_cap": len(kept),
        "capped": int(n_after_euk > HUGE_THRESHOLD),
    }
    return kept, stats


def rebuild_protein_table(protein_reaction: pd.DataFrame) -> pd.DataFrame:
    """Unique gene_locus -> Sequence from filtered protein_reaction."""
    cols = ["gene_locus", "Sequence"]
    for c in cols:
        if c not in protein_reaction.columns:
            raise ValueError(f"protein_reaction missing {c}")
    pt = (
        protein_reaction[cols]
        .dropna(subset=["Sequence"])
        .assign(
            gene_locus=lambda d: d["gene_locus"].astype(str).str.strip(),
            Sequence=lambda d: d["Sequence"].astype(str).str.strip(),
        )
    )
    pt = pt[(pt["gene_locus"] != "") & (pt["Sequence"] != "") & (pt["Sequence"].str.lower() != "nan")]
    pt = pt.drop_duplicates(subset=["gene_locus"], keep="first").reset_index(drop=True)
    return pt


def rebuild_catpred_input(protein_reaction: pd.DataFrame) -> pd.DataFrame:
    """Rebuild CatPred rows for needs_kcat proteins with valid substrate SMILES."""
    from build_protein_tables import rdkit_valid_smiles

    cat_rows: List[dict] = []
    n_skip = 0
    pr = protein_reaction.copy()
    if "needs_kcat" in pr.columns:
        need = pr["needs_kcat"]
        if need.dtype != bool:
            need = need.astype(str).str.lower().isin(["true", "1", "yes"])
        pr = pr.loc[need]
    for _, r in pr.iterrows():
        ids = [p.strip() for p in str(r.get("substrate", "") or "").split(";") if p.strip()]
        parts = [p.strip() for p in str(r.get("substrate_smiles", "") or "").split(";")]
        if len(parts) < len(ids):
            parts += [""] * (len(ids) - len(parts))
        parts = parts[: len(ids)]
        if not ids or any(not p or not rdkit_valid_smiles(p) for p in parts):
            n_skip += 1
            continue
        combined = ".".join(parts)
        if not rdkit_valid_smiles(combined):
            n_skip += 1
            continue
        seq = str(r.get("Sequence", "") or "").strip()
        pdb = str(r.get("pdbpath", "") or "").strip()
        if not seq or not pdb:
            n_skip += 1
            continue
        cat_rows.append({"SMILES": combined, "sequence": seq, "pdbpath": pdb})
    if n_skip:
        print(f"CatPred skipped {n_skip} rows (missing/invalid SMILES or sequence)")
    return pd.DataFrame(cat_rows).drop_duplicates().reset_index(drop=True)


def main() -> None:
    print("=" * 72)
    print("Post-filter huge reaction proteins (Bacteria+Fungi, cap 500+500)")
    print(f"UTC: {datetime.now(timezone.utc).isoformat()}")
    print(f"threshold={HUGE_THRESHOLD} max_per_kingdom={MAX_PER_KINGDOM}")
    print("=" * 72)

    if not PROTEIN_REACTION.exists():
        raise FileNotFoundError(PROTEIN_REACTION)

    pr = pd.read_csv(PROTEIN_REACTION)
    if "id" not in pr.columns or "organism" not in pr.columns:
        raise ValueError("protein_reaction.csv must have id and organism columns")

    counts = pr["id"].astype(str).value_counts()
    huge_ids = sorted(counts[counts > HUGE_THRESHOLD].index.tolist())
    print(f"Huge reactions (>{HUGE_THRESHOLD}): {len(huge_ids)}")
    for rid in huge_ids:
        print(f"  {rid}: {int(counts[rid])}")

    if not huge_ids:
        print("Nothing to filter.")
        return

    # Backup current deliverables once
    BACKUP_DIR.mkdir(parents=True, exist_ok=True)
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    for path in (PROTEIN_REACTION, PROTEIN_TABLE, CATPRED_OUT):
        if path.exists():
            dest = BACKUP_DIR / f"{path.stem}_{stamp}{path.suffix}"
            shutil.copy2(path, dest)
            print(f"Backup: {dest}")

    huge_orgs = pr.loc[pr["id"].astype(str).isin(huge_ids), "organism"].astype(str)
    cache = _load_cache(ORG_CACHE)
    print(f"Loaded organism cache entries: {len(cache)}")
    name_to_taxid, parent = _load_ncbi_taxonomy(NAMES_DMP, NODES_DMP)
    kingdom_map = classify_organisms(huge_orgs.tolist(), cache, name_to_taxid, parent)

    kept_parts: List[pd.DataFrame] = []
    # Non-huge reactions unchanged
    kept_parts.append(pr.loc[~pr["id"].astype(str).isin(huge_ids)].copy())

    log_rows = []
    for rid in huge_ids:
        grp = pr.loc[pr["id"].astype(str) == rid]
        filtered, stats = filter_huge_reaction_group(grp, kingdom_map)
        kept_parts.append(filtered)
        log_rows.append({"reaction_id": rid, **stats})
        print(
            f"{rid}: {stats['n_before']} -> drop_euk {stats['n_after_drop_euk']} "
            f"(bact {stats['n_bacteria_available']}, fungi {stats['n_fungi_available']}) "
            f"-> final {stats['n_after_cap']} (capped={stats['capped']})"
        )

    pr_new = pd.concat(kept_parts, ignore_index=True)
    # Stable-ish order: original reaction order by first appearance
    id_order = pr["id"].astype(str).drop_duplicates().tolist()
    pr_new["id"] = pr_new["id"].astype(str)
    pr_new["_ord"] = pr_new["id"].map({r: i for i, r in enumerate(id_order)})
    pr_new = pr_new.sort_values(["_ord"]).drop(columns=["_ord"]).reset_index(drop=True)

    protein_table = rebuild_protein_table(pr_new)
    catpred = rebuild_catpred_input(pr_new)

    pr_new.to_csv(PROTEIN_REACTION, index=False)
    protein_table.to_csv(PROTEIN_TABLE, index=False)
    catpred.to_csv(CATPRED_OUT, index=False)

    log_df = pd.DataFrame(log_rows)
    log_df.to_csv(FILTER_LOG, index=False)

    if REACTION_GPR.exists():
        from build_protein_tables import log_heterologous_missing_protein

        gpr = pd.read_csv(REACTION_GPR)
        log_heterologous_missing_protein(gpr, pr_new, out_path=KCAT_DIR / "heterologous_missing_protein.csv")

    print("-" * 72)
    print(f"protein_reaction: {len(pr)} -> {len(pr_new)}")
    print(f"protein_table: {len(protein_table)}")
    print(f"catpred_input_combined_reactants: {len(catpred)}")
    print(f"filter log: {FILTER_LOG}")
    print("Done. retrieval_raw.csv left unchanged.")
    print("Re-run CatPred on the new catpred_input_combined_reactants.csv.")


if __name__ == "__main__":
    main()
