#!/usr/bin/env python3
"""Build reaction_table_combined_kcat.csv from CatPred predictions.

Assumptions
-----------
- If SD_MULTIPLIER == 0: kcat (1/s) = Prediction_(s^(-1)) from CatPred.
- If SD_MULTIPLIER != 0: kcat (1/s) =
    10 ** (mean(log10kcat_max_model_*) + SD_MULTIPLIER * sqrt(mve_uncal_var)).
  Current default SD_MULTIPLIER=1 (ensemble mean + 1 SD on log10).
- kcat_sd (1/s) = Prediction_mean * (10 ** SD_log10 - 1), i.e. distance from
  mean prediction to +1 SD on the log10 scale, converted to linear units.
- sd_multiplier_applied: True iff SD_MULTIPLIER != 0.
- OR (isozyme): keep sequence of the candidate with max kcat.
- AND (complex): concatenate subunit sequences in complex_genes order; kcat = max
  subunit kcat among that complex; then OR-select across complexes by max kcat.
- Only reactions with CatPred coverage get Sequence/kcat filled (needs_kcat rows).
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent

REACTION_TABLE = ROOT / "input" / "reaction_table_combined.csv"
PROTEIN_REACTION = HERE / "protein_reaction.csv"
CATPRED_OUTPUT = HERE / "catpred_input_for_catpred_input_output.csv"
OUT_CSV = HERE / "reaction_table_combined_kcat.csv"

# 0 -> Prediction_(s^(-1)) (ensemble mean); 1 -> mean + 1 SD on log10 (mild optimism)
SD_MULTIPLIER = 1


def compute_kcat_and_sd(pred: pd.DataFrame) -> tuple[pd.Series, pd.Series]:
    """Return kcat (1/s) and kcat_sd (1/s) from CatPred ensemble columns.

    SD_log10 comes from sqrt(mve_uncal_var) (same scale as SD_total).
    kcat_sd = mean_kcat * (10 ** SD_log10 - 1).
    """
    model_cols = [c for c in pred.columns if c.startswith("log10kcat_max_model_")]
    if not model_cols:
        raise ValueError("No log10kcat_max_model_* columns in CatPred output")
    if "log10kcat_max_mve_uncal_var" not in pred.columns:
        raise ValueError("Missing log10kcat_max_mve_uncal_var in CatPred output")

    log10_mean = pred[model_cols].mean(axis=1)
    sd_log10 = np.sqrt(pd.to_numeric(pred["log10kcat_max_mve_uncal_var"], errors="coerce"))
    mean_kcat = 10 ** log10_mean

    if SD_MULTIPLIER == 0:
        if "Prediction_(s^(-1))" not in pred.columns:
            raise ValueError("Missing Prediction_(s^(-1)) in CatPred output")
        kcat = pd.to_numeric(pred["Prediction_(s^(-1))"], errors="coerce")
    else:
        kcat = 10 ** (log10_mean + SD_MULTIPLIER * sd_log10)

    # Linear-scale SD: mean -> +1 log10-SD converted to s^-1
    kcat_sd = mean_kcat * (10 ** sd_log10 - 1)
    return kcat, kcat_sd


def _parse_and_genes(complex_genes: str) -> list[str]:
    """Split an AND-complex gene string into ordered gene ids."""
    return [g.strip() for g in str(complex_genes).split(" AND ") if g.strip()]


def _is_and_complex(complex_genes: str) -> bool:
    """True if complex_genes encodes a multi-subunit AND complex."""
    return " AND " in str(complex_genes or "")


def aggregate_reaction_candidates(pr: pd.DataFrame) -> pd.DataFrame:
    """One candidate row per isozyme or AND-complex; then pick max-kcat per reaction.

    Required columns: id, gene_locus, Sequence, complex_genes, isozyme_index, kcat, kcat_sd
    For AND complexes, kcat_sd is taken from the subunit that supplies max kcat.
    """
    required = {
        "id",
        "gene_locus",
        "Sequence",
        "complex_genes",
        "isozyme_index",
        "kcat",
        "kcat_sd",
    }
    missing = required - set(pr.columns)
    if missing:
        raise ValueError(f"protein_reaction missing columns: {sorted(missing)}")

    candidates: list[dict] = []
    for (rid, iso_idx), grp in pr.groupby(["id", "isozyme_index"], sort=False):
        cg0 = str(grp["complex_genes"].iloc[0] or "")
        if _is_and_complex(cg0):
            gene_order = _parse_and_genes(cg0)
            seq_by_gene = {
                str(r.gene_locus): str(r.Sequence)
                for r in grp.itertuples(index=False)
                if str(r.Sequence)
            }
            merged_seq = "".join(seq_by_gene[g] for g in gene_order if g in seq_by_gene)
            if not merged_seq:
                continue
            kcats = pd.to_numeric(grp["kcat"], errors="coerce")
            valid = kcats.notna()
            if not valid.any():
                continue
            best_i = kcats[valid].idxmax()
            candidates.append(
                {
                    "id": rid,
                    "isozyme_index": iso_idx,
                    "complex_genes": cg0,
                    "gene_locus": " AND ".join(gene_order),
                    "Sequence": merged_seq,
                    "kcat": float(kcats.loc[best_i]),
                    "kcat_sd": float(pd.to_numeric(grp.loc[best_i, "kcat_sd"], errors="coerce")),
                    "n_subunits": len(gene_order),
                    "n_subunits_with_kcat": int(valid.sum()),
                }
            )
        else:
            # OR / single-gene: each row is its own candidate
            for r in grp.itertuples(index=False):
                k = pd.to_numeric(r.kcat, errors="coerce")
                if pd.isna(k) or not str(r.Sequence):
                    continue
                candidates.append(
                    {
                        "id": rid,
                        "isozyme_index": iso_idx,
                        "complex_genes": str(r.complex_genes or r.gene_locus),
                        "gene_locus": str(r.gene_locus),
                        "Sequence": str(r.Sequence),
                        "kcat": float(k),
                        "kcat_sd": float(pd.to_numeric(r.kcat_sd, errors="coerce")),
                        "n_subunits": 1,
                        "n_subunits_with_kcat": 1,
                    }
                )

    if not candidates:
        return pd.DataFrame(
            columns=[
                "id",
                "isozyme_index",
                "complex_genes",
                "gene_locus",
                "Sequence",
                "kcat",
                "kcat_sd",
                "n_subunits",
                "n_subunits_with_kcat",
            ]
        )

    cand = pd.DataFrame(candidates)
    # OR across isozymes/complexes: keep max-kcat candidate per reaction
    best_idx = cand.groupby("id", sort=False)["kcat"].idxmax()
    return cand.loc[best_idx].reset_index(drop=True)


def build_reaction_table_kcat(
    reaction_table: Path = REACTION_TABLE,
    protein_reaction: Path = PROTEIN_REACTION,
    catpred_output: Path = CATPRED_OUTPUT,
    out_csv: Path = OUT_CSV,
) -> pd.DataFrame:
    for path in (reaction_table, protein_reaction, catpred_output):
        if not path.is_file():
            raise FileNotFoundError(f"Required input missing: {path}")

    rxn = pd.read_csv(reaction_table)
    pr = pd.read_csv(protein_reaction)
    pred = pd.read_csv(catpred_output)

    pred = pred.copy()
    pred["kcat"], pred["kcat_sd"] = compute_kcat_and_sd(pred)
    sd_multiplier_applied = SD_MULTIPLIER != 0

    # Join CatPred kcat onto protein_reaction via pdbpath
    if "pdbpath" not in pr.columns:
        raise ValueError("protein_reaction missing pdbpath")
    pr = pr.merge(
        pred[["pdbpath", "kcat", "kcat_sd"]],
        on="pdbpath",
        how="left",
        suffixes=("", "_pred"),
    )

    # Only rows that went through CatPred (needs_kcat) contribute Sequence/kcat
    if "needs_kcat" in pr.columns:
        pr_use = pr.loc[pr["needs_kcat"].astype(bool)].copy()
    else:
        pr_use = pr.copy()

    best = aggregate_reaction_candidates(pr_use)
    best["uniprot_id"] = "prot_" + best["id"].astype(str)

    out = rxn.copy()
    for col in ("uniprot_id", "Sequence", "kcat", "kcat_sd", "sd_multiplier_applied"):
        if col in out.columns:
            out = out.drop(columns=[col])
    out = out.merge(
        best[["id", "uniprot_id", "Sequence", "kcat", "kcat_sd"]],
        on="id",
        how="left",
    )
    out["sd_multiplier_applied"] = np.where(
        out["kcat"].notna(), sd_multiplier_applied, pd.NA
    )

    out_csv.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(out_csv, index=False)

    n_filled = int(out["kcat"].notna().sum())
    n_and = int(
        pr_use["complex_genes"].fillna("").astype(str).str.contains(" AND ").sum()
    )
    print(f"Wrote {out_csv}")
    print(
        f"  reactions={len(out)}  with_kcat={n_filled}  "
        f"SD_multiplier={SD_MULTIPLIER}  sd_multiplier_applied={sd_multiplier_applied}"
    )
    print(f"  AND-complex subunit rows used: {n_and}")
    # sanity: all needs_kcat reaction ids should get a kcat if any pred exists
    need_ids = set(pr_use["id"].astype(str))
    filled_ids = set(out.loc[out["kcat"].notna(), "id"].astype(str))
    missing = sorted(need_ids - filled_ids)
    if missing:
        print(f"  WARNING: {len(missing)} needs_kcat reactions without kcat: {missing[:20]}")
    return out


if __name__ == "__main__":
    build_reaction_table_kcat()
