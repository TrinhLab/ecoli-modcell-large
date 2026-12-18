#!/usr/bin/env python
"""Cheap screen: predicted Heckmann kapps that do not matter for proteome RMSE.

Ranks KO_ALE_davidi replacements that are NOT in Dataset_S1B by

    score = |log(Heckmann / GECKO)| * predicted_protein_usage

across ALL Schmidt batch carbon conditions (max-growth, same medium/pool as
proteome_prediction_benchmark). Proteins with zero predicted usage on every
condition are written to models/ for skipping Heckmann replacement in
ec_model_calibration.

Usage (from resource_allocation/code):
  /path/to/gpy/bin/python heckmann_replacement_cheap_screen.py
"""
from __future__ import annotations

import os
import sys
from typing import Dict, List, Set, Tuple

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
os.chdir(HERE)

import proteome_prediction_benchmark as bench

OUT_RXN = os.path.join(
    bench.DATA_DIR, "heckmann_davidi_predicted_replacement_screen_reactions.csv"
)
OUT_PROT = os.path.join(
    bench.DATA_DIR, "heckmann_davidi_predicted_replacement_screen_proteins.csv"
)
# Skip list consumed by ec_model_calibration (keep GECKO kcat for these).
OUT_SKIP = os.path.join(
    bench.MODELS_DIR, "heckmann_kcat_skip_predicted_unused.csv"
)

BOTTLENECK_BASES = {"PUNP3", "PUNP4", "DRPA", "NTD8", "PPM2", "PPM"}
USAGE_FLOOR = 1e-12


def load_s1b_measured_bases(xlsx_path: str) -> Set[Tuple[str, bool]]:
    """Return set of (base_id, is_reverse) present in Dataset_S1B (measured)."""
    s1b = pd.read_excel(xlsx_path, "Dataset_S1B_kappmax_ta")
    react_col = "react_id" if "react_id" in s1b.columns else s1b.columns[0]
    out: Set[Tuple[str, bool]] = set()
    for rid in s1b[react_col].astype(str):
        is_rev = rid.endswith("_b")
        base = rid[:-2] if (rid.endswith("_b") or rid.endswith("_f")) else rid
        out.add((base, is_rev))
    return out


def collect_replacements(
    gecko_model,
    heckmann_lookup: Dict[Tuple[str, bool], float],
) -> pd.DataFrame:
    """One row per protein-reaction with a Heckmann match."""
    rows: List[dict] = []
    for prot in gecko_model.proteins:
        pid = prot.id
        uid = pid[5:] if pid.startswith("prot_") else pid
        for rxn, kcat_old in list(prot.kcats.items()):
            base, is_rev = bench.parse_ec_reaction_id_to_heckmann_base(rxn.id)
            kapp = heckmann_lookup.get((base, is_rev))
            if kapp is None:
                continue
            k_old = float(kcat_old)
            if not (np.isfinite(k_old) and k_old > 0 and np.isfinite(kapp) and kapp > 0):
                continue
            rows.append(
                {
                    "protein_id": pid,
                    "uniprot": uid,
                    "reaction_id": rxn.id,
                    "heckmann_base": base,
                    "is_reverse": is_rev,
                    "kcat_gecko": k_old,
                    "kcat_heckmann": float(kapp),
                    "fold": float(kapp) / k_old,
                    "abs_log_fold": abs(np.log(float(kapp) / k_old)),
                }
            )
    return pd.DataFrame(rows)


def usage_across_conditions(davidi_model) -> Tuple[pd.DataFrame, Dict[str, float]]:
    """Protein usage (mmol/gDW) for each Schmidt carbon condition."""
    usage_by_cond: Dict[str, pd.Series] = {}
    mu_by_cond: Dict[str, float] = {}
    for condition, carbon_rev in bench.CONDITION_TO_CARBON_REV.items():
        model = davidi_model.copy()
        bench.set_medium_and_pool(model, carbon_rev)
        usage, mu = bench.predict_proteome_max_growth(model)
        usage_by_cond[condition] = usage.clip(lower=0.0)
        mu_by_cond[condition] = float(mu)
        print(
            f"  {condition:12s} mu={mu:.3f} n_used={(usage > USAGE_FLOOR).sum()}",
            flush=True,
        )
    all_idx = sorted(set().union(*[set(s.index) for s in usage_by_cond.values()]))
    U = pd.DataFrame(
        {c: usage_by_cond[c].reindex(all_idx).fillna(0.0) for c in usage_by_cond}
    )
    U["max_usage"] = U.max(axis=1)
    U["mean_usage"] = U.mean(axis=1)
    U["n_cond_used"] = (U[list(usage_by_cond)] > USAGE_FLOOR).sum(axis=1)
    U["never_used"] = U["max_usage"] <= USAGE_FLOOR
    return U, mu_by_cond


def main() -> int:
    print("=== Heckmann predicted-replacement screen (all conditions) ===", flush=True)
    os.makedirs(bench.DATA_DIR, exist_ok=True)
    os.makedirs(bench.MODELS_DIR, exist_ok=True)

    measured_keys = load_s1b_measured_bases(bench.HECKMANN_XLSX)
    print(f"S1B measured (base, is_rev) keys: {len(measured_keys)}", flush=True)

    heckmann_df = pd.read_excel(bench.HECKMANN_XLSX, bench.HECKMANN_SHEET)
    lookup = bench.build_heckmann_kapp_lookup(heckmann_df, bench.DAVIDI_KAPP_COLUMN)

    gecko = bench.load_base_model()
    repl = collect_replacements(gecko, lookup)
    repl["in_s1b_measured"] = [
        (b, bool(r)) in measured_keys
        for b, r in zip(repl["heckmann_base"], repl["is_reverse"])
    ]
    print(
        f"Replacements: {len(repl)} "
        f"(predicted={int((~repl['in_s1b_measured']).sum())}, "
        f"measured_S1B={int(repl['in_s1b_measured'].sum())})",
        flush=True,
    )

    davidi = bench.make_variant_model("KO_ALE_davidi", heckmann_df)
    print("Simulating all Schmidt carbons under KO_ALE_davidi...", flush=True)
    U, _mu = usage_across_conditions(davidi)

    # Reaction-level: attach max usage across conditions.
    repl = repl.merge(
        U[["max_usage", "mean_usage", "n_cond_used", "never_used"]],
        left_on="uniprot",
        right_index=True,
        how="left",
    )
    repl["max_usage"] = repl["max_usage"].fillna(0.0)
    repl["mean_usage"] = repl["mean_usage"].fillna(0.0)
    repl["n_cond_used"] = repl["n_cond_used"].fillna(0).astype(int)
    repl["never_used"] = repl["never_used"].fillna(True)
    repl["score"] = repl["abs_log_fold"] * repl["max_usage"]
    repl["is_bottleneck_bigg"] = repl["heckmann_base"].isin(BOTTLENECK_BASES)
    repl["source"] = np.where(repl["in_s1b_measured"], "S1B_measured", "S1C_predicted")

    pred = repl.loc[~repl["in_s1b_measured"]].copy()
    pred = pred.sort_values("score", ascending=False).reset_index(drop=True)
    pred["score_rank"] = np.arange(1, len(pred) + 1)
    pred.to_csv(OUT_RXN, index=False)
    print(f"Saved reaction-level screen -> {OUT_RXN}", flush=True)

    prot = (
        pred.groupby(["uniprot", "protein_id"], as_index=False)
        .agg(
            n_predicted_rxns=("reaction_id", "count"),
            max_abs_log_fold=("abs_log_fold", "max"),
            max_score=("score", "max"),
            sum_score=("score", "sum"),
            max_usage=("max_usage", "first"),
            mean_usage=("mean_usage", "first"),
            n_cond_used=("n_cond_used", "first"),
            never_used=("never_used", "first"),
            mean_fold=("fold", "mean"),
            min_fold=("fold", "min"),
            max_fold=("fold", "max"),
            heckmann_bases=("heckmann_base", lambda s: ",".join(sorted(set(s)))),
            is_bottleneck_bigg=("is_bottleneck_bigg", "any"),
        )
        .sort_values("max_score", ascending=False)
        .reset_index(drop=True)
    )
    prot["score_rank"] = np.arange(1, len(prot) + 1)
    prot.to_csv(OUT_PROT, index=False)
    print(f"Saved protein-level screen -> {OUT_PROT}", flush=True)

    # Skip list: predicted Heckmann only, never used on any Schmidt carbon.
    skip = prot.loc[prot["never_used"]].copy()
    skip = skip.sort_values("uniprot").reset_index(drop=True)
    skip.insert(0, "reason", "S1C_predicted_and_zero_usage_all_schmidt_conditions")
    skip_out = skip[
        [
            "uniprot",
            "protein_id",
            "reason",
            "n_predicted_rxns",
            "heckmann_bases",
            "max_usage",
            "n_cond_used",
            "min_fold",
            "max_fold",
            "is_bottleneck_bigg",
        ]
    ]
    skip_out.to_csv(OUT_SKIP, index=False)
    print(f"Saved skip list ({len(skip_out)} proteins) -> {OUT_SKIP}", flush=True)

    print("\n=== Summary ===", flush=True)
    print(f"predicted-replacement proteins: {len(prot)}", flush=True)
    print(f"  never used (skip Heckmann): {len(skip_out)}", flush=True)
    print(f"  used somewhere: {int((~prot['never_used']).sum())}", flush=True)
    bn = skip_out[skip_out["is_bottleneck_bigg"]]
    print(f"  bottleneck proteins in skip list: {len(bn)}", flush=True)
    if len(bn):
        print(bn[["uniprot", "protein_id", "heckmann_bases"]].to_string(index=False), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
