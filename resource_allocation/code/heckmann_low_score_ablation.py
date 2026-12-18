#!/usr/bin/env python
"""Batch-ablate low-score predicted Heckmann replacements; expand skip list.

1. Histogram of max_score for used S1C-predicted proteins.
2. Try SCORE_FLOORS from tight -> loose (plus a DeoB-only batch). Keep the
   largest set whose mean |ΔRMSE| and |ΔR²| vs never-used-only skip stay below
   ACCEPT_* thresholds.
3. Append accepted proteins to models/heckmann_kcat_skip_predicted_unused.csv
   and regenerate models/eciML1515_heckman.xml (calibration-equivalent replace).

Usage (from resource_allocation/code):
  /path/to/gpy/bin/python heckmann_low_score_ablation.py
"""
from __future__ import annotations

import functools
import math
import os
import re
import sys
from typing import Dict, List, Optional, Set, Tuple

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from geckopy.experimental.molecular_weights import extract_proteins

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
os.chdir(HERE)

import proteome_prediction_benchmark as bench

# Tight -> loose. Largest accepted set wins.
SCORE_FLOORS: Tuple[float, ...] = (1e-6, 2.6e-6, 1e-5, 5e-5)
ACCEPT_DELTA_RMSE = 1e-3
ACCEPT_DELTA_R2 = 1e-3
FORCE_INCLUDE_UNIPROT = ("P0A6K6",)  # DeoB; always tested as its own batch too

SCREEN_PROT = os.path.join(
    bench.DATA_DIR, "heckmann_davidi_predicted_replacement_screen_proteins.csv"
)
SKIP_CSV = os.path.join(bench.MODELS_DIR, "heckmann_kcat_skip_predicted_unused.csv")
OUT_METRICS = os.path.join(bench.DATA_DIR, "heckmann_low_score_ablation_metrics.csv")
OUT_SUMMARY = os.path.join(bench.DATA_DIR, "heckmann_low_score_ablation_summary.csv")
OUT_HIST = os.path.join(bench.FIG_DIR, "heckmann_predicted_used_max_score_hist.png")
OUT_MODEL = os.path.join(bench.MODELS_DIR, "eciML1515_heckman.xml")


def _plot_score_hist(used: pd.DataFrame, floors: Tuple[float, ...], out_path: str) -> None:
    sns.set_style("ticks", {"font.family": "Arial"})
    sns.set_context("notebook", font_scale=1.0)
    fig, ax = plt.subplots(figsize=(5.5, 4.0))
    scores = used["max_score"].to_numpy(dtype=float)
    scores = scores[np.isfinite(scores) & (scores > 0)]
    ax.hist(np.log10(scores), bins=30, color="#4DBBD5", edgecolor="black", linewidth=0.4)
    colors = ["#E64B35", "#F39B7F", "#7E6148", "#DC0000"]
    for i, floor in enumerate(floors):
        ax.axvline(
            np.log10(floor),
            color=colors[i % len(colors)],
            ls="--",
            lw=1.2,
            label=f"floor={floor:g}",
        )
    p0 = used.loc[used["uniprot"] == "P0A6K6", "max_score"]
    if len(p0):
        ax.axvline(
            np.log10(float(p0.iloc[0])),
            color="#00A087",
            ls=":",
            lw=1.5,
            label="P0A6K6",
        )
    ax.set_xlabel("log10(max_score)")
    ax.set_ylabel("n proteins")
    ax.set_title("Used S1C-predicted Heckmann replacements")
    ax.legend(frameon=False, fontsize=8)
    sns.despine(ax=ax)
    fig.tight_layout()
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    fig.savefig(out_path, dpi=300)
    plt.close(fig)
    print(f"Saved histogram -> {out_path}", flush=True)


def _make_davidi_with_skip(heckmann_df: pd.DataFrame, skip_protein_ids: Set[str]):
    model = bench.load_base_model()
    lookup = bench.build_heckmann_kapp_lookup(heckmann_df, bench.DAVIDI_KAPP_COLUMN)
    n_rep, n_tot, _ = bench.replace_kcats_with_heckmann(
        model, lookup, alpha=None, skip_protein_ids=skip_protein_ids
    )
    print(
        f"  replaced {n_rep}/{n_tot} kcats; skipped {len(skip_protein_ids)} proteins",
        flush=True,
    )
    return model


def _eval_variant(
    label: str,
    base_model,
    copies_long: pd.DataFrame,
    meta: pd.DataFrame,
    transporter_uids: set,
) -> List[dict]:
    mw = bench.protein_mw_series(base_model)
    rows: List[dict] = []
    for condition, carbon_rev in bench.CONDITION_TO_CARBON_REV.items():
        ref_mu = bench.reference_growth_rate(condition, meta)
        cond_rows = copies_long[copies_long["condition"] == condition]
        if cond_rows.empty:
            print(f"  [skip] {condition}: no proteomics", flush=True)
            continue
        meas_copies = cond_rows.groupby("uniprot")["copies_per_cell"].sum()
        meas_copies = meas_copies.drop(index=transporter_uids, errors="ignore")
        meas_mass_frac = bench.to_mass_fraction(meas_copies, mw)

        model = base_model.copy()
        try:
            bench.set_medium_and_pool(model, carbon_rev)
            pred_usage, achieved_mu = bench.predict_proteome_max_growth(model)
        except (RuntimeError, KeyError) as exc:
            print(f"  [skip] {condition}/{label}: {exc}", flush=True)
            continue
        pred_usage = pred_usage.drop(index=transporter_uids, errors="ignore")
        pred_mass_frac = bench.to_mass_fraction(pred_usage, mw)
        res = bench.compute_comparison(
            pred_mass_frac, meas_mass_frac, condition, label, achieved_mu, ref_mu
        )
        r2 = res.pearson_log10 ** 2 if np.isfinite(res.pearson_log10) else np.nan
        rows.append(
            {
                "variant": label,
                "condition": condition,
                "achieved_mu": res.achieved_mu,
                "reference_mu": res.reference_mu,
                "n_compared": res.n_compared,
                "rmse_log10": res.rmse_log10,
                "pearson_log10": res.pearson_log10,
                "r2_log10": r2,
            }
        )
        print(
            f"  {condition:>12s} | RMSE={res.rmse_log10:.4f} | "
            f"R2={r2:.4f} | n={res.n_compared}",
            flush=True,
        )
    return rows


def _delta_summary(metrics: pd.DataFrame, base_label: str, abl_label: str) -> pd.DataFrame:
    rows = []
    for condition in metrics.loc[metrics["variant"] == base_label, "condition"]:
        b = metrics[(metrics["variant"] == base_label) & (metrics["condition"] == condition)]
        a = metrics[(metrics["variant"] == abl_label) & (metrics["condition"] == condition)]
        if b.empty or a.empty:
            continue
        rows.append(
            {
                "ablation": abl_label,
                "condition": condition,
                "rmse_base": float(b["rmse_log10"].iloc[0]),
                "rmse_ablated": float(a["rmse_log10"].iloc[0]),
                "delta_rmse": float(a["rmse_log10"].iloc[0] - b["rmse_log10"].iloc[0]),
                "r2_base": float(b["r2_log10"].iloc[0]),
                "r2_ablated": float(a["r2_log10"].iloc[0]),
                "delta_r2": float(a["r2_log10"].iloc[0] - b["r2_log10"].iloc[0]),
            }
        )
    return pd.DataFrame(rows)


def _regen_heckman_xml(skip_protein_ids: Set[str]) -> None:
    import geckopy

    ns: dict = {
        "pd": pd,
        "functools": functools,
        "math": math,
        "re": re,
        "Dict": Dict,
        "Tuple": Tuple,
    }
    chunks: List[str] = []
    for c in open("ec_model_calibration.py").read().split("# %%"):
        if (
            "def parse_ec_reaction_id_to_heckman_base" in c
            or "def build_heckman_kappmax_lookup" in c
            or "def apply_heckman_kappmax_replacement" in c
        ):
            if "def apply_heckman_kappmax_replacement" in c:
                cut = c.find("_HECKMANN_SKIP_CSV")
                if cut < 0:
                    cut = c.find("heckman_kapp_lookup =")
                chunks.append(c[:cut] if cut > 0 else c)
            else:
                chunks.append(c)
    exec(
        compile(
            "from __future__ import annotations\n" + "\n".join(chunks),
            "ec_model_calibration_helpers",
            "exec",
        ),
        ns,
    )
    build = ns["build_heckman_kappmax_lookup"]
    apply = ns["apply_heckman_kappmax_replacement"]

    print("Regenerating eciML1515_heckman.xml ...", flush=True)
    ec_model = geckopy.io.read_sbml_ec_model(os.path.join(bench.MODELS_DIR, "eciML1515.xml"))
    df = extract_proteins(ec_model)
    for row in df.itertuples():
        ec_model.proteins.get_by_id(row[2]).mw = row[3]
    ec_model.constrain_pool(
        p_total=0.32, sigma_saturation_factor=1, fn_mass_fraction_unmeasured_matched=1
    )
    heckman_data = pd.read_excel(bench.HECKMANN_XLSX, sheet_name=bench.HECKMANN_SHEET)
    lookup = build(heckman_data)
    df_upd = apply(ec_model, lookup, skip_protein_ids=skip_protein_ids)
    print(
        f"  lookup={len(lookup)} replaced={len(df_upd)} "
        f"skipped_proteins={df_upd.attrs.get('n_proteins_skipped')}",
        flush=True,
    )
    geckopy.io.write_sbml_ec_model(ec_model, OUT_MODEL)
    print(f"Wrote {OUT_MODEL}", flush=True)


def main() -> int:
    print("=== Heckmann low-score batch ablation ===", flush=True)
    print(
        f"RANDOM_SEED={bench.RANDOM_SEED} floors={SCORE_FLOORS} "
        f"accept |dRMSE|<{ACCEPT_DELTA_RMSE} |dR2|<{ACCEPT_DELTA_R2}",
        flush=True,
    )
    os.makedirs(bench.DATA_DIR, exist_ok=True)
    os.makedirs(bench.FIG_DIR, exist_ok=True)
    os.makedirs(bench.MODELS_DIR, exist_ok=True)

    if not os.path.exists(SCREEN_PROT):
        raise FileNotFoundError(
            f"Missing {SCREEN_PROT}; run heckmann_replacement_cheap_screen.py first"
        )
    if not os.path.exists(SKIP_CSV):
        raise FileNotFoundError(f"Missing never-used skip list: {SKIP_CSV}")

    prot = pd.read_csv(SCREEN_PROT)
    used = prot.loc[~prot["never_used"]].copy()
    print(f"Used predicted proteins: {len(used)}", flush=True)
    print(used["max_score"].describe(percentiles=[0.25, 0.5, 0.75]).to_string(), flush=True)
    _plot_score_hist(used, SCORE_FLOORS, OUT_HIST)

    skip_never = pd.read_csv(SKIP_CSV)
    never_ids = set(skip_never["protein_id"].astype(str))

    copies_long = bench.load_schmidt_copies(bench.SCHMIDT_XLSX)
    meta = bench.load_schmidt_metadata(bench.SCHMIDT_XLSX)
    heckmann_df = pd.read_excel(bench.HECKMANN_XLSX, bench.HECKMANN_SHEET)
    transporter_uids = bench.pure_transporter_proteins(
        bench.load_base_model(), bench.load_transporter_base_ids(bench.TRANSPORTER_CSV)
    )

    print("\n--- variant: skip_never_used (baseline) ---", flush=True)
    m_base = _make_davidi_with_skip(heckmann_df, never_ids)
    all_metric_rows = _eval_variant(
        "skip_never_used", m_base, copies_long, meta, transporter_uids
    )
    del m_base

    # Build candidate batches: DeoB-only, then each floor.
    batches: List[Tuple[str, pd.DataFrame]] = []
    deob = used.loc[used["uniprot"].isin(FORCE_INCLUDE_UNIPROT)].copy()
    if len(deob):
        batches.append(("deoB_P0A6K6_only", deob))
    for floor in SCORE_FLOORS:
        low = used.loc[used["max_score"] < floor].copy()
        batches.append((f"max_score_lt_{floor:g}", low))

    summaries: List[pd.DataFrame] = []
    accepted: Optional[Tuple[str, pd.DataFrame, pd.DataFrame]] = None

    for label, cand in batches:
        new = cand.loc[~cand["protein_id"].isin(never_ids)].copy()
        new_ids = set(new["protein_id"].astype(str))
        print(
            f"\n--- ablation: {label} (n_new={len(new_ids)}) ---",
            flush=True,
        )
        if not new_ids:
            print("  empty candidate set; skip", flush=True)
            continue
        m_abl = _make_davidi_with_skip(heckmann_df, never_ids | new_ids)
        rows = _eval_variant(label, m_abl, copies_long, meta, transporter_uids)
        del m_abl
        all_metric_rows.extend(rows)

        metrics_tmp = pd.DataFrame(all_metric_rows)
        summary = _delta_summary(metrics_tmp, "skip_never_used", label)
        summaries.append(summary)
        mean_abs_drmse = float(summary["delta_rmse"].abs().mean())
        mean_abs_dr2 = float(summary["delta_r2"].abs().mean())
        mean_drmse = float(summary["delta_rmse"].mean())
        mean_dr2 = float(summary["delta_r2"].mean())
        ok = (mean_abs_drmse < ACCEPT_DELTA_RMSE) and (mean_abs_dr2 < ACCEPT_DELTA_R2)
        print(
            f"  mean ΔRMSE={mean_drmse:.6f} |ΔRMSE|={mean_abs_drmse:.6f} | "
            f"mean ΔR2={mean_dr2:.6f} |ΔR2|={mean_abs_dr2:.6f} | accept={ok}",
            flush=True,
        )
        if ok:
            accepted = (label, new, summary)
        else:
            # Floors are ordered tight -> loose; once a larger set fails, stop.
            if label.startswith("max_score_lt_"):
                print(
                    f"  Stopping floor ladder at {label} (larger sets expected worse).",
                    flush=True,
                )
                break

    metrics = pd.DataFrame(all_metric_rows)
    metrics.to_csv(OUT_METRICS, index=False)
    summary_all = pd.concat(summaries, ignore_index=True) if summaries else pd.DataFrame()
    summary_all.to_csv(OUT_SUMMARY, index=False)
    print(f"Saved metrics -> {OUT_METRICS}", flush=True)
    print(f"Saved summary -> {OUT_SUMMARY}", flush=True)

    if accepted is None:
        print(
            "\nNo low-score batch met acceptance thresholds; "
            "skip list / XML unchanged (never-used skip remains).",
            flush=True,
        )
        return 1

    label, add, summary = accepted
    print(f"\nAccepted ablation: {label} (n={len(add)})", flush=True)
    print(summary.to_string(index=False), flush=True)

    reason = f"S1C_predicted_used_{label}"
    add_out = add.copy()
    add_out.insert(0, "reason", reason)
    cols = [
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
    add_out = add_out[cols + (["max_score"] if "max_score" in add_out.columns else [])]

    combined = pd.concat([skip_never, add_out], ignore_index=True)
    combined = combined.drop_duplicates(subset=["protein_id"], keep="first")
    combined = combined.sort_values("uniprot").reset_index(drop=True)
    combined.to_csv(SKIP_CSV, index=False)
    print(
        f"Updated skip list: {len(combined)} proteins (+{len(add_out)}) -> {SKIP_CSV}",
        flush=True,
    )

    _regen_heckman_xml(set(combined["protein_id"].astype(str)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
