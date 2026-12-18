# ---
# jupyter:
#   jupytext:
#     formats: ipynb,py:percent
#     text_representation:
#       extension: .py
#       format_name: percent
#       format_version: '1.3'
#       jupytext_version: 1.19.3
#   kernelspec:
#     display_name: Python 3
#     language: python
#     name: python3
# ---

# %% [markdown]
# # eciML1515 proteome prediction benchmark: baseline vs Heckmann kapp
#
# **Goal.** Test how well the enzyme-constrained model eciML1515 predicts the
# measured E. coli proteome under kcat parameterizations:
#   1. `baseline` - eciML1515 as published (no Heckmann changes).
#   2. `KO_ALE_davidi` - kcats REPLACED by Heckmann 2020
#      `kappmax_KO_ALE_davidi_per_pp_per_s_ensemble_model` where available.
#   3. `KO_ALE` - kcats REPLACED by Heckmann 2020
#      `kappmax_KO_ALE_per_pp_per_s_ensemble_model` where available.
#   4. `KO_ALE_davidi_a{α}` - same davidi column, but downward-bounded:
#      `kcat = max(Heckmann, GECKO * α)` for α in {0.05, 0.1, 0.2, 0.5}.
#   5. `heckmann_up_only` - raise GECKO to KO_ALE_davidi only when lower.
#   6. `heckmann_meas_full_pred_up` - S1B measured κappmax full replace;
#      else S1C davidi up_only.
#   7. `heckmann_davidi_s1b_full_pred_up` - S1B *keys* full replace with
#      KO_ALE_davidi values; else S1C davidi up_only.
# For Heckmann variants, reactions without a Heckmann kapp keep the baseline kcat.
#
# **Simulation protocol (follows Heckmann et al. 2020, PNAS 2001562117).**
# Heckmann maximized growth rate with the carbon source uptake left effectively
# unconstrained (lower bound -1000) under aerobic conditions, and compared the
# predicted proteome to measured data on a MASS-FRACTION basis. We reproduce
# that intent on the ecModel:
#   - per-condition carbon source opened wide (`EX_<c>_e_REV` ub = 1000),
#   - aerobic (O2) and inorganic/ion uptakes open,
#   - Mode A (`--mode max_growth`): MAXIMIZE biomass, pool constrained
#     (`constrain_pool`) as the limiting resource.
#   - Mode B (`--mode fixed_mu_min_pool`, default): FIX biomass to the
#     experimental growth rate and MINIMIZE `prot_pool_exchange` (pool ub still
#     from constrain_pool). Does not re-run Mode A.
#   - Unique protein solution from geckopy optimize (reaction + protein fluxes),
#   - predicted enzyme usage read from the geckopy protein solution (mmol/gDW),
#   - predicted and measured proteomes compared as MASS FRACTIONS.
#
# **Key assumptions (flagged, not silent).**
#   - Individual proteins are not pinned to measured values; the proteome shape is
#     a prediction. The TOTAL protein pool IS constrained (constrain_pool), which
#     is the ecModel's proteome constraint, analogous to Heckmann's MOMENT budget.
#   - Mass-fraction comparison (abundance x MW, normalized to the compared set)
#     mirrors Heckmann and makes the Schmidt copies->mmol/gDW cell-geometry
#     constants cancel, so no single-cell volume/density/water conversion is
#     needed for the comparison.
#   - Comparison is restricted to metabolic enzymes present in BOTH the model
#     and the measured data for that condition. Pure transporter proteins (every
#     catalyzed reaction is a transport reaction, per Heckmann's iML1515
#     transporter list) are EXCLUDED, matching Heckmann's MOMENT validation.
#   - One value per enzyme (UniProt): the ecModel already resolves isozymes and
#     complexes structurally, analogous to MOMENT's one-concentration-per-gene
#     variable, so predicted usage is NOT summed across reactions.
#   - DEVIATION from Heckmann: Heckmann assigned a default keff of 65/s to
#     unmeasured ME-model reactions. Here, reactions without a Heckmann kapp keep
#     the published ecModel kcat (the ecModel already carries a kcat for every
#     enzymatic reaction); we do NOT force 65/s.
#   - Glucose-limited chemostat conditions are excluded: under a max-growth
#     objective with uncapped uptake they collapse to the glucose batch case.
#
# Runnable end-to-end from the `__main__` entry point at the bottom.

# %%
from __future__ import annotations

import os
import platform
import warnings
import functools
import math
import re
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Set, Tuple

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

import cobra
import geckopy
from geckopy.experimental.molecular_weights import extract_proteins

np.set_printoptions(legacy="1.25")
sns.set_style("ticks", {"font.family": "Arial"})
sns.set_context("notebook", font_scale=0.9)

# %% [markdown]
# ## Configuration
#
# All results-affecting parameters live here for reproducibility. Paths are
# relative to this file's folder (`resource_allocation/code`).

# %%
# Deterministic LP, but log a seed for reproducibility bookkeeping.
RANDOM_SEED = 0
np.random.seed(RANDOM_SEED)

HERE = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else os.getcwd()
MODELS_DIR = os.path.normpath(os.path.join(HERE, "..", "models"))
DATA_DIR = os.path.normpath(os.path.join(HERE, "..", "data"))
FIG_DIR = os.path.normpath(os.path.join(HERE, "..", "figures", "ec_kcat_calib"))
SCHMIDT_XLSX = os.path.join(MODELS_DIR, "schmidt_data", "41587_2016_BFnbt3418_MOESM18_ESM.xlsx")
HECKMANN_XLSX = os.path.join(MODELS_DIR, "Heckmann_data", "pnas.2001562117.sd01.xlsx")
HECKMANN_SHEET = "Dataset_S1C_turnover_n"
HECKMANN_REACT_COL = "react_id"

BASE_MODEL_PATH = os.path.join(MODELS_DIR, "eciML1515.xml")
TRANSPORTER_CSV = os.path.join(MODELS_DIR, "Heckmann_data", "iML1515_list_of_transporters.csv")

# kcat variants. 'baseline' uses published kcats; named Heckmann columns REPLACE
# kcats where a mapping exists. Alpha-bounded davidi variants use
# kcat = max(Heckmann, GECKO * alpha) to limit extreme downward collapses.
DAVIDI_KAPP_COLUMN = "kappmax_KO_ALE_davidi_per_pp_per_s_ensemble_model"
KO_ALE_KAPP_COLUMN = "kappmax_KO_ALE_per_pp_per_s_ensemble_model"
ALPHA_VALUES: Tuple[float, ...] = (0.05, 0.1, 0.2, 0.5)

# S1B measured κappmax column (Heckmann Dataset_S1B_kappmax_ta).
S1B_SHEET = "Dataset_S1B_kappmax_ta"
S1B_KAPP_COLUMN = "kappmax_per_s_br_avg"

HECKMANN_KAPP_COLUMNS: Dict[str, Optional[str]] = {
    "baseline": None,
    "KO_ALE_davidi": DAVIDI_KAPP_COLUMN,
    "KO_ALE": KO_ALE_KAPP_COLUMN,
    # Upward-only: replace GECKO with Heckmann davidi only when GECKO < Heckmann
    # (equivalently kcat = max(GECKO, Heckmann) where a Heckmann match exists).
    "heckmann_up_only": DAVIDI_KAPP_COLUMN,
    # Hybrid: S1B measured -> full replace; S1C predicted (not in S1B) -> up_only.
    "heckmann_meas_full_pred_up": DAVIDI_KAPP_COLUMN,
    # S1B *keys* -> full replace with KO_ALE_davidi value; else S1C up_only.
    # (Not S1B measured κappmax — uses Heckmann–Davidi prediction on measured set.)
    "heckmann_davidi_s1b_full_pred_up": DAVIDI_KAPP_COLUMN,
}
# Optional downward floor relative to published GECKO kcat (None = full replace).
VARIANT_ALPHA: Dict[str, Optional[float]] = {
    "baseline": None,
    "KO_ALE_davidi": None,
    "KO_ALE": None,
    "heckmann_up_only": None,
    "heckmann_meas_full_pred_up": None,
    "heckmann_davidi_s1b_full_pred_up": None,
}
# If True, only raise GECKO kcats to Heckmann (never lower).
VARIANT_UP_ONLY: Dict[str, bool] = {
    "baseline": False,
    "KO_ALE_davidi": False,
    "KO_ALE": False,
    "heckmann_up_only": True,
    "heckmann_meas_full_pred_up": False,
    "heckmann_davidi_s1b_full_pred_up": False,
}
# Hybrid measured-full + predicted-up_only (S1B *values*).
VARIANT_MEAS_FULL_PRED_UP: Dict[str, bool] = {
    "baseline": False,
    "KO_ALE_davidi": False,
    "KO_ALE": False,
    "heckmann_up_only": False,
    "heckmann_meas_full_pred_up": True,
    "heckmann_davidi_s1b_full_pred_up": False,
}
# S1B keys full-replace with davidi values + predicted up_only.
VARIANT_DAVIDI_S1B_FULL_PRED_UP: Dict[str, bool] = {
    "baseline": False,
    "KO_ALE_davidi": False,
    "KO_ALE": False,
    "heckmann_up_only": False,
    "heckmann_meas_full_pred_up": False,
    "heckmann_davidi_s1b_full_pred_up": True,
}
for _alpha in ALPHA_VALUES:
    _name = f"KO_ALE_davidi_a{_alpha:g}"
    HECKMANN_KAPP_COLUMNS[_name] = DAVIDI_KAPP_COLUMN
    VARIANT_ALPHA[_name] = float(_alpha)
    VARIANT_UP_ONLY[_name] = False
    VARIANT_MEAS_FULL_PRED_UP[_name] = False
    VARIANT_DAVIDI_S1B_FULL_PRED_UP[_name] = False

BIOMASS_RXN = "BIOMASS_Ec_iML1515_core_75p37M"

# Heckmann-style: carbon source uptake effectively unconstrained.
CARBON_UPTAKE_UB = 1000.0

# Reversible inorganic/ion uptakes kept open for an aerobic medium.
OPEN_UPTAKE_REV: Dict[str, float] = {
    "EX_o2_e_REV": 1000.0,
    "EX_h_e_REV": 1000.0,
    "EX_h2o_e_REV": 1000.0,
    "EX_co2_e_REV": 1000.0,
    "EX_nh4_e_REV": 1000.0,
    "EX_pi_e_REV": 1000.0,
    "EX_so4_e_REV": 1000.0,
    "EX_k_e_REV": 1000.0,
    "EX_na1_e_REV": 1000.0,
    "EX_fe2_e_REV": 1000.0,
    "EX_fe3_e_REV": 1000.0,
    "EX_mg2_e_REV": 1000.0,
    "EX_ca2_e_REV": 1000.0,
    "EX_cl_e_REV": 1000.0,
    "EX_cu2_e_REV": 1000.0,
    "EX_mn2_e_REV": 1000.0,
    "EX_zn2_e_REV": 1000.0,
    "EX_cobalt2_e_REV": 1000.0,
    "EX_ni2_e_REV": 1000.0,
    "EX_mobd_e_REV": 1000.0,
    "EX_sel_e_REV": 1000.0,
    "EX_slnt_e_REV": 1000.0,
    "EX_tungs_e_REV": 1000.0,
}

# Pool constraint parameters (geckopy constrain_pool). The pool bound is the
# resource that limits max growth, analogous to Heckmann's protein budget.
# p_total = 0.32 g protein/gDW is Heckmann's MOMENT total metabolic protein
# budget (RHS): Adadi's 0.56 g/gDW protein x ~0.57 metabolic fraction ~= 0.32.
# With sigma=1 and fn_unmeasured=1 the effective pool upper bound equals 0.32.
POOL_P_TOTAL = 0.32
POOL_SIGMA = 1.0
POOL_FN_UNMEASURED = 1.0

# Modeled conditions: defined single-carbon-source batch media only (matches
# Heckmann's media_dict). S6 column name -> carbon-source `_REV` uptake rxn.
CONDITION_TO_CARBON_REV: Dict[str, str] = {
    "Glucose": "EX_glc__D_e_REV",
    "Acetate": "EX_ac_e_REV",
    "Fumarate": "EX_fum_e_REV",
    "Glucosamine": "EX_gam_e_REV",
    "Glycerol": "EX_glyc_e_REV",
    "Pyruvate": "EX_pyr_e_REV",
    "Xylose": "EX_xyl__D_e_REV",
    "Mannose": "EX_man_e_REV",
    "Galactose ": "EX_gal_e_REV",  # trailing space matches S6 header
    "Succinate": "EX_succ_e_REV",
    "Fructose": "EX_fru_e_REV",
}

# Map S6 condition -> Table S23 growth-rate row (reference only; not enforced
# under the max-growth objective).
S6_TO_S23_LABEL: Dict[str, str] = {"Galactose ": "Galactose "}
PREFERRED_STRAIN = "BW25113"


# %% [markdown]
# ## Heckmann kapp -> ec reaction mapping
#
# Reused logic from `ec_model_calibration.py`: geckopy isozyme ids carry a
# trailing `NoN` suffix and reverse arms use `_REV`; Heckmann `react_id` uses
# `_b` for reverse (no suffix = forward).

# %%
_NO_ISO_SUFFIX: re.Pattern[str] = re.compile(r"No\d+$")


@functools.lru_cache(maxsize=16384)
def parse_ec_reaction_id_to_heckmann_base(reaction_id: str) -> Tuple[str, bool]:
    """Map an ec_model reaction id to a Heckmann (base_id, is_reverse) key.

    Args:
        reaction_id (str): ec_model reaction identifier.

    Returns:
        Tuple[str, bool]: ``(base_bigg_id, is_reverse)``; ``is_reverse`` True for
        the reverse arm (Heckmann ``_b``).
    """
    rid = reaction_id[4:] if reaction_id.startswith("arm_") else reaction_id
    if "_REV" in rid:
        pre = rid.split("_REV", 1)[0]
        return _NO_ISO_SUFFIX.sub("", pre), True
    return _NO_ISO_SUFFIX.sub("", rid), False


def build_heckmann_kapp_lookup(
    heckmann_df: pd.DataFrame, kapp_column: str, react_col: str = HECKMANN_REACT_COL
) -> Dict[Tuple[str, bool], float]:
    """Index a Heckmann kappmax column by (base reaction id, direction).

    Args:
        heckmann_df (pd.DataFrame): Dataset_S1C/S1B with ``react_id`` and kapp columns.
        kapp_column (str): kappmax column name (values in 1/s).
        react_col (str): Reaction-id column (default ``react_id``).

    Returns:
        Dict[Tuple[str, bool], float]: ``(base_id, is_reverse) -> kappmax (1/s)``.
        Duplicate keys keep the maximum. ``_b`` = reverse; ``_f`` or bare = forward.
    """
    if react_col not in heckmann_df.columns:
        react_col = heckmann_df.columns[0]
    sub = heckmann_df[[react_col, kapp_column]].copy()
    sub[kapp_column] = pd.to_numeric(sub[kapp_column], errors="coerce")
    sub = sub.dropna(subset=[react_col, kapp_column])
    rid = sub[react_col].astype(str)
    ends_b = rid.str.endswith("_b")
    ends_f = rid.str.endswith("_f")
    directional = ends_b | ends_f
    base = rid.where(~directional, rid.str.slice(0, -2))
    tmp = pd.DataFrame({"base": base, "is_rev": ends_b, "kapp": sub[kapp_column]})
    grouped = tmp.groupby(["base", "is_rev"], sort=False)["kapp"].max()
    return {(str(b), bool(rev)): float(v) for (b, rev), v in grouped.items()}


def load_s1b_measured_lookup(xlsx_path: str = HECKMANN_XLSX) -> Dict[Tuple[str, bool], float]:
    """Load Dataset_S1B measured κappmax indexed by (base_id, is_reverse).

    Args:
        xlsx_path (str): Heckmann supplementary workbook path.

    Returns:
        Dict[Tuple[str, bool], float]: Measured kappmax in 1/s.
    """
    if not os.path.exists(xlsx_path):
        raise FileNotFoundError(f"Heckmann workbook not found: {xlsx_path}")
    s1b = pd.read_excel(xlsx_path, S1B_SHEET)
    return build_heckmann_kapp_lookup(s1b, S1B_KAPP_COLUMN)


def load_transporter_base_ids(csv_path: str) -> set:
    """Load Heckmann's iML1515 transporter reaction ids as BiGG base ids.

    Args:
        csv_path (str): Path to iML1515_list_of_transporters.csv (column
            ``bigg_id``, with optional ``_f`` / ``_b`` direction suffixes).

    Returns:
        set: Transport reaction BiGG base ids (direction suffix stripped).
    """
    if not os.path.exists(csv_path):
        raise FileNotFoundError(f"Transporter list not found: {csv_path}")
    bigg = pd.read_csv(csv_path)["bigg_id"].astype(str)
    return {re.sub(r"_[fb]$", "", b) for b in bigg}


def pure_transporter_proteins(
    ec_model: geckopy.Model, transporter_bases: set
) -> set:
    """Identify UniProt ids whose every catalyzed reaction is a transporter.

    A protein is a "pure transporter" (excluded from the proteome comparison,
    policy 1a) only if ALL of its enzymatic reactions map to a Heckmann
    transporter base id. Multifunctional enzymes with any metabolic reaction are
    kept.

    Args:
        ec_model (geckopy.Model): Model with proteins and per-protein kcats.
        transporter_bases (set): Transport reaction BiGG base ids.

    Returns:
        set: UniProt ids (``prot_`` stripped) of pure-transporter proteins.
    """
    pure = set()
    for prot in ec_model.proteins:
        rxns = list(prot.kcats.keys())
        if not rxns:
            continue
        bases = {parse_ec_reaction_id_to_heckmann_base(r.id)[0] for r in rxns}
        if bases and bases.issubset(transporter_bases):
            uid = prot.id[5:] if prot.id.startswith("prot_") else prot.id
            pure.add(uid)
    return pure


def replace_kcats_with_heckmann(
    ec_model: geckopy.Model,
    kapp_lookup: Dict[Tuple[str, bool], float],
    alpha: Optional[float] = None,
    skip_protein_ids: Optional[Set[str]] = None,
    up_only: bool = False,
) -> Tuple[int, int, int]:
    """Replace each protein-reaction kcat with the Heckmann kapp where available.

    Default (alpha is None, up_only False): full REPLACEMENT — wherever a
    Heckmann kapp exists, the model kcat is overwritten; otherwise the baseline
    kcat is kept.

    With ``up_only=True``: replace only when GECKO kcat is strictly lower than
    Heckmann (``kcat = max(GECKO, Heckmann)``). Downward Heckmann values leave
    GECKO unchanged. Incompatible with alpha.

    With alpha set: downward-bounded replacement
    ``kcat = max(Heckmann, GECKO_kcat * alpha)``. Extreme Heckmann downs that
    fall below ``alpha * GECKO`` are capped at that floor.

    Args:
        ec_model (geckopy.Model): Model to modify in place.
        kapp_lookup (Dict[Tuple[str, bool], float]): From
            :func:`build_heckmann_kapp_lookup`.
        alpha (Optional[float]): Relative floor vs published GECKO kcat. None =
            full replace (unless up_only). Must be > 0 when set.
        skip_protein_ids (Optional[Set[str]]): Protein ids (e.g. ``prot_P0ABP8``)
            left at published GECKO kcat.
        up_only (bool): If True, only raise GECKO to Heckmann when GECKO is lower.

    Returns:
        Tuple[int, int, int]: (n_kcats_changed, n_kcats_total, n_alpha_capped).
        For up_only, n_kcats_changed counts only raises; n_alpha_capped unused (0).
    """
    if up_only and alpha is not None:
        raise ValueError("up_only and alpha cannot both be set")
    if alpha is not None and not (alpha > 0):
        raise ValueError(f"alpha must be > 0 when set; got {alpha!r}")
    skip = frozenset(skip_protein_ids) if skip_protein_ids else frozenset()
    n_replaced = 0
    n_total = 0
    n_capped = 0
    for prot in ec_model.proteins:
        if prot.id in skip:
            continue
        kcats = prot.kcats
        for rxn in list(kcats.keys()):
            n_total += 1
            base, is_rev = parse_ec_reaction_id_to_heckmann_base(rxn.id)
            kapp = kapp_lookup.get((base, is_rev))
            if kapp is None:
                continue
            if up_only:
                kcat_old = float(kcats[rxn])
                if not (np.isfinite(kcat_old) and kcat_old > 0):
                    continue
                if float(kapp) > kcat_old:
                    kcats[rxn] = float(kapp)
                    n_replaced += 1
                continue
            if alpha is None:
                kcats[rxn] = kapp
            else:
                kcat_old = float(kcats[rxn])
                floor = kcat_old * alpha
                if kapp < floor:
                    kcats[rxn] = floor
                    n_capped += 1
                else:
                    kcats[rxn] = kapp
            n_replaced += 1
    return n_replaced, n_total, n_capped


def replace_kcats_measured_full_pred_up(
    ec_model: geckopy.Model,
    predicted_lookup: Dict[Tuple[str, bool], float],
    measured_lookup: Dict[Tuple[str, bool], float],
) -> Tuple[int, int, int, int]:
    """Hybrid Heckmann policy: measured full replace; predicted upward-only.

    For each protein-reaction with a Heckmann match:
      - if ``(base, is_rev)`` is in ``measured_lookup`` (S1B): set kcat to the
        measured κappmax (full overwrite, up or down);
      - else if in ``predicted_lookup`` (S1C davidi, not measured): set kcat to
        Heckmann only when GECKO < Heckmann (``max(GECKO, Heckmann)``);
      - else keep GECKO.

    Args:
        ec_model: Model modified in place.
        predicted_lookup: S1C davidi κapp map.
        measured_lookup: S1B measured κapp map.

    Returns:
        Tuple[int, int, int, int]:
        ``(n_measured_full, n_predicted_raised, n_kcats_total, n_predicted_kept_gecko)``.
    """
    n_meas = 0
    n_up = 0
    n_pred_keep = 0
    n_total = 0
    for prot in ec_model.proteins:
        kcats = prot.kcats
        for rxn in list(kcats.keys()):
            n_total += 1
            base, is_rev = parse_ec_reaction_id_to_heckmann_base(rxn.id)
            key = (base, is_rev)
            if key in measured_lookup:
                kcats[rxn] = float(measured_lookup[key])
                n_meas += 1
                continue
            kapp = predicted_lookup.get(key)
            if kapp is None:
                continue
            kcat_old = float(kcats[rxn])
            if not (np.isfinite(kcat_old) and kcat_old > 0):
                continue
            if float(kapp) > kcat_old:
                kcats[rxn] = float(kapp)
                n_up += 1
            else:
                n_pred_keep += 1
    return n_meas, n_up, n_total, n_pred_keep


def replace_kcats_s1b_keys_davidi_full_pred_up(
    ec_model: geckopy.Model,
    predicted_lookup: Dict[Tuple[str, bool], float],
    measured_lookup: Dict[Tuple[str, bool], float],
) -> Tuple[int, int, int, int, int]:
    """S1B keys -> full replace with KO_ALE_davidi; else predicted up_only.

    Coverage of the measured set comes from S1B keys. Replacement *values* for
    those keys come from ``predicted_lookup`` (Heckmann–Davidi S1C column). If
    a S1B key has no davidi value, fall back to the S1B measured κappmax.

    Non-S1B reactions with a predicted match: raise GECKO only when
    GECKO < Heckmann–Davidi.

    Args:
        ec_model: Model modified in place.
        predicted_lookup: S1C ``kappmax_KO_ALE_davidi_*`` map.
        measured_lookup: S1B measured map (keys define measured set; values
            used only as fallback when davidi missing).

    Returns:
        Tuple[int, int, int, int, int]:
        ``(n_s1b_davidi_full, n_s1b_meas_fallback, n_predicted_raised,
        n_kcats_total, n_predicted_kept_gecko)``.
    """
    n_s1b_davidi = 0
    n_s1b_fallback = 0
    n_up = 0
    n_pred_keep = 0
    n_total = 0
    for prot in ec_model.proteins:
        kcats = prot.kcats
        for rxn in list(kcats.keys()):
            n_total += 1
            base, is_rev = parse_ec_reaction_id_to_heckmann_base(rxn.id)
            key = (base, is_rev)
            if key in measured_lookup:
                if key in predicted_lookup:
                    kcats[rxn] = float(predicted_lookup[key])
                    n_s1b_davidi += 1
                else:
                    kcats[rxn] = float(measured_lookup[key])
                    n_s1b_fallback += 1
                continue
            kapp = predicted_lookup.get(key)
            if kapp is None:
                continue
            kcat_old = float(kcats[rxn])
            if not (np.isfinite(kcat_old) and kcat_old > 0):
                continue
            if float(kapp) > kcat_old:
                kcats[rxn] = float(kapp)
                n_up += 1
            else:
                n_pred_keep += 1
    return n_s1b_davidi, n_s1b_fallback, n_up, n_total, n_pred_keep


# %% [markdown]
# ## Task 1 - Parse Schmidt 2016 supplement (Table S6 proteomics, Table S23 metadata)

# %%
def load_schmidt_copies(xlsx_path: str) -> pd.DataFrame:
    """Load Table S6 protein copies/cell in long format.

    Table S6 header is on the 3rd row (index 2). Columns 7..28 are the
    'Protein copies/cell' block (one column per condition).

    Args:
        xlsx_path (str): Path to MOESM18 supplementary workbook.

    Returns:
        pd.DataFrame: columns ['uniprot', 'condition', 'copies_per_cell'].
    """
    if not os.path.exists(xlsx_path):
        raise FileNotFoundError(f"Schmidt workbook not found: {xlsx_path}")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s6 = pd.read_excel(xlsx_path, "Table S6", header=2)

    cols = list(s6.columns)
    copies_cols = cols[7:29]
    uni = s6[cols[0]].astype(str)
    records: List[pd.DataFrame] = []
    for copies_col in copies_cols:
        copies = pd.to_numeric(s6[copies_col], errors="coerce")
        records.append(
            pd.DataFrame(
                {"uniprot": uni, "condition": copies_col, "copies_per_cell": copies}
            )
        )
    out = pd.concat(records, ignore_index=True).dropna(subset=["copies_per_cell"])
    out = out[out["copies_per_cell"] > 0].reset_index(drop=True)
    return out


def load_schmidt_metadata(xlsx_path: str) -> pd.DataFrame:
    """Load Table S23 per-condition growth rate (reference only).

    Args:
        xlsx_path (str): Path to MOESM18 supplementary workbook.

    Returns:
        pd.DataFrame: columns ['growth_condition', 'strain', 'growth_rate'].
    """
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s23 = pd.read_excel(xlsx_path, "Table S23", header=2)
    s23 = s23.rename(
        columns={
            "Growth condition": "growth_condition",
            "Strain": "strain",
            "Growth rate (h-1)": "growth_rate",
        }
    )[["growth_condition", "strain", "growth_rate"]].copy()
    s23["growth_rate"] = pd.to_numeric(s23["growth_rate"], errors="coerce")
    return s23.dropna(subset=["strain", "growth_rate"]).reset_index(drop=True)


def reference_growth_rate(condition: str, meta: pd.DataFrame) -> float:
    """Return the measured growth rate for a condition (BW25113 preferred).

    Args:
        condition (str): S6 condition column name.
        meta (pd.DataFrame): Output of :func:`load_schmidt_metadata`.

    Returns:
        float: Measured mu (1/h), or NaN if not found.
    """
    label = S6_TO_S23_LABEL.get(condition, condition)
    rows = meta[meta["growth_condition"] == label]
    if rows.empty:
        return float("nan")
    preferred = rows[rows["strain"] == PREFERRED_STRAIN]
    row = preferred.iloc[0] if not preferred.empty else rows.iloc[0]
    return float(row["growth_rate"])


# %% [markdown]
# ## Task 2 - Build the three kcat-variant ecModels

# %%
def load_base_model() -> geckopy.Model:
    """Load eciML1515 and backfill molecular weights.

    Returns:
        geckopy.Model: Base model with protein molecular weights set.
    """
    if not os.path.exists(BASE_MODEL_PATH):
        raise FileNotFoundError(f"ecModel not found: {BASE_MODEL_PATH}")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        model = geckopy.io.read_sbml_ec_model(BASE_MODEL_PATH)
    mw_df = extract_proteins(model)
    for row in mw_df.itertuples():
        model.proteins.get_by_id(row[2]).mw = row[3]
    return model


def make_variant_model(
    variant: str, heckmann_df: Optional[pd.DataFrame]
) -> geckopy.Model:
    """Return a fresh model for a kcat variant (baseline or Heckmann-replaced).

    Args:
        variant (str): Key of :data:`HECKMANN_KAPP_COLUMNS`.
        heckmann_df (Optional[pd.DataFrame]): Dataset_S1C (None only for baseline).

    Returns:
        geckopy.Model: Model with kcats set per the variant.
    """
    if variant not in HECKMANN_KAPP_COLUMNS:
        raise KeyError(f"Unknown variant {variant!r}; expected one of {list(HECKMANN_KAPP_COLUMNS)}")
    model = load_base_model()
    kapp_column = HECKMANN_KAPP_COLUMNS[variant]
    if kapp_column is None:
        print(f"  [{variant}] baseline kcats (no Heckmann replacement)")
        return model
    if heckmann_df is None:
        raise ValueError("heckmann_df required for a Heckmann variant")
    alpha = VARIANT_ALPHA.get(variant)
    up_only = bool(VARIANT_UP_ONLY.get(variant, False))
    meas_pred = bool(VARIANT_MEAS_FULL_PRED_UP.get(variant, False))
    davidi_s1b = bool(VARIANT_DAVIDI_S1B_FULL_PRED_UP.get(variant, False))
    lookup = build_heckmann_kapp_lookup(heckmann_df, kapp_column)
    if meas_pred and davidi_s1b:
        raise ValueError(
            f"variant {variant!r} cannot set both MEAS_FULL_PRED_UP and "
            "DAVIDI_S1B_FULL_PRED_UP"
        )
    if meas_pred:
        measured_lookup = load_s1b_measured_lookup(HECKMANN_XLSX)
        n_meas, n_up, n_tot, n_keep = replace_kcats_measured_full_pred_up(
            model, lookup, measured_lookup
        )
        print(
            f"  [{variant}] measured_full={n_meas} pred_raised={n_up} "
            f"pred_kept_gecko={n_keep} / {n_tot} kcats "
            f"(S1B '{S1B_KAPP_COLUMN}' + S1C '{kapp_column}' up_only)"
        )
        return model
    if davidi_s1b:
        measured_lookup = load_s1b_measured_lookup(HECKMANN_XLSX)
        n_dav, n_fb, n_up, n_tot, n_keep = replace_kcats_s1b_keys_davidi_full_pred_up(
            model, lookup, measured_lookup
        )
        print(
            f"  [{variant}] s1b_davidi_full={n_dav} s1b_meas_fallback={n_fb} "
            f"pred_raised={n_up} pred_kept_gecko={n_keep} / {n_tot} kcats "
            f"(S1B keys + S1C '{kapp_column}' values; pred up_only)"
        )
        return model
    n_rep, n_tot, n_cap = replace_kcats_with_heckmann(
        model, lookup, alpha=alpha, up_only=up_only
    )
    if up_only:
        print(
            f"  [{variant}] raised {n_rep}/{n_tot} kcats from '{kapp_column}' "
            f"(up_only: GECKO < Heckmann only)"
        )
    elif alpha is None:
        print(f"  [{variant}] replaced {n_rep}/{n_tot} kcats from '{kapp_column}' (full)")
    else:
        print(
            f"  [{variant}] replaced {n_rep}/{n_tot} kcats from '{kapp_column}' "
            f"(alpha={alpha:g}; capped {n_cap})"
        )
    return model


# %% [markdown]
# ## Task 3 - Heckmann-style medium + max-biomass simulation

# %%
def set_medium_and_pool(model: geckopy.Model, carbon_rev: str) -> None:
    """Set aerobic medium with uncapped carbon uptake and apply the pool.

    Args:
        model (geckopy.Model): Model to configure in place.
        carbon_rev (str): Reversible carbon-source uptake reaction id.

    Raises:
        KeyError: If the carbon uptake reaction is absent.
    """
    rxn_ids = {r.id for r in model.reactions}
    if carbon_rev not in rxn_ids:
        raise KeyError(f"Carbon uptake reaction '{carbon_rev}' not in model")

    for r in model.reactions:
        if r.id.startswith("EX_") and r.id.endswith("_REV") and r.upper_bound > 0:
            r.bounds = (0.0, 0.0)
    for rev_id, ub in OPEN_UPTAKE_REV.items():
        if rev_id in rxn_ids:
            model.reactions.get_by_id(rev_id).bounds = (0.0, ub)
    model.reactions.get_by_id(carbon_rev).bounds = (0.0, CARBON_UPTAKE_UB)

    model.constrain_pool(
        p_total=POOL_P_TOTAL,
        sigma_saturation_factor=POOL_SIGMA,
        fn_mass_fraction_unmeasured_matched=POOL_FN_UNMEASURED,
    )


def _protein_usage_from_prot_sol(prot_sol) -> pd.Series:
    """Convert geckopy protein solution fluxes to UniProt-indexed usage (mmol/gDW)."""
    pred = prot_sol.fluxes.copy()
    pred.index = [i[5:] if i.startswith("prot_") else i for i in pred.index]
    pred = pred[~pred.index.str.contains("pool")]
    return pred.clip(lower=0.0)


def predict_proteome_max_growth(model: geckopy.Model) -> Tuple[pd.Series, float]:
    """Maximize biomass; return predicted usage (mmol/gDW) and mu.

    Args:
        model (geckopy.Model): Medium- and pool-configured model (proteins free).

    Returns:
        Tuple[pd.Series, float]: (per-protein predicted usage indexed by UniProt,
        achieved growth rate mu).

    Raises:
        RuntimeError: If the max-growth LP is infeasible.
    """
    model.objective = BIOMASS_RXN
    model.objective.direction = "max"
    rxn_sol, prot_sol = model.optimize()
    if rxn_sol.status != "optimal":
        raise RuntimeError(f"max-growth infeasible (status={rxn_sol.status})")
    mu = float(rxn_sol.fluxes[BIOMASS_RXN])
    return _protein_usage_from_prot_sol(prot_sol), mu


def predict_proteome_fixed_mu_min_pool(
    model: geckopy.Model, mu_target: float
) -> Tuple[pd.Series, float, float]:
    """Fix biomass to ``mu_target`` and minimize ``prot_pool_exchange``.

    Same medium/pool setup as max-growth; only the LP objective/bounds change.
    Biomass flux is fixed exactly to the experimental growth rate.

    Args:
        model (geckopy.Model): Medium- and pool-configured model.
        mu_target (float): Experimental growth rate (1/h), must be finite and > 0.

    Returns:
        Tuple[pd.Series, float, float]: (protein usage by UniProt, achieved mu,
        minimized pool usage g/gDW).

    Raises:
        ValueError: If ``mu_target`` is not a positive finite value.
        RuntimeError: If the fixed-mu min-pool LP is infeasible.
    """
    if not np.isfinite(mu_target) or mu_target <= 0:
        raise ValueError(f"mu_target must be finite and > 0; got {mu_target!r}")
    bio = model.reactions.get_by_id(BIOMASS_RXN)
    bio.bounds = (float(mu_target), float(mu_target))
    model.objective = "prot_pool_exchange"
    model.objective.direction = "min"
    rxn_sol, prot_sol = model.optimize()
    if rxn_sol.status != "optimal":
        raise RuntimeError(
            f"fixed-mu min-pool infeasible (status={rxn_sol.status}, mu={mu_target})"
        )
    mu = float(rxn_sol.fluxes[BIOMASS_RXN])
    pool_used = float(rxn_sol.fluxes["prot_pool_exchange"])
    return _protein_usage_from_prot_sol(prot_sol), mu, pool_used


# %% [markdown]
# ## Task 4 - Mass-fraction comparison (Heckmann basis)

# %%
def to_mass_fraction(abundance: pd.Series, mw: pd.Series) -> pd.Series:
    """Convert molar abundance to mass fraction over the provided set.

    mass_fraction_i = (abundance_i * MW_i) / sum_j(abundance_j * MW_j).
    Any abundance unit works because the normalization cancels it; likewise MW
    units cancel in the ratio. The sum runs over the index shared with ``mw``.

    Args:
        abundance (pd.Series): Molar (or copies) abundance, UniProt-indexed.
        mw (pd.Series): Molecular weight per UniProt (any consistent unit).

    Returns:
        pd.Series: Mass fractions summing to 1 over the shared index.
    """
    shared = abundance.index.intersection(mw.index)
    mass = abundance.reindex(shared) * mw.reindex(shared)
    total = mass.sum()
    if total <= 0:
        raise ValueError("total mass is non-positive; cannot form mass fractions")
    return mass / total


def protein_mw_series(model: geckopy.Model) -> pd.Series:
    """Return per-UniProt molecular weight from the model's proteins.

    Args:
        model (geckopy.Model): Model with ``prot.mw`` set.

    Returns:
        pd.Series: MW indexed by UniProt id (``prot_`` stripped).
    """
    data = {}
    for prot in model.proteins:
        uid = prot.id[5:] if prot.id.startswith("prot_") else prot.id
        mw = getattr(prot, "mw", None)
        if mw is not None and np.isfinite(mw) and mw > 0:
            data[uid] = float(mw)
    return pd.Series(data, name="mw")


# %% [markdown]
# ## Task 5 - Metrics (RMSE linear + log10 on mass fractions)

# %%
@dataclass
class ComparisonResult:
    """Prediction-vs-measurement mass-fraction comparison for one case."""

    condition: str
    variant: str
    achieved_mu: float
    reference_mu: float
    n_compared: int
    n_pred_zero: int
    rmse_linear: float
    rmse_log10: float
    pearson_log10: float
    spearman_log10: float
    paired: pd.DataFrame = field(repr=False)


def compute_comparison(
    pred_mass_frac: pd.Series,
    meas_mass_frac: pd.Series,
    condition: str,
    variant: str,
    achieved_mu: float,
    reference_mu: float,
    log_floor: float = 1e-12,
) -> ComparisonResult:
    """RMSE (linear + log10) and correlations on shared-protein mass fractions.

    Args:
        pred_mass_frac (pd.Series): Predicted mass fractions, UniProt-indexed.
        meas_mass_frac (pd.Series): Measured mass fractions, UniProt-indexed.
        condition (str): Condition label.
        variant (str): kcat variant key.
        achieved_mu (float): Max-growth mu from the simulation (1/h).
        reference_mu (float): Measured mu from Schmidt S23 (1/h, reference).
        log_floor (float): Positive floor below which values are excluded from
            log-space metrics and counted as predicted-zero.

    Returns:
        ComparisonResult: Metrics and the paired dataframe.
    """
    shared = pred_mass_frac.index.intersection(meas_mass_frac.index)
    paired = pd.DataFrame(
        {
            "predicted": pred_mass_frac.reindex(shared),
            "measured": meas_mass_frac.reindex(shared),
        }
    ).dropna()

    n_zero = int((paired["predicted"] <= log_floor).sum())
    resid = paired["predicted"] - paired["measured"]
    rmse_linear = float(np.sqrt(np.mean(resid ** 2))) if len(paired) else np.nan

    pos = paired[(paired["predicted"] > log_floor) & (paired["measured"] > log_floor)]
    if len(pos) >= 2:
        lp, lm = np.log10(pos["predicted"]), np.log10(pos["measured"])
        rmse_log10 = float(np.sqrt(np.mean((lp - lm) ** 2)))
        pearson = float(np.corrcoef(lp, lm)[0, 1])
        spearman = float(pd.Series(lp.values).corr(pd.Series(lm.values), method="spearman"))
    else:
        rmse_log10 = pearson = spearman = np.nan

    return ComparisonResult(
        condition=condition,
        variant=variant,
        achieved_mu=achieved_mu,
        reference_mu=reference_mu,
        n_compared=len(paired),
        n_pred_zero=n_zero,
        rmse_linear=rmse_linear,
        rmse_log10=rmse_log10,
        pearson_log10=pearson,
        spearman_log10=spearman,
        paired=paired,
    )


# %% [markdown]
# ## Task 5 (cont.) - Figures

# %%
def plot_scatter(
    result: ComparisonResult,
    out_dir: str,
    file_prefix: str = "proteome_massfrac",
) -> str:
    """Log-log predicted-vs-measured mass-fraction scatter with y=x and R^2.

    Args:
        result (ComparisonResult): Comparison to plot (positive pairs only).
        out_dir (str): Directory to save the figure.
        file_prefix (str): Filename prefix (keeps max-growth vs fixed-mu outputs distinct).

    Returns:
        str: Saved figure path.
    """
    os.makedirs(out_dir, exist_ok=True)
    pos = result.paired[(result.paired["predicted"] > 0) & (result.paired["measured"] > 0)]
    pastel = sns.color_palette("pastel")

    fig, ax = plt.subplots(figsize=(5.5, 5.5))
    ax.scatter(pos["measured"], pos["predicted"], color=pastel[0],
               edgecolor="black", alpha=0.7, s=35)
    lo = min(pos["measured"].min(), pos["predicted"].min())
    hi = max(pos["measured"].max(), pos["predicted"].max())
    ax.plot([lo, hi], [lo, hi], ls="--", color="grey", lw=1, label="y = x")

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("measured mass fraction")
    ax.set_ylabel("predicted mass fraction")
    ax.set_title(f"{result.condition} [{result.variant}]")
    r2 = result.pearson_log10 ** 2 if np.isfinite(result.pearson_log10) else np.nan
    ax.text(0.05, 0.95,
            f"$R^2$(log10) = {r2:.3f}\nRMSE(log10) = {result.rmse_log10:.3f}\nn = {result.n_compared}",
            transform=ax.transAxes, va="top", ha="left", fontsize=10)
    ax.legend(loc="lower right")
    plt.tight_layout()
    safe = f"{result.variant}_{result.condition}".replace(" ", "_")
    path = os.path.join(out_dir, f"{file_prefix}_{safe}.png")
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_summary(results_df: pd.DataFrame, out_dir: str, filename: str = "proteome_massfrac_summary.png") -> str:
    """Bar comparison of RMSE(log10) and R^2(log10) across variants.

    Args:
        results_df (pd.DataFrame): Tidy metrics table.
        out_dir (str): Directory to save the figure.
        filename (str): Output PNG basename.

    Returns:
        str: Saved figure path.
    """
    os.makedirs(out_dir, exist_ok=True)
    df = results_df.copy()
    df["r2_log10"] = df["pearson_log10"] ** 2
    n_var = df["variant"].nunique()
    fig_w = max(14, 2.0 * n_var + 6)
    fig, axes = plt.subplots(1, 2, figsize=(fig_w, 5))
    for ax, metric, title in zip(
        axes, ["rmse_log10", "r2_log10"], ["RMSE (log10 mass frac)", "R^2 (log10)"]
    ):
        sns.barplot(
            data=df, x="condition", y=metric, hue="variant",
            palette="pastel" if n_var <= 8 else "tab10", ax=ax,
        )
        ax.set_title(title)
        ax.set_xlabel("")
        ax.tick_params(axis="x", rotation=90)
        ax.legend(frameon=False, fontsize=8)
    sns.despine()
    plt.tight_layout()
    path = os.path.join(out_dir, filename)
    fig.savefig(path, dpi=300)
    plt.close(fig)
    return path


def plot_baseline_vs_heckmann_rmse(
    metrics_csv: Optional[str] = None,
    out_path: Optional[str] = None,
    metric: str = "rmse_log10",
) -> str:
    """Single figure: RMSE by condition for eciML1515 vs Heckmann–Davidi calibration.

    Two series only:
      - eciML1515 default  <- variant ``baseline``
      - Heckmann–Davidi    <- ``heckmann_davidi_s1b_full_pred_up``
        (S1B-key full replace with davidi κapp + S1C up_only elsewhere)

    Args:
        metrics_csv: Four-way metrics CSV. Default: fourway_davidi_s1b file in DATA_DIR.
        out_path: Output PNG. Default under FIG_DIR.
        metric: Column to plot (``rmse_log10`` or ``rmse_linear``).

    Returns:
        str: Saved figure path.
    """
    variant_map = {
        "baseline": "eciML1515 default",
        "heckmann_davidi_s1b_full_pred_up": "Heckmann–Davidi calibration",
    }
    metrics_csv = metrics_csv or os.path.join(
        DATA_DIR, "proteome_prediction_massfrac_fourway_davidi_s1b.csv"
    )
    if not os.path.exists(metrics_csv):
        raise FileNotFoundError(
            f"Missing metrics CSV for RMSE figure: {metrics_csv}"
        )
    df = pd.read_csv(metrics_csv)
    df["condition"] = df["condition"].astype(str).str.strip()
    missing = [v for v in variant_map if v not in set(df["variant"])]
    if missing:
        raise ValueError(f"Variants missing from {metrics_csv}: {missing}")
    if metric not in df.columns:
        raise KeyError(f"Metric '{metric}' not in {metrics_csv}")

    plot_df = (
        df[df["variant"].isin(variant_map)]
        .assign(series=lambda x: x["variant"].map(variant_map))
        .copy()
    )
    # Preserve first-seen condition order from CSV
    cond_order = list(dict.fromkeys(plot_df["condition"].tolist()))
    series_order = list(variant_map.values())
    plot_df["condition"] = pd.Categorical(
        plot_df["condition"], categories=cond_order, ordered=True
    )
    plot_df["series"] = pd.Categorical(
        plot_df["series"], categories=series_order, ordered=True
    )
    plot_df = plot_df.sort_values(["condition", "series"])

    os.makedirs(FIG_DIR, exist_ok=True)
    out_path = out_path or os.path.join(
        FIG_DIR, "proteome_rmse_baseline_vs_heckmann_davidi.png"
    )

    y_label = (
        "RMSE (log10 mass fraction)"
        if metric == "rmse_log10"
        else "RMSE (mass fraction)"
    )
    fig, ax = plt.subplots(figsize=(7.2, 4.0))
    sns.barplot(
        data=plot_df,
        x="condition",
        y=metric,
        hue="series",
        hue_order=series_order,
        palette="pastel",
        edgecolor="black",
        linewidth=0.8,
        ax=ax,
    )
    ax.set_xlabel("")
    ax.set_ylabel(y_label)
    ax.tick_params(axis="x", rotation=45)
    for label in ax.get_xticklabels():
        label.set_ha("right")
    ax.legend(
        frameon=False,
        title=None,
        ncols=2,
        loc="lower center",
        bbox_to_anchor=(0.5, 1.02),
        borderaxespad=0.0,
    )
    sns.despine(ax=ax)
    fig.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved RMSE figure -> {out_path}")
    return out_path


# %% [markdown]
# ## Driver + single entry point

# %%
def log_environment(mode: str = "max_growth") -> None:
    """Print package versions and key parameters for reproducibility."""
    print("=== Environment ===")
    print(f"python   : {platform.python_version()}")
    print(f"numpy    : {np.__version__}")
    print(f"pandas   : {pd.__version__}")
    print(f"cobra    : {cobra.__version__}")
    print(f"geckopy  : {getattr(geckopy, '__version__', 'unknown')}")
    print(f"seed     : {RANDOM_SEED}")
    print(f"carbon uptake ub : {CARBON_UPTAKE_UB} (uncapped, Heckmann-style)")
    print(f"mode     : {mode}")
    if mode == "max_growth":
        print(f"objective: maximize {BIOMASS_RXN}")
    elif mode == "fixed_mu_min_pool":
        print(f"objective: minimize prot_pool_exchange with {BIOMASS_RXN} fixed to exp mu")
    else:
        print(f"objective: (unrecognized mode {mode!r})")
    print(f"pool: p_total={POOL_P_TOTAL}, sigma={POOL_SIGMA}, fn_unmeasured={POOL_FN_UNMEASURED}")
    print(f"variants : {list(HECKMANN_KAPP_COLUMNS)}")
    print(f"alpha map: { {k: v for k, v in VARIANT_ALPHA.items() if v is not None} }")
    print("===================")


def _save_metrics_and_summaries(
    results: List[ComparisonResult],
    metrics_extra: Optional[pd.DataFrame],
    out_csv: str,
    summary_filename: str,
    davidi_summary_filename: str,
) -> pd.DataFrame:
    """Write metrics CSV and summary figures; print mean RMSE ranking."""
    metrics = pd.DataFrame(
        [
            {
                "condition": r.condition,
                "variant": r.variant,
                "achieved_mu": r.achieved_mu,
                "reference_mu": r.reference_mu,
                "n_compared": r.n_compared,
                "n_pred_zero": r.n_pred_zero,
                "rmse_linear": r.rmse_linear,
                "rmse_log10": r.rmse_log10,
                "pearson_log10": r.pearson_log10,
                "spearman_log10": r.spearman_log10,
            }
            for r in results
        ]
    )
    if metrics_extra is not None and not metrics_extra.empty:
        metrics = metrics.merge(
            metrics_extra, on=["condition", "variant"], how="left"
        )
    metrics.to_csv(out_csv, index=False)
    print(f"\nSaved metrics -> {out_csv}")

    if not metrics.empty:
        summary_fig = plot_summary(metrics, FIG_DIR, filename=summary_filename)
        print(f"Saved summary figure -> {summary_fig}")
        davidi_mask = metrics["variant"].eq("KO_ALE_davidi") | metrics["variant"].str.startswith(
            "KO_ALE_davidi_a"
        )
        if davidi_mask.any():
            alpha_fig = plot_summary(
                metrics.loc[davidi_mask],
                FIG_DIR,
                filename=davidi_summary_filename,
            )
            print(f"Saved davidi-alpha summary -> {alpha_fig}")
        verdict = metrics.groupby("variant").agg(
            mean_rmse_log10=("rmse_log10", "mean"),
            mean_r_log10=("pearson_log10", "mean"),
        )
        print("\n=== Mean across conditions (lower RMSE / higher r is better) ===")
        print(verdict.to_string())
        print(f"\nBest variant (log10 RMSE): {verdict['mean_rmse_log10'].idxmin()}")
    return metrics


def run_benchmark(
    variants: Optional[List[str]] = None,
    out_csv: Optional[str] = None,
    summary_filename: str = "proteome_massfrac_summary.png",
    davidi_summary_filename: str = "proteome_massfrac_summary_davidi_alpha.png",
    scatter_prefix: str = "proteome_massfrac",
) -> Tuple[pd.DataFrame, List[ComparisonResult]]:
    """Run max-growth benchmark across conditions x kcat variants.

    Does not overwrite fixed-mu outputs. Default writes
    ``proteome_prediction_massfrac.csv`` and ``proteome_massfrac_summary*.png``
    under ``DATA_DIR`` / ``FIG_DIR``.

    Args:
        variants: Subset of ``HECKMANN_KAPP_COLUMNS`` keys. None = all variants.
        out_csv: Metrics CSV path. None -> ``DATA_DIR/proteome_prediction_massfrac.csv``.
        summary_filename: Bar-summary PNG name in ``FIG_DIR``.
        davidi_summary_filename: Optional davidi/alpha-only summary PNG name.
        scatter_prefix: Prefix for per-condition scatter PNGs in ``FIG_DIR``.

    Returns:
        Tuple[pd.DataFrame, List[ComparisonResult]]: metrics table and per-case
        results.
    """
    if variants is None:
        variant_list = list(HECKMANN_KAPP_COLUMNS)
    else:
        unknown = [v for v in variants if v not in HECKMANN_KAPP_COLUMNS]
        if unknown:
            raise KeyError(
                f"Unknown variant(s) {unknown}; expected subset of "
                f"{list(HECKMANN_KAPP_COLUMNS)}"
            )
        variant_list = list(variants)

    log_environment(mode="max_growth")
    print(f"Running variants only: {variant_list}")
    os.makedirs(DATA_DIR, exist_ok=True)
    os.makedirs(FIG_DIR, exist_ok=True)

    copies_long = load_schmidt_copies(SCHMIDT_XLSX)
    meta = load_schmidt_metadata(SCHMIDT_XLSX)

    if not os.path.exists(HECKMANN_XLSX):
        raise FileNotFoundError(f"Heckmann workbook not found: {HECKMANN_XLSX}")
    heckmann_df = pd.read_excel(HECKMANN_XLSX, HECKMANN_SHEET)
    for col in (
        HECKMANN_KAPP_COLUMNS[v] for v in variant_list if HECKMANN_KAPP_COLUMNS[v]
    ):
        if col not in heckmann_df.columns:
            raise KeyError(f"Heckmann column '{col}' not in sheet {HECKMANN_SHEET}")

    conditions = list(CONDITION_TO_CARBON_REV)
    print(f"\nModeled conditions ({len(conditions)}): {conditions}\n")

    transporter_bases = load_transporter_base_ids(TRANSPORTER_CSV)
    transporter_uids = pure_transporter_proteins(load_base_model(), transporter_bases)
    print(f"Excluding {len(transporter_uids)} pure-transporter proteins from comparison.\n")

    results: List[ComparisonResult] = []
    for variant in variant_list:
        print(f"--- variant: {variant} ---")
        base_variant_model = make_variant_model(variant, heckmann_df)
        mw = protein_mw_series(base_variant_model)

        for condition in conditions:
            carbon_rev = CONDITION_TO_CARBON_REV[condition]
            ref_mu = reference_growth_rate(condition, meta)

            cond_rows = copies_long[copies_long["condition"] == condition]
            if cond_rows.empty:
                print(f"[skip] {condition}: no proteomics in S6")
                continue
            meas_copies = cond_rows.groupby("uniprot")["copies_per_cell"].sum()
            meas_copies = meas_copies.drop(index=transporter_uids, errors="ignore")
            meas_mass_frac = to_mass_fraction(meas_copies, mw)

            model = base_variant_model.copy()
            try:
                set_medium_and_pool(model, carbon_rev)
                pred_usage, achieved_mu = predict_proteome_max_growth(model)
            except (RuntimeError, KeyError) as exc:
                print(f"[skip] {condition}/{variant}: {exc}")
                continue
            pred_usage = pred_usage.drop(index=transporter_uids, errors="ignore")
            pred_mass_frac = to_mass_fraction(pred_usage, mw)

            res = compute_comparison(
                pred_mass_frac, meas_mass_frac, condition, variant, achieved_mu, ref_mu
            )
            results.append(res)
            plot_scatter(res, FIG_DIR, file_prefix=scatter_prefix)
            print(
                f"  {condition:>12s} | mu_sim={achieved_mu:4.2f} mu_exp={ref_mu:4.2f} | "
                f"n={res.n_compared:4d} | RMSE_log10={res.rmse_log10:.3f} | "
                f"r_log10={res.pearson_log10:.3f}"
            )

    metrics = _save_metrics_and_summaries(
        results,
        metrics_extra=None,
        out_csv=out_csv
        or os.path.join(DATA_DIR, "proteome_prediction_massfrac.csv"),
        summary_filename=summary_filename,
        davidi_summary_filename=davidi_summary_filename,
    )
    return metrics, results


def run_benchmark_fixed_mu_min_pool() -> Tuple[pd.DataFrame, List[ComparisonResult]]:
    """Fix biomass to experimental mu; minimize protein pool; same comparisons.

    Does NOT re-run max-growth simulations. Writes separate outputs:
    ``proteome_prediction_massfrac_fixedmu_minpool.csv`` and
    ``proteome_massfrac_fixedmu_minpool_summary*.png``.

    Returns:
        Tuple[pd.DataFrame, List[ComparisonResult]]: metrics table and per-case
        results.
    """
    log_environment(mode="fixed_mu_min_pool")
    os.makedirs(DATA_DIR, exist_ok=True)
    os.makedirs(FIG_DIR, exist_ok=True)

    copies_long = load_schmidt_copies(SCHMIDT_XLSX)
    meta = load_schmidt_metadata(SCHMIDT_XLSX)

    if not os.path.exists(HECKMANN_XLSX):
        raise FileNotFoundError(f"Heckmann workbook not found: {HECKMANN_XLSX}")
    heckmann_df = pd.read_excel(HECKMANN_XLSX, HECKMANN_SHEET)
    for col in (c for c in HECKMANN_KAPP_COLUMNS.values() if c):
        if col not in heckmann_df.columns:
            raise KeyError(f"Heckmann column '{col}' not in sheet {HECKMANN_SHEET}")

    conditions = list(CONDITION_TO_CARBON_REV)
    print(f"\nModeled conditions ({len(conditions)}): {conditions}\n")

    transporter_bases = load_transporter_base_ids(TRANSPORTER_CSV)
    transporter_uids = pure_transporter_proteins(load_base_model(), transporter_bases)
    print(f"Excluding {len(transporter_uids)} pure-transporter proteins from comparison.\n")

    results: List[ComparisonResult] = []
    pool_rows: List[dict] = []
    for variant in HECKMANN_KAPP_COLUMNS:
        print(f"--- variant: {variant} ---")
        base_variant_model = make_variant_model(variant, heckmann_df)
        mw = protein_mw_series(base_variant_model)

        for condition in conditions:
            carbon_rev = CONDITION_TO_CARBON_REV[condition]
            ref_mu = reference_growth_rate(condition, meta)
            if not np.isfinite(ref_mu) or ref_mu <= 0:
                print(f"[skip] {condition}/{variant}: invalid experimental mu={ref_mu}")
                continue

            cond_rows = copies_long[copies_long["condition"] == condition]
            if cond_rows.empty:
                print(f"[skip] {condition}: no proteomics in S6")
                continue
            meas_copies = cond_rows.groupby("uniprot")["copies_per_cell"].sum()
            meas_copies = meas_copies.drop(index=transporter_uids, errors="ignore")
            meas_mass_frac = to_mass_fraction(meas_copies, mw)

            model = base_variant_model.copy()
            try:
                set_medium_and_pool(model, carbon_rev)
                pred_usage, achieved_mu, pool_used = predict_proteome_fixed_mu_min_pool(
                    model, ref_mu
                )
            except (RuntimeError, KeyError, ValueError) as exc:
                print(f"[skip] {condition}/{variant}: {exc}")
                continue
            pred_usage = pred_usage.drop(index=transporter_uids, errors="ignore")
            pred_mass_frac = to_mass_fraction(pred_usage, mw)

            res = compute_comparison(
                pred_mass_frac, meas_mass_frac, condition, variant, achieved_mu, ref_mu
            )
            results.append(res)
            pool_rows.append(
                {
                    "condition": condition,
                    "variant": variant,
                    "pool_used": pool_used,
                }
            )
            plot_scatter(
                res, FIG_DIR, file_prefix="proteome_massfrac_fixedmu_minpool"
            )
            print(
                f"  {condition:>12s} | mu_fix={achieved_mu:4.2f} mu_exp={ref_mu:4.2f} | "
                f"pool={pool_used:.4f} | n={res.n_compared:4d} | "
                f"RMSE_log10={res.rmse_log10:.3f} | r_log10={res.pearson_log10:.3f}"
            )

    metrics = _save_metrics_and_summaries(
        results,
        metrics_extra=pd.DataFrame(pool_rows) if pool_rows else None,
        out_csv=os.path.join(DATA_DIR, "proteome_prediction_massfrac_fixedmu_minpool.csv"),
        summary_filename="proteome_massfrac_fixedmu_minpool_summary.png",
        davidi_summary_filename="proteome_massfrac_fixedmu_minpool_summary_davidi_alpha.png",
    )
    return metrics, results


# %% [markdown]
# ## Lightweight sanity check

# %%
def _sanity_check_mass_fraction() -> None:
    """Assert mass fractions sum to 1 and scale-invariance holds."""
    ab = pd.Series([1.0, 2.0, 3.0], index=["A", "B", "C"])
    mw = pd.Series([10.0, 20.0, 30.0], index=["A", "B", "C"])
    mf = to_mass_fraction(ab, mw)
    assert abs(mf.sum() - 1.0) < 1e-12, "mass fractions must sum to 1"
    # scaling abundance by a constant leaves mass fractions unchanged.
    mf2 = to_mass_fraction(ab * 5.0, mw)
    assert np.allclose(mf.values, mf2.values), "mass fraction must be scale-invariant"
    print("[sanity] mass-fraction normalization OK.")


# %%
# Baseline (eciML1515) vs Heckmann–Davidi calibration RMSE by condition.
# Uses existing four-way metrics CSV (no re-solve). Uncomment / run cell to regenerate.
# plot_baseline_vs_heckmann_rmse()


# %%
if __name__ == "__main__":
    import argparse

    _parser = argparse.ArgumentParser(
        description="eciML1515 proteome prediction benchmark"
    )
    _parser.add_argument(
        "--mode",
        choices=("max_growth", "fixed_mu_min_pool"),
        default="fixed_mu_min_pool",
        help=(
            "max_growth: maximize biomass under pool constraint (previous benchmark). "
            "fixed_mu_min_pool: fix biomass to experimental mu and minimize protein pool. "
            "Default is fixed_mu_min_pool; does not re-run max_growth."
        ),
    )
    _parser.add_argument(
        "--variants",
        type=str,
        default=None,
        help=(
            "Comma-separated subset of variants (e.g. baseline,heckmann_up_only). "
            "Default: all registered variants. Only applies to --mode max_growth."
        ),
    )
    _args = _parser.parse_args()
    _sanity_check_mass_fraction()
    if _args.mode == "max_growth":
        _variant_list = (
            [v.strip() for v in _args.variants.split(",") if v.strip()]
            if _args.variants
            else None
        )
        # Dedicated outputs when running the upward-only pair (avoid clobbering
        # the full multi-variant max-growth CSV).
        _up_pair = _variant_list is not None and set(_variant_list) == {
            "baseline",
            "heckmann_up_only",
        }
        _hybrid_only = _variant_list == ["heckmann_meas_full_pred_up"]
        _davidi_s1b_only = _variant_list == ["heckmann_davidi_s1b_full_pred_up"]
        if _up_pair:
            _metrics, _results = run_benchmark(
                variants=_variant_list,
                out_csv=os.path.join(
                    DATA_DIR, "proteome_prediction_massfrac_up_only.csv"
                ),
                summary_filename="proteome_massfrac_up_only_summary.png",
                davidi_summary_filename="proteome_massfrac_up_only_summary_extra.png",
                scatter_prefix="proteome_massfrac_up_only",
            )
        elif _hybrid_only:
            # Run new hybrid only; merge with prior baseline/up_only metrics for
            # three-way comparison (skip re-running old variants).
            _prior_csv = os.path.join(
                DATA_DIR, "proteome_prediction_massfrac_up_only.csv"
            )
            if not os.path.exists(_prior_csv):
                raise FileNotFoundError(
                    f"Need prior up_only metrics at {_prior_csv} for three-way compare"
                )
            _metrics_new, _results = run_benchmark(
                variants=_variant_list,
                out_csv=os.path.join(
                    DATA_DIR, "proteome_prediction_massfrac_meas_full_pred_up.csv"
                ),
                summary_filename="proteome_massfrac_meas_full_pred_up_summary.png",
                davidi_summary_filename=(
                    "proteome_massfrac_meas_full_pred_up_summary_extra.png"
                ),
                scatter_prefix="proteome_massfrac_meas_full_pred_up",
            )
            _prior = pd.read_csv(_prior_csv)
            _prior = _prior[
                _prior["variant"].isin(["baseline", "heckmann_up_only"])
            ]
            _combined = pd.concat([_prior, _metrics_new], ignore_index=True)
            _combined_csv = os.path.join(
                DATA_DIR, "proteome_prediction_massfrac_up_vs_meas_hybrid.csv"
            )
            _combined.to_csv(_combined_csv, index=False)
            print(f"\nMerged three-way metrics -> {_combined_csv}")
            _summary_fig = plot_summary(
                _combined,
                FIG_DIR,
                filename="proteome_massfrac_baseline_up_meas_hybrid_summary.png",
            )
            print(f"Saved three-way summary -> {_summary_fig}")
            _verdict = _combined.groupby("variant").agg(
                mean_rmse_log10=("rmse_log10", "mean"),
                mean_r_log10=("pearson_log10", "mean"),
            )
            print("\n=== Three-way mean (lower RMSE / higher r better) ===")
            print(_verdict.to_string())
            print(
                f"\nBest variant (log10 RMSE): {_verdict['mean_rmse_log10'].idxmin()}"
            )
            _metrics = _combined
        elif _davidi_s1b_only:
            # Run davidi-on-S1B-keys hybrid only; merge with prior three variants.
            _prior_csv = os.path.join(
                DATA_DIR, "proteome_prediction_massfrac_up_vs_meas_hybrid.csv"
            )
            if not os.path.exists(_prior_csv):
                raise FileNotFoundError(
                    f"Need prior three-way metrics at {_prior_csv} for four-way compare"
                )
            _metrics_new, _results = run_benchmark(
                variants=_variant_list,
                out_csv=os.path.join(
                    DATA_DIR,
                    "proteome_prediction_massfrac_davidi_s1b_full_pred_up.csv",
                ),
                summary_filename=(
                    "proteome_massfrac_davidi_s1b_full_pred_up_summary.png"
                ),
                davidi_summary_filename=(
                    "proteome_massfrac_davidi_s1b_full_pred_up_summary_extra.png"
                ),
                scatter_prefix="proteome_massfrac_davidi_s1b_full_pred_up",
            )
            _prior = pd.read_csv(_prior_csv)
            _prior = _prior[
                _prior["variant"].isin(
                    ["baseline", "heckmann_up_only", "heckmann_meas_full_pred_up"]
                )
            ]
            _combined = pd.concat([_prior, _metrics_new], ignore_index=True)
            _combined_csv = os.path.join(
                DATA_DIR,
                "proteome_prediction_massfrac_fourway_davidi_s1b.csv",
            )
            _combined.to_csv(_combined_csv, index=False)
            print(f"\nMerged four-way metrics -> {_combined_csv}")
            _summary_fig = plot_summary(
                _combined,
                FIG_DIR,
                filename="proteome_massfrac_fourway_davidi_s1b_summary.png",
            )
            print(f"Saved four-way summary -> {_summary_fig}")
            _verdict = _combined.groupby("variant").agg(
                mean_rmse_log10=("rmse_log10", "mean"),
                mean_r_log10=("pearson_log10", "mean"),
            )
            print("\n=== Four-way mean (lower RMSE / higher r better) ===")
            print(_verdict.to_string())
            print(
                f"\nBest variant (log10 RMSE): {_verdict['mean_rmse_log10'].idxmin()}"
            )
            _metrics = _combined
        else:
            _metrics, _results = run_benchmark(variants=_variant_list)
    else:
        if _args.variants:
            raise SystemExit("--variants is only supported with --mode max_growth")
        _metrics, _results = run_benchmark_fixed_mu_min_pool()
