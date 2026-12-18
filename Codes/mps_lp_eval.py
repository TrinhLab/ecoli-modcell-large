"""
mps_lp_eval.py — MPS-based wGCP evaluator for ModCell designs (micro-glc).

Formulation (mirrors modcell-hpc3 C source, functions.cpp::calculate_objective)
-------------------------------------------------------------------------------
For each (design, module) pair:
  1. Apply effective deletions: set LB = UB = 0 for each deleted reaction.
  2. Solve the MPS LP **as-is** — the COST row already encodes the correct
     lexicographic objective:
         minimize(−BIOMAS37 + 0.0001 · EX_prod)
     This simultaneously maximises biomass (primary) and minimises product
     (secondary), equivalent to "min product at max growth" in a single LP.
  3. Read g_max = BIOMAS37.X and p_wgcp = EX_prod.X from the solution.
  4. wGCP = p_wgcp / max_prod_growth.

No second LP or biomass-pinning step is used — that was the previous bug.

Assumptions
-----------
- MPS files live in the problem directory (one per module).
- MPS variables use *new* (renamed) IDs from rxnidmap.csv.
- rxnidmap.csv  : all_ids (original) → new_ids (MPS variable names).
- modelidmap.csv: og_model_ids (design column prefix) → new_model_ids (MPS file stem).
- Solver        : Gurobi (gurobipy), dual-simplex, single thread, matching
                  the settings used in lp_solver_gurobi.cpp.
- Flux units    : mmol gDW⁻¹ h⁻¹ (as encoded in MPS).
- Biomass MPS variable : BIOMAS37 (BIOMASS_Ec_iML1515_core_75p37M).
- Zero tolerance: FLUX_ZERO_TOL = 1e-9.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

import gurobipy as gp
import numpy as np
import pandas as pd

log = logging.getLogger(__name__)

BIOMASS_VAR   = "BIOMAS37"
FLUX_ZERO_TOL = 1e-9


# ---------------------------------------------------------------------------
# Data structures
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class ProblemEntry:
    """Metadata for one production module.

    Attributes:
        og_module_id: Original module ID used as column label (e.g., 'met_MP2TN').
        mps_path: Absolute path to the MPS file for this module.
        prod_rxn_new: MPS variable name for the product exchange reaction
            (from .param, e.g., 'EX_met45').
        max_prod_growth: Reference max-production-at-min-growth value from .param
            (units: mmol gDW⁻¹ h⁻¹).
        ncand: Frozen set of new MPS variable IDs that must never be deleted
            for this module (from .ncand file).
    """

    og_module_id: str
    mps_path: Path
    prod_rxn_new: str
    max_prod_growth: float
    ncand: frozenset


@dataclass
class IdMaps:
    """All ID mapping tables needed for design evaluation.

    Attributes:
        rxn_og2new: Map from original reaction ID → new MPS variable ID.
        rxn_new2og: Inverse map: new MPS variable ID → original reaction ID.
        mod_og2new: Map from og_module_id → MPS file stem (new_model_id).
        prob_index: Map from og_module_id → ProblemEntry.
    """

    rxn_og2new: dict[str, str]
    rxn_new2og: dict[str, str]
    mod_og2new: dict[str, str]
    prob_index: dict[str, ProblemEntry]


# ---------------------------------------------------------------------------
# ID map loading
# ---------------------------------------------------------------------------

def load_id_maps(problem_dir: Path) -> IdMaps:
    """Load rxnidmap, modelidmap, and per-module .param/.ncand files.

    Args:
        problem_dir (Path): Path to directory containing the MPS files,
            modelidmap.csv, rxnidmap.csv, and per-module .param/.ncand files.

    Returns:
        IdMaps: Populated IdMaps dataclass with all mapping tables.

    Raises:
        FileNotFoundError: If modelidmap.csv or rxnidmap.csv are missing.
        KeyError: If required columns are absent in the CSV files.
    """
    rxnidmap_path   = problem_dir / "rxnidmap.csv"
    modelidmap_path = problem_dir / "modelidmap.csv"

    if not rxnidmap_path.exists():
        raise FileNotFoundError(f"rxnidmap.csv not found at {rxnidmap_path}")
    if not modelidmap_path.exists():
        raise FileNotFoundError(f"modelidmap.csv not found at {modelidmap_path}")

    df_rxn = pd.read_csv(rxnidmap_path)
    if not {"all_ids", "new_ids"}.issubset(df_rxn.columns):
        raise KeyError("rxnidmap.csv must contain columns: all_ids, new_ids")

    rxn_og2new: dict[str, str] = dict(zip(df_rxn["all_ids"].astype(str),
                                          df_rxn["new_ids"].astype(str)))
    rxn_new2og: dict[str, str] = dict(zip(df_rxn["new_ids"].astype(str),
                                          df_rxn["all_ids"].astype(str)))

    df_mod = pd.read_csv(modelidmap_path)
    if not {"og_model_ids", "new_model_ids"}.issubset(df_mod.columns):
        raise KeyError("modelidmap.csv must contain columns: og_model_ids, new_model_ids")

    mod_og2new: dict[str, str] = dict(zip(df_mod["og_model_ids"].astype(str),
                                          df_mod["new_model_ids"].astype(str)))

    prob_index: dict[str, ProblemEntry] = {}
    for og_id, new_stem in mod_og2new.items():
        mps_path    = problem_dir / f"{new_stem}.mps"
        param_path  = problem_dir / f"{new_stem}.param"
        ncand_path  = problem_dir / f"{new_stem}.ncand"

        if not mps_path.exists():
            log.warning("MPS file missing for module '%s': %s — skipping", og_id, mps_path)
            continue

        prod_rxn_new, max_prod_growth = _parse_param(param_path)
        ncand = _parse_ncand(ncand_path)

        prob_index[og_id] = ProblemEntry(
            og_module_id=og_id,
            mps_path=mps_path,
            prod_rxn_new=prod_rxn_new,
            max_prod_growth=max_prod_growth,
            ncand=ncand,
        )

    log.info("Loaded ID maps: %d rxns, %d modules", len(rxn_og2new), len(prob_index))
    return IdMaps(
        rxn_og2new=rxn_og2new,
        rxn_new2og=rxn_new2og,
        mod_og2new=mod_og2new,
        prob_index=prob_index,
    )


def _parse_param(param_path: Path) -> tuple[str, float]:
    """Parse a .param file to extract prod_rxn_name and max_prod_growth.

    Args:
        param_path (Path): Path to the .param file.

    Returns:
        tuple[str, float]: (prod_rxn_new MPS variable name, max_prod_growth value
            in mmol gDW⁻¹ h⁻¹).

    Raises:
        FileNotFoundError: If the .param file does not exist.
        ValueError: If required keys are missing or malformed.
    """
    if not param_path.exists():
        raise FileNotFoundError(f".param file not found: {param_path}")

    kv: dict[str, str] = {}
    with open(param_path, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line or "=" not in line:
                continue
            k, v = line.split("=", 1)
            kv[k.strip()] = v.strip()

    try:
        prod_rxn_new    = kv["prod_rxn_name"]
        max_prod_growth = float(kv["max_prod_growth"])
    except KeyError as exc:
        raise ValueError(f"Missing key {exc} in {param_path}") from exc
    except ValueError as exc:
        raise ValueError(f"Malformed max_prod_growth in {param_path}: {kv.get('max_prod_growth')}") from exc

    return prod_rxn_new, max_prod_growth


def _parse_ncand(ncand_path: Path) -> frozenset:
    """Parse a .ncand file into a frozenset of new MPS variable IDs.

    Args:
        ncand_path (Path): Path to the .ncand file. Each non-empty line is
            one new reaction ID (MPS variable name).

    Returns:
        frozenset: Set of new IDs that must not be deleted for this module.
            Empty frozenset if the file does not exist.
    """
    if not ncand_path.exists():
        return frozenset()
    with open(ncand_path, encoding="utf-8") as fh:
        return frozenset(line.strip() for line in fh if line.strip())


# ---------------------------------------------------------------------------
# Gurobi model management
# ---------------------------------------------------------------------------

def make_gurobi_env(output_flag: int = 0) -> gp.Env:
    """Create and start a Gurobi environment matching lp_solver_gurobi.cpp settings.

    Replicates the parameter choices from the ModCell C solver:
    dual simplex, single thread, FeasibilityTol/OptimalityTol = 1e-6,
    ScaleFlag = 2, DualReductions = 0, TimeLimit = 10 s.

    Args:
        output_flag (int): Gurobi OutputFlag (0 = silent). Defaults to 0.

    Returns:
        gp.Env: Configured and started Gurobi environment.
    """
    env = gp.Env(empty=True)
    env.setParam("OutputFlag",      output_flag)
    env.setParam("LogToConsole",    0)
    env.setParam("Method",          1)      # dual simplex (matches C code)
    env.setParam("Threads",         1)      # single thread
    env.setParam("Presolve",        1)      # aggressive presolve
    env.setParam("FeasibilityTol",  1e-6)
    env.setParam("OptimalityTol",   1e-6)
    env.setParam("ScaleFlag",       2)
    env.setParam("DualReductions",  0)      # needed for infeasibility analysis
    env.setParam("InfUnbdInfo",     0)
    env.setParam("Sifting",         0)
    env.setParam("TimeLimit",       10.0)
    env.start()
    return env


def load_mps_models(
    prob_index: dict[str, ProblemEntry],
    env: gp.Env,
) -> dict[str, gp.Model]:
    """Load each module's MPS file and warm-start by solving the WT LP once.

    Mirrors the C code in modcell.cpp::read_problem(), which calls
    ``solver_adv_basis()`` + ``solver_simplex()`` immediately after loading
    each MPS file.  The resulting WT solution (with the MPS COST objective,
    no deletions) establishes a basis where the product flux is at its
    natural minimum (typically 0).

    Because ``gp.Model.copy()`` preserves solution/basis information, every
    copy made in ``solve_wgcp_lp`` will inherit this WT warm basis and the
    dual simplex will re-optimise from there.  This reproduces the degenerate
    LP behaviour of the C code: when a deletion set does NOT force product
    synthesis, the solver stays near the WT vertex (product = 0).

    The stored models must not be modified directly; ``solve_wgcp_lp``
    always works on a copy.

    Args:
        prob_index (dict[str, ProblemEntry]): Module metadata keyed by
            og_module_id.
        env (gp.Env): Shared Gurobi environment (from ``make_gurobi_env``).

    Returns:
        dict[str, gp.Model]: Map from og_module_id to WT-warm-started model.
    """
    models: dict[str, gp.Model] = {}
    for og_id, entry in prob_index.items():
        m = gp.read(str(entry.mps_path), env=env)
        m.ModelName = og_id
        # ── WT warm-start (mirrors C: solver_adv_basis + solver_simplex) ────
        m.optimize()
        if m.Status != gp.GRB.OPTIMAL:
            log.warning(
                "WT solve non-optimal for '%s' (status=%d); "
                "warm basis may be absent — results may differ from C code",
                og_id, m.Status,
            )
        else:
            log.debug(
                "Loaded+WT-solved '%s': %d vars, %d constrs  "
                "WT_obj=%.6f",
                og_id, m.NumVars, m.NumConstrs, m.ObjVal,
            )
        models[og_id] = m
    return models


# ---------------------------------------------------------------------------
# Deletion logic
# ---------------------------------------------------------------------------

def get_effective_deletions(
    deletion_ids_og: list[str],
    insertion_ids_og: list[str],
    ncand_new: frozenset,
    rxn_og2new: dict[str, str],
) -> frozenset:
    """Compute the set of MPS variable names to zero out for a design-module pair.

    Effective deletions = map(deletion_ids_og) − map(insertion_ids_og) − ncand_new.
    IDs in deletion_ids_og that are absent from rxn_og2new are silently skipped
    (they may be gene IDs or IDs not present in this MPS).

    Args:
        deletion_ids_og (list[str]): Original reaction IDs to delete (from
            Deletion_id column of the design CSV).
        insertion_ids_og (list[str]): Original reaction IDs to preserve (from
            <module>(module) column; these are re-inserted for this module).
        ncand_new (frozenset): New MPS variable IDs that must not be deleted
            for this module (from .ncand file).
        rxn_og2new (dict[str, str]): Map from original ID → new MPS variable ID.

    Returns:
        frozenset: New MPS variable IDs to set to zero (LB = UB = 0).
    """
    del_new = frozenset(
        rxn_og2new[d] for d in deletion_ids_og if d in rxn_og2new
    )
    ins_new = frozenset(
        rxn_og2new[i] for i in insertion_ids_og if i in rxn_og2new
    )
    return del_new - ins_new - ncand_new


# ---------------------------------------------------------------------------
# wGCP LP solver  (mirrors modcell-hpc3/src/functions.cpp::calculate_objective)
# ---------------------------------------------------------------------------

def solve_wgcp_lp(
    base_model: gp.Model,
    effective_del_new: frozenset,
    prod_var_name: str,
    biomass_var: str = BIOMASS_VAR,
) -> tuple[float, float, dict[str, float], str]:
    """Evaluate wGCP for one (design, module) pair using a single LP solve.

    Exactly mirrors the C implementation in functions.cpp::calculate_objective:
      1. Copy the base model (original is never mutated).
      2. Apply effective deletions: set LB = UB = 0 for each variable in
         effective_del_new.
      3. Solve with the MPS COST objective unchanged.  The COST row encodes
         ``minimize(−BIOMAS37 + 0.0001·EX_prod)``, which is lexicographically
         equivalent to "maximise biomass, then minimise product" in one solve.
      4. Read g_max = BIOMAS37.X and p_wgcp = EX_prod.X.
      wGCP = p_wgcp / max_prod_growth  (division done by the caller).

    Args:
        base_model (gp.Model): Cached MPS model loaded by load_mps_models().
            Never modified; an internal copy is used.
        effective_del_new (frozenset): New MPS variable IDs to zero out
            (LB = UB = 0) for this design-module pair.
        prod_var_name (str): MPS variable name for the product exchange
            reaction (e.g., ``'EX_ibutoh'``).  Used only for reading the
            product flux after the solve.
        biomass_var (str): MPS variable name for the biomass reaction.
            Defaults to ``'BIOMAS37'``.

    Returns:
        tuple[float, float, dict[str, float], str]:
            - g_max (float): Biomass flux at the LP optimum
              (mmol gDW⁻¹ h⁻¹).  0.0 if infeasible.
            - p_wgcp (float): Product flux at the LP optimum — the wGCP
              numerator (mmol gDW⁻¹ h⁻¹).  0.0 if infeasible.
            - flux_dict (dict[str, float]): ``{new_var_name: flux}`` for
              every variable in the LP solution.  Empty dict if infeasible.
            - status (str): ``'optimal'``, ``'infeasible'``,
              ``'missing_biomass_var'``, ``'missing_prod_var'``, or
              ``'other_N'`` where N is the raw Gurobi status integer.
    """
    m = base_model.copy()

    # ── Apply effective deletions ──────────────────────────────────────────
    for new_id in effective_del_new:
        v = m.getVarByName(new_id)
        if v is not None:
            v.LB = 0.0
            v.UB = 0.0
        else:
            log.debug("Deletion target '%s' not found in model '%s'", new_id, m.ModelName)

    m.update()

    # ── Validate required variables ────────────────────────────────────────
    biom_v = m.getVarByName(biomass_var)
    if biom_v is None:
        log.error("Biomass variable '%s' not in model '%s'", biomass_var, m.ModelName)
        m.dispose()
        return 0.0, 0.0, {}, "missing_biomass_var"

    prod_v = m.getVarByName(prod_var_name)
    if prod_v is None:
        log.error("Product variable '%s' not in model '%s'", prod_var_name, m.ModelName)
        m.dispose()
        return 0.0, 0.0, {}, "missing_prod_var"

    # ── Single LP solve with MPS COST objective (unchanged) ───────────────
    # The COST row: minimize(−BIOMAS37 + 0.0001·EX_prod) already implements
    # lexicographic max-biomass / min-product.  No objective modification needed.
    m.optimize()

    if m.Status != gp.GRB.OPTIMAL:
        status_str = (
            "infeasible" if m.Status == gp.GRB.INFEASIBLE else f"other_{m.Status}"
        )
        log.warning(
            "LP non-optimal for model '%s': status=%d", m.ModelName, m.Status
        )
        m.dispose()
        return 0.0, 0.0, {}, status_str

    g_max  = float(biom_v.X)
    p_wgcp = float(prod_v.X)
    flux_dict: dict[str, float] = {v.VarName: v.X for v in m.getVars()}

    m.dispose()
    return g_max, p_wgcp, flux_dict, "optimal"


# Backward-compatible alias so existing call-sites keep working without change.
solve_two_lps = solve_wgcp_lp


# ---------------------------------------------------------------------------
# Parsimonious FBA (pFBA) — minimize total |flux| at fixed biomass + product
# ---------------------------------------------------------------------------

PFBA_PIN_TOL = 1e-6  # default tolerance for pinning biomass / product (mmol gDW⁻¹ h⁻¹)


def solve_pfba_on_mps(
    base_model: gp.Model,
    effective_del_new: frozenset,
    prod_var_name: str,
    biomass_var: str = BIOMASS_VAR,
    flux_pin_tol: float = PFBA_PIN_TOL,
) -> tuple[float, float, dict[str, float], str]:
    """Two-stage pFBA on an MPS model.

    Stage 1: solve the MPS LP with the COST objective unchanged (same as
    ``solve_wgcp_lp``) to obtain the FBA-optimal biomass (``g_max``) and
    product (``p_fba``) fluxes.

    Stage 2: pin both fluxes within ``flux_pin_tol`` of their stage-1 values
    and replace the objective with ``min Σ|v_i|``.  Absolute-value
    linearization adds one auxiliary variable ``a_i ≥ 0`` and two
    constraints (``a_i ≥ v_i``, ``a_i ≥ −v_i``) per original model variable.
    The minimized sum of auxiliaries is the L1 norm of the flux vector.

    The original cached model is never modified; an internal copy is used for
    both stages.

    Args:
        base_model (gp.Model): Cached MPS model loaded by ``load_mps_models()``.
            Never modified; an internal copy is used.
        effective_del_new (frozenset): New MPS variable IDs to zero out
            (LB = UB = 0) for this design-module pair.
        prod_var_name (str): MPS variable name for the product exchange
            reaction (e.g., ``'EX_ibutoh'``).
        biomass_var (str): MPS variable name for the biomass reaction.
            Defaults to ``'BIOMAS37'``.
        flux_pin_tol (float): Tolerance (mmol gDW⁻¹ h⁻¹) by which biomass
            and product bounds are relaxed around their stage-1 values.
            The feasible range for each pinned variable becomes
            ``[max(original_LB, val − tol), min(original_UB, val + tol)]``.
            Defaults to ``1e-6``.

    Returns:
        tuple[float, float, dict[str, float], str]:
            - g_max (float): Biomass flux from the stage-1 solve
              (mmol gDW⁻¹ h⁻¹).  0.0 if stage 1 is infeasible.
            - p_fba (float): Product flux from the stage-1 solve
              (mmol gDW⁻¹ h⁻¹).  0.0 if stage 1 is infeasible.
            - flux_dict (dict[str, float]): ``{new_var_name: flux}`` for
              every *original* model variable at the pFBA optimum.
              Empty dict if any stage fails.
            - status (str): ``'optimal'`` if both stages succeed; otherwise
              ``'infeasible'``, ``'stage2_infeasible'``, ``'stage2_other_N'``,
              ``'missing_biomass_var'``, ``'missing_prod_var'``, or
              ``'other_N'`` where N is the raw Gurobi status integer.
    """
    m = base_model.copy()

    # ── Apply effective deletions ──────────────────────────────────────────
    for new_id in effective_del_new:
        v = m.getVarByName(new_id)
        if v is not None:
            v.LB = 0.0
            v.UB = 0.0
        else:
            log.debug(
                "Deletion target '%s' not found in model '%s'", new_id, m.ModelName
            )

    m.update()

    # ── Validate required variables ────────────────────────────────────────
    biom_v = m.getVarByName(biomass_var)
    if biom_v is None:
        log.error(
            "Biomass variable '%s' not in model '%s'", biomass_var, m.ModelName
        )
        m.dispose()
        return 0.0, 0.0, {}, "missing_biomass_var"

    prod_v = m.getVarByName(prod_var_name)
    if prod_v is None:
        log.error(
            "Product variable '%s' not in model '%s'", prod_var_name, m.ModelName
        )
        m.dispose()
        return 0.0, 0.0, {}, "missing_prod_var"

    # ── Stage 1: FBA with MPS COST objective ──────────────────────────────
    m.optimize()

    if m.Status != gp.GRB.OPTIMAL:
        status_str = (
            "infeasible" if m.Status == gp.GRB.INFEASIBLE else f"other_{m.Status}"
        )
        log.warning(
            "pFBA stage-1 non-optimal for model '%s': status=%d",
            m.ModelName, m.Status,
        )
        m.dispose()
        return 0.0, 0.0, {}, status_str

    g_max = float(biom_v.X)
    p_fba = float(prod_v.X)

    # ── Pin biomass and product within flux_pin_tol of stage-1 values ─────
    # Bounds are clamped to the variable's existing bounds so no infeasibility
    # is introduced (the stage-1 solution always lies inside [LB, UB]).
    biom_v.LB = max(biom_v.LB, g_max - flux_pin_tol)
    biom_v.UB = min(biom_v.UB, g_max + flux_pin_tol)
    prod_v.LB = max(prod_v.LB, p_fba - flux_pin_tol)
    prod_v.UB = min(prod_v.UB, p_fba + flux_pin_tol)

    # ── Capture original variables before adding auxiliaries ──────────────
    # getVars() returns a stable list; new variables appended by addVars()
    # do not appear here, so flux_dict at the end covers only original vars.
    orig_vars: list[gp.Var] = m.getVars()
    n_orig = len(orig_vars)

    # ── Stage 2: minimize Σ|v| via auxiliary-variable linearization ───────
    # a_i ≥ 0,  a_i ≥  v_i,  a_i ≥ −v_i   for each original variable v_i
    aux = m.addVars(n_orig, lb=0.0, obj=0.0, name="_pfba_aux")
    m.update()

    for i, vi in enumerate(orig_vars):
        m.addConstr(aux[i] >= vi,   name=f"_pfba_p_{i}")
        m.addConstr(aux[i] >= -vi,  name=f"_pfba_n_{i}")

    m.setObjective(gp.quicksum(aux[i] for i in range(n_orig)), gp.GRB.MINIMIZE)
    m.update()

    m.optimize()

    if m.Status != gp.GRB.OPTIMAL:
        status_str = (
            "stage2_infeasible"
            if m.Status == gp.GRB.INFEASIBLE
            else f"stage2_other_{m.Status}"
        )
        log.warning(
            "pFBA stage-2 non-optimal for model '%s': status=%d",
            m.ModelName, m.Status,
        )
        m.dispose()
        return g_max, p_fba, {}, status_str

    # Read fluxes from original variables only (not aux)
    flux_dict: dict[str, float] = {v.VarName: v.X for v in orig_vars}

    m.dispose()
    return g_max, p_fba, flux_dict, "optimal"


# ---------------------------------------------------------------------------
# Flux remapping
# ---------------------------------------------------------------------------

def remap_and_reindex(
    flux_dict: dict[str, float],
    rxn_new2og: dict[str, str],
    rxn_index: pd.Index,
) -> pd.Series:
    """Remap MPS variable names to original IDs and reindex to the master row index.

    New IDs present in flux_dict but absent from rxn_new2og (e.g., module-specific
    LP variables with no original equivalent) are dropped.
    Original IDs in rxn_index but absent from this module's MPS are filled with 0.0.

    Args:
        flux_dict (dict[str, float]): {new_var_name: flux} from an LP solution.
        rxn_new2og (dict[str, str]): Inverse rxnidmap: new ID → original ID.
        rxn_index (pd.Index): Master row index (original reaction IDs from prod_model).

    Returns:
        pd.Series: Flux values indexed by rxn_index, dtype float64. Missing
            entries filled with 0.0.
    """
    og_flux: dict[str, float] = {}
    for new_id, flux in flux_dict.items():
        og_id = rxn_new2og.get(new_id)
        if og_id is not None:
            og_flux[og_id] = flux

    s = pd.Series(og_flux, dtype=float)
    return s.reindex(rxn_index, fill_value=0.0)
