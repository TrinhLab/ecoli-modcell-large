# ---
# jupyter:
#   jupytext:
#     formats: ipynb,py:percent
#     text_representation:
#       extension: .py
#       format_name: percent
#       format_version: '1.3'
#       jupytext_version: 1.19.4
#   kernelspec:
#     display_name: Python 3
#     language: python
#     name: python3
# ---

# %%
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import os, argparse
import sys
import math
import cobra
import scipy as sp
import straindesign as sd
import geckopy
import re
import Bio
import Bio.SeqUtils
import seaborn as sns
from collections import Counter
np.set_printoptions(legacy='1.25')

sns.set_style('ticks', {"font.family": 'Arial'})
sns.set_context("notebook", font_scale=0.9)


# %%
parent_model = cobra.io.load_model("iML1515")
parent_model

# %%
# load original ec model
ec_model = geckopy.io.read_sbml_ec_model(r"../models/eciML1515.xml")
ec_model

# %%
from geckopy.experimental.molecular_weights import extract_proteins

df = extract_proteins(ec_model)
for row in df.itertuples():
    ec_model.proteins.get_by_id(row[2]).mw = row[3]

# %%
ec_model.constrain_pool(
    p_total=0.32,
    sigma_saturation_factor=1,
    fn_mass_fraction_unmeasured_matched=1
)
ec_model.protein_pool_exchange

# %%
parent_rxn = [r.id for r in parent_model.reactions]
# Strip arm_, REV, and isozyme NoN suffixes so ec ids match parent BiGG ids.
ec_rxn = [
    re.sub(r"(?:_REVNo\d+|_REV|No\d+)$", "", rid[4:] if rid.startswith("arm_") else rid)
    for rid in (r.id for r in ec_model.reactions)
]

for r in parent_rxn:
    if r not in ec_rxn:
        print(r, parent_model.reactions.get_by_id(r).reaction, parent_model.reactions.get_by_id(r).bounds)


# %%
for r in ec_model.metabolites.glc__D_e.reactions:
    print(r.id, r.reaction)

# %%
# Heckmann 2020 (PNAS 2001562117) turnover numbers. Use the KO_ALE_davidi
# ensemble kappmax vector, which was the best-performing variant for proteome
# prediction (see models/simulation_test.md). react_id is a BiGG id with '_b'
# marking the reverse direction; kappmax is in 1/s.
heckman_data = pd.read_excel(
    r"../models/Heckmann_data/pnas.2001562117.sd01.xlsx",
    sheet_name="Dataset_S1C_turnover_n",
)
HECKMANN_KAPP_COLUMN = "kappmax_KO_ALE_davidi_per_pp_per_s_ensemble_model"
heckman_data.head()

# %%
from __future__ import annotations

import functools
import math
import re
from typing import Dict, Tuple

# Geckopy isozyme suffix (strip before matching Heckman ``bigg.id``).
_NO_ISO_SUFFIX: re.Pattern[str] = re.compile(r"No\d+$")


@functools.lru_cache(maxsize=16384)
def parse_ec_reaction_id_to_heckman_base(reaction_id: str) -> Tuple[str, bool]:
    """Map an ec_model reaction id to Heckman ``bigg.id`` base and direction.

    Geckopy isoforms use a trailing ``No1``, ``No2``, ... suffix on the BiGG id.
    Reverse arms use ``_REV`` (e.g. ``..._REVNo1``) before the isozyme suffix.
    Heckman uses ``_f`` for forward and ``_b`` for reverse (equivalent to ``_REV``).

    Some ec_model reactions use an ``arm_`` prefix (e.g. ``arm_ACALD_REVNo1``,
    ``arm_PFKNo2``); that prefix is stripped before resolving the BiGG base for
    Heckman lookup.

    Args:
        reaction_id (str): ec_model reaction identifier, unitless string id.

    Returns:
        tuple[str, bool]: ``(base_bigg_id, is_reverse)`` where ``is_reverse`` is
            True when the model reaction is the reverse arm (maps to Heckman ``_b``).
    """
    rid = reaction_id[4:] if reaction_id.startswith("arm_") else reaction_id
    if "_REV" in rid:
        pre = rid.split("_REV", 1)[0]
        return _NO_ISO_SUFFIX.sub("", pre), True
    return _NO_ISO_SUFFIX.sub("", rid), False


def build_heckman_kappmax_lookup(
    heckman_data: pd.DataFrame,
    kapp_column: str = "kappmax_KO_ALE_davidi_per_pp_per_s_ensemble_model",
    bigg_column: str = "react_id",
) -> Dict[Tuple[str, bool], float]:
    """Index Heckman kappmax by BiGG base id and direction.

    Args:
        heckman_data (pd.DataFrame): Table with Heckman ``bigg.id`` and kapp columns.
        kapp_column (str): Column name for kappmax in s^-1 (1/s).
        bigg_column (str): Column name for BiGG reaction id (with optional ``_f`` / ``_b``).

    Returns:
        dict[tuple[str, bool], float]: Maps ``(base_id, is_reverse)`` to kappmax in s^-1.
            Rows without ``_f`` / ``_b`` are treated as forward (``is_reverse`` False).
            If duplicate keys exist, the maximum kappmax is kept.
    """
    sub = heckman_data[[bigg_column, kapp_column]].copy()
    sub[kapp_column] = pd.to_numeric(sub[kapp_column], errors="coerce")
    sub = sub.dropna(subset=[bigg_column, kapp_column], how="any")
    bids = sub[bigg_column].astype(str)
    ends_b = bids.str.endswith("_b")
    ends_f = bids.str.endswith("_f")
    directional = ends_b | ends_f
    base = bids.where(~directional, bids.str.slice(0, -2))
    tmp = pd.DataFrame(
        {
            "base": base,
            "is_rev": ends_b,
            "kapp": sub[kapp_column].astype("float64"),
        }
    )
    grouped = tmp.groupby(["base", "is_rev"], sort=False)["kapp"].max()
    return {(str(b), bool(rev)): float(v) for (b, rev), v in grouped.items()}


def apply_heckman_kappmax_replacement(
    ec_model,
    heckman_kapp_lookup: Dict[Tuple[str, bool], float],
) -> pd.DataFrame:
    """Replace each protein kcat with the Heckmann kappmax where available.

    This is a full REPLACEMENT (not a floor): for every protein and every
    reaction in ``protein.kcats``, the ec reaction id is mapped to Heckmann
    ``(base, direction)``; if a matching kappmax exists, the model kcat is
    overwritten with it regardless of whether it is larger or smaller. Reactions
    without a Heckmann match keep their published kcat.

    Args:
        ec_model: Geckopy ec model with ``proteins`` and per-protein ``kcats``.
        heckman_kapp_lookup (dict): Pre-built map from
            :func:`build_heckman_kappmax_lookup` (keys ``(base_id, is_reverse)``,
            values kappmax in s^-1 (1/s)).

    Returns:
        pd.DataFrame: One row per replacement with columns ``protein_id``,
            ``reaction_id``, ``kcat_old``, ``kcat_new``, ``heckman_base``,
            ``is_reverse``.
    """
    lookup_get = heckman_kapp_lookup.get
    rows: list[tuple[str, str, object, float, str, bool]] = []
    for prot in ec_model.proteins:
        pid = prot.id
        kcats = prot.kcats
        for rxn, kcat in list(kcats.items()):
            rid = rxn.id
            base, is_rev = parse_ec_reaction_id_to_heckman_base(rid)
            kapp = lookup_get((base, is_rev))
            if kapp is None:
                continue
            kcats[rxn] = kapp
            rows.append((pid, rid, kcat, kapp, base, is_rev))
    cols = [
        "protein_id",
        "reaction_id",
        "kcat_old",
        "kcat_new",
        "heckman_base",
        "is_reverse",
    ]
    return pd.DataFrame.from_records(rows, columns=cols)


heckman_kapp_lookup = build_heckman_kappmax_lookup(heckman_data)
df_kcat_heckman_updates = apply_heckman_kappmax_replacement(ec_model, heckman_kapp_lookup)
print(
    f"Heckman lookup keys: {len(heckman_kapp_lookup)}; "
    f"kcat entries replaced: {len(df_kcat_heckman_updates)}"
)
df_kcat_heckman_updates.head(10)

# %%
# Scatter of old vs new kcat with regression line and R^2.
# R^2 = squared Pearson correlation between kcat_old and kcat_new.
_x = df_kcat_heckman_updates['kcat_old'].to_numpy(dtype=float)
_y = df_kcat_heckman_updates['kcat_new'].to_numpy(dtype=float)
# Log axes require strictly positive values; fit/correlation in log10 space.
_mask = np.isfinite(_x) & np.isfinite(_y) & (_x > 0) & (_y > 0)
_x, _y = _x[_mask], _y[_mask]
_lx, _ly = np.log10(_x), np.log10(_y)
_r = np.corrcoef(_lx, _ly)[0, 1]
_r2 = _r ** 2

sns.set_palette('pastel')
_pastel = sns.color_palette('pastel')
fig, ax = plt.subplots(figsize=(6, 6))
ax.scatter(_x, _y, color=_pastel[0], edgecolor='black', alpha=0.8, s=75)

# Least-squares regression line fit in log10 space, drawn on log axes.
_slope, _intercept = np.polyfit(_lx, _ly, 1)
_lxline = np.linspace(_lx.min(), _lx.max(), 100)
ax.plot(10 ** _lxline, 10 ** (_slope * _lxline + _intercept), color=_pastel[3], lw=2,)

# y = x reference diagonal.
_lim_lo = min(_x.min(), _y.min())
_lim_hi = max(_x.max(), _y.max())
ax.plot([_lim_lo, _lim_hi], [_lim_lo, _lim_hi], ls='--', color='grey', lw=1)

ax.set_xscale('log')
ax.set_yscale('log')
ax.set_xlabel('kcat_old')
ax.set_ylabel('kcat_new')
ax.set_title('Heckman kcat updates')
ax.text(0.05, 0.95, f'$R^2$ = {_r2:.3f} (log-log)', transform=ax.transAxes,
        va='top', ha='left', fontsize=12)
ax.legend(loc='lower right')
plt.tight_layout()
plt.show()
print(f"R^2 = {_r2:.4f} (Pearson r = {_r:.4f}, log10 space)")

# %%
# for prot in ec_model.proteins:
#     pid = prot.id
#     kcats = prot.kcats
#     for rxn, kcat in list(kcats.items()):
#         rid = rxn.id
#         base, is_rev = parse_ec_reaction_id_to_heckman_base(rid)
#         curr = float(kcat)
#         curr_bad = math.isnan(curr)
#         if not curr_bad and curr < 6.32:
#             kcats[rxn] = 6.32
            

geckopy.io.write_sbml_ec_model(ec_model, r"../models/eciML1515_heckman.xml")

# %%
df_ecoli_cost_seq = pd.read_excel(r"../data/ecoli_cost_sequence_merged.xlsx")
df_ecoli_cost_seq.head()

# %%
# One row per (protein, enzymatic reaction); kcat from geckopy is in 1/s.
uniprot_seq = (
    df_ecoli_cost_seq.drop_duplicates(subset=["UniProt ID"])
    .set_index("UniProt ID")["Sequence"]
)


def get_parent_reaction_id(reaction_id: str) -> str:
    """Return parent-model reaction id from an EC-model reaction id.

    Strips ``arm_`` prefix, reverse ``_REV`` / ``_REVNoN``, and isozyme ``NoN``
    suffixes so the id matches the parent BiGG reaction.

    Args:
        reaction_id (str): EC-model reaction id (dimensionless string), for example
            ``PFKNo1``, ``ACALD_REVNo2``, ``arm_PFKNo2``, or ``GHMT2r_REVNo1``.

    Returns:
        str: Parent-model reaction id (dimensionless string) with EC suffixes
        removed.
    """
    rid = reaction_id[4:] if reaction_id.startswith("arm_") else reaction_id
    return re.sub(r"(?:_REVNo\d+|_REV|No\d+)$", "", rid)


def get_parent_reaction_string(parent_reaction_id: str) -> object:
    """Return the stoichiometric reaction string from the parent GEM.

    Args:
        parent_reaction_id (str): Parent-model reaction id (dimensionless string),
            typically from :func:`get_parent_reaction_id`.

    Returns:
        object: Mass-balanced reaction string (dimensionless metabolite ids and
        stoichiometric coefficients as written by COBRApy), or ``pd.NA`` if the
        id is not present in ``parent_model.reactions``.
    """
    try:
        return parent_model.reactions.get_by_id(parent_reaction_id).reaction
    except KeyError:
        return pd.NA


def _merged_parent_reaction_annotations(parent_reaction_id: str) -> dict[str, object]:
    """Merge annotation dicts from a parent-model reaction.

    Args:
        parent_reaction_id (str): Parent-model reaction id (dimensionless string).

    Returns:
        dict[str, object]: Merged mapping from ``.annotation`` and ``.annotations``.
        Empty if ``parent_reaction_id`` is not in ``parent_model.reactions``.
    """
    try:
        parent_rxn = parent_model.reactions.get_by_id(parent_reaction_id)
    except KeyError:
        return {}

    annotation: dict[str, object] = {}
    if hasattr(parent_rxn, "annotation") and isinstance(parent_rxn.annotation, dict):
        annotation.update(parent_rxn.annotation)
    if hasattr(parent_rxn, "annotations") and isinstance(parent_rxn.annotations, dict):
        annotation.update(parent_rxn.annotations)
    return annotation


def get_ec_number(parent_reaction_id: str) -> object:
    """Return EC annotation from a parent-model reaction.

    Args:
        parent_reaction_id (str): Parent-model reaction id (dimensionless string).

    Returns:
        object: EC number annotation (dimensionless identifier), or ``pd.NA`` if
        the reaction or annotation is missing.
    """
    annotation = _merged_parent_reaction_annotations(parent_reaction_id)
    if not annotation:
        return pd.NA

    for key in ("ec-code", "ec_number", "ec-number", "ec"):
        if key not in annotation:
            continue
        ec_number = annotation[key]
        if ec_number is None:
            continue
        if isinstance(ec_number, (list, tuple, set, np.ndarray, pd.Series)):
            ec_values = [str(x) for x in ec_number if x is not None and str(x) != "nan"]
            if ec_values:
                return ";".join(ec_values)
            continue
        if pd.isna(ec_number):
            continue
        return ec_number

    return pd.NA


_SABIO_RK_IN_STRING = re.compile(
    r"(?:https?://)?(?:www\.)?identifiers\.org/sabiork[:/](\d+)|\bsabiork[:/](\d+)",
    re.IGNORECASE,
)


def _strings_from_annotation_value(val: object) -> list[str]:
    """Flatten an annotation field value into plain strings.

    Args:
        val (object): Value from a reaction annotation (may be nested).

    Returns:
        list[str]: Non-empty string fragments (dimensionless).
    """
    if val is None:
        return []
    if isinstance(val, (list, tuple, set, np.ndarray, pd.Series)):
        out: list[str] = []
        for x in val:
            if isinstance(x, tuple) and len(x) >= 2:
                out.extend(_strings_from_annotation_value(x[1]))
            else:
                out.extend(_strings_from_annotation_value(x))
        return out
    try:
        if pd.isna(val):
            return []
    except (ValueError, TypeError):
        pass
    s = str(val).strip()
    return [s] if s and s.lower() != "nan" else []


def _parse_sabio_rk_ids_from_annotation_value(val: object) -> list[str]:
    """Parse SABIO-RK numeric ids from an annotation value.

    Args:
        val (object): Annotation value (string, number, list, etc.).

    Returns:
        list[str]: SABIO-RK reaction ids as digit strings (dimensionless).
    """
    ids: list[str] = []
    for piece in _strings_from_annotation_value(val):
        found = False
        for m in _SABIO_RK_IN_STRING.finditer(piece):
            g1, g2 = m.group(1), m.group(2)
            if g1:
                ids.append(g1)
                found = True
            elif g2:
                ids.append(g2)
                found = True
        if not found and piece.isdigit():
            ids.append(piece)
    return ids


def get_sabio_rk(parent_reaction_id: str) -> object:
    """Return SABIO-RK reaction id(s) from a parent-model reaction.

    SBML MIRIAM URIs such as ``https://identifiers.org/sabiork/146`` are parsed by
    COBRA into the ``sabiork`` provider key; MAT models may use ``sabiork.reaction``.

    Args:
        parent_reaction_id (str): Parent-model reaction id (dimensionless string).

    Returns:
        object: Semicolon-separated SABIO-RK ids (dimensionless strings), or
        ``pd.NA`` if none are found.
    """
    annotation = _merged_parent_reaction_annotations(parent_reaction_id)
    if not annotation:
        return pd.NA

    collected: list[str] = []
    priority_keys = ("sabiork", "sabiork.reaction", "sabio-rk", "sabio_rk", "SABIO-RK")
    for key in priority_keys:
        if key not in annotation:
            continue
        collected.extend(_parse_sabio_rk_ids_from_annotation_value(annotation[key]))

    if not collected:
        for key, val in annotation.items():
            if "sabiork" in key.lower() or "sabio" in key.lower():
                collected.extend(_parse_sabio_rk_ids_from_annotation_value(val))

    if not collected:
        return pd.NA

    seen: set[str] = set()
    uniq: list[str] = []
    for x in collected:
        if x not in seen:
            seen.add(x)
            uniq.append(x)
    return ";".join(uniq)


rows: list[dict[str, object]] = []
for prot in ec_model.proteins:
    uid = prot.id.removeprefix("prot_")
    seq = uniprot_seq.get(uid, pd.NA)
    for rxn in prot.reactions:
        parent_reaction_id = get_parent_reaction_id(rxn.id)
        rows.append(
            {
                "protein_id": prot.id,
                "reaction": rxn.id,
                "parent_reaction": parent_reaction_id,
                "reaction_string": get_parent_reaction_string(parent_reaction_id),
                "kcat": prot.kcats[rxn],
                "Sequence": seq,
                "ec_number": get_ec_number(parent_reaction_id),
                "sabio_rk": get_sabio_rk(parent_reaction_id),
            }
        )

df_ec_model_proteins = pd.DataFrame(rows)
df_ec_model_proteins.head()

# %%
df_ec_model_proteins[df_ec_model_proteins['kcat'] <= 1].drop_duplicates(subset=['parent_reaction','protein_id'])

# %%
df_ec_model_proteins[df_ec_model_proteins['kcat'] <= 1].drop_duplicates(subset=['parent_reaction','protein_id']).to_csv('../data/ec_model_native_proteins_kcat_lte_1.csv',index=False)

# %%
ec_core = geckopy.io.read_sbml_ec_model(r"../models/ec_coli_core.xml")
ec_core

# %%
# One row per (protein, enzymatic reaction); kcat from geckopy is in 1/s.
uniprot_seq = (
    df_ecoli_cost_seq.drop_duplicates(subset=["UniProt ID"])
    .set_index("UniProt ID")["Sequence"]
)

rows: list[dict[str, object]] = []
for prot in ec_core.proteins:
    uid = prot.id.removeprefix("prot_")
    seq = uniprot_seq.get(uid, pd.NA)
    for rxn in prot.reactions:
        rows.append(
            {
                "protein_id": prot.id,
                "reaction": rxn.id,
                "reaction_string": rxn.reaction,
                "kcat": prot.kcats[rxn],
                "Sequence": seq,
            }
        )

df_ec_core_proteins = pd.DataFrame(rows)
df_ec_core_proteins.head()

# %%
df_ec_core_proteins['kcat'].min()
