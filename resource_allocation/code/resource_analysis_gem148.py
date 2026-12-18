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
import os
import re
import csv
import ast
import warnings
from collections import Counter, defaultdict
from itertools import combinations

import cobra
import Bio.SeqUtils
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import matplotlib.patches as mpatches
import matplotlib.lines as mlines
import matplotlib.ticker as mtick
from matplotlib.ticker import FuncFormatter, PercentFormatter
from matplotlib.transforms import blended_transform_factory
import seaborn as sns
import plotly.express as px

from numpy.linalg import norm
from scipy import stats
from scipy.cluster.hierarchy import dendrogram, linkage, fcluster, leaves_list
from scipy.spatial.distance import cosine, euclidean, pdist, squareform, jensenshannon
from scipy.stats import pearsonr, spearmanr
from sklearn.decomposition import PCA
from sklearn.linear_model import LinearRegression
from sklearn.metrics import (
    silhouette_score,
    calinski_harabasz_score,
    davies_bouldin_score,
)
from sklearn.model_selection import train_test_split
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings('ignore')

# customization and color
np.set_printoptions(legacy='1.25')
sns.set_style("ticks", {'font.family': 'Arial',})
sns.set_context("notebook", font_scale=1.0)

set2_hex = ['#66c2a5', '#fc8d62', '#8da0cb',  '#e78ac3', '#a6d854', '#ffd92f', '#e5c494', '#b3b3b3']
npj_hex = ['#E64B35', '#4DBBD5', '#00A087', '#3C5488', '#F39B7F', '#8491B4', '#91D1C2', '#DC0000', '#7E6148', '#B09C85']
px_palette = [c if c.startswith('#') else '#{:02x}{:02x}{:02x}'.format(*map(int, re.findall(r'\d+', c)[:3])) for c in px.colors.qualitative.Prism]
px_palette_pastel = [c if c.startswith('#') else '#{:02x}{:02x}{:02x}'.format(*map(int, re.findall(r'\d+', c)[:3])) for c in px.colors.qualitative.Pastel]
px_palette_ant = [c if c.startswith('#') else '#{:02x}{:02x}{:02x}'.format(*map(int, re.findall(r'\d+', c)[:3])) for c in px.colors.qualitative.Antique]

# %matplotlib inline

# %%
solution_id = 'a6_b2'

base_path = "../../"
# pf_path = os.path.join(base_path,'Results/modcell_150','{}_500_1000-nd.csv'.format(solution_id))
pf_path = os.path.join(base_path,'Analysis/universal/results','{}_delmin.csv'.format(solution_id))
df = pd.read_csv(pf_path)
####
df.reset_index(inplace=True, drop=True)
# df.Deletion_id = df.Deletion_id.apply(lambda x: ', '.join(sorted(x.split(', '))))
df.drop_duplicates(subset=['Deletion_id']+list(df.filter(regex='(module)')), inplace=True)
# frequency calculation for different reactions
freq = (
    df['Deletion_id']
    .str.split(", ", expand=False)   # Split on comma (returns lists)
    .explode()                     # Flatten lists into rows
    .str.strip()                   # Remove whitespace
    .value_counts()                # Count frequencies
)
freq = pd.DataFrame(freq/df.shape[0])

#############
# df['Solution index'] = [i for i in range(len(df))] # add solution index
df.set_index('Solution index', inplace=True)
df_full = df.copy()
df = df[df.columns.drop(list(df.filter(regex='(module)|(Deletion)|Unnamed')))] # Drop module columns and deletion columns
df = df.rename(lambda x: x.replace('(objective)', ''), axis='columns') # rename columns to product ids

print(df.shape)
df.head()

# %%
best_index = 4
# real from hpc
sdf_df = (pd.DataFrame(df.loc[best_index,:].sort_values(ascending=False))
       .join(pd.DataFrame(df.max(0), columns=['max']))
)
fdf_df = sdf_df.pipe(lambda x: x[x[best_index] >= 0.5])
fdf_df.shape

# %%
# index_list = [621, 316, 1398, 1408, 1012, 1357, 782, 1208, 1204, 932, 594, 1239, 1365, 1330, 232, 210, 717, 1451, 17, 794, 945, 330, 338, 1227, 1175, 631, 1185, 1023, 353, 1221, 365, 292, 123, 1356, 777, 549, 190, 55, 527, 49, 561, 618, 746, 64, 60, 980, 440, 197, 111, 14, 127, 83, 75, 92, 788, 543, 609, 176, 422, 213, 436, 84, 423, 103, 461]
# pf_index = [461, 103, 84, 422, 543, 92, 14, 111, 197, 440, 980, 527, 1408, 1398, 316]

# resource_data_file = "../data/alloc_canonical/resource_allocation_all_no_constraint.h5"
# pfba_rxn_file = "../data/pfba_canonical/sol_ec_pfba_universal.h5"
# pfba_prot_file = "../data/pfba_canonical/sol_ec_prot_universal.h5"
# pfba_prot_rcost_file = "../data/pfba_canonical/sol_prot_rcost_no_constraint.h5"

# --- Data source selection ---------------------------------------------------
# Set `use_sweep = True` to analyze a specific (p_total, kcat) parameter-sweep
# combination instead of the canonical files. `p_total` and `kcat` are matched
# verbatim against the directory/file naming convention used by the sweep, e.g.
# p_total="0.32", kcat="1" -> alloc_universal/resource_allocation_all_p0.32_k1.h5
#                            pfba_universal/p0.32_k1/sol_{rxn,prot}_design_pfba_delins.h5
# Available combos (from run_sweep.slurm output): p in
# {0.1,0.125,0.15,0.175,0.2,0.225,0.25,0.275,0.3,0.32,100}; k in {0.1,1,10}.
# Baseline for decomposition / top-endogenous analyses: p=0.32, k=1.
#
# Heterologous kcat scale: default is k=1 only. Set compare_kcat_sweep=True to
# also load/plot k in {0.1, 1, 10} (compat curves, AA heatmaps, CDFs, Euclidean).
use_sweep = True
p_total = "0.32"  # p_total tag as it appears in the sweep file/dir names
kcat = "1"        # default heterologous kcat scale tag
compare_kcat_sweep = False

# Sweep comparison constants (micro-glc min growth from input/parameters.csv)
MIN_GROWTH = 0.0532
WGCP_THRESH = 0.5
P_TOTAL_CONSTRAINED = [0.1, 0.125, 0.15, 0.175, 0.2, 0.225, 0.25, 0.275, 0.3, 0.32]
KCAT_SWEEP_TAGS = ["0.1", "1", "10"]
KCAT_TAGS = list(KCAT_SWEEP_TAGS) if compare_kcat_sweep else [str(kcat)]
BIOMASS_RXN = "BIOMASS_Ec_iML1515_core_75p37M"
print(f"KCAT_TAGS={KCAT_TAGS} (compare_kcat_sweep={compare_kcat_sweep})")


def sweep_paths(p_total_val, kcat_val):
    """Return alloc/pfba paths for a (p_total, kcat) sweep combo."""
    tag = f"p{p_total_val}_k{kcat_val}"
    return {
        "tag": tag,
        "alloc": f"../data/alloc_universal/resource_allocation_all_{tag}.h5",
        "rxn": f"../data/pfba_universal/{tag}/sol_rxn_design_pfba_delins.h5",
        "prot": f"../data/pfba_universal/{tag}/sol_prot_design_pfba_delins.h5",
    }


if use_sweep:
    sweep_tag = f"p{p_total}_k{kcat}"
    resource_data_file = f"../data/alloc_universal/resource_allocation_all_{sweep_tag}.h5"
    pfba_rxn_file = f"../data/pfba_universal/{sweep_tag}/sol_rxn_design_pfba_delins.h5"
    pfba_prot_file = f"../data/pfba_universal/{sweep_tag}/sol_prot_design_pfba_delins.h5"
else:
    resource_data_file = "../data/alloc_universal/resource_allocation_all.h5"
    pfba_rxn_file = "../data/pfba_universal/sol_rxn_design_pfba_delins.h5"
    pfba_prot_file = "../data/pfba_universal/sol_prot_design_pfba_delins.h5"

# Fail loudly if a selected file is missing (avoids silent wrong-data analysis)
for _f in (resource_data_file, pfba_rxn_file, pfba_prot_file):
    if not os.path.exists(_f):
        raise FileNotFoundError(
            f"Expected data file not found: {_f} "
            f"(use_sweep={use_sweep}, p_total={p_total!r}, kcat={kcat!r})"
        )
print(f"Loading: {resource_data_file}\n         {pfba_rxn_file}\n         {pfba_prot_file}")

index_to_analyze = 4
atp_demand = pd.read_hdf(resource_data_file, key=f"sol_{index_to_analyze}/atp_demand")
atp_demand_by_id = atp_demand.copy()
aa_frac = pd.read_hdf(resource_data_file, key=f"sol_{index_to_analyze}/aa_frac")
aa_frac_change = pd.read_hdf(resource_data_file, key=f"sol_{index_to_analyze}/aa_frac_change")
module_atp_cost = pd.read_hdf(resource_data_file, key=f"sol_{index_to_analyze}/module_atp_cost")
module_aa_frac = pd.read_hdf(resource_data_file, key=f"sol_{index_to_analyze}/module_aa_frac")
module_aa_frac_change = pd.read_hdf(resource_data_file, key=f"sol_{index_to_analyze}/module_aa_frac_change")
module_prot_frac = pd.read_hdf(resource_data_file, key=f"sol_{index_to_analyze}/module_prot_frac")
module_prot_frac_overall = pd.read_hdf(resource_data_file, key=f"sol_{index_to_analyze}/module_prot_frac_overall")
prot_mass = pd.read_hdf(resource_data_file, key=f"sol_{index_to_analyze}/prot_mass")

df_rxns = pd.read_hdf(pfba_rxn_file, key=f"design_{index_to_analyze}")
df_prots = pd.read_hdf(pfba_prot_file, key=f"design_{index_to_analyze}")
array_prot_rxn = pd.read_csv('../data/array_prot_rxn_universal.csv', index_col=0).T
# df_prot_rcost = pd.read_hdf(pfba_prot_rcost_file, key=f"design_{index_to_analyze}")

# %%
# Parse molecule string to dictionary of element:number
# Convert formulas to dict, note that CH.., C1H.., and C2H.. are all possible and elements might apper in any order.
def get_molecule(element_string):
    #print(element_string)
    molecule = {}
    for element_and_number in  re.findall("[A-Z][a-z]*[0-9]*", element_string):
        match = re.search("([A-Z][a-z]*)([0-9]*)", element_and_number)
        element = match.group(1)
        number = match.group(2)
        if number == '':
            number = 1
        molecule[element] = float(number)  # This should be an int, but some models might violate that for pseudo-metabolites
    return molecule

valency = {'C':4, 'H':1, 'O':-2, 'N':-3, 'P':5,'S':-2, 'Mo':6, 'Fe':2, 'Cu':2} # IMPORTANT NOTE: This depends on how many electrons are being donated in a certain molecule
def get_dor(molecule):
    numerator = 0
    for element,number in molecule.items():
        numerator = numerator + valency[element]*number
    return numerator/molecule['C']  # electrons (donated to reach full valence shell)/carbon atom


def prepare_pathway_table(df, prod_id2name):
    """Parse pathway table columns used across flux, metadata, and ATP normalization."""
    pathway = df.copy()
    pathway['rxns'] = pathway['rxns'].apply(
        lambda x: x.replace('[', '').replace(']', '').replace("'", '').replace(' ', '').split(',')
    )
    pathway['rxns_new'] = pathway['rxns_new'].apply(
        lambda x: x.replace('[', '').replace(']', '').replace("'", '').replace(' ', '').split(',')
    )
    pathway['C'] = pathway['formula'].map(lambda x: get_molecule(x)['C'])
    pathway['prot_length'] = pathway['Length']
    pathway['name_new'] = pathway['id'].map(prod_id2name)
    return pathway


def add_protein_id_column(df):
    out = df.copy()
    out['protein_id'] = out['UniProt ID'].map(
        lambda x: f'prot_{x}' if not str(x).startswith('prot_') else str(x)
    )
    return out


def _mw_kda_from_sequence(seq) -> float:
    """Biopython protein MW in kDa; NaN if sequence unusable."""
    if seq is None or (isinstance(seq, float) and pd.isna(seq)):
        return np.nan
    s = str(seq).strip().replace('X', '')
    if not s or s.lower() in ('nan', 'none'):
        return np.nan
    if not re.fullmatch(r'[ACDEFGHIKLMNPQRSTVWY]+', s.upper()):
        return np.nan
    return Bio.SeqUtils.molecular_weight(s, seq_type='protein') / 1000.0


def enrich_ec_protein_details_mw(
    ec_details: pd.DataFrame,
    reaction_table_path: str = '../data/reaction_table_combined_kcat.csv',
    array_prot_rxn: pd.DataFrame | None = None,
) -> pd.DataFrame:
    """Ensure MW for endogenous + heterologous proteins used in class decomp.

    Gaps in ec_protein_details (common for prot_<rxn> heterologous IDs) are
    filled from reaction_table sequences via Biopython. Proteins present in
    array_prot_rxn but missing from ec_details are appended when a sequence
    exists.
    """
    out = add_protein_id_column(ec_details)
    rxn = pd.read_csv(reaction_table_path)
    seq_col = 'Sequence' if 'Sequence' in rxn.columns else 'sequence'
    rxn = rxn.copy()
    rxn['uid'] = (
        rxn['uniprot_id'].astype(str).str.replace('prot_', '', regex=False)
        .replace({'nan': np.nan, 'None': np.nan, '': np.nan})
    )
    # Fallback key = reaction id when uniprot missing
    rxn['uid'] = rxn['uid'].where(rxn['uid'].notna(), rxn['id'].astype(str))
    rxn['mw_seq'] = rxn[seq_col].apply(_mw_kda_from_sequence)
    uid_to_mw = (
        rxn.dropna(subset=['uid'])
        .loc[lambda d: d['mw_seq'].notna() & (d['mw_seq'] > 0)]
        .drop_duplicates('uid', keep='first')
        .set_index('uid')['mw_seq']
        .to_dict()
    )
    uid_to_seq = (
        rxn.dropna(subset=['uid'])
        .drop_duplicates('uid', keep='first')
        .set_index('uid')[seq_col]
        .astype(str)
        .to_dict()
    )

    # Fill missing/nonpositive MW on existing rows
    uids = out['UniProt ID'].astype(str).str.replace('prot_', '', regex=False)
    need = out['MW'].isna() | (out['MW'] <= 0)
    filled = 0
    for i in out.index[need]:
        uid = str(uids.loc[i])
        mw = uid_to_mw.get(uid, np.nan)
        if pd.isna(mw) or mw <= 0:
            mw = _mw_kda_from_sequence(uid_to_seq.get(uid))
        if pd.notna(mw) and mw > 0:
            out.at[i, 'MW'] = float(mw)
            filled += 1

    # Append proteins present in GECKO matrix but absent from details
    added = 0
    if array_prot_rxn is not None:
        have = set(out['protein_id'].astype(str))
        for pid in array_prot_rxn.columns.astype(str):
            if not pid.startswith('prot_') or pid in have:
                continue
            uid = pid.replace('prot_', '')
            mw = uid_to_mw.get(uid, np.nan)
            if pd.isna(mw) or mw <= 0:
                mw = _mw_kda_from_sequence(uid_to_seq.get(uid))
            if pd.isna(mw) or mw <= 0:
                continue
            out = pd.concat([out, pd.DataFrame([{
                'ID': uid,
                'Protein': uid,
                'Name': uid,
                'UniProt ID': uid,
                'Sequence': uid_to_seq.get(uid, np.nan),
                'Length': len(str(uid_to_seq.get(uid, ''))) if uid_to_seq.get(uid) else np.nan,
                'Pathway': np.nan,
                'Total ATP cost': np.nan,
                'MW': float(mw),
                'protein_id': pid,
            }])], ignore_index=True)
            added += 1
            have.add(pid)

    out = add_protein_id_column(out)
    print(
        f"enrich_ec_protein_details_mw: filled_MW={filled}, "
        f"appended_proteins={added}, n={len(out)}, "
        f"MW>0={int((out['MW'].notna() & (out['MW'] > 0)).sum())}"
    )
    return out


def atp_demand_modules_table(atp_demand_raw, prod_id2name):
    """Return ATP demand with product-name rows and metric columns (idempotent)."""
    if 'Total ATP cost' in atp_demand_raw.index:
        return atp_demand_raw.T.rename(index=prod_id2name)
    if 'Total ATP cost' in atp_demand_raw.columns:
        return atp_demand_raw.rename(index=prod_id2name)
    raise KeyError("'Total ATP cost' not found in atp_demand")


# Test the functions above with different strings for ethanol
assert(get_dor(get_molecule('C2H6O')) == 6)
assert(get_dor(get_molecule('OC2H6')) == 6)
assert(get_dor(get_molecule('C2H6O1')) == 6)

#weights = {'C':12.011, 'H':1.008"}
#def get_mw(molecule):


# %%
# # product to name
with open(r"../../id2name.csv") as f:
    prod_id2name = {d['id']: d['name'] for d in csv.DictReader(f, fieldnames=('id', 'name'))}

pf_path = "../../Analysis/universal/results/a6_b2_delmin.csv"

_pf_raw = pd.read_csv(pf_path)
_module_cols = list(_pf_raw.filter(regex='(module)').columns)
design_df = _pf_raw.set_index('Solution index')
sol_df = (
    _pf_raw.reset_index(drop=True)
    .drop_duplicates(subset=['Deletion_id'] + _module_cols)
    .set_index('Solution index')
    .pipe(lambda x: x.drop(columns=list(x.filter(regex='(module)|(Deletion)'))))
    .rename(lambda x: x.replace('(objective)', ''), axis='columns')
)

best_index = 4

sdf = (pd.DataFrame(sol_df.loc[best_index,:].sort_values(ascending=False))
       .join(pd.DataFrame(sol_df.max(0), columns=['max']))
)
fdf = sdf.pipe(lambda x: x[x[best_index] >= WGCP_THRESH])
print(fdf.shape)

# %%
# Compatible products vs p_total (optional multi-k via compare_kcat_sweep).
# Ignore unconstrained p=100. Design-table wGCP is fixed; growth gate varies with (p, k).
compat_rows = []
candidate_ids = list(fdf.index)
for p_val in P_TOTAL_CONSTRAINED:
    for k_val in KCAT_TAGS:
        paths = sweep_paths(p_val, k_val)
        if not os.path.exists(paths["rxn"]):
            raise FileNotFoundError(f"Missing pfba file for compatibility count: {paths['rxn']}")
        rxn_combo = pd.read_hdf(paths["rxn"], key=f"design_{index_to_analyze}")
        if BIOMASS_RXN not in rxn_combo.index:
            raise KeyError(f"{BIOMASS_RXN} missing in {paths['rxn']} design_{index_to_analyze}")
        present = [pid for pid in candidate_ids if pid in rxn_combo.columns]
        growth = rxn_combo.loc[BIOMASS_RXN, present]
        n_compat = int((growth >= MIN_GROWTH).sum())
        compat_rows.append({
            "p_total": p_val,
            "kcat": k_val,
            "n_compatible": n_compat,
            "n_candidates": len(present),
        })

df_compat_counts = pd.DataFrame(compat_rows)
df_compat_counts["kcat"] = df_compat_counts["kcat"].astype(str)
df_compat_counts.to_csv("../data/compatible_product_counts_design4.csv", index=False)
print(df_compat_counts.head())

fig, ax = plt.subplots(figsize=(4.5, 3.5))
k_colors = {"0.1": npj_hex[1], "1": npj_hex[3], "10": npj_hex[0]}
for k_val in KCAT_TAGS:
    sub = df_compat_counts[df_compat_counts["kcat"] == k_val].sort_values("p_total")
    ax.plot(
        sub["p_total"], sub["n_compatible"],
        marker="o", markersize=5, linewidth=1.8,
        color=k_colors.get(k_val, npj_hex[3]), label=f"k={k_val}",
    )
ax.set_xlabel(r"$p_{\mathrm{total}}$ (g protein / gDW)")
ax.set_ylabel("Compatible products")
ax.legend(frameon=False, title=None)
sns.despine(ax=ax)
plt.tight_layout()
_compat_fig = (
    "../figures/compatible_products_vs_ptotal_by_k.png"
    if compare_kcat_sweep
    else f"../figures/compatible_products_vs_ptotal_k{kcat}.png"
)
plt.savefig(_compat_fig, dpi=300, bbox_inches="tight")
plt.show()

# %%
# wGCP retained vs protein-pool upper bound.
# Design-table wGCP is fixed; under a tight pool, products that fail the growth
# gate contribute 0 to the retained sum → shows wGCP reduction with p_total.
design_wgcp = sol_df.loc[best_index, candidate_ids].astype(float)
wgcp_tradeoff_rows = []
for p_val in P_TOTAL_CONSTRAINED:
    for k_val in KCAT_TAGS:
        paths = sweep_paths(p_val, k_val)
        if not os.path.exists(paths["rxn"]):
            raise FileNotFoundError(
                f"Missing pfba file for wGCP–pool tradeoff: {paths['rxn']}"
            )
        rxn_combo = pd.read_hdf(paths["rxn"], key=f"design_{index_to_analyze}")
        present = [pid for pid in candidate_ids if pid in rxn_combo.columns]
        growth = rxn_combo.loc[BIOMASS_RXN, present].astype(float)
        compatible_mask = growth >= MIN_GROWTH
        wgcp_present = design_wgcp.reindex(present)
        wgcp_total = float(wgcp_present.sum())
        wgcp_retained = float(wgcp_present[compatible_mask].sum())
        frac_retained = wgcp_retained / wgcp_total if wgcp_total > 0 else np.nan
        wgcp_tradeoff_rows.append({
            "p_total": p_val,
            "kcat": str(k_val),
            "wgcp_retained": wgcp_retained,
            "wgcp_total": wgcp_total,
            "frac_wgcp_retained": frac_retained,
            "pct_wgcp_reduction": 100.0 * (1.0 - frac_retained),
            "n_compatible": int(compatible_mask.sum()),
            "n_candidates": len(present),
        })

df_wgcp_pool_tradeoff = pd.DataFrame(wgcp_tradeoff_rows)
df_wgcp_pool_tradeoff.to_csv(
    "../data/wgcp_retained_vs_ptotal_design4.csv", index=False
)

fig, ax = plt.subplots(figsize=(4.5, 3.5))
for k_val in KCAT_TAGS:
    sub = df_wgcp_pool_tradeoff[
        df_wgcp_pool_tradeoff["kcat"] == str(k_val)
    ].sort_values("p_total")
    ax.plot(
        sub["p_total"], sub["pct_wgcp_reduction"],
        marker="o", markersize=5, linewidth=1.8,
        color=k_colors.get(str(k_val), npj_hex[3]), label=f"k={k_val}",
    )
ax.set_xlabel(r"$p_{\mathrm{total}}$ (g protein / gDW)")
ax.set_ylabel("wGCP reduction (%)")
ax.legend(frameon=False, title=None)
sns.despine(ax=ax)
plt.tight_layout()
_wgcp_pool_fig = (
    "../figures/wgcp_reduction_vs_ptotal_by_k.png"
    if compare_kcat_sweep
    else f"../figures/wgcp_reduction_vs_ptotal_k{kcat}.png"
)
plt.savefig(_wgcp_pool_fig, dpi=300, bbox_inches="tight")
plt.show()
print(df_wgcp_pool_tradeoff.head())

# %%
# Count number of deletions per module by subtracting module reactions from Deletion_id
# For each module column, calculate how many reactions were deleted

# Get all module columns
module_cols = [c for c in design_df.columns if '(module)' in c.lower()]

# Create a dataframe to store deletion counts
deletion_counts = pd.DataFrame()
deletion_counts['Deletion_id'] = design_df['Deletion_id'].apply(lambda x: len(set(x.split(', '))))  # Convert Deletion_id string to set of reactions

# For each module column, calculate the number of deletions
for col in module_cols:
    # Extract the number of reactions in the module from the module column
    # Assuming the column contains the count of reactions, calculate deletions as the difference
    deletion_counts[f'{col.replace("(module)", "")}'] = design_df[col].apply(lambda x: len(x.split(', ')) if isinstance(x, str) else 0)  # Count reactions in module
    deletion_counts[f'{col.replace("(module)", "")}'] = deletion_counts['Deletion_id'] - deletion_counts[f'{col.replace("(module)", "")}']  # Calculate deletions as difference

deletion_counts = pd.DataFrame(deletion_counts[[c.replace("(module)", "") for c in design_df.columns if '(module)' in c.lower()]].loc[index_to_analyze].T.loc[fdf.index])
deletion_counts.columns = ['num_deletions']
deletion_counts

# %%
# df_names.rename(columns={'etoh':'Ethanol'}, inplace=True)

pathway_table_path = r"../data/pathway_table_detailed.csv"

native_prot_details = add_protein_id_column(pd.read_csv('../data/native_prot_details.csv'))
# MW for native UniProt + heterologous prot_<rxn>; fill gaps from reaction sequences.
ec_protein_details = enrich_ec_protein_details_mw(
    pd.read_csv('../data/ec_protein_details.csv'),
    reaction_table_path='../data/reaction_table_combined_kcat.csv',
    array_prot_rxn=array_prot_rxn,
)

pt_full = pd.read_csv(pathway_table_path)
df_pathways = prepare_pathway_table(pt_full, prod_id2name)
df_pathway_pfba = df_pathways[df_pathways['id'].isin(df_rxns.columns)].copy()

prod_flux_data = {
    row['name_new']: df_rxns.loc[row['secretion_id'], row['id']]
    for _, row in df_pathway_pfba.iterrows()
}
df_prod_flux = pd.DataFrame(prod_flux_data, index=['prod_flux'])
c_df = df_pathway_pfba.set_index('name_new')[['C']]
c_df.index.name = None

# Create color mapping from ALL product_tags (not just filtered ones)
lut = dict(zip(pt_full.product_tags.unique(), sns.color_palette("tab20", 15).as_hex()[:len(pt_full.product_tags.unique())]))

# Now filter pt to only products in fdf
pt = pt_full.query('id in @fdf.index').copy()

aa_frac_change = aa_frac_change[aa_frac_change.columns[aa_frac_change.columns.isin(pt.id)]]
aa_frac_change_names = aa_frac_change.rename(prod_id2name, axis='columns')

# Create id_to_col using the full lut (which includes all product_tags)
id_to_col = dict(zip(pt.id, pt.product_tags.map(lut)))
row_colors = [id_to_col[id] for id in aa_frac_change.columns]
print(f"Total product tags in full pathway table: {len(pt_full.product_tags.unique())}")
print(f"Product tags: {list(pt_full.product_tags.unique())}")
print(f"Colors in lut: {len(lut)}")

lut

# %%
X = aa_frac_change.T.values
print(X.shape)

linkage_matrix = linkage(X, method='ward')

cluster_range = list(range(3, 16))
wss, sil_scores, ch_scores, db_scores = [], [], [], []

for k in cluster_range:
    labels = fcluster(linkage_matrix, k, criterion='maxclust')
    wss_k = 0
    for cluster_id in np.unique(labels):
        pts = X[labels == cluster_id]
        centroid = pts.mean(axis=0)
        wss_k += np.sum((pts - centroid) ** 2)
    wss.append(wss_k)
    sil_scores.append(silhouette_score(X, labels))
    ch_scores.append(calinski_harabasz_score(X, labels))
    db_scores.append(davies_bouldin_score(X, labels))

plt.figure(figsize=(5, 3))
plt.plot(cluster_range, wss, marker='o')
plt.xlabel('Number of clusters (k)')
plt.ylabel('WSS')
plt.title('Elbow Plot')
sns.despine()
plt.show()

plt.figure(figsize=(5, 3))
plt.plot(cluster_range, sil_scores, marker='o')
plt.xlabel('Number of clusters (k)')
plt.ylabel('Silhouette Score')
plt.title('Silhouette plot')
sns.despine()
plt.show()

# %%
cluster_data = aa_frac_change.copy().T

# %% [markdown]
# ## Clustermap with Product Type and Cluster Colors
#
# **How to use:**
# 1. **First run:** This cell will create a clustermap with product type colors only
# 2. **Second run:** Run this same cell again and it will add cluster-based colors automatically
#
# The cell intelligently detects if it's the first or second run and creates the appropriate visualization.

# %%
plt.rcParams['font.family'] = 'Arial'

# df_names is already defined in cell 8, so we don't need to redefine it

# Create a mapping from product names to colors (not just IDs to colors)
# This ensures colors align properly with df_names.columns
name_to_col = {}
missing_colors = []

# First pass: Map all products that have IDs in df.columns
for prod_id in aa_frac_change.columns:
    prod_name = prod_id2name.get(prod_id, prod_id)  # Get name, fallback to ID if not found
    if prod_id in id_to_col:
        name_to_col[prod_name] = id_to_col[prod_id]
    else:
        missing_colors.append(prod_id)
        print('prod_id not in id_to_col (pathway table):', prod_id)

# Second pass: For any df_names columns not in name_to_col, try to find their color by ID
unmapped_products = []
for prod_name in aa_frac_change_names.columns:
    if prod_name not in name_to_col:
        # Try to find the original ID for this name
        found_id = None
        for prod_id in aa_frac_change.columns:
            renamed = prod_id2name.get(prod_id, prod_id)
            if renamed == prod_name:
                found_id = prod_id
                if prod_id in id_to_col:
                    name_to_col[prod_name] = id_to_col[prod_id]
                    print(f"✓ Found color for '{prod_name}' via ID '{prod_id}': {id_to_col[prod_id]}")
                else:
                    print(f"✗ Found ID '{prod_id}' for '{prod_name}' but ID not in id_to_col (pathway table)")
                    unmapped_products.append((prod_name, prod_id))
                break
        
        # If still not found, assign default color
        if prod_name not in name_to_col:
            if found_id:
                name_to_col[prod_name] = '#cccccc'
            else:
                print(f"✗ No ID found for '{prod_name}' in df.columns")
                name_to_col[prod_name] = '#cccccc'
                unmapped_products.append((prod_name, "ID_NOT_FOUND"))

if unmapped_products:
    print(f"\n{'='*60}")
    print(f"Summary: {len(unmapped_products)} products not in pathway table:")
    for name, prod_id in unmapped_products[:7]:
        print(f"  - '{name}' (ID: {prod_id})")
    print(f"These products will be shown in GRAY.")
    print(f"{'='*60}\n")

if missing_colors:
    print(f"\nWarning: {len(missing_colors)} product IDs missing in id_to_col: {missing_colors[:5]}...")
    print(f"These will be shown in gray. Check that all products are in pathway_table.csv")

# Create product type colors as a Series indexed by product names
# This ensures alignment with df_names
prod_type_colors = pd.Series([name_to_col.get(name, '#cccccc') for name in aa_frac_change_names.columns], 
                              index=aa_frac_change_names.columns, 
                              name='Product type')

# Debug: Check if any products don't have colors
products_without_colors = [name for name in aa_frac_change_names.columns if name not in name_to_col]
if products_without_colors:
    print(f"Products without colors in name_to_col: {products_without_colors}")
    print(f"Total: {len(products_without_colors)}")
    # Show what's in name_to_col vs df_names
    print(f"\nFirst 5 keys in name_to_col: {list(name_to_col.keys())[:5]}")
    print(f"First 5 names in aa_frac_change_names.columns: {list(aa_frac_change_names.columns)[:5]}")

# Try to create cluster colors if cells 9-10 have been run
# Generate fresh linkage from current df_names data to ensure dimensions match
    
# Calculate linkage from current data
row_linkage = linkage(pdist(aa_frac_change_names.transpose()), method='ward')
    
n_clusters = 6
cluster_labels = fcluster(row_linkage, n_clusters, criterion='maxclust')
# Use aa_frac_change_names instead of aa_frac_change to match the dimensions used in clustermap
cluster_data = aa_frac_change.copy().T
cluster_data['cluster'] = cluster_labels
# ['#b3b3b3', '#7E6148', '#B09C85', "#cbd0a8", "grey"]
lut_cluster = dict(zip(list(set(cluster_labels)), px_palette[:len(set(cluster_labels))]))
id_to_col_cluster = dict(zip(cluster_data.index, cluster_data.cluster.map(lut_cluster)))
    
# Create cluster colors as a Series indexed by product names (not IDs!)
# Make sure to align df.columns (IDs) with df_names.columns (names)
cluster_colors_list = []
for prod_id in aa_frac_change.columns:
    cluster_colors_list.append(id_to_col_cluster.get(prod_id, '#cccccc'))
    
cluster_colors = pd.Series(cluster_colors_list,
                               index=aa_frac_change_names.columns,
                               name='Cluster')
    
# Create DataFrame with both color types
row_colors_combined = pd.DataFrame({
        "Cluster": cluster_colors,
        "Product type": prod_type_colors
    })
    
    # Check for NaN or empty string values and replace with gray
for col in row_colors_combined.columns:
    mask = row_colors_combined[col].isna() | (row_colors_combined[col] == '') | (row_colors_combined[col] == '#')
    if mask.any():
        print(f"Note: {mask.sum()} products in '{col}' have missing colors (showing as gray)")
        # Uncomment to see which products:
        # print(f"Products: {row_colors_combined[mask].index.tolist()}")
        row_colors_combined.loc[mask, col] = '#cccccc'
    
# Diverging blue↔magenta palette (must center at 0 so white = no change).
AA_REALLOC_CMAP = sns.diverging_palette(240, 313, s=75, l=65, as_cmap=True)
N_CLUSTERS_AA = 6
N_COL_CLUSTERS_AA = 5
_AA_CBAR_POS = (0.025, 0.88, 0.02, 0.1)
# Compact clustermap: horizontal legend in the top margin (left, bottom, width, height).
_AA_CBAR_POS_H = (0.048, 0.918, 0.15, 0.030)
# Saved PNG stays this size. Do not pass bbox_inches="tight" (seaborn default).
_AA_FIGSIZE = (7.65, 4.35)
# AA (column) clusters: light grey → black
_AA_COL_LUT = {
    1: "#F1F3F5",
    2: "#CED4DA",
    3: "#868E96",
    4: "#495057",
    5: "#212529",
}
_AA_ONE_TO_THREE = {
    "A": "Ala", "C": "Cys", "D": "Asp", "E": "Glu", "F": "Phe",
    "G": "Gly", "H": "His", "I": "Ile", "K": "Lys", "L": "Leu",
    "M": "Met", "N": "Asn", "P": "Pro", "Q": "Gln", "R": "Arg",
    "S": "Ser", "T": "Thr", "V": "Val", "W": "Trp", "Y": "Tyr",
}


def _aa_clustermap_compact(plot_data, out_png, n_row_clusters=N_CLUSTERS_AA):
    """Preferred AA-reallocation clustermap (compact, C-labels, center=0).

    Args:
        plot_data: DataFrame with products as rows, amino acids as columns.
        out_png: Output PNG path.
        n_row_clusters: Number of product clusters (C1..).

    Returns:
        Tuple[ClusterGrid, ndarray, list]: grid, row cluster ids (input order),
        product names (plot_data.index).
    """
    row_linkage = linkage(pdist(plot_data.values), method="ward")
    col_linkage = linkage(pdist(plot_data.values.T), method="ward")
    row_labels = fcluster(row_linkage, n_row_clusters, criterion="maxclust")
    col_labels = fcluster(col_linkage, N_COL_CLUSTERS_AA, criterion="maxclust")

    row_lut = dict(zip(sorted(set(row_labels)), px_palette[:n_row_clusters]))
    row_colors = pd.Series(
        [row_lut[c] for c in row_labels], index=plot_data.index, name="Cluster"
    )
    col_colors = pd.Series(
        [_AA_COL_LUT.get(int(c), "#ADB5BD") for c in col_labels],
        index=plot_data.columns,
        name="Cluster",
    )

    g = sns.clustermap(
        plot_data,
        row_linkage=row_linkage,
        col_linkage=col_linkage,
        row_colors=row_colors,
        col_colors=col_colors,
        cmap=AA_REALLOC_CMAP,
        center=0,
        linewidths=0,
        figsize=_AA_FIGSIZE,
        cbar_kws={
            "orientation": "horizontal",
            "ticks": [-0.4, -0.2, 0, 0.2, 0.4, 0.6],
        },
        dendrogram_ratio=(0.15, 0.1),
        colors_ratio=(0.045, 0.02),
        cbar_pos=_AA_CBAR_POS_H,
        xticklabels=True,
        yticklabels=False,
    )

    for ax_name in ("ax_row_colors", "ax_col_colors"):
        ax = getattr(g, ax_name, None)
        if ax is not None:
            for patch in ax.patches:
                patch.set_linewidth(0)
                patch.set_edgecolor("none")
            ax.set_xticks([])
            ax.set_yticks([])
            ax.tick_params(left=False, labelleft=False, bottom=False, labelbottom=False)

    row_order = leaves_list(row_linkage)
    ordered_row_cids = row_labels[row_order]
    cid_to_display = {}
    display_i = 1
    for cid in ordered_row_cids:
        if cid not in cid_to_display:
            cid_to_display[cid] = f"C{display_i}"
            display_i += 1

    cluster_label_positions = []
    cluster_label_text = []
    start = 0
    while start < len(ordered_row_cids):
        cid = ordered_row_cids[start]
        end = start
        while end < len(ordered_row_cids) and ordered_row_cids[end] == cid:
            end += 1
        cluster_label_positions.append((start + end - 1) / 2 + 0.5)
        cluster_label_text.append(cid_to_display[cid])
        start = end

    if g.ax_row_colors is not None:
        row_color_ax = g.ax_row_colors
        row_color_trans = blended_transform_factory(
            row_color_ax.transAxes, row_color_ax.transData
        )
        for y_center, label in zip(cluster_label_positions, cluster_label_text):
            row_color_ax.text(
                0.6,
                y_center,
                label,
                transform=row_color_trans,
                ha="center",
                va="center",
                fontsize=12,
                rotation=90,
                color="white",
                clip_on=True,
            )

    ordered_aas = g.data2d.columns
    aa_ticklabels = [_AA_ONE_TO_THREE.get(aa, aa) for aa in ordered_aas]
    g.ax_heatmap.set_xticks([i + 0.5 for i in range(len(ordered_aas))])
    g.ax_heatmap.set_xticklabels(
        aa_ticklabels, rotation=45, ha="right", rotation_mode="anchor",
    )
    g.ax_heatmap.set_yticks([])
    g.ax_heatmap.set_yticklabels([])

    # Top margin holds the horizontal legend; subplots_adjust resets axes,
    # so the colorbar position is reapplied after it and after draw.
    # Fill the fixed canvas. Right/top were leaving a blank band once tight-crop was off.
    g.fig.subplots_adjust(left=0.025, right=0.988, top=0.945, bottom=0.12)
    if g.ax_cbar is not None:
        cbar = g.ax_heatmap.collections[0].colorbar
        g.ax_cbar.set_position(_AA_CBAR_POS_H)
        g.fig.canvas.draw()
        g.ax_cbar.set_position(_AA_CBAR_POS_H)
        cbar.ax.tick_params(axis="x", labelsize=8, length=0.5, pad=1, labelrotation=90)
        for tick_label in cbar.ax.get_xticklabels():
            tick_label.set_rotation(60)
            tick_label.set_ha("center")
            tick_label.set_va("top")
        cbar.ax.xaxis.set_label_position("top")
        cbar.set_label("Change in AA fraction", fontsize=8)

    os.makedirs(os.path.dirname(out_png) or ".", exist_ok=True)
    # bbox_inches=None overrides seaborn's tight crop so the file stays _AA_FIGSIZE.
    g.fig.set_size_inches(_AA_FIGSIZE, forward=True)
    g.savefig(out_png, format="png", dpi=300, bbox_inches=None)
    return g, row_labels, list(plot_data.index)


g = sns.clustermap(
        aa_frac_change_names.transpose(),
        metric='euclidean',
        method='ward',
        row_colors=row_colors_combined[['Cluster']],
        cmap=AA_REALLOC_CMAP,
        center=0,
        linewidths=.75,
        figsize=(7, 11),
        cbar_kws={"label": "Change in\nAA fraction", "ticks":[-0.4,-0.2,0,0.2,0.4,0.6]},
        dendrogram_ratio=(.1, .05)
    )

plt.setp(g.ax_heatmap.get_yticklabels(), rotation=0)
# g.ax_heatmap.set_yticklabels(g.ax_heatmap.get_yticklabels(), fontsize=7)
g.ax_heatmap.set_xticklabels(g.ax_heatmap.get_xticklabels(), fontsize=8)

y_positions = [i + 0.5 for i in range(len(aa_frac_change_names.columns))]
g.ax_heatmap.set_yticks(y_positions)
g.ax_heatmap.set_yticklabels(aa_frac_change_names.columns, rotation=0, fontsize=7)

x_positions = [i + 0.5 for i in range(len(aa_frac_change_names.index))]
g.ax_heatmap.set_xticks(x_positions)
g.ax_heatmap.set_xticklabels(aa_frac_change_names.index, rotation=0)

if g.cax is not None:
    cbar = g.ax_heatmap.collections[0].colorbar
    cbar.ax.tick_params(labelsize=8, length=0.5)
    cbar.set_label("Change in\nAA fraction", fontsize=8)

# Create legend for product types
# legend_prod = [mpatches.Patch(color=c, label=l) for l, c in lut.items()]
# l_prod = g.ax_heatmap.legend(
#     handles=legend_prod,
#     loc='upper left',
#     bbox_to_anchor=(1.01, 1.5),
#     frameon=True,
#     fontsize=12,
#     title="Product type"
# )
# l_prod.set_title("Product type", prop={'size': 12})


if hasattr(g, "ax_row_dendrogram"):
    for lbl in g.ax_row_dendrogram.get_yticklabels():
        lbl.set_fontsize(12)
if hasattr(g, "ax_col_dendrogram"):
    for lbl in g.ax_col_dendrogram.get_xticklabels():
        lbl.set_fontsize(12)

# Adjust layout to minimize whitespace and maximize plot area
g.fig.subplots_adjust(left=0.02, right=0.85, top=0.98, bottom=0.12)

# Force colorbar to be smaller - manually override position after layout adjustment
if g.ax_cbar is not None:
    g.ax_cbar.set_position([1.05, 0.9, 0.02, 0.08])  # [left, bottom, width, height]

# g.fig.set_size_inches(7, 7)
solution_id = 'wgcp-universal-6-2-4'
# g.savefig(
#     os.path.join(
#         r"../figures",
#         f"aa_allocation-{solution_id}.png"
#     ),
#     format='png',
#     dpi=300,
#     bbox_inches='tight'
# )
plt.show()

# %%
# AA reallocation clustermaps at p_total=0.32 (preferred compact style).
# Default: k=1 only. Multi-k if compare_kcat_sweep=True.
heatmap_product_ids = list(fdf.index)
cluster_label_frames = []

for k_val in KCAT_TAGS:
    paths = sweep_paths("0.32", k_val)
    if not os.path.exists(paths["alloc"]):
        raise FileNotFoundError(f"Missing alloc file for AA heatmap: {paths['alloc']}")
    aa_change_k = pd.read_hdf(paths["alloc"], key=f"sol_{index_to_analyze}/aa_frac_change")
    cols_k = [pid for pid in heatmap_product_ids if pid in aa_change_k.columns]
    if len(cols_k) == 0:
        raise ValueError(f"No design-compatible products found in {paths['alloc']}")
    # Rows = products, cols = AA (same orientation as preferred compact figure).
    plot_data_k = aa_change_k[cols_k].rename(prod_id2name, axis="columns").transpose()

    out_png = f"../figures/aa_allocation_p0.32_k{k_val}_design4.png"
    _g_k, labels_k, ordered_names_k = _aa_clustermap_compact(plot_data_k, out_png)

    # Map cluster labels back to product ids (same order as plot_data_k.index).
    name_to_id = {prod_id2name.get(pid, pid): pid for pid in cols_k}
    cluster_frame_k = pd.DataFrame({
        "product_id": [name_to_id.get(n, n) for n in plot_data_k.index],
        "product_name": list(plot_data_k.index),
        "cluster": labels_k,
        "kcat": k_val,
        "p_total": 0.32,
    })
    cluster_label_frames.append(cluster_frame_k)
    cluster_frame_k.to_csv(f"../data/aa_allocation_clusters_p0.32_k{k_val}_design4.csv", index=False)
    print(f"Saved {out_png} (n_products={len(cols_k)}, n_clusters={N_CLUSTERS_AA})")
    plt.show()

pd.concat(cluster_label_frames, ignore_index=True).to_csv(
    "../data/aa_allocation_clusters_p0.32_all_k_design4.csv", index=False
)

# %%
# Preferred compact AA reallocation figure (baseline loaded alloc / design-4).
plot_data = aa_frac_change_names.transpose()
solution_id = "wgcp-universal-6-2-4"
g2, _row_labs_g2, _ = _aa_clustermap_compact(
    plot_data,
    os.path.join("..", "figures", f"aa_allocation-{solution_id}-cluster_labels.png"),
)
plt.show()

# %%
# boxprops = dict(linestyle='-', linewidth=1.5, color='black')
# medianprops = dict(linestyle='-', linewidth=1.5, color='firebrick')

# ax = df_atp.boxplot(column='Total ATP cost', patch_artist=True, boxprops=boxprops, medianprops=medianprops)
# for patch in ax.artists:  # Use ax.artists for boxes
#     patch.set_facecolor('#FF5733')  # Set fill color

# plt.ylabel('ATP cost distrbution (mmol/gDCW)')
# plt.xlabel(None)
# plt.grid(False)
# plt.show()

# %%
"""
Amino Acid Reallocation Analysis for Modular Cell Design
=========================================================
Analyzes 116 modules × 20 amino acids reallocation data from ecGEM
relative to wildtype, integrating ATP cost and proteome fraction.
"""

# =============================================================================
# 1. DATA LOADING AND SETUP
# =============================================================================

# --- Amino acid biosynthetic costs (ATP equivalents) ---
# From Akashi & Gojobori (2002) and Kaleta et al. (2013)
# Units: high-energy phosphate bonds per amino acid in E. coli aerobic glucose
AA_COSTS = {
    'A': -1, 'R': 0, 'N': 2, 'D': 0, 'C': 8, 'E': -7, 'Q': -6, 'G': -2, 'H': 3,'I': 7,
    'L': -9, 'K': 5, 'M': 18, 'F': 0, 'P': -2, 'S': -2, 'T': 6, 'W': -1, 'Y': -2, 'V': -2  
}

# --- Amino acid precursor families ---
# Maps each AA to its central carbon precursor
AA_PRECURSOR = {
    'G': '3PG', 'S': '3PG', 'C': '3PG',                          # 3-Phosphoglycerate
    'A': 'PYR', 'V': 'PYR', 'L': 'PYR+ACCOA',                          # Pyruvate
    'D': 'OAA', 'N': 'OAA', 'M': 'OAA', 'T': 'OAA', 'I': 'PYR+OAA', 'K': 'PYR+OAA',  # Oxaloacetate
    'E': 'AKG', 'Q': 'AKG', 'R': 'AKG', 'P': 'AKG',             # ÃÂ±-Ketoglutarate
    'F': 'PEP+E4P', 'Y': 'PEP+E4P', 'W': 'PEP+E4P+R5P',             # PEP + Erythrose-4-P
    'H': 'R5P',                                                     # Ribose-5-phosphate
}

AA_ORDER = list('ACDEFGHIKLMNPQRSTVWY')
WT_COL = 'Biomass'
WT_FLUX_COL = 'Biomass'
RXN_EXCLUDE = ['prot_pool_exchange']
AA_NAMES_FULL = {
    'A': 'Ala', 'C': 'Cys', 'D': 'Asp', 'E': 'Glu', 'F': 'Phe',
    'G': 'Gly', 'H': 'His', 'I': 'Ile', 'K': 'Lys', 'L': 'Leu',
    'M': 'Met', 'N': 'Asn', 'P': 'Pro', 'Q': 'Gln', 'R': 'Arg',
    'S': 'Ser', 'T': 'Thr', 'V': 'Val', 'W': 'Trp', 'Y': 'Tyr'
}

# Precursor order for consistent plotting
PRECURSOR_ORDER = sorted(set(AA_PRECURSOR.values()))

# Color palette for precursor families
PRECURSOR_COLORS = {
    #'3PG': '#2196F3', 'PYR': '#FF9800', 'OAA': '#4CAF50',
    #'AKG': '#9C27B0', 'PEP+E4P': '#F44336', 'R5P': '#795548'
}

for i, pc in enumerate(PRECURSOR_ORDER):
    PRECURSOR_COLORS[pc] = px_palette[i]

# Order amino acids grouped by precursor family for visualization
AA_BY_PRECURSOR = []
for prec in PRECURSOR_ORDER:
    AA_BY_PRECURSOR.extend(sorted([aa for aa, p in AA_PRECURSOR.items() if p == prec]))
# AA_BY_PRECURSOR: ['C','G','S', 'A','L','V', 'D','I','K','M','N','T', 'E','P','Q','R', 'F','W','Y', 'H']

def load_data():
    """
    Load your data here. Expected format:
    
    aa_reallocation: DataFrame (116 ÃÂÃÂ 20)
        - Rows: module names/IDs
        - Columns: 20 amino acids (single letter codes)
        - Values: ÃÂÃ frequency relative to wildtype
    
    module_metadata: DataFrame (116 ÃÂÃÂ n)
        - Columns should include: 'atp_cost', 'proteome_fraction',
          'product', 'num_deletions', 'num_insertions', etc.
    """
    module_metadata = pd.concat([
        atp_demand[fdf.index].T, module_prot_frac.loc[fdf.index], 
        df_pathways.set_index('id').loc[fdf.index], 
        deletion_counts.loc[fdf.index], cluster_data[['cluster']].loc[fdf.index], module_prot_frac_overall.loc[fdf.index]
    ], axis=1).rename(columns={'prot_frac': 'proteome_fraction', 'Total ATP cost': 'atp_cost', 'product_tags': 'product_class', 'cluster':'cluster_label', 'prot_frac_overall': 'proteome_fraction_cellmass'})
    
    aa_reallocation = aa_frac.copy()
    aa_reallocation = aa_reallocation.drop(columns=['Biomass']).subtract(aa_reallocation['Biomass'], axis=0)
    aa_reallocation = aa_reallocation[fdf.index].T  # Ensure rows align with metadata
    
    return aa_reallocation, module_metadata


# %%
# Calculate Cmol yield with correct denominator
# For each product: secretion_id value / (EX_glc_e_REV * 6 + EX_co2_e_REV * 2)

cmol_yield_data = {}
for _, row in df_pathway_pfba.iterrows():
    prod_name = row['name_new']
    c_number = row['C']
    secretion_id = row['secretion_id']
    module_col = row['id']

    # Get the secretion flux
    secretion_flux = df_rxns.loc[secretion_id, module_col]

    # Get glucose and CO2 uptake fluxes for this product
    glc_flux = df_rxns.loc['EX_glc__D_e_REV', module_col]
    co2_flux = df_rxns.loc['EX_co2_e_REV', module_col]
    
    # Calculate denominator: glucose*6 + CO2*2
    denominator = glc_flux * 6 + co2_flux * 2
    
    # Calculate Cmol yield
    cmol_yield = secretion_flux * c_number / denominator if denominator != 0 else 0
    cmol_yield_data[prod_name] = cmol_yield

df_prod_yield = pd.DataFrame(cmol_yield_data, index=['cmol_yield']).T
df_prod_yield.head()

# %%
obj_df = sdf.copy()
obj_df = obj_df[[obj_df.columns[0]]]
obj_df.rename(columns = {obj_df.columns[0]:'objective'}, inplace=True)
obj_df.index.name = None
obj_df.rename(index=prod_id2name, inplace=True)
obj_df.head()

# %%
def calculate_distances(col1, col2):
    """
    Calculate Euclidean and Cosine distances between two pandas Series.

    Parameters:
    col1, col2 : pandas.Series
        Numeric columns of equal length and aligned indices.

    Returns:
    tuple: (euclidean_distance, cosine_distance)
    """
    # Convert to numpy arrays
    v1 = col1.values
    v2 = col2.values

    # Euclidean distance
    # euclidean_distance = np.sqrt(np.sum((v1 - v2) ** 2))
    euclidean_distance = euclidean(v1, v2)

    # Cosine similarity and distance
    # cosine_similarity = np.dot(v1, v2) / (norm(v1) * norm(v2))
    cosine_distance = cosine(v1, v2)

    def clr(x, eps=1e-8):
        x = np.asarray(x, dtype=float)
        x = np.maximum(x, eps)
        x = x / x.sum()
        gm = np.exp(np.mean(np.log(x)))
        return np.log(x / gm)

    def aitchison_distance_calc(p, q, eps=1e-8):
        cp = clr(p, eps)
        cq = clr(q, eps)
        return np.linalg.norm(cp - cq)

    aitchison_distance = aitchison_distance_calc(v1, v2)

    def hellinger_distance(p, q):
        p = np.asarray(p, dtype=float); p = p / p.sum()
        q = np.asarray(q, dtype=float); q = q / q.sum()
        return np.linalg.norm(np.sqrt(p) - np.sqrt(q)) / np.sqrt(2.0)

    def js_distance(p, q, base=np.e):
        p = np.asarray(p, dtype=float)
        q = np.asarray(q, dtype=float)
        p = p / p.sum()
        q = q / q.sum()
        # scipy returns the square root of the JS divergence; this is already a metric
        return float(jensenshannon(p, q, base=base))

    return [euclidean_distance, cosine_distance, aitchison_distance, hellinger_distance(v1, v2), js_distance(v1, v2)]


# %%
distance_df_module = pd.DataFrame(columns=module_aa_frac.columns[module_aa_frac.columns!='Biomass'], index=['Euclidean', 'Cosine', 'Aitchison','Hellinger', 'JS'])
module_aa_frac.fillna(0, inplace=True)
for i in distance_df_module.columns:
    distance_df_module[i] = calculate_distances(module_aa_frac[i], module_aa_frac['Biomass'])

aa_frac.fillna(0, inplace=True)
distance_df = pd.DataFrame(columns=aa_frac.columns[aa_frac.columns!='Biomass'], index=['Euclidean', 'Cosine', 'Aitchison','Hellinger', 'JS'])
for i in distance_df.columns:
    distance_df[i] = calculate_distances(aa_frac[i], aa_frac['Biomass'])

distance_df

# %%
aa_frac_change.T @ pd.DataFrame.from_dict(AA_COSTS, orient='index', columns=['cost'])[['cost']]


# %%
# =============================================================================
# COST COMPUTATIONS (CORRECTED)
# =============================================================================

def compute_per_residue_cost_shift(aa_realloc):
    """
     mean AA cost = Â£_i (f_ij Ã c_i)
    
    Change in average ATP cost PER AMINO ACID RESIDUE.
    Units: ATP equivalents per residue.
    
    Negative Â module proteome uses cheaper amino acids on average.
    """
    costs = pd.DataFrame.from_dict(AA_COSTS, orient='index', columns=['cost'])[['cost']]
    cost_shift = aa_frac.T @ costs
    cost_shift = (cost_shift.T.drop(columns=['Biomass']).subtract(cost_shift.T['Biomass'], axis=0)).T
    return cost_shift.rename(columns={'cost':'delta_mean_aa_cost'})

aa_realloc, module_metadata = load_data()

# entropy and other related to protein mass
prot_mass_frac = prot_mass/prot_mass.sum()
entropy_prot_mass = pd.DataFrame((-prot_mass_frac*np.log(prot_mass_frac)).sum(), columns=['entropy'])
module_metadata = pd.concat([module_metadata, entropy_prot_mass.loc[entropy_prot_mass.index.isin(module_metadata.index)]], axis=1)

# aa reallocation analysis
aa_realloc_distance = pd.DataFrame(columns=aa_realloc.T.columns, index=['Euclidean', 'Cosine', 'Aitchison','Hellinger', 'JS'])
for i in aa_realloc_distance.columns:
    aa_realloc_distance[i] = calculate_distances(aa_realloc.T[i], aa_realloc.T.mean(axis=1))

aa_realloc_distance = aa_realloc_distance.T
module_metadata = pd.concat([module_metadata, distance_df[module_metadata.index].T], axis=1)

# aa cost shift
aa_cost_shift = compute_per_residue_cost_shift(aa_realloc)
# module_metadata = pd.concat([module_metadata, aa_cost_shift], axis=1)

# global proteome fraction and biomass growth
global_prot_frac = pd.DataFrame(df_rxns[module_metadata.index].loc[['prot_pool_exchange','BIOMASS_Ec_iML1515_core_75p37M'], :].T).rename(columns={'prot_pool_exchange':'global_prot_frac','BIOMASS_Ec_iML1515_core_75p37M':'biomass_growth'})
# module_metadata = pd.concat([module_metadata, global_prot_frac], axis=1)


# add insertion information
module_ins = design_df[[c for c in design_df.columns if '(module)' in c]].rename(lambda x: x.replace('(module)', ''), axis='columns')
module_ins = module_ins.loc[[index_to_analyze]].T.rename(columns={index_to_analyze: 'insertions'})
module_ins['insertions'] = module_ins['insertions'].apply(lambda x: x.replace('[', '').replace(']', '').replace("'","").replace(" ","").split(',') if not isinstance(x, float) else [])

module_ins['deletions'] = module_ins['insertions'].apply(lambda x: list(set(design_df['Deletion_id'].loc[index_to_analyze].split(', ')) - set(x)))
module_metadata = pd.concat([module_metadata, module_ins.loc[module_metadata.index], global_prot_frac, aa_cost_shift], axis=1)


module_metadata.head()

# %%
atp_demand_modules = atp_demand_modules_table(atp_demand_by_id, prod_id2name)
atp_demand_mol = pd.DataFrame(
    atp_demand_modules['Total ATP cost'] / (df_prod_flux.loc['prod_flux'] * c_df['C']),
    columns=['atp_demand_mol'],
)
atp_demand_prot = pd.DataFrame(
    atp_demand_modules['Total ATP cost'] / df_pathways.set_index('name_new')['prot_length'],
    columns=['atp_demand_prot'],
)
atp_demand_aa = pd.DataFrame(
    atp_demand_modules['Total ATP cost'] / df_pathways.set_index('name_new')['Length'],
    columns=['atp_demand_aa'],
)
atp_demand_norm = pd.concat([atp_demand_mol, atp_demand_prot, atp_demand_aa], axis=1)
atp_demand_norm.head()

# %%
df_obj_atp = pd.concat([obj_df, atp_demand_modules, atp_demand_norm], axis=1)
df_obj_atp.fillna(0, inplace=True)
df_obj_atp

# %%
parent_model = cobra.io.load_model('iML1515')
parent_model_rxn = [r.id for r in parent_model.reactions]
parent_model_rxn_set = set(parent_model_rxn)
parent_model_met_set = {m.id for m in parent_model.metabolites}

# %%
### Pathway recovery from unconstrained (p100, k=1) pFBA
# Trace active precursor→product base reactions (ignore cofactors) for all
# modules (endogenous + heterologous). On success, set rxns_new to the unique
# union of annotated + traced. If product == precursor or trace fails, keep
# annotated. Baseline flux: pfba_universal/p100_k1.


def base_rxn_id(rxn_id):
    """Map GECKO reaction ids (arm / isoenzyme / reverse) to base reaction id."""
    rid = re.sub(r'_REV$', '', re.sub(r'No\d+$', '', str(rxn_id)))
    if rid.startswith('arm_'):
        rid = rid[4:]
    return rid


def parse_rxn_list(value):
    if isinstance(value, list):
        return [str(x).strip() for x in value if str(x).strip()]
    if pd.isna(value):
        return []
    text = str(value).strip()
    if not text:
        return []
    try:
        parsed = ast.literal_eval(text)
        if isinstance(parsed, (list, tuple, set)):
            return [str(x).strip() for x in parsed if str(x).strip()]
    except (SyntaxError, ValueError):
        pass
    return [
        x.strip()
        for x in text.replace('[', '').replace(']', '').replace("'", '').replace('"', '').split(',')
        if x.strip()
    ]


# Currency cofactors ignored in carbon-path edges (not precursors like accoa/pyr).
PATH_COFACTOR_BASES = {
    'h', 'h2o', 'h2o2', 'o2', 'co2', 'nh4', 'pi', 'ppi', 'so4',
    'fe2', 'fe3', 'mg2', 'k', 'na1', 'cl', 'ca2', 'zn2', 'cu2', 'mn2', 'cobalt2',
    'atp', 'adp', 'amp', 'gtp', 'gdp', 'gmp', 'ctp', 'cdp', 'cmp', 'utp', 'udp', 'ump',
    'itp', 'idp', 'imp',
    'nad', 'nadh', 'nadp', 'nadph', 'fad', 'fadh2', 'q8', 'q8h2', 'mqn8', 'mql8',
    'coa', 'gthrd', 'gthox', 'amet', 'ahcys', 'thf', 'mlthf', 'methf', '10fthf', '5mthf',
    'btn', 'sheme', 'hemeO', 'fmnh2', 'fmn', 'ribflv',
    # N-transfer partners treated as currency for AA pathways
    'glu__L', 'gln__L', 'akg',
}
# Stop upstream walk at annotated precursors OR these central carbon nodes.
PATH_CENTRAL_STOP = {
    'glc__D', 'g6p', 'f6p', 'fdp', 'dhap', 'g3p', '3pg', '13dpg', '2pg', 'pep', 'pyr',
    'accoa', 'succoa',
    'xu5p__D', 'ru5p__D', 'r5p', 'e4p', 's7p',
}
UNCONSTRAINED_PFBA_PATH = '../data/pfba_universal/p100_k1/sol_rxn_design_pfba_delins.h5'
STOICH_MET_RXN_PATH = '../data/array_met_rxn_universal.csv'


def _met_base(met_id: str) -> str:
    mid = str(met_id)
    return mid.rsplit('_', 1)[0] if re.search(r'_[cep]$', mid) else mid


def _to_cytosol_id(met_token: str) -> str:
    t = str(met_token).strip()
    if re.search(r'_[cep]$', t):
        return t[:-2] + '_c'
    return t + '_c'


def _product_in_parent(product_id: str, parent_mets: set) -> bool:
    pid = str(product_id).strip()
    return (f'{pid}_c' in parent_mets) or (f'{pid}_e' in parent_mets) or (pid in parent_mets)


def _filter_traced_module_rxns(rxns: set, secretion_id) -> list:
    """Drop non-product exchanges / glucose PTS; keep secretion base id."""
    sec_base = base_rxn_id(secretion_id) if isinstance(secretion_id, str) and secretion_id else None
    out = set()
    for r in rxns:
        if r.startswith('EX_') and r != sec_base:
            continue
        if r.startswith('GLCtex') or r == 'GLCptspp':
            continue
        out.add(r)
    if sec_base:
        out.add(sec_base)
    return sorted(out)


def trace_endogenous_pathway_rxns(
    stoich: pd.DataFrame,
    flux_col: pd.Series,
    precursors: list,
    product_id: str,
    secretion_id: str,
    eps: float = 1e-9,
    max_steps: int = 200,
) -> tuple:
    """Greedy max-|flux| upstream traceback from product to precursor/central stop.

    Returns (rxn_base_ids: list, status: str).
    """
    prec_bases = {_met_base(_to_cytosol_id(p)) for p in precursors}
    prod_base = _met_base(_to_cytosol_id(product_id))
    if prod_base in prec_bases:
        return [], 'precursor_is_product'

    stop_bases = set(prec_bases) | PATH_CENTRAL_STOP
    keep_bases = set(prec_bases) | {prod_base}

    v = flux_col.reindex(stoich.columns).fillna(0.0).astype(float)
    product_c = _to_cytosol_id(product_id)

    producers = defaultdict(list)
    for rid in v.index[v.abs() > eps]:
        flux = float(v[rid])
        stoich_eff = stoich[rid] * np.sign(flux)
        consumed, produced = [], []
        for met_id, s in stoich_eff.items():
            if abs(s) <= eps:
                continue
            mb = _met_base(met_id)
            if mb in PATH_COFACTOR_BASES and mb not in keep_bases:
                continue
            (consumed if s < 0 else produced).append(met_id)
        if not produced:
            continue
        base = base_rxn_id(rid)
        af = abs(flux)
        for pmet in produced:
            producers[pmet].append((af, base, tuple(consumed)))
    for pmet in producers:
        producers[pmet].sort(key=lambda x: -x[0])

    rxns = set()
    frontier = {product_c}
    seen_mets = set()
    hit = False
    for _ in range(max_steps):
        if any(_met_base(m) in stop_bases for m in frontier):
            hit = True
            break
        next_frontier = set()
        progressed = False
        for met_id in list(frontier):
            if met_id in seen_mets:
                continue
            seen_mets.add(met_id)
            if _met_base(met_id) in stop_bases:
                hit = True
                continue
            cands = producers.get(met_id, [])
            if not cands:
                continue
            _, base, substrates = cands[0]
            rxns.add(base)
            progressed = True
            for sub in substrates:
                sb = _met_base(sub)
                if sb in PATH_COFACTOR_BASES and sb not in keep_bases:
                    continue
                if sb in stop_bases:
                    hit = True
                    continue
                next_frontier.add(sub)
        if hit:
            break
        if not progressed:
            break
        frontier = next_frontier - seen_mets

    if not hit or not rxns:
        return [], 'no_path'
    return _filter_traced_module_rxns(rxns, secretion_id), 'ok'


# Apply pathway recovery to module_metadata / df_pathways (all modules).
_endo_stoich = pd.read_csv(STOICH_MET_RXN_PATH, index_col=0)
if not os.path.exists(UNCONSTRAINED_PFBA_PATH):
    raise FileNotFoundError(
        f"Unconstrained pFBA required for pathway tracing: {UNCONSTRAINED_PFBA_PATH}"
    )
_endo_flux = pd.read_hdf(UNCONSTRAINED_PFBA_PATH, key=f'design_{index_to_analyze}')
_endo_stoich = _endo_stoich.loc[:, _endo_stoich.columns.intersection(_endo_flux.index)]

if 'rxns_new_annotated' not in module_metadata.columns:
    module_metadata['rxns_new_annotated'] = module_metadata['rxns_new']

_pw_lookup = df_pathways.set_index('id')
_pt_lookup = pt_full.set_index('id')
_endo_trace_rows = []
_n_merged = 0
_n_unchanged_prec = 0
_n_fallback = 0
_n_hetero_merged = 0
_n_endo_merged = 0

for _mid in list(module_metadata.index):
    if _mid not in _endo_flux.columns:
        _endo_trace_rows.append({'module_id': _mid, 'status': 'missing_flux', 'rxns_new': None})
        continue
    _row = module_metadata.loc[_mid]
    _prod = _row['product_id'] if 'product_id' in module_metadata.columns else None
    if _prod is None or (isinstance(_prod, float) and pd.isna(_prod)):
        if _mid in _pw_lookup.index:
            _prod = _pw_lookup.loc[_mid, 'product_id']
        else:
            _endo_trace_rows.append({'module_id': _mid, 'status': 'missing_product_id', 'rxns_new': None})
            continue

    _is_endo = _product_in_parent(str(_prod), parent_model_met_set)
    _annotated = parse_rxn_list(_row['rxns_new_annotated'])
    _annotated_base = [base_rxn_id(r) for r in _annotated]

    _prec = parse_rxn_list(_row['precursor_ids']) if 'precursor_ids' in module_metadata.columns else []
    if not _prec and _mid in _pt_lookup.index:
        _prec = parse_rxn_list(_pt_lookup.loc[_mid, 'precursor_ids'])
    _sec = _row['secretion_id'] if 'secretion_id' in module_metadata.columns else None

    _traced, _status = trace_endogenous_pathway_rxns(
        stoich=_endo_stoich,
        flux_col=_endo_flux[_mid],
        precursors=_prec,
        product_id=str(_prod),
        secretion_id=_sec,
    )

    if _status == 'precursor_is_product':
        _n_unchanged_prec += 1
        module_metadata.at[_mid, 'rxns_new'] = _annotated_base
        _endo_trace_rows.append({
            'module_id': _mid, 'status': _status,
            'origin': 'endogenous' if _is_endo else 'heterologous',
            'rxns_new': _annotated_base, 'n_rxns': len(_annotated_base),
        })
        continue

    if _status != 'ok' or len(_traced) == 0:
        _n_fallback += 1
        module_metadata.at[_mid, 'rxns_new'] = _annotated_base
        _endo_trace_rows.append({
            'module_id': _mid, 'status': 'fallback_annotated',
            'origin': 'endogenous' if _is_endo else 'heterologous',
            'rxns_new': _annotated_base, 'n_rxns': len(_annotated_base),
            'trace_status': _status,
        })
        continue

    _merged = sorted(set(_annotated_base) | set(_traced))
    _n_merged += 1
    if _is_endo:
        _n_endo_merged += 1
    else:
        _n_hetero_merged += 1
    module_metadata.at[_mid, 'rxns_new'] = _merged
    _endo_trace_rows.append({
        'module_id': _mid, 'status': 'merged_annotated_traced',
        'origin': 'endogenous' if _is_endo else 'heterologous',
        'rxns_new': _merged, 'n_rxns': len(_merged),
        'n_annotated': len(_annotated_base), 'n_traced': len(_traced),
        'n_added_from_trace': len(set(_traced) - set(_annotated_base)),
        'changed': _merged != sorted(_annotated_base),
        'traced': _traced,
    })

# Keep df_pathways in sync for any downstream use of rxns_new
_pw = df_pathways.set_index('id')
for _mid in module_metadata.index:
    if _mid in _pw.index:
        _pw.at[_mid, 'rxns_new'] = module_metadata.at[_mid, 'rxns_new']
df_pathways = _pw.reset_index()

_endo_trace_df = pd.DataFrame(_endo_trace_rows)
_endo_trace_out = f'../data/pathway_trace_merge_p100_k1_design{index_to_analyze}.csv'
_endo_trace_df.to_csv(_endo_trace_out, index=False)
print(
    f'Pathway trace+merge (p100 k1, design {index_to_analyze}): '
    f'merged={_n_merged} (endo={_n_endo_merged}, hetero={_n_hetero_merged}), '
    f'precursor=product unchanged={_n_unchanged_prec}, '
    f'fallback_annotated={_n_fallback}'
)
print(f'Saved {_endo_trace_out}')
if 'changed' in _endo_trace_df.columns:
    _n_changed = int(_endo_trace_df['changed'].eq(True).sum())
    print(f'  merges that add/change vs annotated: {_n_changed}')

# %%
### Recalculate module proteome fraction from (updated) rxns_new
# Unique proteins coupled to pathway base reactions via array_prot_rxn.
# Mass = sum_p sol_prot[p] * MW[p] (g/gDW); fraction = mass / prot_pool_exchange.
# Same unique-protein accounting as allocation; uses post-trace merged rxns_new.


def unique_proteins_for_base_rxns(rxns, array_prot_rxn_rxn_by_prot, base_to_prots=None):
    """Return unique prot_* IDs coupled to any GECKO rxn with base id in rxns."""
    bases = {base_rxn_id(r) for r in parse_rxn_list(rxns)}
    if not bases:
        return []
    if base_to_prots is None:
        base_to_prots = {}
        for rid in array_prot_rxn_rxn_by_prot.index:
            row = array_prot_rxn_rxn_by_prot.loc[rid]
            prots = row.index[row.abs() > 0].tolist()
            if not prots:
                continue
            base_to_prots.setdefault(base_rxn_id(rid), set()).update(prots)
    out = set()
    for b in bases:
        out |= base_to_prots.get(b, set())
    return sorted(out)


_mw_by_pid = (
    ec_protein_details.drop_duplicates(subset=['protein_id'], keep='first')
    .set_index('protein_id')['MW']
    .astype(float)
)
_base_to_prots = defaultdict(set)
for _rid in array_prot_rxn.index:
    _row = array_prot_rxn.loc[_rid]
    _prots = _row.index[_row.abs() > 0]
    if len(_prots) == 0:
        continue
    _base_to_prots[base_rxn_id(_rid)].update(_prots.tolist())

if 'proteome_fraction_annotated' not in module_metadata.columns:
    module_metadata['proteome_fraction_annotated'] = module_metadata['proteome_fraction'].astype(float)
    module_metadata['proteome_fraction_cellmass_annotated'] = (
        module_metadata['proteome_fraction_cellmass'].astype(float)
    )

_recalc_rows = []
for _mid in module_metadata.index:
    _prot_ids = unique_proteins_for_base_rxns(
        module_metadata.at[_mid, 'rxns_new'],
        array_prot_rxn,
        base_to_prots=_base_to_prots,
    )
    _prot_ids = [p for p in _prot_ids if p in df_prots.index and p in _mw_by_pid.index]
    if _prot_ids and _mid in df_prots.columns:
        _conc = df_prots.loc[_prot_ids, _mid].astype(float)
        _mw = _mw_by_pid.reindex(_prot_ids).astype(float)
        _mass = float((_conc * _mw).sum())
    else:
        _mass = 0.0
    if _mid in df_rxns.columns:
        _pool = float(df_rxns.loc['prot_pool_exchange', _mid])
        _frac = _mass / (_pool + 1e-12)
    else:
        _pool = np.nan
        _frac = np.nan
    module_metadata.at[_mid, 'proteome_fraction_cellmass'] = _mass
    module_metadata.at[_mid, 'proteome_fraction'] = _frac
    _recalc_rows.append({
        'module_id': _mid,
        'n_unique_prots': len(_prot_ids),
        'prot_mass': _mass,
        'prot_frac': _frac,
        'pool_mass': _pool,
        'prot_mass_annotated': float(
            module_metadata.at[_mid, 'proteome_fraction_cellmass_annotated']
        ),
        'prot_frac_annotated': float(
            module_metadata.at[_mid, 'proteome_fraction_annotated']
        ),
    })

# Keep imported tables in sync for later cells that still read them.
module_prot_frac = module_prot_frac.copy()
module_prot_frac_overall = module_prot_frac_overall.copy()
module_prot_frac.loc[module_metadata.index, 'prot_frac'] = module_metadata['proteome_fraction']
module_prot_frac_overall.loc[module_metadata.index, 'prot_frac_overall'] = (
    module_metadata['proteome_fraction_cellmass']
)

_recalc_df = pd.DataFrame(_recalc_rows)
_recalc_out = f'../data/module_prot_frac_recalc_design{index_to_analyze}.csv'
_recalc_df.to_csv(_recalc_out, index=False)
_delta = (
    _recalc_df['prot_mass'] - _recalc_df['prot_mass_annotated']
).abs()
print(
    f'Module proteome recalc (unique proteins, design {index_to_analyze}): '
    f'n={len(_recalc_df)}, '
    f'|Δmass|>1e-6 vs annotated: {int((_delta > 1e-6).sum())}, '
    f'mean |Δmass|={float(_delta.mean()):.3e}'
)
print(f'Saved {_recalc_out}')
for _mid in ['frdp', 'grdp', 'ipdp', '12ppd__S', 'pyr', 'ibt']:
    if _mid not in _recalc_df['module_id'].values:
        continue
    _r = _recalc_df.set_index('module_id').loc[_mid]
    print(
        f"  {_mid}: mass {_r['prot_mass_annotated']:.4g} -> {_r['prot_mass']:.4g} "
        f"(frac {_r['prot_frac_annotated']:.4g} -> {_r['prot_frac']:.4g}, "
        f"n_prot={int(_r['n_unique_prots'])})"
    )

# %%
df_subsystems = pd.read_csv('../../parent-model-generation/reaction_list_iML1515.csv')
df_subsystems.head()

# %%
### AA decomposition

# %%
# Production-module reactions (heterologous or endogenous) share class 'in_module'.
# Deletion class omitted from contribution plots (knocked-out flux ≈ 0).
CLASS_ORDER = ['in_module', 'reinserted', 'endo_bg']
CLASS_LABELS = {
    'in_module': 'Production\nmodule\nenzymes',
    'reinserted': 'Reinserted\nenzymes',
    'endo_bg': 'Non-module\nendogenous\nenzymes',
}


def build_reaction_class_sets(rxns_new, insertions, deletions, parent_model_rxn_ids, all_base_rxns):
    """Return mutually exclusive base-reaction sets for contribution classes.

    'in_module' = all production-module reactions (heterologous or endogenous).
    Knocked-out (deleted) bases are excluded from endo_bg but not plotted as a class.
    parent_model_rxn_ids kept for API compatibility; not used for in_module split.
    """
    in_module = set(parse_rxn_list(rxns_new))
    insertions = set(parse_rxn_list(insertions))
    deletions = set(parse_rxn_list(deletions))

    reinserted = insertions - in_module
    deleted = deletions - in_module - reinserted
    endo_bg = set(all_base_rxns) - in_module - reinserted - deleted

    return {
        'in_module': in_module,
        'reinserted': reinserted,
        'endo_bg': endo_bg,
    }


def reaction_class_masks(class_sets, base_to_rows, n_reactions):
    masks = np.zeros((len(CLASS_ORDER), n_reactions), dtype=bool)
    for ci, class_name in enumerate(CLASS_ORDER):
        for base_id in class_sets[class_name]:
            for row_idx in base_to_rows.get(base_id, ()):
                masks[ci, row_idx] = True
    return masks


def _prepare_k_flux_matrices(
    df_rxns,
    array_prot_rxn,
    modules,
    wt_col=WT_COL,
    rxn_exclude=None,
):
    if rxn_exclude is None:
        rxn_exclude = RXN_EXCLUDE

    k_matrix = array_prot_rxn.drop(index=rxn_exclude, errors='ignore')
    flux = df_rxns.drop(index=rxn_exclude, errors='ignore')
    flux_cols = [wt_col] + [m for m in modules if m in flux.columns]
    flux = flux.reindex(columns=flux_cols)

    common_rxns = k_matrix.index.intersection(flux.index)
    k_matrix = k_matrix.loc[common_rxns]
    flux = flux.loc[common_rxns]

    base_to_rows = {}
    for row_idx, rxn_id in enumerate(k_matrix.index):
        base_to_rows.setdefault(base_rxn_id(rxn_id), []).append(row_idx)

    return k_matrix, flux, base_to_rows, list(base_to_rows)


def decompose_aa_reallocation_by_class(
    df_rxns,
    array_prot_rxn,
    module_metadata,
    aa_frac,
    aa_frac_change,
    aa_realloc,
    parent_model_rxn_ids,
    ec_protein_details,
    wt_col=WT_COL,
    rxn_exclude=None,
):
    if rxn_exclude is None:
        rxn_exclude = RXN_EXCLUDE

    modules = aa_realloc.index.tolist()
    aa_order = list(aa_realloc.columns)
    parent_set = set(parent_model_rxn_ids)

    k_matrix, flux, base_to_rows, all_base_rxns = _prepare_k_flux_matrices(
        df_rxns, array_prot_rxn, modules, wt_col=wt_col, rxn_exclude=rxn_exclude
    )

    aa_cols = [aa for aa in aa_order if aa in ec_protein_details.columns]
    protein_ids = k_matrix.columns
    s_matrix = (
        ec_protein_details.set_index('protein_id')[aa_cols]
        .reindex(protein_ids, fill_value=0)
        .reindex(columns=aa_order, fill_value=0)
        .astype(float)
    )

    k_abs = k_matrix.abs().to_numpy()
    s_vals = s_matrix.to_numpy()
    flux_vals = flux.to_numpy()
    n_reactions = k_abs.shape[0]

    flux_wt = flux_vals[:, 0]
    a_wt = (k_abs * flux_wt[:, None]) @ s_vals
    total_wt = a_wt.sum()

    a_abs = np.zeros((len(CLASS_ORDER), len(aa_order), len(modules)), dtype=float)

    for mi, module_id in enumerate(modules):
        meta_row = module_metadata.loc[module_id]
        class_sets = build_reaction_class_sets(
            meta_row['rxns_new'],
            meta_row['insertions'],
            meta_row['deletions'],
            parent_set,
            all_base_rxns,
        )
        row_masks = reaction_class_masks(class_sets, base_to_rows, n_reactions)

        flux_m = flux_vals[:, mi + 1]
        a_m = (k_abs * flux_m[:, None]) @ s_vals
        total_m = a_m.sum()

        for ci in range(len(CLASS_ORDER)):
            if not row_masks[ci].any():
                continue
            frac_m = a_m[row_masks[ci]].sum(axis=0) / total_m
            frac_wt = a_wt[row_masks[ci]].sum(axis=0) / total_wt
            a_abs[ci, :, mi] = frac_m - frac_wt

    wt_aa_frac = aa_frac.loc[aa_order, wt_col].to_numpy()
    a_rel = a_abs / wt_aa_frac[None, :, None]

    abs_by_class = {
        class_name: pd.DataFrame(a_abs[ci].T, index=modules, columns=aa_order)
        for ci, class_name in enumerate(CLASS_ORDER)
    }
    rel_by_class = {
        class_name: pd.DataFrame(a_rel[ci].T, index=modules, columns=aa_order)
        for ci, class_name in enumerate(CLASS_ORDER)
    }

    recon_abs = sum(abs_by_class.values())
    recon_rel = sum(rel_by_class.values())

    checks = {
        'max_abs_residual_vs_aa_realloc': float(np.max(np.abs(recon_abs.values - aa_realloc.values))),
        'max_rel_residual_vs_aa_frac_change': float(
            np.max(np.abs(recon_rel.values - aa_frac_change[modules].T.values))
        ),
    }

    long_parts = []
    for ci, class_name in enumerate(CLASS_ORDER):
        delta_abs = pd.DataFrame(a_abs[ci].T, index=modules, columns=aa_order).stack(future_stack=True).rename('delta_abs')
        delta_rel = pd.DataFrame(a_rel[ci].T, index=modules, columns=aa_order).stack(future_stack=True).rename('delta_rel')
        part = pd.concat([delta_abs, delta_rel], axis=1).reset_index()
        part = part.rename(columns={'level_0': 'module_id', 'level_1': 'amino_acid'})
        part['class'] = class_name
        long_parts.append(part)
    decomposition_long = pd.concat(long_parts, ignore_index=True)

    return {
        'a_abs': a_abs,
        'a_rel': a_rel,
        'abs_by_class': abs_by_class,
        'rel_by_class': rel_by_class,
        'recon_abs': recon_abs,
        'recon_rel': recon_rel,
        'checks': checks,
        'decomposition_long': decomposition_long,
    }


def decompose_aa_euclidean_contribution_by_class(
    aa_decomp,
    module_metadata,
    modules,
    euclidean_col='Euclidean',
):
    """Partition squared AA Euclidean distance into additive class contributions."""
    a_abs = aa_decomp['a_abs']
    total_delta = a_abs.sum(axis=0)
    sq_euclidean = np.sum(total_delta ** 2, axis=0)

    sq_contrib = np.sum(a_abs * total_delta[None, :, :], axis=1)
    pct = np.zeros_like(sq_contrib)
    for mi in range(len(modules)):
        denom = sq_contrib[:, mi].sum()
        if denom > 0:
            pct[:, mi] = 100.0 * sq_contrib[:, mi] / denom

    target_euclidean = module_metadata.loc[modules, euclidean_col].to_numpy(dtype=float)
    recon_euclidean = np.sqrt(sq_euclidean)

    checks = {
        'max_euclidean_residual_vs_metadata': float(np.max(np.abs(recon_euclidean - target_euclidean))),
        'max_pct_sum_deviation_from_100': float(np.max(np.abs(pct.sum(axis=0) - 100.0))),
    }

    long_parts = []
    for ci, class_name in enumerate(CLASS_ORDER):
        part = pd.DataFrame({
            'module_id': modules,
            'class': class_name,
            'sq_euclidean_contrib': sq_contrib[ci],
            'pct_euclidean_sq': pct[ci],
        })
        long_parts.append(part)
    decomposition_long = pd.concat(long_parts, ignore_index=True)

    summary = pd.DataFrame(
        {
            'mean_pct': [np.mean(pct[ci]) for ci in range(len(CLASS_ORDER))],
            'var_pct_over_modules': [np.var(pct[ci]) for ci in range(len(CLASS_ORDER))],
        },
        index=CLASS_ORDER,
    )
    summary['pct_inter_module_variance'] = (
        100 * summary['var_pct_over_modules'] / summary['var_pct_over_modules'].sum()
    )

    return {
        'sq_contrib': sq_contrib,
        'pct': pct,
        'recon_euclidean': recon_euclidean,
        'target_euclidean': target_euclidean,
        'checks': checks,
        'summary': summary,
        'decomposition_long': decomposition_long,
        'per_module_pct': {
            class_name: pct[ci]
            for ci, class_name in enumerate(CLASS_ORDER)
        },
    }


def decompose_aa_l2_contribution_by_class(aa_decomp, modules):
    """Class composition by L2 of WT-normalized AA fraction change (not absolute Δf).

    For each module, class vector r_c = Δf_c / f_WT (same metric as aa_frac_change).
    Total r = Σ_c r_c. Report:
        l2_c = ||r_c||_2
        pct_c = 100 * l2_c / Σ_k l2_k

    Note: Σ_c ||r_c||_2 ≥ ||r||_2 (triangle inequality), so these percentages
    measure relative class-vector size, not an exact partition of ||r||_2.
    Differs from absolute-Δf Euclidean / squared-L2 decompositions.
    """
    a_rel = aa_decomp['a_rel']  # (n_class, n_aa, n_module); Δf / f_WT
    total_delta = a_rel.sum(axis=0)
    l2_total = np.linalg.norm(total_delta, axis=0)
    l2_class = np.linalg.norm(a_rel, axis=1)  # (n_class, n_module)

    pct = np.zeros_like(l2_class)
    for mi in range(len(modules)):
        denom = l2_class[:, mi].sum()
        if denom > 0:
            pct[:, mi] = 100.0 * l2_class[:, mi] / denom

    checks = {
        'max_pct_sum_deviation_from_100': float(np.max(np.abs(pct.sum(axis=0) - 100.0))),
        'min_triangle_ratio_sum_class_over_total': float(
            np.min(np.divide(l2_class.sum(axis=0), l2_total, out=np.ones_like(l2_total), where=l2_total > 0))
        ),
        'mean_triangle_ratio_sum_class_over_total': float(
            np.mean(np.divide(l2_class.sum(axis=0), l2_total, out=np.ones_like(l2_total), where=l2_total > 0))
        ),
    }

    long_parts = []
    for ci, class_name in enumerate(CLASS_ORDER):
        long_parts.append(pd.DataFrame({
            'module_id': modules,
            'class': class_name,
            'l2_norm': l2_class[ci],
            'pct_l2': pct[ci],
            'l2_total': l2_total,
        }))
    decomposition_long = pd.concat(long_parts, ignore_index=True)

    summary = pd.DataFrame(
        {
            'mean_pct': [np.mean(pct[ci]) for ci in range(len(CLASS_ORDER))],
            'var_pct_over_modules': [np.var(pct[ci]) for ci in range(len(CLASS_ORDER))],
            'mean_l2_norm': [np.mean(l2_class[ci]) for ci in range(len(CLASS_ORDER))],
        },
        index=CLASS_ORDER,
    )
    summary['pct_inter_module_variance'] = (
        100 * summary['var_pct_over_modules'] / summary['var_pct_over_modules'].sum()
    )

    return {
        'l2_class': l2_class,
        'l2_total': l2_total,
        'pct': pct,
        'checks': checks,
        'summary': summary,
        'decomposition_long': decomposition_long,
        'per_module_pct': {
            class_name: pct[ci]
            for ci, class_name in enumerate(CLASS_ORDER)
        },
    }


def decompose_atp_cost_by_class(
    df_rxns,
    array_prot_rxn,
    module_metadata,
    atp_demand,
    aa_realloc,
    parent_model_rxn_ids,
    ec_protein_details,
    wt_col=WT_COL,
    rxn_exclude=None,
):
    """Decompose module ATP cost (not delta from WT) across reaction classes."""
    if rxn_exclude is None:
        rxn_exclude = RXN_EXCLUDE

    modules = aa_realloc.index.tolist()
    parent_set = set(parent_model_rxn_ids)

    k_matrix, flux, base_to_rows, all_base_rxns = _prepare_k_flux_matrices(
        df_rxns, array_prot_rxn, modules, wt_col=wt_col, rxn_exclude=rxn_exclude
    )
    atp_cost_vec = (
        ec_protein_details.set_index('protein_id')[['Total ATP cost']]
        .reindex(k_matrix.columns, fill_value=0)
        .astype(float)
        .to_numpy()
    )

    k_abs = k_matrix.abs().to_numpy()
    flux_vals = flux.to_numpy()
    n_reactions = k_abs.shape[0]
    atp_cost = np.zeros((len(CLASS_ORDER), len(modules)), dtype=float)

    for mi, module_id in enumerate(modules):
        meta_row = module_metadata.loc[module_id]
        class_sets = build_reaction_class_sets(
            meta_row['rxns_new'],
            meta_row['insertions'],
            meta_row['deletions'],
            parent_set,
            all_base_rxns,
        )
        row_masks = reaction_class_masks(class_sets, base_to_rows, n_reactions)

        flux_m = flux_vals[:, mi + 1]
        atp_m = (k_abs * flux_m[:, None]) @ atp_cost_vec

        for ci in range(len(CLASS_ORDER)):
            if not row_masks[ci].any():
                continue
            atp_cost[ci, mi] = atp_m[row_masks[ci]].sum()

    target_total = atp_demand.loc['Total ATP cost', modules].to_numpy(dtype=float)
    recon_total = atp_cost.sum(axis=0)
    pct = np.zeros_like(atp_cost)
    for mi in range(len(modules)):
        if recon_total[mi] > 0:
            pct[:, mi] = 100.0 * atp_cost[:, mi] / recon_total[mi]

    checks = {
        'max_total_residual_vs_atp_demand': float(np.max(np.abs(recon_total - target_total))),
        'max_pct_sum_deviation_from_100': float(np.max(np.abs(pct.sum(axis=0) - 100.0))),
    }

    long_parts = []
    for ci, class_name in enumerate(CLASS_ORDER):
        part = pd.DataFrame({
            'module_id': modules,
            'class': class_name,
            'atp_cost': atp_cost[ci],
            'pct_atp_cost': pct[ci],
        })
        long_parts.append(part)
    decomposition_long = pd.concat(long_parts, ignore_index=True)

    summary = pd.DataFrame(
        {
            'mean_pct': [np.mean(pct[ci]) for ci in range(len(CLASS_ORDER))],
            'var_pct_over_modules': [np.var(pct[ci]) for ci in range(len(CLASS_ORDER))],
        },
        index=CLASS_ORDER,
    )
    summary['pct_inter_module_variance'] = (
        100 * summary['var_pct_over_modules'] / summary['var_pct_over_modules'].sum()
    )

    return {
        'atp_cost': atp_cost,
        'pct': pct,
        'recon_total': recon_total,
        'target_total': target_total,
        'checks': checks,
        'summary': summary,
        'decomposition_long': decomposition_long,
        'per_module_pct': {
            class_name: pct[ci]
            for ci, class_name in enumerate(CLASS_ORDER)
        },
    }


def decompose_prot_mass_by_class(
    df_rxns,
    array_prot_rxn,
    module_metadata,
    aa_realloc,
    parent_model_rxn_ids,
    ec_protein_details,
    wt_col=WT_COL,
    rxn_exclude=None,
):
    """Decompose cell proteome mass (g/gDW) across reaction classes.

    Mass contribution uses |S_prot| × flux × MW_kDa, same GECKO accounting as
    prot_pool_exchange. Reported as % of reconstructed total proteome mass.
    """
    if rxn_exclude is None:
        rxn_exclude = RXN_EXCLUDE

    modules = aa_realloc.index.tolist()
    parent_set = set(parent_model_rxn_ids)

    k_matrix, flux, base_to_rows, all_base_rxns = _prepare_k_flux_matrices(
        df_rxns, array_prot_rxn, modules, wt_col=wt_col, rxn_exclude=rxn_exclude
    )
    mw_vec = (
        ec_protein_details.set_index('protein_id')[['MW']]
        .reindex(k_matrix.columns, fill_value=0)
        .astype(float)
        .to_numpy()
    )

    k_abs = k_matrix.abs().to_numpy()
    flux_vals = flux.to_numpy()
    n_reactions = k_abs.shape[0]
    prot_mass_cls = np.zeros((len(CLASS_ORDER), len(modules)), dtype=float)

    for mi, module_id in enumerate(modules):
        meta_row = module_metadata.loc[module_id]
        class_sets = build_reaction_class_sets(
            meta_row['rxns_new'],
            meta_row['insertions'],
            meta_row['deletions'],
            parent_set,
            all_base_rxns,
        )
        row_masks = reaction_class_masks(class_sets, base_to_rows, n_reactions)

        flux_m = flux_vals[:, mi + 1]
        mass_m = (k_abs * flux_m[:, None]) @ mw_vec

        for ci in range(len(CLASS_ORDER)):
            if not row_masks[ci].any():
                continue
            prot_mass_cls[ci, mi] = mass_m[row_masks[ci]].sum()

    recon_total = prot_mass_cls.sum(axis=0)
    pool_total = df_rxns.loc['prot_pool_exchange', modules].to_numpy(dtype=float)
    pct = np.zeros_like(prot_mass_cls)
    for mi in range(len(modules)):
        if recon_total[mi] > 0:
            pct[:, mi] = 100.0 * prot_mass_cls[:, mi] / recon_total[mi]

    checks = {
        'max_total_residual_vs_prot_pool': float(np.max(np.abs(recon_total - pool_total))),
        'max_pct_sum_deviation_from_100': float(np.max(np.abs(pct.sum(axis=0) - 100.0))),
    }

    long_parts = []
    for ci, class_name in enumerate(CLASS_ORDER):
        part = pd.DataFrame({
            'module_id': modules,
            'class': class_name,
            'prot_mass': prot_mass_cls[ci],
            'pct_prot_mass': pct[ci],
        })
        long_parts.append(part)
    decomposition_long = pd.concat(long_parts, ignore_index=True)

    summary = pd.DataFrame(
        {
            'mean_pct': [np.mean(pct[ci]) for ci in range(len(CLASS_ORDER))],
            'var_pct_over_modules': [np.var(pct[ci]) for ci in range(len(CLASS_ORDER))],
        },
        index=CLASS_ORDER,
    )
    summary['pct_inter_module_variance'] = (
        100 * summary['var_pct_over_modules'] / summary['var_pct_over_modules'].sum()
    )

    return {
        'prot_mass': prot_mass_cls,
        'pct': pct,
        'recon_total': recon_total,
        'pool_total': pool_total,
        'checks': checks,
        'summary': summary,
        'decomposition_long': decomposition_long,
        'per_module_pct': {
            class_name: pct[ci]
            for ci, class_name in enumerate(CLASS_ORDER)
        },
    }


def build_subsystem_lookup(df_subsystems, reaction_id_col='ID', subsystem_col='Subsystem'):
    subsystems = (
        df_subsystems[[reaction_id_col, subsystem_col]]
        .dropna(subset=[reaction_id_col, subsystem_col])
        .drop_duplicates(subset=[reaction_id_col])
        .set_index(reaction_id_col)[subsystem_col]
    )
    return subsystems.to_dict()


def decompose_endo_bg_atp_by_subsystem(
    df_rxns,
    array_prot_rxn,
    module_metadata,
    aa_realloc,
    parent_model_rxn_ids,
    ec_protein_details,
    df_subsystems,
    wt_col=WT_COL,
    rxn_exclude=None,
    reaction_id_col='ID',
    subsystem_col='Subsystem',
    unassigned_label='Unassigned',
    top_n_subsystems=12,
):
    """Decompose endogenous-background ATP cost by iML1515 subsystem."""
    if rxn_exclude is None:
        rxn_exclude = RXN_EXCLUDE

    modules = aa_realloc.index.tolist()
    parent_set = set(parent_model_rxn_ids)
    subsystem_lookup = build_subsystem_lookup(
        df_subsystems, reaction_id_col=reaction_id_col, subsystem_col=subsystem_col
    )

    k_matrix, flux, base_to_rows, all_base_rxns = _prepare_k_flux_matrices(
        df_rxns, array_prot_rxn, modules, wt_col=wt_col, rxn_exclude=rxn_exclude
    )
    atp_cost_vec = (
        ec_protein_details.set_index('protein_id')[['Total ATP cost']]
        .reindex(k_matrix.columns, fill_value=0)
        .astype(float)
        .to_numpy()
    )

    k_abs = k_matrix.abs().to_numpy()
    flux_vals = flux.to_numpy()
    n_reactions = k_abs.shape[0]
    base_ids = [base_rxn_id(rxn_id) for rxn_id in k_matrix.index]

    endo_bg_atp = np.zeros(len(modules), dtype=float)
    endo_bg_class_atp = np.zeros(len(modules), dtype=float)
    endo_bg_ci = CLASS_ORDER.index('endo_bg')
    subsystem_names = set()
    per_module_subsystem_atp = []

    for mi, module_id in enumerate(modules):
        meta_row = module_metadata.loc[module_id]
        class_sets = build_reaction_class_sets(
            meta_row['rxns_new'],
            meta_row['insertions'],
            meta_row['deletions'],
            parent_set,
            all_base_rxns,
        )
        endo_bg_set = class_sets['endo_bg']
        row_masks = reaction_class_masks(class_sets, base_to_rows, n_reactions)
        flux_m = flux_vals[:, mi + 1]
        atp_m = ((k_abs * flux_m[:, None]) @ atp_cost_vec).ravel()
        endo_bg_class_atp[mi] = atp_m[row_masks[endo_bg_ci]].sum()

        subsystem_atp = {}
        for row_idx, base_id in enumerate(base_ids):
            if base_id not in endo_bg_set:
                continue
            subsys = subsystem_lookup.get(base_id, unassigned_label)
            subsystem_atp[subsys] = subsystem_atp.get(subsys, 0.0) + atp_m[row_idx]

        endo_bg_total = sum(subsystem_atp.values())
        endo_bg_atp[mi] = endo_bg_total
        subsystem_names.update(subsystem_atp.keys())
        per_module_subsystem_atp.append(subsystem_atp)

    subsystem_order = sorted(subsystem_names)
    atp_by_subsystem = np.zeros((len(subsystem_order), len(modules)), dtype=float)
    pct = np.zeros_like(atp_by_subsystem)
    subsys_to_idx = {name: idx for idx, name in enumerate(subsystem_order)}

    for mi, subsystem_atp in enumerate(per_module_subsystem_atp):
        total = endo_bg_atp[mi]
        for subsys, val in subsystem_atp.items():
            si = subsys_to_idx[subsys]
            atp_by_subsystem[si, mi] = val
        if total > 0:
            pct[:, mi] = 100.0 * atp_by_subsystem[:, mi] / total

    summary = pd.DataFrame(
        {
            'mean_pct': [np.mean(pct[si]) for si in range(len(subsystem_order))],
            'mean_atp_cost': [np.mean(atp_by_subsystem[si]) for si in range(len(subsystem_order))],
            'var_pct_over_modules': [np.var(pct[si]) for si in range(len(subsystem_order))],
        },
        index=subsystem_order,
    ).sort_values('mean_pct', ascending=False)
    summary['pct_inter_module_variance'] = (
        100 * summary['var_pct_over_modules'] / summary['var_pct_over_modules'].sum()
    )

    long_parts = []
    for si, subsys in enumerate(subsystem_order):
        part = pd.DataFrame({
            'module_id': modules,
            'subsystem': subsys,
            'endo_bg_atp_cost': atp_by_subsystem[si],
            'pct_endo_bg_atp_cost': pct[si],
        })
        long_parts.append(part)
    decomposition_long = pd.concat(long_parts, ignore_index=True)

    checks = {
        'max_endo_bg_residual_vs_class_decomp': float(np.max(np.abs(endo_bg_atp - endo_bg_class_atp))),
        'max_pct_sum_deviation_from_100': float(np.max(np.abs(pct.sum(axis=0) - 100.0))),
        'n_subsystems_observed': len(subsystem_order),
        'mean_endo_bg_atp_cost': float(np.mean(endo_bg_atp)),
    }

    return {
        'subsystem_order': subsystem_order,
        'atp_by_subsystem': atp_by_subsystem,
        'pct': pct,
        'endo_bg_atp': endo_bg_atp,
        'checks': checks,
        'summary': summary,
        'decomposition_long': decomposition_long,
        'per_module_pct': {
            subsys: pct[subsys_to_idx[subsys]]
            for subsys in subsystem_order
        },
        'top_n_subsystems': top_n_subsystems,
    }


def class_order_by_contribution(*decomps, stat='mean', class_candidates=CLASS_ORDER):
    """Sort plot classes by mean or median contribution (shared order for multi-panel figures)."""
    if stat not in {'mean', 'median'}:
        raise ValueError("stat must be 'mean' or 'median'")

    scores = {}
    for class_name in class_candidates:
        class_scores = []
        for decomp in decomps:
            if stat == 'median':
                class_scores.append(np.median(decomp['per_module_pct'][class_name]))
            else:
                class_scores.append(decomp['summary'].loc[class_name, 'mean_pct'])
        scores[class_name] = float(np.mean(class_scores))

    return pd.Series(scores).sort_values(ascending=True).index.tolist()


def collapse_subsystem_decomp(decomp, top_n=None):
    if top_n is None:
        top_n = decomp.get('top_n_subsystems', 12)

    summary = decomp['summary'].sort_values('mean_pct', ascending=False)
    top_subsystems = summary.head(top_n).index.tolist()
    other_label = 'Other subsystems'

    per_module_pct = {}
    for subsys in top_subsystems:
        per_module_pct[subsys] = decomp['per_module_pct'][subsys]

    other_vals = np.zeros(len(next(iter(decomp['per_module_pct'].values()))), dtype=float)
    for subsys, vals in decomp['per_module_pct'].items():
        if subsys not in top_subsystems:
            other_vals += np.asarray(vals, dtype=float)
    if np.any(other_vals > 0):
        per_module_pct[other_label] = other_vals

    collapsed_summary = pd.DataFrame({'mean_pct': [np.mean(vals) for vals in per_module_pct.values()]},
                                     index=list(per_module_pct.keys()))
    collapsed_summary = collapsed_summary.sort_values('mean_pct', ascending=False)

    return {
        'summary': collapsed_summary,
        'per_module_pct': per_module_pct,
        'subsystem_order': collapsed_summary.index.tolist(),
    }


def plot_subsystem_decomposition_figure(
    decomp_collapsed,
    colors=None,
    xlabel='Contribution to endogenous-background ATP cost (%)',
    title='Which subsystem drives ATP cost in endogenous background?',
    figsize=(5.2, 4.8),
    savepath=None,
):
    if colors is None:
        n_sub = len(decomp_collapsed['subsystem_order'])
        palette = sns.color_palette('Set2', n_colors=max(n_sub, 3))

    class_order = decomp_collapsed['subsystem_order']
    if colors is None:
        # colors = palette[: len(class_order)]
        colors = [set2_hex[0]]*len(class_order)

    fig, ax = plt.subplots(figsize=figsize)
    plot_bar_violin_class_panel(
        ax,
        decomp_collapsed['summary'],
        decomp_collapsed['per_module_pct'],
        bar_col='mean_pct',
        class_order=class_order,
        class_labels={k: k for k in class_order},
        colors=colors,
        xlabel=xlabel,
        title=title,
    )
    sns.despine(ax=ax)
    plt.tight_layout()
    if savepath is not None:
        plt.savefig(savepath, dpi=300,)
    return fig, ax

def plot_bar_violin_class_panel(
    ax,
    summary,
    per_module_values,
    bar_col='mean_pct',
    class_order=CLASS_ORDER,
    class_labels=CLASS_LABELS,
    colors=None,
    xlabel='Contribution (%)',
    title='',
    scale_violin_to_bar=False,
):
    if colors is None:
        colors = [npj_hex[i] for i in range(len(class_order))]

    y_pos = np.arange(len(class_order))
    bar_vals = summary.loc[class_order, bar_col].to_numpy()
    violin_vals = []
    for ci, class_name in enumerate(class_order):
        vals = np.asarray(per_module_values[class_name], dtype=float)
        if scale_violin_to_bar:
            mean_val = np.mean(vals)
            vals = vals * (bar_vals[ci] / mean_val) if mean_val > 0 else vals
        violin_vals.append(vals)

    vp = ax.violinplot(
        violin_vals,
        positions=y_pos,
        vert=False,
        widths=0.7,
        showmeans=True,
        showmedians=False,
        showextrema=False,
    )
    for idx, body in enumerate(vp['bodies']):
        body.set_facecolor(mcolors.to_rgba(colors[idx], alpha=0.25))
        body.set_edgecolor(mcolors.to_rgba('black', alpha=1.0))
        body.set_linewidth(1)

    vp['cmeans'].set_colors(colors)
    vp['cmeans'].set_linewidth(1.5)
    vp['cmeans'].set_alpha(1.0)
    vp['cmeans'].set_zorder(4)
    ax.set_yticks(y_pos)
    yticklabels = [class_labels[c] for c in class_order]
    ax.set_yticklabels(yticklabels)
    for tick_label in ax.get_yticklabels():
        tick_label.set_linespacing(0.95)
    ax.set_xlabel(xlabel)
    ax.set_xlim(left=0)
    x0, x1 = ax.get_xlim()
    xticks = [t for t in ax.get_xticks() if x0 - 1e-9 <= t <= x1 + 1e-9]
    ax.set_xticks(xticks)
    ax.set_xticklabels([f'{x:g}%' for x in xticks])


def _apply_class_panel_tick_labels(ax, class_order, class_labels):
    """Force multiline y-labels and percent x-tick strings after layout."""
    ax.set_yticklabels([class_labels[c] for c in class_order])
    for tick_label in ax.get_yticklabels():
        tick_label.set_linespacing(0.95)
    x0, x1 = ax.get_xlim()
    xticks = [t for t in ax.get_xticks() if x0 - 1e-9 <= t <= x1 + 1e-9]
    ax.set_xticks(xticks)
    ax.set_xticklabels([f'{x:g}%' for x in xticks])


def plot_class_decomposition_figure(
    decomp,
    bar_col='mean_pct',
    per_module_key='per_module_pct',
    class_order=CLASS_ORDER,
    class_labels=CLASS_LABELS,
    colors=None,
    xlabel='Contribution (%)',
    title='',
    show_inter_module_panel=False,
    inter_module_bar_col='pct_inter_module_variance',
    inter_module_title='Inter-module diversity in class contribution (%)',
    figsize=(4, 3.5),
    savepath=None,
):
    if colors is None:
        colors = [npj_hex[i] for i in range(len(class_order))]

    n_panels = 2 if show_inter_module_panel else 1
    fig, axes = plt.subplots(1, n_panels, figsize=(figsize[0] * n_panels, figsize[1]), sharey=True)
    if n_panels == 1:
        axes = [axes]

    plot_bar_violin_class_panel(
        axes[0], decomp['summary'], decomp[per_module_key],
        bar_col=bar_col, class_order=class_order, class_labels=class_labels,
        colors=colors, xlabel=xlabel, title=title,
    )
    if show_inter_module_panel:
        plot_bar_violin_class_panel(
            axes[1], decomp['summary'], decomp[per_module_key],
            bar_col=inter_module_bar_col, class_order=class_order,
            class_labels=class_labels, colors=colors, scale_violin_to_bar=True,
            xlabel='Inter-module variance share (%)', title=inter_module_title,
        )

    for ax in axes:
        sns.despine(ax=ax)
    plt.tight_layout()
    for ax in axes:
        _apply_class_panel_tick_labels(ax, class_order, class_labels)
    if savepath is not None:
        # Re-apply immediately before save (bbox_inches / backend redraw).
        for ax in axes:
            _apply_class_panel_tick_labels(ax, class_order, class_labels)
        plt.savefig(savepath, dpi=300, bbox_inches='tight')
    return fig, axes


def plot_prot_mass_atp_class_decomposition_figure(
    prot_mass_decomp,
    atp_decomp,
    colors=None,
    class_order=CLASS_ORDER,
    class_labels=CLASS_LABELS,
    mass_xlabel='% of cell proteome mass',
    atp_xlabel='% Contribution to\nproteome ATP cost',
    figsize=(8, 3.5),
    savepath=None,
):
    if colors is None:
        colors = [npj_hex[i] for i in range(len(class_order))]

    fig, axes = plt.subplots(1, 2, figsize=figsize, sharey=True)
    yticklabels = [class_labels[c] for c in class_order]
    plot_bar_violin_class_panel(
        axes[0], prot_mass_decomp['summary'], prot_mass_decomp['per_module_pct'],
        class_order=class_order, class_labels=class_labels,
        colors=colors, xlabel=mass_xlabel,
    )
    plot_bar_violin_class_panel(
        axes[1], atp_decomp['summary'], atp_decomp['per_module_pct'],
        class_order=class_order, class_labels=class_labels,
        colors=colors, xlabel=atp_xlabel,
    )
    axes[1].tick_params(axis='y', labelleft=False)
    for ax in axes:
        sns.despine(ax=ax)
    plt.tight_layout()
    _apply_class_panel_tick_labels(axes[0], class_order, class_labels)
    axes[1].set_xlim(left=0)
    _apply_class_panel_tick_labels(axes[1], class_order, class_labels)
    axes[1].tick_params(axis='y', labelleft=False)
    if savepath is not None:
        _apply_class_panel_tick_labels(axes[0], class_order, class_labels)
        _apply_class_panel_tick_labels(axes[1], class_order, class_labels)
        axes[1].tick_params(axis='y', labelleft=False)
        plt.savefig(savepath, dpi=300, bbox_inches='tight')
    return fig, axes


modules = aa_realloc.index.tolist()
parent_model_rxn_set = set(parent_model_rxn)

# Keep AA decomp for downstream tables / optional analyses, but class figure
# uses proteome mass + ATP (no deletion class).
aa_decomp = decompose_aa_reallocation_by_class(
    df_rxns=df_rxns,
    array_prot_rxn=array_prot_rxn,
    module_metadata=module_metadata,
    aa_frac=aa_frac,
    aa_frac_change=aa_frac_change,
    aa_realloc=aa_realloc,
    parent_model_rxn_ids=parent_model_rxn_set,
    ec_protein_details=ec_protein_details,
)

aa_eucl_decomp = decompose_aa_euclidean_contribution_by_class(
    aa_decomp=aa_decomp,
    module_metadata=module_metadata,
    modules=modules,
)

aa_l2_decomp = decompose_aa_l2_contribution_by_class(
    aa_decomp=aa_decomp,
    modules=modules,
)

atp_decomp = decompose_atp_cost_by_class(
    df_rxns=df_rxns,
    array_prot_rxn=array_prot_rxn,
    module_metadata=module_metadata,
    atp_demand=atp_demand_by_id,
    aa_realloc=aa_realloc,
    parent_model_rxn_ids=parent_model_rxn_set,
    ec_protein_details=ec_protein_details,
)

prot_mass_decomp = decompose_prot_mass_by_class(
    df_rxns=df_rxns,
    array_prot_rxn=array_prot_rxn,
    module_metadata=module_metadata,
    aa_realloc=aa_realloc,
    parent_model_rxn_ids=parent_model_rxn_set,
    ec_protein_details=ec_protein_details,
)

print('AA reallocation sanity checks:')
for check_name, value in aa_decomp['checks'].items():
    print(f'  {check_name}: {value:.3e}')

print('AA Euclidean sanity checks:')
for check_name, value in aa_eucl_decomp['checks'].items():
    print(f'  {check_name}: {value:.3e}')

print('AA normalized-L2 (Δf/f_WT) composition sanity checks:')
for check_name, value in aa_l2_decomp['checks'].items():
    print(f'  {check_name}: {value:.3e}')

print('ATP cost sanity checks:')
for check_name, value in atp_decomp['checks'].items():
    print(f'  {check_name}: {value:.3e}')

print('Proteome mass sanity checks:')
for check_name, value in prot_mass_decomp['checks'].items():
    print(f'  {check_name}: {value:.3e}')


endo_bg_atp_sub_decomp = decompose_endo_bg_atp_by_subsystem(
    df_rxns=df_rxns,
    array_prot_rxn=array_prot_rxn,
    module_metadata=module_metadata,
    aa_realloc=aa_realloc,
    parent_model_rxn_ids=parent_model_rxn_set,
    ec_protein_details=ec_protein_details,
    df_subsystems=df_subsystems,
)

endo_bg_atp_sub_decomp_collapsed = collapse_subsystem_decomp(endo_bg_atp_sub_decomp)

print('Endogenous-background ATP subsystem checks:')
for check_name, value in endo_bg_atp_sub_decomp['checks'].items():
    if isinstance(value, float):
        print(f'  {check_name}: {value:.3e}')
    else:
        print(f'  {check_name}: {value}')

pd.concat({
    'prot_mass_pct': prot_mass_decomp['summary']['mean_pct'],
    'atp_cost_pct': atp_decomp['summary']['mean_pct'],
}, axis=1)


# %%
SHOW_INTER_MODULE_PANELS = False

aa_decomp['decomposition_long'].to_parquet('../data/aa_realloc_decomposition_classes.parquet', index=False)
aa_eucl_decomp['decomposition_long'].to_parquet('../data/aa_euclidean_decomposition_classes.parquet', index=False)
aa_eucl_decomp['summary'].to_csv('../data/aa_euclidean_decomposition_summary.csv')
aa_l2_decomp['decomposition_long'].to_parquet('../data/aa_l2_decomposition_classes.parquet', index=False)
aa_l2_decomp['summary'].to_csv('../data/aa_l2_decomposition_summary.csv')
atp_decomp['decomposition_long'].to_parquet('../data/atp_cost_decomposition_classes.parquet', index=False)
atp_decomp['summary'].to_csv('../data/atp_cost_decomposition_summary.csv')
prot_mass_decomp['decomposition_long'].to_parquet('../data/prot_mass_decomposition_classes.parquet', index=False)
prot_mass_decomp['summary'].to_csv('../data/prot_mass_decomposition_summary.csv')
endo_bg_atp_sub_decomp['decomposition_long'].to_parquet('../data/endo_bg_atp_subsystem_decomposition.parquet', index=False)
endo_bg_atp_sub_decomp['summary'].to_csv('../data/endo_bg_atp_subsystem_decomposition_summary.csv')

CLASS_PLOT_SORT_STAT = 'mean'  # 'mean' or 'median'
class_order_plot = class_order_by_contribution(
    prot_mass_decomp,
    stat=CLASS_PLOT_SORT_STAT,
)
color_by_class = dict(zip(CLASS_ORDER, [px_palette[i] for i in range(len(CLASS_ORDER))]))
colors = [color_by_class[c] for c in class_order_plot]

# Force two-line endo label even if an older CLASS_LABELS is in the kernel.
_class_labels_plot = {
    **CLASS_LABELS,
    'endo_bg': 'Non-module\nendogenous\nenzymes',
}
fig_mass, _ = plot_class_decomposition_figure(
    prot_mass_decomp,
    colors=colors,
    class_order=class_order_plot,
    class_labels=_class_labels_plot,
    xlabel='% fraction in proteome\n(g/g protein)',
    figsize=(3.5, 3),
    savepath='../figures/class_decomposition_prot_mass.png',
)
plt.show()

# AA reallocation composition by normalized L2 (||r_c|| / Σ||r_k||), r = Δf/f_WT.
class_order_aa_l2 = class_order_by_contribution(
    aa_l2_decomp,
    stat=CLASS_PLOT_SORT_STAT,
)
colors_aa_l2 = [color_by_class[c] for c in class_order_aa_l2]
fig_aa_l2, _ = plot_class_decomposition_figure(
    aa_l2_decomp,
    colors=colors_aa_l2,
    class_order=class_order_aa_l2,
    class_labels=_class_labels_plot,
    xlabel='Share of AA reallocation\n($\\|\\Delta f / f_\\mathrm{WT}\\|_2$ composition, %)',
    figsize=(3.5, 3),
    savepath='../figures/class_decomposition_aa_l2.png',
)
plt.show()

fig_endo_bg, _ = plot_subsystem_decomposition_figure(
    endo_bg_atp_sub_decomp_collapsed,
    title='Which subsystem drives ATP cost in endogenous background?',
    savepath='../figures/endo_bg_atp_subsystem_decomposition.png',
)
plt.show()

print(
    'Saved figures: ../figures/class_decomposition_prot_mass.png, '
    '../figures/class_decomposition_aa_l2.png, '
    '../figures/endo_bg_atp_subsystem_decomposition.png'
)
print('AA normalized-L2 (Δf/f_WT) class mean_pct:')
print(aa_l2_decomp['summary']['mean_pct'].round(2))
endo_bg_atp_sub_decomp_collapsed['summary']


# %%
module_metadata.proteome_fraction_cellmass.max()

# %%
x = module_metadata['global_prot_frac'] #- df_rxns.loc['prot_pool_exchange', 'Biomass']
y = module_metadata['delta_mean_aa_cost']
c = module_metadata['atp_cost']

mask = np.isfinite(x) & np.isfinite(y) & np.isfinite(c)
x, y, c = x[mask], y[mask], c[mask]

result = stats.pearsonr(x, y)
result_spearman = stats.spearmanr(x, y)
r, p = result.statistic, result.pvalue
ci = result.confidence_interval(confidence_level=0.95)

fig, ax = plt.subplots(figsize=(4, 3.5))
sc = ax.scatter(x, y, s=40, edgecolors='black', c=c, alpha=0.9, cmap='Reds', zorder=3)

slope, intercept = np.polyfit(x, y, 1)
x_line = np.linspace(x.min(), x.max(), 300)
y_line = slope * x_line + intercept
n = len(x)
x_mean = x.mean()
se = np.sqrt(
    np.sum((y - (slope * x + intercept)) ** 2) / (n - 2)
    * (1 / n + (x_line - x_mean) ** 2 / np.sum((x - x_mean) ** 2))
)
ax.plot(x_line, y_line, color='black', linewidth=1.8, zorder=2)
ax.fill_between(x_line, y_line - 2.576 * se, y_line + 2.576 * se, color=npj_hex[0], alpha=0.15, zorder=1)

ax.set_xlabel('Proteome mass in cell (g/gDCW)')
ax.set_ylabel('Cost shift per residue\n(mmol ATP/mmol residue)')
fig.colorbar(sc, ax=ax, label='Total ATP cost of metabolic\nproteome (mmol ATP/gDCW)')
ax.annotate(f'$r$ = {r:.2f}', (0.65, 0.9), xycoords='axes fraction')
sns.despine(ax=ax)
plt.tight_layout()
plt.savefig('../figures/aa_cost_shift_vs_proteome_fraction_change.png', dpi=300, bbox_inches='tight')
plt.show()

# %%

# %%
costs = pd.DataFrame.from_dict(AA_COSTS, orient='index', columns=['cost'])[['cost']]
aa_frac.T @ costs

# %%
module_metadata['delta_atp_cost'] = (
    module_metadata['atp_cost'] - atp_demand_modules.loc[prod_id2name.get('Biomass', 'Biomass'), 'Total ATP cost']
)


def cost_shift_series_from_alloc(alloc_path, module_ids, design_index=index_to_analyze):
    """Return (delta_atp_cost, delta_mean_aa_cost) Series indexed by product id."""
    atp_raw = pd.read_hdf(alloc_path, key=f"sol_{design_index}/atp_demand")
    aa_raw = pd.read_hdf(alloc_path, key=f"sol_{design_index}/aa_frac")
    if "Total ATP cost" in atp_raw.index:
        atp_total = atp_raw.loc["Total ATP cost"]
    elif "Total ATP cost" in atp_raw.columns:
        atp_total = atp_raw["Total ATP cost"]
    else:
        raise KeyError(f"'Total ATP cost' not found in {alloc_path}")
    if "Biomass" not in atp_total.index:
        raise KeyError(f"'Biomass' missing from ATP demand in {alloc_path}")
    present = [m for m in module_ids if m in atp_total.index and m in aa_raw.columns]
    delta_atp = atp_total[present] - atp_total["Biomass"]
    delta_atp.name = "delta_atp_cost"

    costs = pd.DataFrame.from_dict(AA_COSTS, orient="index", columns=["cost"])[["cost"]]
    mean_cost = (aa_raw.T @ costs)["cost"]
    if "Biomass" not in mean_cost.index:
        raise KeyError(f"'Biomass' missing from aa_frac in {alloc_path}")
    delta_aa = mean_cost[present] - mean_cost["Biomass"]
    delta_aa.name = "delta_mean_aa_cost"
    return delta_atp, delta_aa


def prot_pool_series_from_pfba(rxn_path, module_ids, design_index=index_to_analyze):
    """Return (module prot_pool_exchange Series, WT pool mass) from pfba H5."""
    rxn = pd.read_hdf(rxn_path, key=f"design_{design_index}")
    if "prot_pool_exchange" not in rxn.index:
        raise KeyError(f"'prot_pool_exchange' missing in {rxn_path}")
    if "Biomass" not in rxn.columns:
        raise KeyError(f"'Biomass' column missing in {rxn_path}")
    present = [m for m in module_ids if m in rxn.columns]
    s = rxn.loc["prot_pool_exchange", present].astype(float)
    s.name = "prot_pool_mass"
    wt_pool = float(rxn.loc["prot_pool_exchange", "Biomass"])
    return s, wt_pool


# CDF at p_total=0.32. Top: proteome ATP cost shift. Bottom: total protein mass
# fraction with WT vertical marker. Optional multi-k overlay.
cdf_series_by_k = {}
cdf_wt_pool_by_k = {}
for k_val in KCAT_TAGS:
    paths = sweep_paths("0.32", k_val)
    if k_val == str(kcat):
        cdf_series_by_k[k_val] = {
            "delta_atp_cost": module_metadata["delta_atp_cost"].rename(
                index=prod_id2name
            ),
            "prot_pool_mass": module_metadata["global_prot_frac"].rename(
                index=prod_id2name
            ),
        }
        cdf_wt_pool_by_k[k_val] = float(
            df_rxns.loc["prot_pool_exchange", "Biomass"]
        )
    else:
        if not os.path.exists(paths["alloc"]):
            raise FileNotFoundError(f"Missing alloc file for CDF overlay: {paths['alloc']}")
        if not os.path.exists(paths["rxn"]):
            raise FileNotFoundError(f"Missing pfba file for CDF overlay: {paths['rxn']}")
        d_atp, _ = cost_shift_series_from_alloc(paths["alloc"], list(fdf.index))
        pool_s, wt_pool = prot_pool_series_from_pfba(paths["rxn"], list(fdf.index))
        cdf_series_by_k[k_val] = {
            "delta_atp_cost": d_atp.rename(index=prod_id2name),
            "prot_pool_mass": pool_s.rename(index=prod_id2name),
        }
        cdf_wt_pool_by_k[k_val] = wt_pool

fig, axes = plt.subplots(1, 2, figsize=(4.75, 3), sharey=True)
cdf_specs = [
    ("delta_atp_cost", "Proteome cost shift\n(mmol ATP/gDCW)", px_palette[3], "zero"),
    ("prot_pool_mass", "Total protein mass\n(g/gDCW)", px_palette[4], "wt"),
]
k_draw_order = [k for k in KCAT_TAGS if k != str(kcat)] + [str(kcat)]
k_style = {
    k: (
        {"linewidth": 2.0, "alpha": 1.0, "label_suffix": " (baseline)"}
        if k == str(kcat)
        else {"linewidth": 1.2, "alpha": 0.35, "label_suffix": ""}
    )
    for k in KCAT_TAGS
}

for ax, (col, xlabel, color, vline_mode) in zip(axes, cdf_specs):
    for k_val in k_draw_order:
        data = cdf_series_by_k[k_val][col].dropna().sort_values()
        if len(data) == 0:
            raise ValueError(f"Empty {col} series for k={k_val} at p=0.32")
        y_pct = 100 * np.arange(1, len(data) + 1) / len(data)
        sty = k_style[k_val]
        ax.step(
            data, y_pct, where="post", color=color,
            linewidth=sty["linewidth"], alpha=sty["alpha"],
            #label=f"k={k_val}{sty['label_suffix']}",
        )
    if vline_mode == "zero":
        ax.axvline(0, color="black", lw=0.8, ls="--", alpha=0.6)
    elif vline_mode == "wt":
        wt_pool = cdf_wt_pool_by_k[str(kcat)]
        ax.axvline(
            wt_pool, color="black", lw=0.8, ls="--", alpha=0.8,
            label=f"WT ({wt_pool:.3f})",
        )
        ax.legend(frameon=False, fontsize=8, loc="lower right")
    ax.set_xlabel(xlabel)
    ax.set_ylim(0, 100)
    ax.set_yticks(np.arange(0, 101, 25))
    # sharey hides tick labels on the right panel; keep them on both.
    ax.tick_params(axis="y", labelleft=True)
    if ax is axes[0]:
        ax.set_ylabel("Percent of\nmodules (%)")
    sns.despine(ax=ax)

plt.tight_layout()
_cdf_fig = (
    "../figures/delta_atp_and_prot_mass_cdf_p0.32_k_overlay.png"
    if compare_kcat_sweep
    else f"../figures/delta_atp_and_prot_mass_cdf_p0.32_k{kcat}.png"
)
plt.savefig(_cdf_fig, dpi=300)
plt.show()

# %%
# Module protein mass (pathway enzymes, g/gDW) vs total cell protein mass
# (prot_pool_exchange, g/gDW). Both from design-4 p=0.32 k=1 solutions.
_x_mod_mass = module_metadata['proteome_fraction_cellmass']
_y_tot_mass = module_metadata['global_prot_frac']
_ok_mass = _x_mod_mass.notna() & _y_tot_mass.notna()
_x_mod_mass = _x_mod_mass[_ok_mass].astype(float)
_y_tot_mass = _y_tot_mass[_ok_mass].astype(float)

print("spearmann rank r:", spearmanr(_x_mod_mass, _y_tot_mass))

if len(_x_mod_mass) < 2:
    raise ValueError(
        f"Need >=2 paired points for module vs total protein mass; got {len(_x_mod_mass)}."
    )
_r_mass, _ = pearsonr(_x_mod_mass, _y_tot_mass)
_r2_mass = float(_r_mass) ** 2

fig, ax = plt.subplots(figsize=(3.8, 3.8))
ax.scatter(
    _x_mod_mass, _y_tot_mass, s=30, edgecolors='black',
    c=npj_hex[4], alpha=0.7, zorder=3,
)
_slope_m, _intercept_m = np.polyfit(_x_mod_mass, _y_tot_mass, 1)
_x_line_m = np.linspace(_x_mod_mass.min(), _x_mod_mass.max(), 200)
ax.plot(
    _x_line_m, _slope_m * _x_line_m + _intercept_m,
    color='black', linewidth=1.5, zorder=2,
)
ax.set_xlabel('Module protein mass (g/gDCW)')
ax.set_ylabel('Total protein mass (g/gDCW)')
ax.text(
    0.70, 0.15, f'$R^2$ = {_r2_mass:.2f}',
    transform=ax.transAxes, ha='left', va='top',
)
sns.despine(ax=ax)
plt.tight_layout()
_mass_corr_fig = f'../figures/module_vs_total_protein_mass_p{p_total}_k{kcat}.png'
plt.savefig(_mass_corr_fig, dpi=300, bbox_inches='tight')
plt.show()
print(
    f'Saved {_mass_corr_fig}; n={len(_x_mod_mass)}; '
    f'r={_r_mass:.3f}; R^2={_r2_mass:.3f}'
)

# %%
# Same module vs total protein mass scatter; color by endogenous vs heterologous
# product (product_id present in iML1515 metabolites).
_mass_eh = module_metadata.loc[_ok_mass, ['proteome_fraction_cellmass', 'global_prot_frac', 'product_id']].copy()
_mass_eh['origin'] = _mass_eh['product_id'].map(
    lambda pid: 'Endogenous' if _product_in_parent(str(pid), parent_model_met_set) else 'Heterologous'
)
_origin_colors = {'Endogenous': px_palette[5], 'Heterologous': px_palette[1]}

fig, ax = plt.subplots(figsize=(3.8, 3.8))
for _origin, _sub in _mass_eh.groupby('origin', sort=False):
    ax.scatter(
        _sub['proteome_fraction_cellmass'].astype(float),
        _sub['global_prot_frac'].astype(float),
        s=30, edgecolors='black', c=_origin_colors[_origin],
        alpha=0.7, zorder=3, label=_origin,
    )
_x_all = _mass_eh['proteome_fraction_cellmass'].astype(float)
_y_all = _mass_eh['global_prot_frac'].astype(float)
_slope_eh, _intercept_eh = np.polyfit(_x_all, _y_all, 1)
_x_line_eh = np.linspace(_x_all.min(), _x_all.max(), 200)
ax.plot(
    _x_line_eh, _slope_eh * _x_line_eh + _intercept_eh,
    color='black', linewidth=1.5, zorder=2,
)
_r_eh, _ = pearsonr(_x_all, _y_all)
ax.set_xlabel('Module protein mass (g/gDCW)')
ax.set_ylabel('Total protein mass (g/gDCW)')
ax.text(
    0.70, 0.15, f'$R^2$ = {float(_r_eh) ** 2:.2f}',
    transform=ax.transAxes, ha='left', va='top',
)
ax.legend(frameon=True, loc='upper left')
sns.despine(ax=ax)
plt.tight_layout()
_mass_corr_eh_fig = (
    f'../figures/module_vs_total_protein_mass_by_origin_p{p_total}_k{kcat}.png'
)
plt.savefig(_mass_corr_eh_fig, dpi=300, bbox_inches='tight')
plt.show()
print(
    f"Saved {_mass_corr_eh_fig}; "
    f"n_endo={int((_mass_eh['origin']=='Endogenous').sum())}, "
    f"n_hetero={int((_mass_eh['origin']=='Heterologous').sum())}"
)

# %%
# AA fraction distance (Euclidean vs WT) on y; total proteome mass / module
# proteome fraction on x. Points colored by AA-heatmap cluster (px_palette).
_aa_dist = module_metadata['Euclidean'].astype(float)
_tot_mass = module_metadata['global_prot_frac'].astype(float)
_mod_frac = module_metadata['proteome_fraction'].astype(float)
_cluster = module_metadata['cluster_label']
_cluster_ids = sorted(_cluster.dropna().unique())
_cluster_lut = {
    cid: px_palette[i % len(px_palette)] for i, cid in enumerate(_cluster_ids)
}

_aa_vs_specs = [
    (
        _tot_mass,
        'Total protein mass (g/gDCW)',
        f'../figures/aa_euclidean_vs_total_protein_mass_p{p_total}_k{kcat}.png',
    ),
    (
        _mod_frac,
        'Module proteome fraction',
        f'../figures/aa_euclidean_vs_module_proteome_fraction_p{p_total}_k{kcat}.png',
    ),
]

for _x_series, _xlabel, _figpath in _aa_vs_specs:
    _ok = _aa_dist.notna() & _x_series.notna() & _cluster.notna()
    _x = _x_series[_ok]
    _y = _aa_dist[_ok]
    _c = _cluster[_ok]
    if len(_x) < 2:
        raise ValueError(
            f"Need >=2 paired points for {_xlabel} vs AA distance; got {len(_x)}."
        )
    _r, _ = pearsonr(_x, _y)
    _r2 = float(_r) ** 2
    fig, ax = plt.subplots(figsize=(3.8, 3.8))
    for _cid in _cluster_ids:
        _mask = _c == _cid
        if not _mask.any():
            continue
        ax.scatter(
            _x[_mask], _y[_mask], s=30, edgecolors='black',
            c=_cluster_lut[_cid], alpha=0.75, zorder=3,
            label=f'C{_cid}',
        )
    _slope, _intercept = np.polyfit(_x, _y, 1)
    _x_line = np.linspace(_x.min(), _x.max(), 200)
    ax.plot(_x_line, _slope * _x_line + _intercept, color='black', linewidth=1.5, zorder=2)
    ax.set_xlabel(_xlabel)
    ax.set_ylabel('Euclidean AA distance from WT')
    ax.text(
        0.05, 0.95, f'$R^2$ = {_r2:.2f}',
        transform=ax.transAxes, ha='left', va='top',
    )
    ax.legend(frameon=False, fontsize=8, loc='lower right', title='Cluster')
    sns.despine(ax=ax)
    plt.tight_layout()
    plt.savefig(_figpath, dpi=300, bbox_inches='tight')
    plt.show()
    print(f'Saved {_figpath}; n={len(_x)}; r={_r:.3f}; R^2={_r2:.3f}')

# %%
# Driver amino acids of cell AA reallocation (relative to WT fraction).
# Per module: rel_j = |ΔAA_j| / f_WT_j ; share_j = rel_j / Σ_k rel_k.
# Across modules: mean share + frequency in top-5 by rel.
_aa_cols_drv = [aa for aa in AA_ORDER if aa in aa_realloc.columns]
_delta_aa = aa_realloc[_aa_cols_drv].astype(float)
_wt_frac_drv = aa_frac.loc[_aa_cols_drv, WT_COL].astype(float)
if (_wt_frac_drv <= 0).any():
    raise ValueError(
        f"Non-positive WT AA fractions for driver analysis: "
        f"{_wt_frac_drv[_wt_frac_drv <= 0].index.tolist()}"
    )
_rel_delta = _delta_aa.abs().div(_wt_frac_drv, axis=1)
_row_sum_rel = _rel_delta.sum(axis=1).replace(0.0, np.nan)
_aa_share = _rel_delta.div(_row_sum_rel, axis=0)
_aa_driver_summary = pd.DataFrame({
    'mean_share_pct': 100.0 * _aa_share.mean(axis=0),
    'median_share_pct': 100.0 * _aa_share.median(axis=0),
    'mean_rel_pct': 100.0 * _rel_delta.mean(axis=0),
    'median_rel_pct': 100.0 * _rel_delta.median(axis=0),
    'mean_abs_delta': _delta_aa.abs().mean(axis=0),
    'wt_frac': _wt_frac_drv,
})
_topk_aa = 5
_top_counts = pd.Series(0, index=_aa_cols_drv, dtype=float)
for _mod_id, _row in _rel_delta.iterrows():
    if not np.isfinite(_row.sum()) or _row.sum() <= 0:
        continue
    for _aa in _row.nlargest(_topk_aa).index:
        _top_counts[_aa] += 1
_aa_driver_summary['top5_freq_pct'] = 100.0 * _top_counts / len(_rel_delta)
_aa_driver_summary = _aa_driver_summary.sort_values('mean_share_pct', ascending=False)
_aa_driver_summary.to_csv(
    f'../data/aa_reallocation_driver_summary_relative_p{p_total}_k{kcat}.csv'
)
_aa_share.to_csv(
    f'../data/aa_reallocation_driver_shares_relative_p{p_total}_k{kcat}.csv'
)
print('Top driver AAs by mean relative |ΔAA|/f_WT share (%):')
print(_aa_driver_summary.head(10).round(2))

# Horizontal bars (AA on y); highest relative share at top.
_aa_plot_order = _aa_driver_summary.index.tolist()[::-1]
fig, ax = plt.subplots(figsize=(3.75, 3.75))
ax.barh(
    np.arange(len(_aa_plot_order)),
    _aa_driver_summary.loc[_aa_plot_order, 'mean_share_pct'],
    color=npj_hex[1], edgecolor='black', linewidth=0.6, alpha=0.85,
)
ax.set_yticks(np.arange(len(_aa_plot_order)))
ax.set_yticklabels(_aa_plot_order)
ax.set_xlabel('Mean share of |ΔAA|/f$_\\mathrm{WT}$ (%)')
ax.set_ylabel('Amino acid')
ax.set_xlim(0, None)
sns.despine(ax=ax)
plt.tight_layout()
_aa_drv_fig = f'../figures/aa_reallocation_drivers_relative_p{p_total}_k{kcat}.png'
plt.savefig(_aa_drv_fig, dpi=300, bbox_inches='tight')
plt.show()
print(f'Saved {_aa_drv_fig}')

# %%
# Mean AA fraction *change* vs WT ± stdev (same metric as heatmap: aa_frac_change).
# Values plotted as percentage change (×100).
_aa_cols_re = [aa for aa in AA_ORDER if aa in aa_frac_change.index]
_change_re = aa_frac_change.loc[_aa_cols_re].T.astype(float)
_change_re = _change_re.reindex(module_metadata.index).dropna(how='all')
_change_pct = 100.0 * _change_re
_mean_all = _change_pct.mean(axis=0)
_std_all = _change_pct.std(axis=0, ddof=1)
_aa_realloc_all_summary = pd.DataFrame({
    'mean_pct_change': _mean_all,
    'stdev_pct_change': _std_all,
    'n_modules': len(_change_pct),
})
_aa_realloc_all_summary.to_csv(
    f'../data/aa_reallocation_mean_stdev_all_p{p_total}_k{kcat}.csv'
)

fig, ax = plt.subplots(figsize=(3.75, 3.75))
ax.bar(
    np.arange(len(_aa_cols_re)),
    _mean_all.loc[_aa_cols_re].values,
    yerr=_std_all.loc[_aa_cols_re].values,
    color=npj_hex[1], edgecolor='black', linewidth=0.6, alpha=0.85,
    capsize=2, error_kw={'linewidth': 0.8},
)
ax.axhline(0, color='black', lw=0.8, ls='--', alpha=0.6)
ax.set_xticks(np.arange(len(_aa_cols_re)))
ax.set_xticklabels(_aa_cols_re)
ax.set_xlabel('Amino acid')
ax.set_ylabel('Mean AA fraction change (%)')
sns.despine(ax=ax)
plt.tight_layout()
_aa_all_fig = f'../figures/aa_reallocation_mean_stdev_all_p{p_total}_k{kcat}.png'
plt.savefig(_aa_all_fig, dpi=300, bbox_inches='tight')
plt.show()
print(f'Saved {_aa_all_fig}; n={len(_change_pct)}')

# %%
# Mean AA fraction change (%) ± stdev within each heatmap cluster (one plot).
_cluster_re = module_metadata['cluster_label'].reindex(_change_pct.index)
_ok_re = _cluster_re.notna()
_change_pct_c = _change_pct.loc[_ok_re]
_cluster_re = _cluster_re.loc[_ok_re].astype(int)
_cluster_ids_re = sorted(_cluster_re.unique())
_cluster_lut_re = {
    cid: px_palette[i % len(px_palette)] for i, cid in enumerate(_cluster_ids_re)
}
_cluster_mean = _change_pct_c.groupby(_cluster_re).mean()
_cluster_std = _change_pct_c.groupby(_cluster_re).std(ddof=1)
_cluster_n = _change_pct_c.groupby(_cluster_re).size()
_aa_realloc_by_cluster = []
for _cid in _cluster_ids_re:
    for _aa in _aa_cols_re:
        _aa_realloc_by_cluster.append({
            'cluster': _cid,
            'amino_acid': _aa,
            'mean_pct_change': float(_cluster_mean.loc[_cid, _aa]),
            'stdev_pct_change': float(_cluster_std.loc[_cid, _aa]),
            'n_modules': int(_cluster_n.loc[_cid]),
        })
_aa_realloc_by_cluster = pd.DataFrame(_aa_realloc_by_cluster)
_aa_realloc_by_cluster.to_csv(
    f'../data/aa_reallocation_mean_stdev_by_cluster_p{p_total}_k{kcat}.csv',
    index=False,
)

_n_aa = len(_aa_cols_re)
_n_cl = len(_cluster_ids_re)
_x = np.arange(_n_aa, dtype=float)
_width = 0.8 / _n_cl
fig, ax = plt.subplots(figsize=(7.5, 3.75))
for _i, _cid in enumerate(_cluster_ids_re):
    _offset = (_i - (_n_cl - 1) / 2) * _width
    ax.bar(
        _x + _offset,
        _cluster_mean.loc[_cid, _aa_cols_re].values,
        _width,
        yerr=_cluster_std.loc[_cid, _aa_cols_re].values,
        color=_cluster_lut_re[_cid], edgecolor='black', linewidth=0.4,
        alpha=0.85, capsize=1.5, error_kw={'linewidth': 0.6},
        label=f'C{_cid} (n={int(_cluster_n.loc[_cid])})',
    )
ax.axhline(0, color='black', lw=0.8, ls='--', alpha=0.6)
ax.set_xticks(_x)
ax.set_xticklabels(_aa_cols_re)
ax.set_xlabel('Amino acid')
ax.set_ylabel('Mean AA fraction change (%)')
ax.legend(frameon=False, fontsize=7, ncol=2, loc='best')
sns.despine(ax=ax)
plt.tight_layout()
_aa_cl_fig = f'../figures/aa_reallocation_mean_stdev_by_cluster_p{p_total}_k{kcat}.png'
plt.savefig(_aa_cl_fig, dpi=300, bbox_inches='tight')
plt.show()
print(f'Saved {_aa_cl_fig}')

# %%
# Module AA distance (module protein mix vs WT cell proteome) vs total cell
# AA distance (cell proteome vs WT). Same Euclidean metric as module_metadata.
_wt_aa = aa_frac[WT_COL].astype(float).fillna(0.0)
_mod_dist = {}
for _mid in module_metadata.index:
    if _mid not in module_aa_frac.columns:
        continue
    _v = module_aa_frac[_mid].astype(float).fillna(0.0)
    _mod_dist[_mid] = float(euclidean(_v.values, _wt_aa.reindex(_v.index).fillna(0.0).values))
_mod_dist = pd.Series(_mod_dist, name='module_euclidean')
_tot_dist = module_metadata['Euclidean'].astype(float).rename('total_euclidean')
_cluster_d2 = module_metadata['cluster_label']
_cluster_ids_d2 = sorted(_cluster_d2.dropna().unique())
_cluster_lut_d2 = {
    cid: px_palette[i % len(px_palette)] for i, cid in enumerate(_cluster_ids_d2)
}
_df_dist2 = pd.concat([_mod_dist, _tot_dist, _cluster_d2], axis=1, join='inner').dropna()
if len(_df_dist2) < 2:
    raise ValueError(
        f"Need >=2 modules for module vs total AA distance; got {len(_df_dist2)}."
    )
_r_d2, _ = pearsonr(_df_dist2['module_euclidean'], _df_dist2['total_euclidean'])
_r2_d2 = float(_r_d2) ** 2

fig, ax = plt.subplots(figsize=(3.8, 3.8))
for _cid in _cluster_ids_d2:
    _mask = _df_dist2['cluster_label'] == _cid
    if not _mask.any():
        continue
    ax.scatter(
        _df_dist2.loc[_mask, 'module_euclidean'],
        _df_dist2.loc[_mask, 'total_euclidean'],
        s=30, edgecolors='black', c=_cluster_lut_d2[_cid], alpha=0.75, zorder=3,
        label=f'C{_cid}',
    )
_slope_d2, _intercept_d2 = np.polyfit(
    _df_dist2['module_euclidean'], _df_dist2['total_euclidean'], 1
)
_x_line_d2 = np.linspace(
    _df_dist2['module_euclidean'].min(), _df_dist2['module_euclidean'].max(), 200
)
ax.plot(
    _x_line_d2, _slope_d2 * _x_line_d2 + _intercept_d2,
    color='black', linewidth=1.5, zorder=2,
)
ax.set_xlabel('Module AA Euclidean distance from WT')
ax.set_ylabel('Total cell AA Euclidean\ndistance from WT')
ax.text(
    0.05, 0.95, f'$R^2$ = {_r2_d2:.2f}',
    transform=ax.transAxes, ha='left', va='top',
)
ax.legend(frameon=False, fontsize=8, loc='lower right', title='Cluster')
sns.despine(ax=ax)
plt.tight_layout()
_dist2_fig = f'../figures/module_vs_total_aa_euclidean_p{p_total}_k{kcat}.png'
plt.savefig(_dist2_fig, dpi=300, bbox_inches='tight')
plt.show()
print(
    f'Saved {_dist2_fig}; n={len(_df_dist2)}; r={_r_d2:.3f}; R^2={_r2_d2:.3f}'
)

# %%
pearsonr(module_metadata['proteome_fraction_cellmass']-df_rxns.loc['prot_pool_exchange', 'Biomass'], module_metadata['delta_mean_aa_cost'])

# %%
# Level 2a: Per-enzyme contribution to ΔAA
# ΔAA_mod = Σ_i Δw_i · aa_i,  where Δw_i = w_i^mod - w_i^WT and w_i = proteome mass fraction
TOP_K = [5, 10, 20]
OUT_DIR = '../data/per_enzyme_aa_attribution'


def count_aa_all(seq):
    counts = Counter(str(seq).replace('X', ''))
    return {aa: counts.get(aa, 0) for aa in AA_ORDER}


def build_enzyme_aa_matrix(protein_ids):
    """Per-enzyme AA mass fractions (count-based, row-normalized)."""
    cost_file = '../data/ecoli_cost_sequence_merged.xlsx'
    reaction_file = '../data/reaction_table_combined_kcat.csv'
    df_cost = pd.read_excel(cost_file, engine='openpyxl')
    df_rxn = pd.read_csv(reaction_file)
    ext = pd.DataFrame({
        'UniProt ID': df_rxn['uniprot_id'].astype(str).str.replace('prot_', '', regex=False),
        'Sequence': df_rxn['Sequence'].astype(str).str.replace('X', '', regex=False),
    })
    full = pd.concat([df_cost, ext], ignore_index=True).drop_duplicates('UniProt ID', keep='first')
    full['uid'] = 'prot_' + full['UniProt ID'].astype(str)
    aa_counts = (
        full['Sequence'].astype(str).str.replace('X', '', regex=False)
        .apply(count_aa_all).apply(pd.Series)
    )
    full = pd.concat([full, aa_counts], axis=1)
    df_aa = full[full['uid'].isin(protein_ids)].set_index('uid')[AA_ORDER]
    return df_aa.div(df_aa.sum(axis=1), axis=0)


def per_enzyme_aa_attribution(prot_mass, aa_frac, modules, top_k=TOP_K):
    """
    Decompose global AA shift into per-enzyme contributions.

    Returns
    -------
    summary : DataFrame (modules × metrics)
    delta_w : DataFrame (enzymes × modules)
    top_enzymes : DataFrame (modules × top_k) with enzyme ids ranked by |Δw_i|
    """
    enzyme_aa = build_enzyme_aa_matrix(prot_mass.index)
    shared = prot_mass.index.intersection(enzyme_aa.index)
    enzyme_aa = enzyme_aa.loc[shared]
    prot_mass_s = prot_mass.loc[shared, [WT_COL] + list(modules)]

    # Proteome mass fractions (w_i = c_i * MW_i / P)
    w = prot_mass_s.div(prot_mass_s.sum(axis=0), axis=1)
    delta_w = w[list(modules)].subtract(w[WT_COL], axis=0)

    # Exact reconstruction check: ΔAA = Σ_i Δw_i · aa_i
    delta_aa_direct = aa_frac[list(modules)].subtract(aa_frac[WT_COL], axis=0)
    delta_aa_decomp = enzyme_aa.T @ delta_w
    max_recon_err = (delta_aa_decomp - delta_aa_direct).abs().max().max()
    print(f'ΔAA decomposition max abs error vs aa_frac: {max_recon_err:.2e}')

    # Per-enzyme contribution magnitude: ||Δw_i · aa_i||_2 = |Δw_i| · ||aa_i||_2
    aa_norm = np.linalg.norm(enzyme_aa.values, axis=1)
    contrib_mag = np.abs(delta_w.values) * aa_norm[:, None]
    total_mag = contrib_mag.sum(axis=0)

    # Rank enzymes by |Δw_i| and compute cumulative fraction explained
    order = np.argsort(-np.abs(delta_w.values), axis=0)
    summary = {
        'delta_aa_l2': np.linalg.norm(delta_aa_direct.values, axis=0),
        'total_contrib_mag': total_mag,
    }
    for k in top_k:
        top_idx = order[:k, :]
        cols = np.arange(len(modules))[None, :]
        part = contrib_mag[top_idx, cols]
        summary[f'top{k}_fraction'] = np.divide(
            part.sum(axis=0), total_mag, out=np.zeros_like(total_mag), where=total_mag > 0
        )

    summary_df = pd.DataFrame(summary, index=list(modules))
    delta_w_df = pd.DataFrame(delta_w.values, index=shared, columns=list(modules))

    top_enzyme_rows = {}
    for j, mod in enumerate(modules):
        ranked = delta_w.iloc[:, j].abs().sort_values(ascending=False).index
        top_enzyme_rows[mod] = ranked[:max(top_k)].tolist()
    top_enzymes_df = pd.DataFrame.from_dict(top_enzyme_rows, orient='index')

    return summary_df, delta_w_df, top_enzymes_df


# Run for feasible modules (WT reference = aa_frac['Biomass'])
modules = [m for m in fdf.index if m in aa_frac.columns and m in prot_mass.columns]
aa_attr_summary, delta_w_all, top_enzymes = per_enzyme_aa_attribution(
    prot_mass, aa_frac, modules, top_k=TOP_K
)

# Attach module metadata for downstream plots
if 'module_metadata' in globals():
    aa_attr_summary = aa_attr_summary.join(
        module_metadata[['Euclidean', 'proteome_fraction', 'entropy']], how='left'
    )

# os.makedirs(OUT_DIR, exist_ok=True)
solution_tag = f'sol_{index_to_analyze}'
# aa_attr_summary.to_csv(f'{OUT_DIR}/aa_attribution_summary_{solution_tag}.csv')
# delta_w_all.to_parquet(f'{OUT_DIR}/delta_w_{solution_tag}.parquet')
# top_enzymes.to_csv(f'{OUT_DIR}/top_enzymes_by_abs_delta_w_{solution_tag}.csv')

print('Modules analyzed:', len(modules))
print(aa_attr_summary[['top5_fraction', 'top10_fraction', 'top20_fraction']].describe().round(3))
aa_attr_summary.head()

# %%
# Level 2a (ATP): Per-enzyme contribution to endogenous ΔATP
# ΔATP_mod = Σ_i Δc_i · S_i,  where S_i = sequence ATP cost (mmol ATP / mmol protein)
OUT_DIR_ATP = '../data/per_enzyme_atp_attribution'


def per_enzyme_atp_attribution(df_prots, native_prot_df, modules, wt_col=WT_COL, top_k=TOP_K):
    """
    Decompose endogenous ATP cost shift into per-protein contributions.

    Returns
    -------
    summary : DataFrame (modules × metrics)
    delta_atp : DataFrame (proteins × modules), mmol ATP/gDCW
    top_proteins : DataFrame (modules × top_k) ranked by |ΔATP_i|
    """
    meta = native_prot_df.copy()
    meta['id'] = meta['UniProt ID'].map(lambda x: f'prot_{x}')
    shared = df_prots.index.intersection(meta['id'])
    S = meta.set_index('id').loc[shared, 'Total ATP cost']

    c = df_prots.loc[shared, [wt_col] + list(modules)]
    delta_c = c[list(modules)].sub(c[wt_col], axis=0)
    delta_atp = delta_c.mul(S, axis=0)

    delta_atp_total = delta_atp.sum(axis=0)
    contrib_mag = delta_atp.abs().values
    total_mag = contrib_mag.sum(axis=0)

    order = np.argsort(-contrib_mag, axis=0)
    summary = {
        'delta_atp_total': delta_atp_total.values,
        'total_contrib_mag': total_mag,
    }
    for k in top_k:
        top_idx = order[:k, :]
        cols = np.arange(len(modules))[None, :]
        part = contrib_mag[top_idx, cols]
        summary[f'top{k}_fraction'] = np.divide(
            part.sum(axis=0), total_mag, out=np.zeros_like(total_mag), where=total_mag > 0,
        )

    summary_df = pd.DataFrame(summary, index=list(modules))
    delta_atp_df = delta_atp.copy()

    top_rows = {}
    for mod in modules:
        ranked = delta_atp[mod].abs().sort_values(ascending=False).index
        top_rows[mod] = ranked[:max(top_k)].tolist()
    top_proteins_df = pd.DataFrame.from_dict(top_rows, orient='index')

    return summary_df, delta_atp_df, top_proteins_df


modules_atp = [m for m in fdf.index if m in df_prots.columns and m != WT_COL]
atp_attr_summary, delta_atp_all, top_proteins_atp = per_enzyme_atp_attribution(
    df_prots, native_prot_details, modules_atp, top_k=TOP_K,
)

# Cross-module top-5 influencers (mean |ΔATP_i| and top-5 frequency)
atp_impact = delta_atp_all.abs().mean(axis=1).sort_values(ascending=False)
top5_freq_atp = pd.Series(Counter(top_proteins_atp.iloc[:, :5].values.ravel())).sort_values(ascending=False)

meta_atp = native_prot_details.assign(
    id=native_prot_details['UniProt ID'].map(lambda x: f'prot_{x}')
).set_index('id')

top5_global_atp = pd.DataFrame({
    'mean_abs_delta_atp': atp_impact.head(5),
    'top5_module_freq': top5_freq_atp.reindex(atp_impact.head(5).index).fillna(0).astype(int),
    'Name': meta_atp.loc[atp_impact.head(5).index, 'Name'],
    'Protein': meta_atp.loc[atp_impact.head(5).index, 'Protein'],
})

print('Modules analyzed:', len(modules_atp))
print('Top-5 fraction of |ΔATP| explained (per module):')
print(atp_attr_summary[['top5_fraction', 'top10_fraction', 'top20_fraction']].describe().round(3))
print('\nTop 5 endogenous ATP influencers across modules:')
top5_global_atp

# os.makedirs(OUT_DIR_ATP, exist_ok=True)
# atp_attr_summary.to_csv(f'{OUT_DIR_ATP}/atp_attribution_summary_{solution_tag}.csv')
# delta_atp_all.to_parquet(f'{OUT_DIR_ATP}/delta_atp_{solution_tag}.parquet')
# top5_global_atp.to_csv(f'{OUT_DIR_ATP}/top5_global_atp_drivers_{solution_tag}.csv')

# %%
# Cumulative ΔAA attribution vs JS distance
fig, ax = plt.subplots(figsize=(4, 4))
for k, color in zip(TOP_K, sns.color_palette('Set2', n_colors=len(TOP_K))):
    ax.scatter(
        aa_attr_summary['Euclidean'],
        aa_attr_summary[f'top{k}_fraction'],
        s=22,
        alpha=0.75,
        edgecolors='black',
        linewidths=0.4,
        c=[color],
        label=f'Top {k} enzymes',
    )
ax.set_xlabel('L2 distance (AA reallocation)')
ax.set_ylabel('Cumulative fraction of ||ΔAA|| explained')
ax.set_ylim(0, 1.02)
sns.despine(ax=ax)
ax.legend(frameon=False, loc='lower right')
plt.tight_layout()
# plt.savefig(f'../figures/aa_attribution_topk_vs_js_{solution_tag}.png', dpi=300, bbox_inches='tight')
plt.show()

# %%
# Level 2b: Identify the "usual suspects" — top-10 frequency across modules
TOP10_RANK = 10
N_MODULES = len(modules)
CHASSIS_FRAC = 0.80      # chassis-universal: top-10 in ≥80% of modules
MODULE_SPEC_MAX = 5      # module-specific: top-10 in ≤5 modules
MIN_RECURRENT = 5        # include in Δw matrix if top-10 in ≥5 modules

# Tally enzymes appearing in each module's top-10 (by |Δw_i|)
top10_flat = top_enzymes.iloc[:, :TOP10_RANK].values.ravel()
top10_freq = pd.Series(Counter(top10_flat), name='top10_count').sort_values(ascending=False)
top10_freq_pct = top10_freq / N_MODULES

chassis_universal = top10_freq[top10_freq >= CHASSIS_FRAC * N_MODULES]
module_specific = top10_freq[top10_freq <= MODULE_SPEC_MAX]

driver_class = pd.DataFrame({
    'top10_count': top10_freq,
    'top10_fraction': top10_freq_pct,
})
driver_class['class'] = 'intermediate'
driver_class.loc[chassis_universal.index, 'class'] = 'chassis_universal'
driver_class.loc[module_specific.index, 'class'] = 'module_specific'

recurrent_enzymes = top10_freq[top10_freq >= MIN_RECURRENT].index.tolist()
delta_w_recurrent = delta_w_all.loc[recurrent_enzymes].T  # modules × enzymes
delta_w_recurrent.index.name = 'module'

print(f'Unique enzymes in any top-10 list: {len(top10_freq)}')
print(f'Chassis-universal (≥{CHASSIS_FRAC:.0%} of modules): {len(chassis_universal)}')
print(f'Module-specific (≤{MODULE_SPEC_MAX} modules): {len(module_specific)}')
print(f'Recurrent enzymes for clustering (≥{MIN_RECURRENT} modules): {len(recurrent_enzymes)}')
print('\nTop 15 by top-10 frequency:')
driver_class.head(15)

# os.makedirs(OUT_DIR, exist_ok=True)
# driver_class.to_csv(f'{OUT_DIR}/top10_driver_frequency_{solution_tag}.csv')
# delta_w_recurrent.to_parquet(f'{OUT_DIR}/delta_w_recurrent_{solution_tag}.parquet')

# %%
# # Level 2b (cont.): Cluster modules × recurrent-enzyme Δw matrix
# fig_w = max(6, 0.22 * len(recurrent_enzymes))
# fig_h = max(6, 0.06 * N_MODULES)
# g_dw = sns.clustermap(
#     delta_w_recurrent,
#     cmap='RdBu_r',
#     center=0,
#     figsize=(fig_w, fig_h),
#     col_cluster=True,
#     row_cluster=True,
#     yticklabels=False,
#     xticklabels=True,
#     dendrogram_ratio=(0.1, 0.12),
#     cbar_kws={'label': 'Δw (proteome mass fraction)'},
# )
# g_dw.ax_heatmap.tick_params(axis='x', rotation=90, labelsize=7)
# g_dw.ax_heatmap.set_xlabel('Enzyme (recurrent top-10 drivers)')
# g_dw.ax_heatmap.set_ylabel('Module')
# sns.despine(ax=g_dw.ax_heatmap)
# plt.tight_layout()
# # plt.savefig(f'../figures/delta_w_recurrent_clustermap_{solution_tag}.png', dpi=300, bbox_inches='tight')
# plt.show()

# %%
# Level 2c: AA unusualness of dominant enzymes
# d_i = ||aa_i - AA^WT||_2; weighted unusualness = Σ_i |Δw_i| · d_i

enzyme_aa = build_enzyme_aa_matrix(prot_mass.index)
aa_wt = aa_frac[WT_COL]
d_i = pd.Series(
    np.linalg.norm(enzyme_aa.sub(aa_wt, axis=1), axis=1),
    index=enzyme_aa.index,
    name='aa_unusualness',
)

weighted_unusualness = delta_w_all.abs().T @ d_i.reindex(delta_w_all.index).fillna(0)
weighted_unusualness.name = 'weighted_unusualness'
aa_attr_summary['weighted_unusualness'] = weighted_unusualness.reindex(aa_attr_summary.index)

js = aa_attr_summary['Euclidean'].dropna()
wu = aa_attr_summary.loc[js.index, 'weighted_unusualness']
r_pearson, p_pearson = pearsonr(js, wu)
r_spearman, p_spearman = spearmanr(js, wu)
print(f'Pearson r (weighted unusualness vs JS): {r_pearson:.3f} (p={p_pearson:.2e})')
print(f'Spearman ρ: {r_spearman:.3f} (p={p_spearman:.2e})')

fig, ax = plt.subplots(figsize=(4, 4))
ax.scatter(
    js, wu,
    s=22, alpha=0.75, edgecolors='black', linewidths=0.4, c='#4DBBD5',
)
ax.set_xlabel('L2 distance (AA reallocation)')
ax.set_ylabel('Weighted AA unusualness\nΣ|Δw_i| · d_i')
sns.despine(ax=ax)
ax.text(
    0.05, 0.95,
    f'Pearson r = {r_pearson:.2f}\nSpearman ρ = {r_spearman:.2f}',
    transform=ax.transAxes, va='top', ha='left',
)

ax.set_xlim(-0.005, 0.08)
ax.set_ylim(-0.005, 0.12)

plt.tight_layout()
# plt.savefig(f'../figures/weighted_unusualness_vs_js_{solution_tag}.png', dpi=300, bbox_inches='tight')
plt.show()

aa_attr_summary[['Euclidean', 'weighted_unusualness', 'top10_fraction']].describe().round(4)

# %%
# Level 3: Flux topology metrics (3a–3c)
ACTIVE_EPS = 1e-6          # mmol/gDCW/h — treat |v| ≤ eps as inactive
FOLD_THRESHOLD = 2.0
OUT_DIR_FLUX = '../data/flux_topology'


def compute_flux_topology(df_rxns, df_prots, modules, wt_col=WT_FLUX_COL):
    """
    Per-module flux distance, protein distance, and qualitative reaction counts.

    Qualitative changes (union, counted once per reaction):
      - active ↔ inactive (|v| crosses ACTIVE_EPS)
      - direction reversal (sign flip above ACTIVE_EPS)
      - > FOLD_THRESHOLD fold change in |v|
    """
    flux = df_rxns.drop(index=RXN_EXCLUDE, errors='ignore')
    prot = df_prots
    mods = [m for m in modules if m in flux.columns and m in prot.columns and m != wt_col]

    v_wt = flux[wt_col].to_numpy(dtype=float)[:, None]
    v_mod = flux[mods].to_numpy(dtype=float)
    delta_v = v_mod - v_wt

    c_wt = prot[wt_col].to_numpy(dtype=float)[:, None]
    c_mod = prot[mods].to_numpy(dtype=float)
    delta_c = c_mod - c_wt

    wt_active = np.abs(v_wt) > ACTIVE_EPS
    mod_active = np.abs(v_mod) > ACTIVE_EPS
    switch_active = wt_active ^ mod_active
    reverse = ((v_wt > ACTIVE_EPS) & (v_mod < -ACTIVE_EPS)) | ((v_wt < -ACTIVE_EPS) & (v_mod > ACTIVE_EPS))
    ratio = np.maximum(np.abs(v_mod), ACTIVE_EPS) / np.maximum(np.abs(v_wt), ACTIVE_EPS)
    fold_change = wt_active & mod_active & (
        (ratio > FOLD_THRESHOLD) | (ratio < 1.0 / FOLD_THRESHOLD)
    )
    qual_changed = switch_active | reverse | fold_change

    return pd.DataFrame({
        'D_flux_l1': np.abs(delta_v).sum(axis=0),
        'D_flux_l2': np.linalg.norm(delta_v, axis=0),
        'D_protein_l1': np.abs(delta_c).sum(axis=0),
        'n_qual_changed': qual_changed.sum(axis=0),
        'n_switch_active': switch_active.sum(axis=0),
        'n_reverse': reverse.sum(axis=0),
        'n_fold_change': fold_change.sum(axis=0),
    }, index=mods)


modules_flux = [
    m for m in fdf.index
    if m in df_rxns.columns and m in df_prots.columns and m != WT_FLUX_COL
]
flux_topology = compute_flux_topology(df_rxns, df_prots, modules_flux)

if 'module_metadata' in globals() and 'JS' in module_metadata.columns:
    flux_topology = flux_topology.join(module_metadata[['JS']], how='inner')
    new_cols = flux_topology.drop(columns=['JS'], errors='ignore')
    module_metadata = module_metadata.drop(columns=new_cols.columns, errors='ignore').join(new_cols, how='left')

corr_rows = []
for metric in ['D_flux_l1', 'D_flux_l2', 'D_protein_l1', 'n_qual_changed']:
    rp, pp = pearsonr(flux_topology['JS'], flux_topology[metric])
    rs, ps = spearmanr(flux_topology['JS'], flux_topology[metric])
    corr_rows.append({
        'metric': metric,
        'pearson_r': rp, 'pearson_p': pp,
        'spearman_rho': rs, 'spearman_p': ps,
    })
flux_js_correlation = pd.DataFrame(corr_rows).set_index('metric')

print(f'Modules analyzed: {len(flux_topology)}')
print(f'Reactions in flux matrix (excl. {RXN_EXCLUDE}): {df_rxns.drop(index=RXN_EXCLUDE, errors="ignore").shape[0]}')
print('\nCorrelation with JS distance:')
print(flux_js_correlation.round(4))
print('\nD_protein vs D_flux for JS (3c):')
print(f'  D_protein Pearson r = {flux_js_correlation.loc["D_protein_l1", "pearson_r"]:.3f}')
print(f'  D_flux    Pearson r = {flux_js_correlation.loc["D_flux_l1", "pearson_r"]:.3f}')
flux_topology.describe().round(4)

# os.makedirs(OUT_DIR_FLUX, exist_ok=True)
# flux_topology.to_csv(f'{OUT_DIR_FLUX}/flux_topology_{solution_tag}.csv')
# flux_js_correlation.to_csv(f'{OUT_DIR_FLUX}/flux_js_correlation_{solution_tag}.csv')

# %%
# PCA of AA reallocation (kept for proteome-mass biplot below).
# Multi-method AA-driver consensus (SHAP/LDA/Lasso/etc.) removed; use the
# relative |ΔAA|/f_WT driver cell instead.
AA_COLS = [c for c in cluster_data.columns if c != 'cluster']
X_aa = cluster_data[AA_COLS].astype(float)
X_scaled = StandardScaler().fit_transform(X_aa)
pca = PCA(n_components=3)
pca_scores = pca.fit_transform(X_scaled)
print(
    f'AA-reallocation PCA: n={X_aa.shape[0]}, AAs={X_aa.shape[1]}; '
    f'PC1+PC2 var={pca.explained_variance_ratio_[:2].sum():.1%}'
)

# %%
# PCA module scores colored by global proteome mass
module_ids = X_aa.index
pc1, pc2 = pca_scores[:, 0], pca_scores[:, 1]

# 3) PCA biplot colored by global proteome mass (g/gDCW)
global_proteome_gdcw = prot_mass[module_ids].sum(axis=0)
loadings = pca.components_.T
arrow_scale = 2 * np.max(np.abs(pca_scores[:, :2])) / np.max(np.abs(loadings[:, :2]))

fig, ax = plt.subplots(figsize=(4, 4.5))
sc = ax.scatter(
    pc1, pc2, s=30, c=global_proteome_gdcw, cmap='RdBu_r', alpha=0.85,
    edgecolors='black', linewidths=0.4, zorder=3,
)
for j, aa in enumerate(AA_COLS):
    ax.arrow(
        0, 0, loadings[j, 0] * arrow_scale, loadings[j, 1] * arrow_scale,
        head_width=0.08, head_length=0.05, fc='0.3', ec='0.3', linewidth=0.6,
        zorder=2,
    )
    ax.text(
        loadings[j, 0] * arrow_scale * 1.08, loadings[j, 1] * arrow_scale * 1.08,
        aa, ha='center', va='center', zorder=4,
    )
ax.axhline(0, color='0.85', linewidth=0.8, zorder=1)
ax.axvline(0, color='0.85', linewidth=0.8, zorder=1)
ax.set_xlabel(f'PC1 ({pca.explained_variance_ratio_[0]:.1%})')
ax.set_ylabel(f'PC2 ({pca.explained_variance_ratio_[1]:.1%})')
# cbar = plt.colorbar(sc, ax=ax, fraction=0.046, pad=0.04)
cbar = plt.colorbar(sc, ax=ax, orientation='horizontal', location='bottom',
                    fraction=0.046, pad=0.16)
cbar.set_label('Proteome mass (g/gDCW)')
sns.despine(ax=ax)
plt.tight_layout()
plt.savefig(f'../figures/pca_biplot_global_proteome_{solution_tag}.png', dpi=300)
plt.show()

# %%
module_metadata.columns

# %%
plt.figure(figsize=(4.5, 4))
module_metadata_f = module_metadata[module_metadata['proteome_fraction']!=0]
# module_metadata is product-id indexed; design wGCP from sol_df uses same ids.
_x_cos = module_metadata_f['Cosine']
_y_wgcp = sol_df.loc[best_index].reindex(module_metadata_f.index).astype(float)
_ok = _x_cos.notna() & _y_wgcp.notna()
_x_cos, _y_wgcp = _x_cos[_ok], _y_wgcp[_ok]
_r_cos_wgcp, _ = pearsonr(_x_cos, _y_wgcp)
_r2_cos_wgcp = float(_r_cos_wgcp) ** 2
plt.scatter(
    _x_cos, _y_wgcp, s=25, edgecolors='black',
    c=module_metadata_f.loc[_ok, 'proteome_fraction'], alpha=0.5, cmap='Reds',
)
plt.grid(False)
plt.xlabel("Cosine distance")
plt.ylabel("wGCP objective")
plt.colorbar(label='Proteome fraction')
ax = plt.gca()
ax.text(
    0.7, 0.95, f"$R^2$ = {_r2_cos_wgcp:.2f}",
    transform=ax.transAxes, ha='left', va='top', fontsize=10,
)
sns.despine()
plt.show()


# %%
df_obj_dis = pd.concat([obj_df, distance_df.rename(prod_id2name, axis='columns').T], axis=1)
df_obj_dis_module = pd.concat([obj_df, distance_df_module.rename(prod_id2name, axis='columns').T], axis=1)
df_obj_dis

# %%
total_prot_frac = df_rxns.loc[['prot_pool_exchange'], :].T
total_prot_frac.rename(prod_id2name, axis='index', inplace=True)
total_prot_frac.head()


# %%
df_obj_mass = pd.concat([obj_df, module_prot_frac.rename(prod_id2name, axis='index'), total_prot_frac], axis=1)
df_obj_mass = df_obj_mass.loc[[i for i in df_obj_mass.index.to_list() if i!='Biomass']]
df_obj_mass.head()

# %%
df_obj_mass.prot_frac.max()

# %%
df_obj_mass.prot_pool_exchange.max()

# %%
plt.figure(figsize=(3.5, 3.5))
mask = (df_obj_atp['objective'] > 0) & pd.notna(df_obj_atp['atp_demand_mol']) & (df_obj_atp['atp_demand_prot'] > 0)
plt.scatter(df_obj_atp[mask]['atp_demand_mol'], df_obj_atp[mask]['objective'], s=25, edgecolors='black', c=npj_hex[1], alpha=0.5)
plt.grid(False)
plt.xlabel("ATP cost\n(mol/C mol product in pathway)")
plt.ylabel("wGCP objective")
ax = plt.gca()
ax.tick_params(axis='both', which='both', 
                   bottom=True, top=False, left=True, right=False,)
for spine in ax.spines.values():
        spine.set_color('black')
        spine.set_linewidth(1)
sns.despine()
# plt.savefig(os.path.join(r"D:\1. UTK PhD\1. Lab Works\Modcell\Models\stats\syl_sg\Figures","pathway_length_vs_yield_unzero.png"), dpi=300, bbox_inches='tight')
plt.show()

# %%
# Proteome cost shift from WT (delta_atp_cost) vs wGCP objective.
# module_metadata is product-id indexed; obj_df is product-name indexed.
_delta_atp_named = module_metadata['delta_atp_cost'].rename(index=prod_id2name)
_df_obj_dcost = pd.concat([obj_df, _delta_atp_named], axis=1, join='inner')
_mask_dcost = (
    (_df_obj_dcost['objective'] > 0)
    & pd.notna(_df_obj_dcost['delta_atp_cost'])
)
_x_dcost = _df_obj_dcost.loc[_mask_dcost, 'delta_atp_cost']
_y_obj = _df_obj_dcost.loc[_mask_dcost, 'objective']
if len(_x_dcost) < 2:
    raise ValueError(
        f"Need >=2 paired points for R^2; got {len(_x_dcost)}. "
        f"Check obj_df vs module_metadata index alignment."
    )
_r_dcost, _ = pearsonr(_x_dcost, _y_obj)
_r2_dcost = float(_r_dcost) ** 2

plt.figure(figsize=(3.75, 3.75))
plt.scatter(
    _x_dcost, _y_obj, s=25, edgecolors='black', c=npj_hex[1], alpha=0.5
)
plt.grid(False)
plt.xlabel("Proteome cost shift from WT\n(mmol ATP/gDCW)")
plt.ylabel("wGCP objective")
ax = plt.gca()
ax.tick_params(
    axis='both', which='both',
    bottom=True, top=False, left=True, right=False,
)
for spine in ax.spines.values():
    spine.set_color('black')
    spine.set_linewidth(1)
ax.text(
    0.75, 0.95, f"$R^2$ = {_r2_dcost:.2f}",
    transform=ax.transAxes, ha='left', va='top', fontsize=10,
)
sns.despine()
plt.show()

# %%
plt.figure(figsize=(3.5, 3.5))
mask1 = df_obj_dis['objective'] >= 0.5
mask2 = df_obj_mass['objective'] >= 0.5
_df_mass_wgcp = pd.concat(
    [
        df_obj_mass.loc[mask2, 'prot_pool_exchange'].astype(float),
        df_obj_dis.loc[mask1, 'objective'].astype(float),
    ],
    axis=1,
    join='inner',
).dropna()
_df_mass_wgcp.columns = ['prot_pool_exchange', 'objective']
_x_mass_wgcp = _df_mass_wgcp['prot_pool_exchange']
_y_mass_wgcp = _df_mass_wgcp['objective']
if len(_x_mass_wgcp) < 2:
    raise ValueError(
        f"Need >=2 paired points for wGCP vs total protein mass; got {len(_x_mass_wgcp)}."
    )
_r_mass_wgcp, _ = pearsonr(_x_mass_wgcp, _y_mass_wgcp)
_r2_mass_wgcp = float(_r_mass_wgcp) ** 2
plt.scatter(
    _x_mass_wgcp, _y_mass_wgcp,
    s=25, edgecolors='black', c=npj_hex[4], alpha=0.9, zorder=3,
)
_slope_mass_wgcp, _intercept_mass_wgcp = np.polyfit(_x_mass_wgcp, _y_mass_wgcp, 1)
_x_line_mass_wgcp = np.linspace(_x_mass_wgcp.min(), _x_mass_wgcp.max(), 200)
plt.plot(
    _x_line_mass_wgcp,
    _slope_mass_wgcp * _x_line_mass_wgcp + _intercept_mass_wgcp,
    color='black', linewidth=1.5, zorder=2,
)
plt.grid(False)
plt.ylabel("wGCP objective")
plt.xlabel("Total protein mass in cell (g/gDCW)")
ax = plt.gca()
ax.tick_params(
    axis='both', which='both',
    bottom=True, top=False, left=True, right=False,
)
for spine in ax.spines.values():
    spine.set_color('black')
    spine.set_linewidth(1)
ax.text(
    0.75, 0.5, f'$R^2$ = {_r2_mass_wgcp:.2f}',
    transform=ax.transAxes, ha='left', va='top',
)
sns.despine()
figure_name = f'../figures/wgcp_vs_total_protein_mass_p{p_total}_k{kcat}.png'
dpi = 300
plt.tight_layout()
plt.savefig(os.path.join(figure_name), dpi=dpi)
plt.show()

# %%
plt.figure(figsize=(3.5, 3.5))
mask1 = df_obj_dis['objective']>0
mask2 = df_obj_mass['objective']>0
plt.scatter(df_obj_dis[mask1]['Cosine'],df_obj_mass[mask2]['prot_frac'], s=25, edgecolors='black', c=npj_hex[4], alpha=0.9)
plt.grid(False)
plt.xlabel("Cosine distance of amino acid\nfraction from biomass WT")
plt.ylabel("Proteome fraction allocated\nto production module")
ax = plt.gca()
ax.tick_params(axis='both', which='both', 
                   bottom=True, top=False, left=True, right=False,)
for spine in ax.spines.values():
        spine.set_color('black')
        spine.set_linewidth(1)
sns.despine()
# plt.savefig(os.path.join(r"D:\1. UTK PhD\1. Lab Works\Modcell\Models\stats\syl_sg\Figures","pathway_length_vs_yield_unzero.png"), dpi=300, bbox_inches='tight')
plt.show()

# %%
# # prod_id2name['etoh'] = 'Ethanol'
# df_obj_atp.index = df_obj_atp.index.to_series().map(prod_id2name)
# df_mass_frac.index = df_mass_frac.index.to_series().map(prod_id2name)
# df_obj_atp

# %%
plt.figure(figsize=(3.5, 3.5))
df_atp_mass = pd.concat([df_obj_atp, module_prot_frac.rename(index=prod_id2name)], axis=1)
df_atp_mass.fillna(0, inplace=True)
df_atp_mass[df_atp_mass>0]

# Example data (replace with your own DataFrame/arrays)
X = np.array(df_atp_mass['atp_demand_prot'])  # Independent variable (ATP demand per protein)
y = np.array(df_atp_mass['prot_frac'])                # Dependent variable

# Fit the linear regression model
model = LinearRegression()
X_train, X_test, y_train, y_test = train_test_split(X.reshape(-1, 1), y, test_size=0.6, random_state=42)
model.fit(X.reshape(-1, 1), y)

# Extract coefficients for the fit equation
slope = model.coef_[0]         # For simple (single-variable) regression
intercept = model.intercept_

# Get R^2 value ("coefficient of determination")
r_squared = model.score(X.reshape(-1, 1), y)

print(f"Fit equation: y = {slope:.3f} * x + {intercept:.3f}")
print(f"R^2: {r_squared:.3f}")

# Predict values for line
y_pred = model.predict(X.reshape(-1, 1))

plt.scatter(X,y, s=40, edgecolors='black', c=npj_hex[0], alpha=0.5, zorder=2)
plt.plot(X, y_pred, color='black', zorder=1, linewidth=1, linestyle='-',\
         label=f'$R^2$ = {r_squared:.2f}')
plt.grid(False)
plt.xlabel("ATP demand\n(mol/protein in pathway)")
plt.ylabel("Proteome fraction allocated\nto production module")
ax = plt.gca()
ax.tick_params(axis='both', which='both', 
                   bottom=True, top=False, left=True, right=False,)
for spine in ax.spines.values():
        spine.set_color('black')
        spine.set_linewidth(1)
ax.set_ylim(-0.05, 0.8)
ax.set_xlim(-0.05, 0.8)
sns.despine()
plt.legend(fontsize=10)
# plt.savefig(os.path.join(r"D:\1. UTK PhD\1. Lab Works\Modcell\Case_wise_analysis\ecoli_gem_sg_20\Figures\resource_allocation","prot_allocation_vs_cost_per_protein.png"), dpi=600, bbox_inches='tight')
plt.show()

# %%
# wGCP vs Euclidean AA reallocation distance from WT.
_x_aa_wgcp = df_obj_dis['Euclidean'].astype(float)
_y_aa_wgcp = df_obj_dis['objective'].astype(float)
_ok_aa_wgcp = _x_aa_wgcp.notna() & _y_aa_wgcp.notna()
_x_aa_wgcp = _x_aa_wgcp[_ok_aa_wgcp]
_y_aa_wgcp = _y_aa_wgcp[_ok_aa_wgcp]
if len(_x_aa_wgcp) < 2:
    raise ValueError(
        f"Need >=2 paired points for wGCP vs AA distance; got {len(_x_aa_wgcp)}."
    )
_r_aa_wgcp, _ = pearsonr(_x_aa_wgcp, _y_aa_wgcp)
_r2_aa_wgcp = float(_r_aa_wgcp) ** 2

fig, ax = plt.subplots(figsize=(3.75, 3.75))
ax.scatter(
    _x_aa_wgcp, _y_aa_wgcp, s=30, edgecolors='black',
    c=npj_hex[4], alpha=0.7, zorder=3,
)
_slope_aa_wgcp, _intercept_aa_wgcp = np.polyfit(_x_aa_wgcp, _y_aa_wgcp, 1)
_x_line_aa_wgcp = np.linspace(_x_aa_wgcp.min(), _x_aa_wgcp.max(), 200)
ax.plot(
    _x_line_aa_wgcp,
    _slope_aa_wgcp * _x_line_aa_wgcp + _intercept_aa_wgcp,
    color='black', linewidth=1.5, zorder=2,
)
ax.set_xlabel('Euclidean AA distance from WT')
ax.set_ylabel('wGCP objective')
ax.text(
    0.6, 0.1, f'$R^2$ = {_r2_aa_wgcp:.2f}',
    transform=ax.transAxes, ha='left', va='top',
)
sns.despine(ax=ax)
plt.tight_layout()
_aa_wgcp_fig = f'../figures/wgcp_vs_aa_euclidean_p{p_total}_k{kcat}.png'
plt.savefig(_aa_wgcp_fig, dpi=300, bbox_inches='tight')
plt.show()
print(f'Saved {_aa_wgcp_fig}; n={len(_x_aa_wgcp)}; r={_r_aa_wgcp:.3f}; R^2={_r2_aa_wgcp:.3f}')

# %%
# wGCP vs L2 of relative AA fraction change (heatmap metric aa_frac_change).
# 1) keep modules with wGCP >= 0.5
# 2) X = ||aa_frac_change||_2 (WT-normalized relative Δ per AA)
# 3) scatter + Pearson R^2
_aa_cols_l2 = [aa for aa in AA_ORDER if aa in aa_frac_change.index]
_wgcp_by_id = sol_df.loc[best_index].astype(float)
_mods_l2 = [
    m for m in fdf.index
    if m in aa_frac_change.columns and m in _wgcp_by_id.index
]
_chg_l2 = aa_frac_change.loc[_aa_cols_l2, _mods_l2].astype(float).T
_x_rel_l2 = pd.Series(
    np.linalg.norm(_chg_l2.values, axis=1),
    index=_chg_l2.index,
    name='aa_frac_change_l2',
)
_y_rel_l2 = _wgcp_by_id.reindex(_mods_l2)
_df_rel_l2 = pd.concat([_x_rel_l2, _y_rel_l2.rename('objective')], axis=1).dropna()
_df_rel_l2 = _df_rel_l2[_df_rel_l2['objective'] >= WGCP_THRESH]
if len(_df_rel_l2) < 2:
    raise ValueError(
        f"Need >=2 modules with wGCP>={WGCP_THRESH} for relative-L2 vs wGCP; "
        f"got {len(_df_rel_l2)}."
    )
_r_rel_l2, _ = pearsonr(_df_rel_l2['aa_frac_change_l2'], _df_rel_l2['objective'])
_r2_rel_l2 = float(_r_rel_l2) ** 2

fig, ax = plt.subplots(figsize=(3.75, 3.75))
ax.scatter(
    _df_rel_l2['aa_frac_change_l2'], _df_rel_l2['objective'],
    s=30, edgecolors='black', c=npj_hex[3], alpha=0.7, zorder=3,
)
_slope_rel_l2, _intercept_rel_l2 = np.polyfit(
    _df_rel_l2['aa_frac_change_l2'], _df_rel_l2['objective'], 1
)
_x_line_rel_l2 = np.linspace(
    _df_rel_l2['aa_frac_change_l2'].min(),
    _df_rel_l2['aa_frac_change_l2'].max(),
    200,
)
ax.plot(
    _x_line_rel_l2,
    _slope_rel_l2 * _x_line_rel_l2 + _intercept_rel_l2,
    color='black', linewidth=1.5, zorder=2,
)
ax.set_xlabel('L2 of relative AA fraction change\n($\\|\\Delta f / f_\\mathrm{WT}\\|_2$)')
ax.set_ylabel('wGCP objective')
ax.text(
    0.75, 0.6, f'$R^2$ = {_r2_rel_l2:.2f}',
    transform=ax.transAxes, ha='left', va='top',
)
sns.despine(ax=ax)
plt.tight_layout()
_rel_l2_fig = f'../figures/wgcp_vs_aa_frac_change_l2_p{p_total}_k{kcat}.png'
plt.savefig(_rel_l2_fig, dpi=300, bbox_inches='tight')
plt.show()
print(
    f'Saved {_rel_l2_fig}; n={len(_df_rel_l2)}; '
    f'r={_r_rel_l2:.3f}; R^2={_r2_rel_l2:.3f}'
)

# %%
# Euclidean AA distance from WT vs design wGCP at p_total=0.32
# Default: k=1 only. Multi-k if compare_kcat_sweep=True.
obj_by_id = sol_df.loc[best_index].rename(prod_id2name)
for k_val in KCAT_TAGS:
    paths = sweep_paths("0.32", k_val)
    if not os.path.exists(paths["alloc"]):
        raise FileNotFoundError(f"Missing alloc file for Euclidean-vs-wGCP: {paths['alloc']}")
    aa_k = pd.read_hdf(paths["alloc"], key=f"sol_{index_to_analyze}/aa_frac")
    if "Biomass" not in aa_k.columns:
        raise KeyError(f"'Biomass' missing in aa_frac for {paths['alloc']}")
    module_ids = [pid for pid in fdf.index if pid in aa_k.columns]
    eucl = pd.Series(
        {pid: euclidean(aa_k[pid].values, aa_k["Biomass"].values) for pid in module_ids},
        name="Euclidean",
    ).rename(index=prod_id2name)
    plot_df = pd.concat([obj_by_id.rename("objective"), eucl], axis=1, join="inner")
    plot_df = plot_df[plot_df["objective"] >= WGCP_THRESH].dropna()
    if plot_df.empty:
        raise ValueError(f"No modules with wGCP>={WGCP_THRESH} for Euclidean plot k={k_val}")

    X = plot_df["Euclidean"].to_numpy(dtype=float).reshape(-1, 1)
    y = plot_df["objective"].to_numpy(dtype=float)
    model = LinearRegression().fit(X, y)
    r_squared = model.score(X, y)
    y_pred = model.predict(X)
    r_pears, p_pears = pearsonr(X.flatten(), y)
    print(f"k={k_val}: Pearson r={r_pears:.4f}, p={p_pears:.4e}, R^2={r_squared:.3f}, n={len(plot_df)}")

    fig, ax = plt.subplots(figsize=(3.5, 3.5))
    ax.scatter(X, y, s=40, edgecolors="black", c=npj_hex[4], alpha=0.7, zorder=2)
    order = np.argsort(X.flatten())
    ax.plot(
        X.flatten()[order], y_pred[order],
        color="black", linewidth=1.2, zorder=1,
        label=f"$R^2$ = {r_squared:.2f}",
    )
    ax.set_xlabel("Euclidean AA distance from WT")
    ax.set_ylabel("wGCP objective")
    ax.legend(frameon=False, loc="best")
    sns.despine(ax=ax)
    plt.tight_layout()
    out_png = f"../figures/euclidean_aa_vs_wgcp_p0.32_k{k_val}_design4.png"
    plt.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.show()

# %%
plt.figure(figsize=(3.5, 3.5))
mask = df_obj_mass.objective>0.0
plt.scatter(df_obj_mass[mask]['prot_frac'], df_obj_mass[mask]['objective'], s=25, edgecolors='black', c=npj_hex[4], alpha=0.5)
plt.grid(False)
plt.xlabel("Protome fraction allocated\nto production module")
plt.ylabel("wGCP objective")
ax = plt.gca()
ax.tick_params(axis='both', which='both', 
                   bottom=True, top=False, left=True, right=False,)
for spine in ax.spines.values():
        spine.set_color('black')
        spine.set_linewidth(1)
sns.despine()
plt.savefig("../figures/prot_fraction_vs_objective.png", dpi=300, bbox_inches='tight')
# plt.savefig(os.path.join(r"D:\1. UTK PhD\1. Lab Works\Modcell\Models\stats\syl_sg\Figures","pathway_length_vs_yield_unzero.png"), dpi=300, bbox_inches='tight')
plt.show()

# %%
### Stacked bar: total cell protein mass (g/gDCW) per module, stacked by class.
# Bar height = sum of class proteome masses (= prot_pool_exchange / global_prot_frac).
# Stacks = absolute class masses (not within-proteome %). Sorted high -> low by total.
_stack_order = ['endo_bg', 'reinserted', 'in_module']  # bottom -> top
_stack_long = prot_mass_decomp['decomposition_long'].copy()
_stack_mass = (
    _stack_long.pivot(index='module_id', columns='class', values='prot_mass')
    .reindex(columns=_stack_order)
)
_stack_mass['_total'] = _stack_mass.sum(axis=1)
# Prefer metadata total if present (same quantity); keep decomp total as fallback.
if 'global_prot_frac' in module_metadata.columns:
    _meta_total = module_metadata['global_prot_frac'].reindex(_stack_mass.index).astype(float)
    _ok = _meta_total.notna()
    _stack_mass.loc[_ok, '_total'] = _meta_total.loc[_ok]
_stack_mass = _stack_mass.sort_values('_total', ascending=False)
_stack_labels = [prod_id2name.get(mid, mid) for mid in _stack_mass.index]
_stack_totals = _stack_mass['_total'].to_numpy(dtype=float)
# Scale class masses so stacks exactly match bar height (total protein mass in cell).
_stack_class = _stack_mass[_stack_order].to_numpy(dtype=float)
_row_sum = _stack_class.sum(axis=1)
_scale = np.divide(
    _stack_totals, _row_sum,
    out=np.ones_like(_stack_totals), where=_row_sum > 0,
)
_stack_class = _stack_class * _scale[:, None]

_color_by_class_stack = dict(zip(CLASS_ORDER, [px_palette[i] for i in range(len(CLASS_ORDER))]))
_stack_colors = [_color_by_class_stack[c] for c in _stack_order]
_stack_legend = [CLASS_LABELS[c].replace('\n', ' ') for c in _stack_order]

fig, ax = plt.subplots(figsize=(7.5, 3.5))
_x = np.arange(len(_stack_mass))
_bottom = np.zeros(len(_stack_mass), dtype=float)
for _ci, _cname in enumerate(_stack_order):
    _vals = _stack_class[:, _ci]
    ax.bar(
        _x, _vals, bottom=_bottom, width=0.85, color=_stack_colors[_ci],
        edgecolor='none', label=_stack_legend[_ci],
    )
    _bottom = _bottom + _vals
ax.set_xlim(-0.5, len(_stack_mass) - 0.5)
ax.set_ylim(0, float(np.nanmax(_stack_totals)) * 1.05)
ax.set_ylabel('Total protein mass in cell (g/gDCW)')
ax.set_xlabel('Production module')
ax.set_xticks(_x)
ax.set_xticklabels(_stack_labels, rotation=90, fontsize=5)
ax.legend(loc='upper right', frameon=False, fontsize=8)
sns.despine(ax=ax)
plt.tight_layout()
_stack_fig = f'../figures/prot_mass_class_stacked_by_module_p{p_total}_k{kcat}.png'
plt.savefig(_stack_fig, dpi=300, bbox_inches='tight')
_stack_out = pd.DataFrame(
    _stack_class, index=_stack_mass.index, columns=_stack_order,
).assign(total=_stack_totals, module_name=_stack_labels)
_stack_out.to_csv(f'../data/prot_mass_class_stacked_by_module_p{p_total}_k{kcat}.csv')
plt.show()
print(
    f'Saved {_stack_fig}; n_modules={len(_stack_mass)}; '
    f'total range={_stack_totals.min():.4f}-{_stack_totals.max():.4f} g/gDCW'
)

# %%
### Same stacked bars (vertical), only modules with total proteome mass > WT.
_wt_pool_mass = float(df_rxns.loc['prot_pool_exchange', WT_COL])
_stack_mass_gt = _stack_mass.loc[_stack_mass['_total'] > _wt_pool_mass].copy()
if _stack_mass_gt.empty:
    raise ValueError(
        f'No modules with total proteome mass > WT ({_wt_pool_mass:.4g} g/gDCW).'
    )
_stack_labels_gt = [prod_id2name.get(mid, mid) for mid in _stack_mass_gt.index]
_stack_totals_gt = _stack_mass_gt['_total'].to_numpy(dtype=float)
_stack_class_gt = _stack_mass_gt[_stack_order].to_numpy(dtype=float)
_row_sum_gt = _stack_class_gt.sum(axis=1)
_scale_gt = np.divide(
    _stack_totals_gt, _row_sum_gt,
    out=np.ones_like(_stack_totals_gt), where=_row_sum_gt > 0,
)
_stack_class_gt = _stack_class_gt * _scale_gt[:, None]

_n_gt = len(_stack_mass_gt)
fig, ax = plt.subplots(figsize=(8.25, 3.7))
_x_gt = np.arange(_n_gt)
_bottom_gt = np.zeros(_n_gt, dtype=float)
for _ci, _cname in enumerate(_stack_order):
    _vals = _stack_class_gt[:, _ci]
    ax.bar(
        _x_gt, _vals, bottom=_bottom_gt, width=0.85, color=_stack_colors[_ci],
        edgecolor='none', label=_stack_legend[_ci],
    )
    _bottom_gt = _bottom_gt + _vals
ax.set_xlim(-0.5, _n_gt - 0.5)
ax.set_ylim(0, float(np.nanmax(_stack_totals_gt)) * 1.05)
ax.set_ylabel('Total protein mass\nin cell (g/gDCW)')
ax.set_xlabel('Production module')
def _short_module_tick(name: str) -> str:
    """Axis tick only. Saved module_name stays the full metabolite name.

    Acyl phosphates become 'acyl-P (n-C16:0)'. The pantothenate intermediate
    (R)-2,3-dihydroxy-3-methylbutanoate becomes dihydroxyisovalerate.
    Stereo and trans prefixes, charge, and 'zwitterion' are dropped.
    Chain tags (n-C..) stay only on acyl phosphates. _path_ suffixes stay.
    """
    label = str(name)
    chain = re.search(r"\(n-C\d+:\d+\)", label)
    if chain and re.search(r"phosphate", label, flags=re.IGNORECASE):
        return f"acyl-P {chain.group(0)}"
    if "2,3-dihydroxy-3-methylbutanoate" in label.lower():
        return "dihydroxyisovalerate"
    label = re.sub(r"\s*\(n-C\d+:\d+\)", "", label)
    label = re.sub(r"\(\d+-\)", "", label)
    label = re.sub(
        r"^(?:2-trans,6-trans,10-trans-|2-trans,6-trans-|\(2-trans,6-trans\)-)",
        "",
        label,
    )
    label = re.sub(r"^\([+\-RES0-9,]+\)-", "", label)
    label = re.sub(r"\s+zwitterion$", "", label, flags=re.IGNORECASE)
    return label

ax.set_xticks(_x_gt)
ax.set_xticklabels(
    [_short_module_tick(name) for name in _stack_labels_gt],
    rotation=45, fontsize=10, ha='right', rotation_mode='anchor',
)
# Heterologous labels black; endogenous dark grey
for _tick, _mid in zip(ax.get_xticklabels(), _stack_mass_gt.index):
    _pid = module_metadata.at[_mid, 'product_id'] if _mid in module_metadata.index else _mid
    _tick.set_color(
        'black' if not _product_in_parent(str(_pid), parent_model_met_set) else '#555555'
    )
ax.legend(loc='upper right', frameon=True, fontsize=10)
sns.despine(ax=ax)
plt.tight_layout()
_stack_gt_fig = (
    f'../figures/prot_mass_class_stacked_by_module_gtWT_vertical_p{p_total}_k{kcat}.png'
)
plt.savefig(_stack_gt_fig, dpi=300, bbox_inches='tight')
_stack_gt_out = pd.DataFrame(
    _stack_class_gt, index=_stack_mass_gt.index, columns=_stack_order,
).assign(
    total=_stack_totals_gt,
    module_name=_stack_labels_gt,
    wt_pool_mass=_wt_pool_mass,
)
_stack_gt_out.to_csv(
    f'../data/prot_mass_class_stacked_by_module_gtWT_vertical_p{p_total}_k{kcat}.csv'
)
plt.show()
print(
    f'Saved {_stack_gt_fig}; n_modules={len(_stack_mass_gt)} / {len(_stack_mass)} '
    f'with total > WT ({_wt_pool_mass:.4f} g/gDCW); '
    f'total range={_stack_totals_gt.min():.4f}-{_stack_totals_gt.max():.4f} g/gDCW'
)

# %%
df_obj_atp.columns

# %%
plt.figure(figsize=(5, 4))

# Plot the histogram with extensive customization
sns.histplot(
    data=df_obj_atp[df_obj_atp.objective>=0.5], 
    x='atp_demand_prot', 
    bins=30, 
    kde=False,
    
    # Histogram bar styling
    color='skyblue',           # Fill color
    alpha=0.6,                 # Transparency of the fill
    edgecolor='black',          # Color of the bar borders
    linewidth=1.5,             # Thickness of the bar borders
    
    # KDE line styling
    # line_kws={
    #     'color': 'darkred',    # Color of the KDE line
    #     'linewidth': 2.5,      # Thickness of the KDE line
    #     'linestyle': '--'      # Style of the KDE line
    # }
)
sns.despine()
plt.show()


# %%
def plot_hist(data, ax, xlabel, ylabel,bins, bin_color='#66c2a5', bin_edgecolor='black'):
    
    ax.hist(data, bins=bins,
            weights=np.ones(len(data)) / len(data), color=bin_color, edgecolor=bin_edgecolor)  # Format y axis as %
    
    ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))  # Format y axis as %
    
    ax.set_ylabel(ylabel)
    ax.set_xlabel(xlabel)
    
    ax.xaxis.grid(False)
    ax.grid(which='major', axis='y', linestyle='--', color='grey', alpha=0.5)
    ax.tick_params(axis='both', which='both', 
                   bottom=True, top=False, left=True, right=False,)
    for spine in ax.spines.values():
        spine.set_color('black')
        spine.set_linewidth(1)
    sns.despine()


# %%
def create_horizontal_bar_plot(
    data, 
    threshold=0, 
    bar_fill=npj_hex[0], 
    bar_edge='black', 
    figsize=(4, 3), 
    dpi=100, 
    xlim=None, 
    figure_name='bar_plot.png', 
    xlabel=None,
    ylabel=None,
    yrotation=0, yerr=None
):
    # Filter data based on threshold and sort descending
    filtered_data = {k: v for k, v in data.sort_values(ascending=True).items() if pd.notna(v) and v >= threshold}
    
    if not filtered_data:
        print(f"No data to plot for {figure_name} (all values < threshold or empty).")
        return

    labels = list(filtered_data.keys())
    values = list(filtered_data.values())

    sorted_data = sorted(zip(values, labels), reverse=False)
    values, labels = zip(*sorted_data)

    # Create figure and axis
    # plt.rcParams.update({'font.size': 14})
    fig, ax = plt.subplots(figsize=figsize)
    if yerr is None:
        bars = ax.barh(labels, values, color=bar_fill, edgecolor=bar_edge)
    else:
        bars = ax.barh(labels, values, color=bar_fill, edgecolor=bar_edge, yerr=yerr, capsize=5, alpha=0.8)

    # Customize axis ticks and remove gridlines
    ax.tick_params(axis='both', which='both', bottom=True, top=False, left=True, right=False)
    ax.grid(False)

    ax.xaxis.set_major_formatter(mtick.PercentFormatter(1, decimals=0))

    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.grid(axis='x', which='major', linestyle='--', color='grey', alpha=0.5, visible=True, zorder=0)

    # Hide only the right and upper spines
    ax.spines['right'].set_visible(False)
    ax.spines['top'].set_visible(False)

    # Optionally set x-axis limits
    if xlim is not None:
        ax.set_xlim(xlim)

    # Rotate y-tick labels if desired
    ax.set_yticklabels(ax.get_yticklabels(), rotation=yrotation)
    ax.set_xticklabels(ax.get_xticklabels())

    # Further axis styling
    ax.xaxis.grid(False)
    ax.grid(which='major', axis='x', linestyle='--', color='grey', alpha=0.5)
    for spine in ax.spines.values():
        spine.set_color('black')
        spine.set_linewidth(1)

    # Save figure if desired
    plt.savefig(os.path.join(r"../figures/",figure_name), dpi=dpi, bbox_inches='tight')
    plt.show()



# %%
def create_bar_plot(data, threshold=0, bar_fill=npj_hex[0], bar_edge='black', figsize=(4, 3), dpi=100, 
                    xlim=None, ylim=None, figure_name='bar_plot.png', xlabel=None, ylabel=None, xrotation=0, alpha=1):
    # Filter data based on threshold
    filtered_data = {k: v for k, v in data.sort_values(ascending=False).items() if pd.notna(v) and v >= threshold}
    
    if not filtered_data:
        print(f"No data to plot for {figure_name} (all values < threshold or empty).")
        return

    labels = list(filtered_data.keys())
    heights = list(filtered_data.values())

    sorted_data = sorted(zip(heights, labels), reverse=True)
    heights, labels = zip(*sorted_data)

    # Create figure and axis
    fig, ax = plt.subplots(figsize=figsize)
    bars = ax.bar(labels, heights, color=bar_fill, edgecolor=bar_edge, alpha=alpha)
    # ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))  # Format y axis as %

    # Customize axis ticks and remove gridlines
    # ax.tick_params(axis='both', which='both', bottom=True, top=False, left=True, right=False)
    ax.grid(False)

    ax.set_xlabel(xlabel )
    ax.set_ylabel(ylabel )
    ax.grid(axis='y', which='major', linestyle='--', color='grey', alpha=0.5, visible=True, zorder=0)

    # Hide only the right and upper spines
    ax.spines['right'].set_visible(False)
    ax.spines['top'].set_visible(False)

    # plt.savefig(figure_name, dpi=dpi, bbox_inches='tight')
    if ylim is not None:
        ax.set_ylim(ylim)
    if xlim is not None:
        ax.set_xlim(xlim)

    if xrotation not in [0,90]:
        ax.set_xticklabels(ax.get_xticklabels(), rotation=xrotation, ha='right', rotation_mode='anchor')
    else:
        ax.set_xticklabels(ax.get_xticklabels(), rotation=xrotation)
    ax.xaxis.grid(False)
    ax.grid(which='major', axis='y', linestyle='--', color='grey', alpha=0.5)
    ax.tick_params(axis='both', which='both', 
                   bottom=True, top=False, left=True, right=False,)
    for spine in ax.spines.values():
        spine.set_color('black')
        spine.set_linewidth(1)

    plt.savefig(os.path.join(r"../figures",figure_name), dpi=dpi, bbox_inches='tight')
    plt.show()



# %%
