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

# %%
import os
import pandas as pd
import numpy as np
import seaborn as sns
import plotly
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import matplotlib.patches as mpatches
import matplotlib.lines as mlines
import networkx as nx
import re
import csv
import plotly.express as px
np.set_printoptions(legacy='1.25')

# plot asthetics

sns.set_style("ticks", {'font.family': 'Arial',})
sns.set_context("notebook", font_scale=1.0)

set2_hex = ['#66c2a5', '#fc8d62', '#8da0cb',  '#e78ac3', '#a6d854', '#ffd92f', '#e5c494', '#b3b3b3']
npj_hex = ['#E64B35', '#4DBBD5', '#00A087', '#3C5488', '#F39B7F', '#8491B4', '#91D1C2', '#DC0000', '#7E6148', '#B09C85']
okabe_ito = ['#E69F00', '#56B4E9', '#009E73', '#F0E442', '#0072B2', '#D55E00', '#CC79A7', '#000000'  ]

px_palette = [c if c.startswith('#') else '#{:02x}{:02x}{:02x}'.format(*map(int, re.findall(r'\d+', c)[:3])) for c in px.colors.qualitative.Prism]
px_palette_ant = [c if c.startswith('#') else '#{:02x}{:02x}{:02x}'.format(*map(int, re.findall(r'\d+', c)[:3])) for c in px.colors.qualitative.Pastel]

plt.rcParams["patch.force_edgecolor"] = True # bar plot edges

# %matplotlib inline

# %%
solution_id = "a6_b2"
# df = pd.read_csv(f"../min_cover/cover_summary_{solution_id}.csv")
# df.head()

# %%
def extract_cover_info(cover_df, threshold=0.5):
    """
    Extract desired information from cover_df:
    - Solution index, Deletion_id, module_rxns, Compatibility, compatible_products
    """
    results = []
    
    for idx, row in cover_df.iterrows():
        # Get solution index (from index or column)
        if cover_df.index.name == 'Solution index':
            solution_index = idx
        elif 'Solution index' in cover_df.columns:
            solution_index = row['Solution index']
        else:
            solution_index = idx
            
        # Get deletion_id if exists
        deletion_id = row.get('Deletion_id', 'N/A')
        
        # Find objective and module columns
        obj_cols = [col for col in cover_df.columns if '(objective)' in col]
        mod_cols = [col for col in cover_df.columns if '(module)' in col]

        # Count compatibility (products with objective > threshold)
        compatible_count = 0
        compatible_products = []
        module_reactions = []
        
        for col in obj_cols:
            if row[col] >= threshold:
                compatible_count += 1
                # Extract product name (remove "(objective)")
                product_name = col.replace('(objective)', '').strip()
                compatible_products.append(product_name)
                
                # Find corresponding module column
                module_col = product_name + '(module)'
                if module_col in cover_df.columns and pd.notna(row[module_col]) and row[module_col] != '':
                    module_reactions.append(f"{product_name}({row[module_col]})")
        
        # Format module_rxns
        module_rxns_str = ', '.join(module_reactions) if module_reactions else ''
        compatible_products_str = ', '.join(compatible_products)
        
        results.append({
            'Solution index': solution_index,
            'Deletion_id': deletion_id,
            'module_rxns': module_rxns_str,
            'Compatibility': compatible_count,
            'compatible_products': compatible_products_str
        })
    
    return pd.DataFrame(results)

# import original data
sol_df = pd.read_csv(f"../Analysis/micro-glc/results/a6_b2.csv")

# Apply the function to cover_df
cover_df_main = pd.read_csv(f"../min_cover/setcover_results_formatted_a6_b2.csv")
cover_id = 0
cover_df_main.Solution_Indices = cover_df_main['Solution_Indices'].apply(lambda x: x.replace('[', '').replace(']', '').replace(' ', '').split(','))

# cover_df = sol_df.loc[[int(i) for i in df['Solution_Indices'][cover_id]]]
cover_df = sol_df[sol_df['Solution index'].isin([int(i) for i in cover_df_main['Solution_Indices'][cover_id]])]
cover_summary = extract_cover_info(cover_df=cover_df, threshold=0.5)
cover_summary.set_index('Solution index', inplace=True)
print("Cover summary:")
cover_summary

# %%
# --- Batch: each row of set-cover results (cover_df_main) → one micro-glc formatted row ---
# Requires: extract_cover_info (cell above), setcover CSV from min_cover, micro-glc sol_df.

import ast

def _parse_setcover_indices(val):
    if isinstance(val, list):
        return [int(str(x).strip()) for x in val]
    s = str(val).strip()
    if s.startswith('['):
        return [int(x) for x in ast.literal_eval(s)]
    return [int(x) for x in s.replace(' ', '').strip('[]').split(',') if x]


def cover_summary_to_out_df(cover_summary):
    if 'Solution index' in cover_summary.columns:
        cs = cover_summary
    else:
        cs = cover_summary.reset_index()

    design_deletions = {}
    universal_deletions = set()
    for _, row in cs.iterrows():
        dels = {d.strip() for d in str(row['Deletion_id']).split(',') if d.strip()}
        sid = row['Solution index']
        design_deletions[sid] = dels
        universal_deletions.update(dels)

    design_conflicts = {sid: universal_deletions - dels for sid, dels in design_deletions.items()}

    def parse_module_rxns(s):
        if not s or pd.isna(s):
            return {}
        res = {}
        for part in str(s).split('),'):
            part = part.strip()
            if not part or '(' not in part:
                continue
            prod, rxns = part.split('(', 1)
            prod = prod.strip()
            rxns = [r.strip() for r in rxns.replace(')', '').split(',') if r.strip()]
            res[prod] = set(rxns)
        return res

    solution_modules = {row['Solution index']: parse_module_rxns(row['module_rxns']) for _, row in cs.iterrows()}

    product_map = []
    for _, row in cs.iterrows():
        sol_idx = row['Solution index']
        products = [p.strip() for p in str(row['compatible_products']).split(',') if p.strip()]
        conflicts_to_reinsert = design_conflicts[sol_idx]
        for p in products:
            explicit_ins = solution_modules[sol_idx].get(p, set())
            total_insertions = explicit_ins | conflicts_to_reinsert
            product_map.append({
                'Product': p,
                'Source_Design': sol_idx,
                'Deletion_id': ', '.join(sorted(universal_deletions)),
                'Base_Module_Insertions': ', '.join(sorted(explicit_ins)) if explicit_ins else 'None',
                'Rescued_Deletions_as_Insertions': ', '.join(sorted(conflicts_to_reinsert)) if conflicts_to_reinsert else 'None',
                'Total_Insertions_Payload': ', '.join(sorted(total_insertions)) if total_insertions else 'None',
            })

    out_df = pd.DataFrame(product_map)
    out_df.drop_duplicates(subset='Product', keep='first', inplace=True)
    return out_df


def out_df_to_microglc_record(out_df, micro, cols):
    rec = {c: (pd.NA if c.endswith('(objective)') else '') for c in cols}

    uniq_sol = out_df['Source_Design'].dropna().unique()
    rec['Solution index'] = int(uniq_sol[0]) if len(uniq_sol) == 1 else pd.NA

    deletions = out_df['Deletion_id'].dropna().unique()
    if len(deletions) == 1:
        rec['Deletion_id'] = deletions[0]
    elif len(deletions) == 0:
        rec['Deletion_id'] = ''
    else:
        rec['Deletion_id'] = deletions[0]

    for _, r in out_df.iterrows():
        sol = int(r['Source_Design']) if pd.notna(r['Source_Design']) else None
        prod = r['Product']
        payload = r['Total_Insertions_Payload']
        if pd.notna(payload) and str(payload).strip() and str(payload).strip() != 'None':
            mod_col = f'{prod}(module)'
            if mod_col in rec:
                rec[mod_col] = payload
        obj_col = f'{prod}(objective)'
        if obj_col in rec and sol is not None and sol in micro.index:
            rec[obj_col] = micro.loc[sol, obj_col]

    return rec


def all_setcovers_to_microglc(sol_df, cover_df_main, case_id, threshold=0.5, outfile=None,
                               base_path=None, template_csv=None):
    """Each set-cover row → cover_summary → out_df → one wide micro-glc row. Loads micro-glc CSV once."""
    if template_csv is not None:
        template_path = template_csv
    else:
        if base_path is None:
            base_path = '/lustre/isaac24/proj/UTK0336/Modcell/Modcell_study_new/Cases/ecoli_gem_148'
        template_path = f'{base_path}/Analysis/micro-glc/results/{case_id}.csv'

    micro_full = pd.read_csv(template_path, low_memory=False)
    cols = micro_full.columns.tolist()
    micro = micro_full.set_index('Solution index')

    scm = cover_df_main.reset_index(drop=True)
    indices_series = scm['Solution_Indices'].apply(_parse_setcover_indices)
    all_needed = set()
    for j in range(len(scm)):
        all_needed.update(indices_series.iloc[j])
    sol_sub = sol_df[sol_df['Solution index'].isin(all_needed)]

    out_records = []
    for j in range(len(scm)):
        indices = indices_series.iloc[j]
        cover_df = sol_sub[sol_sub['Solution index'].isin(indices)]
        cover_summary = extract_cover_info(cover_df=cover_df, threshold=threshold)
        out_df = cover_summary_to_out_df(cover_summary)
        out_records.append(out_df_to_microglc_record(out_df, micro, cols))

    final_df = pd.DataFrame(out_records).reindex(columns=cols)
    final_df['Solution index'] = np.arange(1, len(final_df) + 1)

    meta = scm.drop(columns=[c for c in scm.columns if c.startswith('Unnamed')], errors='ignore')
    combined = pd.concat([meta.reset_index(drop=True), final_df.reset_index(drop=True)], axis=1)
    combined = combined[combined.columns[7:]]

    if outfile is None:
        outfile = f'../Analysis/universal/{case_id}.csv'
    combined.to_csv(outfile, index=False)
    print(f'Saved {len(combined)} designs to {outfile}')
    return combined


# Example: load set-cover + micro-glc for solution_id, run batch (same case as single-row cells above)
_base = "/lustre/isaac24/proj/UTK0336/Modcell/Modcell_study_new/Cases/ecoli_gem_148"
_setcover_csv = f"{_base}/min_cover/setcover_results_formatted_{solution_id}.csv"
_micro_csv = f"{_base}/Analysis/micro-glc/results/{solution_id}.csv"

cover_df_main = pd.read_csv(_setcover_csv)
sol_df_batch = pd.read_csv(_micro_csv, low_memory=False)

all_covers_microglc = all_setcovers_to_microglc(
    sol_df_batch, cover_df_main, solution_id, threshold=0.5,
    template_csv=_micro_csv,
    outfile=f"{_base}/Analysis/universal/{solution_id}.csv",
)
all_covers_microglc.head()


# %%
## universal module minimized
df_uni_mod = pd.read_csv(f"../Analysis/universal/results/{solution_id}_delmin.csv")
df_uni_mod.head()


# %%

# %%
def _module_token_count(x):
    if pd.isna(x) or str(x).strip() == "":
        return 0
    return sum(1 for p in str(x).split(",") if p.strip())

_mod_cols = [c for c in df_uni_mod.columns if c.endswith("(module)")]
_mod_counts = df_uni_mod[_mod_cols].map(_module_token_count)

# Per row: max token count across all (module) columns; which column attains it
max_module_per_row = _mod_counts.max(axis=1)
module_col_at_max_per_row = _mod_counts.idxmax(axis=1)

pd.DataFrame({
    'max_module_tokens': max_module_per_row,
    'module_column_at_max': module_col_at_max_per_row,
})

# %%
df_uni_mod['Deletion_id'].str.split(',').str.len()

# %%
# df_final = df_uni_mod[df_uni_mod.columns[df_uni_mod.columns.str.endswith("(objective)")]]
# df_final[df_final>=0.5].count(axis=1)

# %%
### Import design data and preprocessing

solution_id = 'a6_b2'

base_path = "/lustre/isaac24/proj/UTK0336/Modcell/Modcell_study_new/Cases/ecoli_gem_148"
pf_path = os.path.join(base_path,f'Analysis/universal/results/{solution_id}_delmin.csv')
pathway_table_path = os.path.join(base_path, 'input','pathway_table.csv')

# # product to name
reader = csv.DictReader(open(os.path.join(base_path,'id2name.csv'), 'r'))
with open(os.path.join(base_path,'id2name.csv'), 'r') as f:
    prod_id2name = {d['id']: d['name'] for d in csv.DictReader(f, fieldnames=('id', 'name'))}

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
previous_df = pd.read_csv(f"../Analysis/micro-glc/results/{solution_id}.csv")
# print(previous_df.head())
previous_df.reset_index(inplace=True, drop=True)
# df.Deletion_id = df.Deletion_id.apply(lambda x: ', '.join(sorted(x.split(', '))))
previous_df.drop_duplicates(subset=['Deletion_id']+list(previous_df.filter(regex='(module)')), inplace=True)

#############
# df['Solution index'] = [i for i in range(len(df))] # add solution index
previous_df.set_index('Solution index', inplace=True)
# df_full = previous_df.copy()
previous_df = previous_df[previous_df.columns.drop(list(previous_df.filter(regex='(module)|(Deletion)|Unnamed')))] # Drop module columns and deletion columns
previous_df = previous_df.rename(lambda x: x.replace('(objective)', ''), axis='columns') # rename columns to product ids

print(previous_df.shape)
previous_df.head()

# %%
### Mapping product precursors to color for row annotation
pt = pd.read_csv(pathway_table_path)
lut = dict(zip(pt.product_tags.unique(), set2_hex[0:len(pt.product_tags.unique())]))
id_to_col = dict(zip(pt.id, pt.product_tags.map(lut)))
row_colors = [id_to_col[id] for id in list(df.columns)]
lut
### Heatmap of wgcp objective values for different production modules across designs
## Rename the columns from product ids to names for better visualization
df_names = df.rename(prod_id2name, axis='columns')
previous_df_names = previous_df.rename(prod_id2name, axis='columns')

cpf = df_names >= 0.5
comp = cpf.sum(axis=1)
compc = pd.DataFrame(cpf.sum(axis=0))
compc['norm'] = compc[0].map(lambda x: x/cpf.shape[0])
compc = compc.sort_values(0, ascending=False)


import matplotlib.patches as mpatches

# specify the design index and fetch the design
best_index = 4

sdf = pd.DataFrame(df_names.loc[best_index,:].sort_values(ascending=False)) # design row
maxdf = pd.DataFrame(previous_df_names.max(0), columns=['max']) # max value across designs for each product

# Join them together for plotting
fdf = sdf.join(maxdf)
fdf=fdf[fdf[best_index]>0]
print(fdf[fdf[best_index]>=0.5].count())

# Reverse the order for horizontal plot (largest at top)
fdf = fdf.iloc[::-1]

# horizontal version plot
fig = plt.figure(figsize=(5,15))
ax = fig.gca()
yticks = np.arange(0,len(fdf))
ax.barh(y=yticks, width=fdf['max'], color='whitesmoke', zorder=1, linewidth=0.5, edgecolor='black', height=0.4)
ax.scatter(x=fdf[best_index], y=yticks, zorder=2, color=npj_hex[1], marker='d', s=25)
# ax.plot(fdf[best_index].values, yticks, color=npj_hex[1])

# plot customization
ax.set_xlim((0,1.1))
ax.set_ylim(-0.6, len(fdf) - 0.4)
ax.set_yticks(yticks)
ax.set_yticklabels(fdf.index, fontsize=8)
ax.set_xlabel('Objective value', fontsize=12)

# Plot legend
bar_patch = mpatches.Patch(label='Maximum across designs', facecolor='whitesmoke', edgecolor='k',linewidth=0.5,)
blue_line = mlines.Line2D([], [], color=npj_hex[1], marker='o',
                          markersize=5, label=f'a17-b10-{best_index}')

ax.legend(handles=[bar_patch, blue_line], loc='upper center', bbox_to_anchor=(0.0, 1.05), fontsize=10, ncol=2, frameon=True)

# Final adjustments
plt.subplots_adjust(left=0.25, right=0.95, top=0.92)
sns.despine()
plt.tight_layout()
fig.set_size_inches(3.5,10)
# plt.savefig(f'../Analysis/universal/figures/tradeoff-{solution_id}-{best_index}-horizontal.png', dpi=300, bbox_inches='tight')
plt.show()

# %%
# Vertical version of design vs max-across-designs tradeoff (same data as horizontal above).
# Largest objective on the left (descending sort; no reverse).
fdf_v = (
    pd.DataFrame(df_names.loc[best_index, :].sort_values(ascending=False))
    .join(pd.DataFrame(previous_df_names.max(0), columns=['max']))
)
fdf_v = fdf_v[fdf_v[best_index] > 0]

fig, ax = plt.subplots(figsize=(12, 4.5))
xticks = np.arange(0, len(fdf_v))
ax.bar(
    x=xticks, height=fdf_v['max'], color='whitesmoke', zorder=1,
    linewidth=0.5, edgecolor='black', width=0.4,
)
ax.scatter(
    x=xticks, y=fdf_v[best_index], zorder=2,
    color=npj_hex[1], marker='d', s=25,
)
ax.set_ylim((0, 1.1))
ax.set_xlim(-0.6, len(fdf_v) - 0.4)
ax.set_xticks(xticks)
ax.set_xticklabels(fdf_v.index, fontsize=8, rotation=90)
ax.set_ylabel('Objective value', fontsize=12)

bar_patch = mpatches.Patch(
    label='Maximum across designs', facecolor='whitesmoke',
    edgecolor='k', linewidth=0.5,
)
blue_line = mlines.Line2D(
    [], [], color=npj_hex[1], marker='d', markersize=5,
    label=f'a17-b10-{best_index}', linestyle='None',
)
# ax.legend(
#     handles=[bar_patch, blue_line], loc='upper right',
#     fontsize=10, frameon=True,
# )
sns.despine()
plt.tight_layout()
plt.savefig(f'../Analysis/universal/figures/tradeoff-{solution_id}-{best_index}-vertical.png', dpi=600, bbox_inches='tight')
plt.show()

# %%
import matplotlib.patches as mpatches

# specify the design index and fetch the design
best_index = 4

sdf = pd.DataFrame(df_names.loc[best_index,:].sort_values(ascending=False)) # design row
maxdf = pd.DataFrame(previous_df_names.max(0), columns=['max']) # max value across designs for each product

# Join them together for plotting
fdf = sdf.join(maxdf)
fdf = fdf[fdf[best_index] > 0]
print(fdf[fdf[best_index] >= 0.5].count())

# Reverse the order for horizontal plot (largest at top)
fdf = fdf.iloc[::-1]


# OPTION 1: Scale height to number of items

# fig_height = len(fdf) * 0.15


# OPTION 2: Fixed size, dense packing

# fig_height = 5


# OPTION 3: Filter to threshold (recommended)

fdf = fdf[fdf[best_index] >= 0.5]   # keep only meaningful products
fig_height = 6

# horizontal version plot
fig, ax = plt.subplots(figsize=(2.5, fig_height))
yticks = np.arange(0, len(fdf))

# hlines instead of barh
ax.hlines(y=yticks, xmin=0, xmax=fdf['max'], color='whitesmoke',
          linewidth=4, zorder=1)
ax.hlines(y=yticks, xmin=0, xmax=fdf['max'], color='black',
          linewidth=0.5, zorder=1)  # thin border to mimic edgecolor

ax.scatter(x=fdf[best_index], y=yticks, zorder=2, color=npj_hex[1], marker='d', s=25)
ax.plot(fdf[best_index].values, yticks, color=npj_hex[1], linewidth=0.8)

# plot customization
ax.set_xlim((0, 1.1))
ax.set_ylim(-0.6, len(fdf) - 0.4)
ax.set_yticks(yticks)
ax.set_yticklabels([])                      # no y-axis tick labels
ax.set_xlabel('wGCP objective', fontsize=10)
ax.set_yticks([])

# Plot legend
bar_patch = mpatches.Patch(label='Maximum', facecolor='whitesmoke',
                            edgecolor='k', linewidth=0.5)
blue_line = mlines.Line2D([], [], color=npj_hex[1], marker='d',
                           markersize=5, label=f'ModCell')

ax.legend(handles=[bar_patch, blue_line], loc='upper center',
          bbox_to_anchor=(0.5, 1.08), fontsize=8, ncol=2, frameon=True)

# Final adjustments
sns.despine()
# plt.tight_layout()
# plt.savefig(f'../Analysis/universal/figures/tradeoff-{solution_id}-{best_index}-horizontal-compressed.png', dpi=300, bbox_inches='tight')
plt.show()

# %%
### Cleveland Dot Plot - universal designs vs maximum across all 7 values
# 6 plotted points = universal ModCell designs (df_names)
# Maximum = max of those 6 + micro-glc best (previous_df_names.max) per product

# Compatible products: at least one universal design >= 0.5
compatible_mask = (df_names >= 0.5).any(axis=0)
compatible_cols = df_names.columns[compatible_mask]

univ_data = df_names.loc[:, compatible_cols]                          # (6, n_products)
micro_max = previous_df_names.max(axis=0).loc[compatible_cols]        # (n_products,)
all_seven = pd.concat([univ_data, micro_max.to_frame().T])            # (7, n_products)
point_max = all_seven.max(axis=0)                                     # max over all 7

sort_order = point_max.sort_values(ascending=True).index
product_names = sort_order.tolist()

design_data = univ_data.loc[:, sort_order].values.T                   # (n_products, 6)
sorted_ref = point_max.loc[sort_order].values
n_products = len(sort_order)
n_designs = design_data.shape[1]
y_positions = np.arange(n_products)

# Guide lines span all 7 values (6 universal + micro-glc max)
all_seven_sorted = np.column_stack([
    design_data,
    micro_max.loc[sort_order].values,
])

fig, ax = plt.subplots(figsize=(4.5, 11))

ax.hlines(
    y_positions,
    xmin=np.min(all_seven_sorted, axis=1),
    xmax=np.max(all_seven_sorted, axis=1),
    color='gray', alpha=0.15, linewidth=0.8,
)

for i in range(n_designs):
    ax.scatter(
        design_data[:, i], y_positions,
        color=npj_hex[6], alpha=0.5, edgecolors='none', s=15,
        label='ModCell' if i == 0 else "",
    )

ax.scatter(
    sorted_ref, y_positions,
    color=npj_hex[0], marker='d', s=25,
    label='Maximum', zorder=3, edgecolors='none',
)

ax.set_yticks(y_positions)
ax.set_yticklabels(product_names, fontsize=7)
ax.set_xlabel('wGCP objective')
ax.set_xlim((-0.05, 1.1))
ax.set_ylim(-1, n_products - 0.5)
ax.legend(loc='lower right', frameon=True, fontsize=8)

sns.despine()
# plt.subplots_adjust(left=0.42, right=0.95)
plt.tight_layout()
plt.savefig(f'../Analysis/universal/figures/cleveland_dot_plot_universal_all.png', dpi=300)
plt.show()

# %%
wgcp_weights = np.ones(len(fdf[4])) / len(fdf[4]) * 100
plt.figure(figsize=(3.5,3.5))
plt.hist(fdf[4], bins=10, weights=wgcp_weights, edgecolor='black', color=npj_hex[6], alpha=0.7)
plt.xlabel('wGCP value')
plt.ylabel('Percentage of modules (%)')
plt.ylim(0, 25)
plt.gca().yaxis.set_major_formatter(FuncFormatter(lambda y, _: f'{y:.0f}%'))
# plt.title(f'a17-b10-{best_index}')
sns.despine()
plt.tight_layout()
plt.savefig(f'../Analysis/universal/figures/wgcp_histogram-a17-b10-{best_index}.png', dpi=300)
plt.show()


# %%
def calculate_avg_distance_from_max(df, threshold=0.5):
    """
    Calculate the average distance from maximum for each design.
    
    Parameters:
    df (pd.DataFrame): DataFrame where rows are designs and columns are products
    threshold (float): Threshold to consider a product as compatible
    
    Returns:
    pd.DataFrame: DataFrame with columns ['compatibility', 'avg_distance']
    """
    # Get maximum value for each product across all designs
    max_values = df.max(axis=0)
    
    # Calculate difference from max for each design
    distance_from_max = max_values - df
    
    # Calculate average distance for each design (only for products above threshold)
    avg_distances = []
    compatibilities = []
    
    for idx in df.index:
        # Get products that are compatible (above threshold) for this design
        compatible_mask = df.loc[idx] >= threshold
        
        if compatible_mask.sum() > 0:
            # Calculate average distance only for compatible products
            # Distance for compatible products only
            avg_dist = distance_from_max.loc[idx, compatible_mask].mean()
            # avg_dist = distance_from_max.loc[idx, :].mean()
        else:
            avg_dist = np.nan
        
        avg_distances.append(avg_dist)
        compatibilities.append(compatible_mask.sum())
    
    result_df = pd.DataFrame({
        'compatibility': compatibilities,
        'avg_distance': avg_distances
    }, index=df.index)
    result_df.dropna(inplace=True)  # Drop designs with no compatible products
    return result_df

# Calculate compatibility and average distance
threshold = 0.5
result_df = calculate_avg_distance_from_max(df_names, threshold=threshold)

# Remove designs with zero compatibility
result_df_filtered = result_df[result_df['compatibility'] > 0]

print(f"Threshold: {threshold}")
print(f"Number of designs with compatibility > 0: {len(result_df_filtered)}")
print("\nSummary Statistics:")
# print(result_df_filtered.describe()) # use this if want statitics

result_df_filtered.head(10)

# %%
data = result_df_filtered['avg_distance'].dropna()

fig, ax = plt.subplots(figsize=(3, 3))

plot_df = pd.DataFrame({
    'group': ['All'] * len(data),
    'avg_distance': data
})

# Box plot
sns.boxplot(
    data=plot_df,
    x='group',
    y='avg_distance',
    ax=ax,
    width=0.5,
    showcaps=True,
    showfliers=False,
    boxprops=dict(facecolor=npj_hex[4], edgecolor='black', alpha=0.6),
    medianprops=dict(color='black', linewidth=2),
    whiskerprops=dict(color='black'),
    capprops=dict(color='black')
)

# Overlay all points without overlap
sns.swarmplot(
    data=plot_df,
    x='group',
    y='avg_distance',
    ax=ax,
    color=npj_hex[1],
    edgecolor='black',
    linewidth=1,
    size=10,
    alpha=0.8,
    zorder=3
)

ax.set_yscale('log')
ax.set_ylabel('Average tradeoff')
ax.set_xlabel('')
ax.set_xticklabels([''])
sns.despine()
plt.tight_layout()
plt.savefig(
    f'../Analysis/universal/figures/tradeoff_avg_boxplot_{solution_id}_univ_all_swarm.png',
    dpi=300,
)
plt.show()

# %%
# data = result_df_filtered['avg_distance']

# fig, ax = plt.subplots(figsize=(3, 3))

# # Box plot
# ax.boxplot(data, patch_artist=True, widths=0.5,
#            boxprops=dict(facecolor=npj_hex[4], color='black', alpha=0.6,),
#            medianprops=dict(color='black', linewidth=2),
#            whiskerprops=dict(color='black'),
#            capprops=dict(color='black'),
#            flierprops=dict(marker=''))  # Hide default outlier markers

# # Overlay individual data points with jitter
# np.random.seed()
# x = np.random.normal(1, 0.1, size=len(data))  # jitter around x=1
# ax.scatter(x, data, alpha=0.6, color=npj_hex[2], edgecolors='black', s=60, zorder=3)

# ax.set_yscale('log')  # compresses distant points; requires all values > 0
# ax.set_ylabel('Average tradeoff')
# ax.set_xticks([1])
# ax.set_xticklabels('')
# sns.despine()
# plt.tight_layout()
# plt.savefig(f'../Analysis/universal/figures/tradeoff_avg_boxplot_{solution_id}_univ_all.png', dpi=300)
# plt.show()

# %%
result_df_filtered.to_csv(f'../Analysis/universal/metrics/tradeoff_stats_{solution_id}.csv', index=True)

# %%
### import parent ecoli model
import cobra
parent_model = cobra.io.load_model('iML1515')
parent_model

# %%
frequencies = (
    df_uni_mod[df_uni_mod.columns[df_uni_mod.columns.str.endswith("(module)")]].loc[[4]].stack()                           # Collapse columns into one vertical index
    # df_uni_mod[df_uni_mod.columns[df_uni_mod.columns.str.endswith("(module)")]].loc[:].stack()
    .str.split(',')                      # Split strings by comma
    .explode()                           # Break lists into individual rows
    .str.strip()                         # Remove leading/trailing whitespace
    .replace('', pd.NA)                  # Handle any empty strings created by commas
    .dropna()                            # Drop the NaNs
    .value_counts()                      # The magic step: count occurrences
)
frequencies.head()

# %%
frequencies.loc['PPC']

# %%
## extract the deletions and details for universal design
reaction_df = pd.read_csv("../parent-model-generation/reaction_list_iML1515.csv")
del_info = pd.DataFrame(df_uni_mod.loc[4,'Deletion_id'].split(', '), columns=['Deletion'])
del_info['name'] = del_info['Deletion'].apply(lambda x: parent_model.reactions.get_by_id(x).name)
del_info['Subsystem'] = del_info['Deletion'].apply(lambda x: reaction_df.loc[reaction_df['ID'] == x, 'Subsystem'].values[0])
del_info['rxn_str'] = del_info['Deletion'].apply(lambda x: parent_model.reactions.get_by_id(x).reaction)
del_info['module_insertions'] = del_info['Deletion'].map(frequencies).fillna(0)/116
del_info


# %%
del_info.to_csv(f'../Analysis/universal/metrics/deletions_{solution_id}_univ_4.csv', index=False)

# %%
color_map = sns.color_palette("pastel", n_colors=6)

# %%
from matplotlib.colors import to_rgba
from matplotlib.patches import Patch

plot_df = (
    del_info[['Deletion', 'module_insertions', 'Subsystem']]
    .sort_values('module_insertions', ascending=True)
    .fillna({'Subsystem': 'Unknown'})
)

plot_df =plot_df[plot_df['module_insertions'] >= 0.0001]

subsystems = plot_df['Subsystem'].unique()
color_map = sns.color_palette("pastel", n_colors=len(subsystems))
color_map = {s: color_map[i % len(color_map)] for i, s in enumerate(subsystems)}

fig, ax = plt.subplots(figsize=(3.5, 3.5))
ax.barh(
    plot_df['Deletion'],
    plot_df['module_insertions'],
    color=[to_rgba(color_map[s], 0.6) for s in plot_df['Subsystem']],
    edgecolor='black',
)
ax.set_xlim(0, 1)
ax.set_ylim(-0.75, len(plot_df) - 0.25)
ax.grid(axis='x', which='major', visible=True, zorder=0, linestyle='--', linewidth=0.5, color='lightgrey')
ax.set_ylabel('Reactions in deletion set')
ax.set_xlabel('Insertion frequency')
ax.set_xticks([0, 0.25, 0.5, 0.75, 1])
# ax.legend(
#     handles=[
#         Patch(facecolor=to_rgba(color_map[s], 0.85), edgecolor='black', label=s)
#         for s in subsystems
#     ],
#     title='Subsystem',
#     bbox_to_anchor=(1.02, 1),
#     loc='upper left',
#     frameon=False,
# )
sns.despine()
plt.tight_layout()
plt.savefig(f'../Analysis/universal/figures/insertion_frequency_sussytem_colored_{solution_id}_univ_4.png', dpi=300, bbox_inches='tight')
plt.show()


# %%
### Literature hit counts (ELISER) for universal deletions
# Assumptions:
# - Lit BiGG IDs from gene_clasification_ec_number_title_grouped_v2.csv (Reaction_Group)
# - Count unique Paper_ID per deletion
# - E. coli = Organism string contains 'Escherichia coli' (case-insensitive)
# - Negative = Classification contains 'Negative'
# - Two figures: negative-only, any perturbation; each with series E. coli vs all hosts

_lit_csv = (
    '../Lit_val/ELISER-StrainDesignDB/src/03_Extract_information/'
    '04_Gene_Modification/gene_clasification_ec_number_title_grouped_v2.csv'
)
lit_df = pd.read_csv(_lit_csv)
lit_df = lit_df.dropna(subset=['Reaction_Group', 'Paper_ID']).copy()
lit_df['Organism'] = lit_df['Organism'].fillna('').astype(str)
lit_df['Classification'] = lit_df['Classification'].fillna('').astype(str)
lit_df['is_ecoli'] = lit_df['Organism'].str.contains('Escherichia coli', case=False, regex=False)
lit_df['is_negative'] = lit_df['Classification'].str.contains('Negative', case=False, regex=False)

# Reaction_Group e.g. "ALCD2x_1" or "A;B_1" -> BiGG reaction id(s)
lit_rxn = (
    lit_df.assign(Reaction_Group=lit_df['Reaction_Group'].astype(str).str.split(';'))
    .explode('Reaction_Group')
)
lit_rxn['Reaction_Group'] = lit_rxn['Reaction_Group'].str.strip()
lit_rxn['bigg_id'] = lit_rxn['Reaction_Group'].str.replace(r'_\d+$', '', regex=True)
lit_rxn = lit_rxn[lit_rxn['bigg_id'].isin(del_info['Deletion'])].copy()

deletion_order = del_info['Deletion'].tolist()


def _lit_paper_counts(df: pd.DataFrame, deletions: list[str]) -> pd.Series:
    """Unique Paper_ID count per BiGG deletion; zeros for missing."""
    counts = df.groupby('bigg_id')['Paper_ID'].nunique()
    return counts.reindex(deletions, fill_value=0).astype(int)


lit_hit_counts = pd.DataFrame({
    'Deletion': deletion_order,
    'neg_all_hosts': _lit_paper_counts(lit_rxn[lit_rxn['is_negative']], deletion_order).values,
    'neg_ecoli': _lit_paper_counts(
        lit_rxn[lit_rxn['is_negative'] & lit_rxn['is_ecoli']], deletion_order
    ).values,
    'any_all_hosts': _lit_paper_counts(lit_rxn, deletion_order).values,
    'any_ecoli': _lit_paper_counts(lit_rxn[lit_rxn['is_ecoli']], deletion_order).values,
})
lit_hit_counts = lit_hit_counts.merge(
    del_info[['Deletion', 'name', 'Subsystem']], on='Deletion', how='left'
)
lit_hit_counts.to_csv(
    f'../Analysis/universal/metrics/lit_hit_counts_{solution_id}_univ_4.csv', index=False
)
lit_hit_counts


# %%
def plot_lit_hit_grouped(
    counts_df: pd.DataFrame,
    ecoli_col: str,
    all_hosts_col: str,
    xlabel: str,
    outfile: str,
    figsize: tuple[float, float] = (4.0, 4.0),
) -> None:
    """Grouped horizontal bars: E. coli vs all hosts for each deletion."""
    plot_order = counts_df.sort_values(all_hosts_col, ascending=True)
    y = np.arange(len(plot_order))
    height = 0.38

    fig, ax = plt.subplots(figsize=figsize)
    ax.barh(
        y - height / 2,
        plot_order[all_hosts_col],
        height=height,
        color=px_palette_ant[1],
        edgecolor='black',
        label='All hosts',
    )
    ax.barh(
        y + height / 2,
        plot_order[ecoli_col],
        height=height,
        color=px_palette_ant[0],
        edgecolor='black',
        label='E. coli',
    )
    ax.set_yticks(y)
    ax.set_yticklabels(plot_order['Deletion'])
    ax.set_xlabel(xlabel)
    ax.set_ylabel('Reactions in deletion set')
    ax.set_ylim(-0.75, len(plot_order) - 0.25)
    ax.legend(frameon=False, loc='lower right')
    sns.despine()
    plt.tight_layout()
    plt.savefig(outfile, dpi=300, bbox_inches='tight')
    plt.show()


plot_lit_hit_grouped(
    lit_hit_counts[lit_hit_counts['neg_all_hosts'] > 0],
    ecoli_col='neg_ecoli',
    all_hosts_col='neg_all_hosts',
    xlabel='Literature papers (Deletions)',
    outfile=f'../Analysis/universal/figures/lit_hits_negative_{solution_id}_univ_4.png',
)

plot_lit_hit_grouped(
    lit_hit_counts[lit_hit_counts['any_all_hosts'] > 0],
    ecoli_col='any_ecoli',
    all_hosts_col='any_all_hosts',
    xlabel='Literature papers (Any perturbation)',
    outfile=f'../Analysis/universal/figures/lit_hits_any_{solution_id}_univ_4.png',
)


# %%
uni_insertion = df_uni_mod[df_uni_mod.columns[df_uni_mod.columns.str.endswith("(module)")]].loc[[4]]
uni_insertion.columns = [i.split('(module')[0] for i in uni_insertion.columns]
uni_insertion.rename(prod_id2name, axis='columns', inplace=True)
uni_insertion = uni_insertion.T
uni_insertion.columns = ['insertion']
uni_insertion['insertion_count'] = uni_insertion['insertion'].apply(lambda x: len(x.split(', ')) if isinstance(x, str) else 0)
obj_ins = uni_insertion.join(fdf).dropna(subset=['max'])
obj_ins.rename(columns={4:'wgcp'}, inplace=True)
obj_ins['retention'] = obj_ins['wgcp']/obj_ins['max']
obj_ins['tradeoff'] = obj_ins['max']-obj_ins['wgcp']
uni_insertion_count = obj_ins['insertion_count'].value_counts()/116
uni_insertion_count = uni_insertion_count.sort_index()

plt.figure(figsize=(3.5, 3.5))
plt.bar([str(i) for i in uni_insertion_count.index], uni_insertion_count.values, color=npj_hex[1], edgecolor='black', alpha=0.8)
ax = plt.gca()
# ax.set_xlim(0, 10.5)
ax.set_ylim(0, 0.30)
ax.set_xlabel('Number of insertions')
ax.set_ylabel('Frequency')
sns.despine()
plt.tight_layout()
plt.savefig(f'../Analysis/universal/figures/insertion_number_vs_frequency_{solution_id}_univ_4.png', dpi=300)
plt.show()

# %%
obj_ins['tradeoff'].describe()

# %%
# obj_ins = uni_insertion.join(fdf).dropna(subset=['max'])
# obj_ins.rename(columns={4:'wgcp'}, inplace=True)
groups = sorted(obj_ins['insertion_count'].unique())
data_by_group = [obj_ins[obj_ins['insertion_count'] == g]['wgcp'].dropna().values for g in groups]

fig, ax = plt.subplots(figsize=(4, 3))

ax.boxplot(data_by_group, flierprops=dict(marker=''))

for i, data in enumerate(data_by_group, start=1):
    ax.scatter(np.random.normal(i, 0.04, size=len(data)), data, alpha=0.5, s=30, zorder=3)

ax.set_xticks(range(1, len(groups) + 1))
ax.set_xticklabels(groups)
ax.set_ylabel('wGCP value')
ax.set_xlabel('Number of insertions')
sns.despine()
plt.tight_layout()
plt.savefig(f'../Analysis/universal/figures/insertions_vs_wgcp_boxplot_{solution_id}_univ_4.png', dpi=300)
plt.show()

# %%
plt.figure(figsize=(4, 3))
plt.scatter(obj_ins['insertion_count'], obj_ins['wgcp'], color=npj_hex[5], edgecolor='black')
ax = plt.gca()
ax.set_ylabel('wGCP value')
ax.set_xlabel('Number of insertions')
ax.set_xticks(range(1, len(groups) + 1))
sns.despine()
plt.tight_layout()
plt.savefig(f'../Analysis/universal/figures/insertions_vs_wgcp_scatter_{solution_id}_univ_4.png', dpi=300)
plt.show()

# %%
plt.figure(figsize=(4, 3))
plt.scatter(obj_ins['insertion_count'], obj_ins['tradeoff'], color=npj_hex[5], edgecolor='black')
ax = plt.gca()
ax.set_ylabel('Tradeoff')
ax.set_xlabel('Number of insertions')
ax.set_xticks(range(1, len(groups) + 1))
# ax.set_ylim(0.4, 1.2)
sns.despine()
plt.tight_layout()
plt.savefig(f'../Analysis/universal/figures/insertions_vs_tradeoff_scatter_{solution_id}_univ_4.png', dpi=300)
plt.show()

# %%
obj_ins[obj_ins['retention']>=0.9].shape[0]/116

# %%
df_pathway = pd.read_csv("/lustre/isaac24/proj/UTK0336/Modcell/Modcell_study_new/Cases/ecoli_gem_148/pathway_table_all.csv")
print(df_pathway['id'].nunique())
# df_pathway.head()

# %%
hetero_map = df_pathway[['id','hetero']].set_index('id').to_dict()['hetero']

# %%
name2prod_id = {v: k for k, v in prod_id2name.items()}
obj_ins_type = obj_ins.reset_index().rename(columns={'index':'name'})
obj_ins_type['id'] = obj_ins_type['name'].map(name2prod_id)
obj_ins_type['hetero'] = obj_ins_type['id'].map(hetero_map)
obj_ins_type['hetero'] = obj_ins_type['hetero'].apply(lambda x: 'Heterologous' if x else 'Endogenous')

groups = sorted(obj_ins_type['hetero'].unique())
data_by_group = [obj_ins_type[obj_ins_type['hetero'] == g]['retention'].dropna().values for g in groups]

fig, ax = plt.subplots(figsize=(3.5, 3))

ax.boxplot(data_by_group, flierprops=dict(marker=''), notch=True)

for i, data in enumerate(data_by_group, start=1):
    ax.scatter(np.random.normal(i, 0.04, size=len(data)), data, alpha=0.3, s=30, zorder=3)

ax.set_xticks(range(1, len(groups) + 1))
ax.set_xticklabels(groups)
ax.set_ylabel('wGCP retention')
ax.set_xlabel('Heterogeneity')
ax.set_ylim(0.5, 1.1)
sns.despine()
plt.tight_layout()
plt.savefig(f'../Analysis/universal/figures/heterogeneity_vs_retention_boxplot_{solution_id}_univ_4.png', dpi=300)
plt.show()


# %%
