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
#     display_name: gpyjp
#     language: python
#     name: gpy_jupyter
# ---

# %%
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import plotly.express as px
from plotly.colors import convert_colors_to_same_type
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
import csv
import seaborn as sns
np.set_printoptions(legacy='1.25')
sns.set_style("ticks", {'font.family': 'Arial',})
sns.set_context("notebook", font_scale=1.0)
sns.set_palette('Set2')

set2_hex = [
    '#66c2a5', '#fc8d62', '#8da0cb',  '#e78ac3', '#a6d854', '#ffd92f', '#e5c494', '#b3b3b3']
npj_hex = [
    '#E64B35', '#4DBBD5', '#00A087', '#3C5488', '#F39B7F', '#8491B4', '#91D1C2', '#DC0000', '#7E6148', '#B09C85']
px_palette = [c if c.startswith('#') else '#{:02x}{:02x}{:02x}'.format(*map(int, re.findall(r'\d+', c)[:3])) for c in px.colors.qualitative.Prism]
px_palette_pastel = [c if c.startswith('#') else '#{:02x}{:02x}{:02x}'.format(*map(int, re.findall(r'\d+', c)[:3])) for c in px.colors.qualitative.Pastel]
px_palette_ant = [c if c.startswith('#') else '#{:02x}{:02x}{:02x}'.format(*map(int, re.findall(r'\d+', c)[:3])) for c in px.colors.qualitative.Antique]

# %%
# sol_df = pd.read_csv(r'/lustre/isaac24/proj/UTK0336/Modcell/Modcell_study_new/Cases/ecoli_gem_het40/Results/modcell_het40/wGCP-4-0_400_500-nd.csv')

# sol_df['count'] =( sol_df[sol_df.columns[sol_df.columns.str.contains(r"\(objective\)")]]>=0.6).sum(axis=1)
# obj_idx = sol_df.columns.str.contains(r"\(objective\)|index|count")

# sol_df.sort_values(by='count', ascending=True, inplace=True)
# sol_df.drop_duplicates(subset=sol_df.columns[np.logical_not(obj_idx)], inplace=True, keep='last')
# sol_df['Solution index'] = [i for i in range(len(sol_df))]
# sol_df.drop(columns=['count'], inplace=True)

# sol_df['Solution index'] =  sol_df['Solution index'].map(lambda x: x + 1)
# sol_df.set_index('Solution index', inplace=True)
# print(sol_df.shape)
# sol_df.to_csv('design_wgcp-4-0.csv', index=True)

# %%
# # !python "/nfs/home/gkhan2/ModCell/modcell-hpc/tools/mc_setcover.py" /lustre/isaac24/proj/UTK0336/Modcell/Modcell_study_new/Cases/ecoli_gem_het40/min_cover/design_wgcp-4-0.csv -t=0.6 --solver='gurobi'

# %%
# # Save output to CSV using tee (shows output AND saves to file)
# # !python "/nfs/home/gkhan2/ModCell/modcell-hpc/tools/mc_setcover.py" /lustre/isaac24/proj/UTK0336/Modcell/modcell_study_sg_repeat/min_cover/design_wgcp-4-0.csv -t=0.6 --solver='gurobi' | tee setcover_results.csv

# %%
# Option 2: Save output directly to CSV (no display)
# # !python "/nfs/home/gkhan2/ModCell/modcell-hpc/tools/mc_setcover.py" /lustre/isaac24/proj/UTK0336/Modcell/modcell_study_sg_repeat/min_cover/design_wgcp-4-0.csv -t=0.6 --solver='gurobi' > setcover_results.csv

# %%
input_file = '/lustre/isaac24/proj/UTK0336/Modcell/Modcell_study_new/Cases/ecoli_gem_148/Analysis/micro-glc/results/a6_b2.csv'
case_id = input_file.split('/')[-1].replace('.csv','') 

# %%
# # Capture output and create a proper CSV with Python
# import subprocess
# import pandas as pd
# import re

# input_file = '/lustre/isaac24/proj/UTK0336/Modcell/Modcell_study_new/Cases/ecoli_gem_148/Analysis/micro-glc/results/a6_b2.csv'
# # input_file = '/lustre/isaac24/proj/UTK0336/Modcell/Modcell_study_new/Cases/ecoli_gem_148/resource_allocation/data/yield_ec/a6_b2.csv'
# case_id = input_file.split('/')[-1].replace('.csv','') 
# # Run the command and capture output
# # result = subprocess.run([
# #     'python', '/nfs/home/gkhan2/ModCell/modcell-hpc/tools/mc_setcover.py', 
# #     input_file,
# #     '-t=0.5', '--solver=gurobi', '--max_sol=100', '--tol=1e-7', '--compat_weight=False', '--objective_weight=False'
# # ], capture_output=True, text=True)

# result = subprocess.run([
#     'python', '/nfs/home/gkhan2/ModCell/modcell-hpc/tools/mc_setcover.py', 
#     input_file,
#     '-t=0.5', '--max_sol=100', '--tol=1e-6', '--solver=gurobi'
# ], capture_output=True, text=True)

# print(result.stdout)  # Display the output

# # Save stdout and stderr to log file
# with open(f"mc_setcover_run_{case_id}.log", "w") as log_file:
#     log_file.write(result.stdout)
#     log_file.write("\n--- STDERR ---\n")
#     log_file.write(result.stderr)

# print(f"Output written to mc_setcover_run_{case_id}.log")

# # Parse the results to create a proper CSV
# output_lines = result.stdout.strip().split('\n')
# covers_data = []

# for line in output_lines:
#     # Look for lines that start with '[' and contain solution indices
#     if line.strip().startswith('[') and ']' in line:
#         # Parse lines like: [35, 46, 60, 66] 	 4.0
#         parts = line.split('\t')
#         parts = [p.strip() for p in parts if p.strip()]  # Clean up whitespace
        
#         if len(parts) >= 2:
#             # Extract the solution indices
#             solution_match = re.findall(r'\[([^\]]+)\]', parts[0])
#             if solution_match:
#                 try:
#                     indices = [int(x.strip()) for x in solution_match[0].split(',')]
#                     objective_value = float(parts[-1])
#                     covers_data.append({
#                         'Solution_Indices': str(indices),
#                         'Objective_Value': objective_value,
#                         'Cover_Size': len(indices),
#                         'Index_1': indices[0] if len(indices) > 0 else None,
#                         'Index_2': indices[1] if len(indices) > 1 else None,
#                         'Index_3': indices[2] if len(indices) > 2 else None,
#                         'Index_4': indices[3] if len(indices) > 3 else None,
#                     })
#                 except (ValueError, IndexError) as e:
#                     print(f"Could not parse line: {line} - Error: {e}")
#                     continue

# # Create DataFrame and save to CSV
# if covers_data:
#     df = pd.DataFrame(covers_data)
#     df.to_csv(f'setcover_results_formatted_{case_id}.csv', index=False)
#     print(f"\nSaved {len(covers_data)} solutions to 'setcover_results_formatted_{case_id}_micro.csv'")
#     print("\nFirst few rows of the CSV:")
#     print(df.head())

# %%
sol_df = pd.read_csv(input_file)
df =  pd.read_csv(f'setcover_results_formatted_{case_id}.csv')
cover_id = 0
df.Solution_Indices = df['Solution_Indices'].apply(lambda x: x.replace('[', '').replace(']', '').replace(' ', '').split(','))

# cover_df = sol_df.loc[[int(i) for i in df['Solution_Indices'][cover_id]]]
cover_df = sol_df[sol_df['Solution index'].isin([int(i) for i in df['Solution_Indices'][cover_id]])]
# cover_df = cover_df[cover_df.columns[~cover_df.columns.str.contains(r"\(module\)")]]

# %%
print("Number of unique designs participating is all set covers:", df.Solution_Indices.explode().nunique())
raw_comp = pd.read_csv(f'.././Analysis/raw_compatibility-{case_id}.csv')

min_cover_freq = df['Solution_Indices'].explode().value_counts()/df.shape[0]
min_cover_freq = min_cover_freq.reset_index()
min_cover_freq.rename(columns={'Solution_Indices':'Solution index','count':'min_cover_freq'}, inplace=True)
min_cover_freq['Solution index'] = min_cover_freq['Solution index'].astype(int)
min_cover_freq = pd.merge(min_cover_freq, raw_comp, on='Solution index', how='inner')
min_cover_freq.columns = ['Solution index', 'min_cover_freq', 'raw_comp']
min_cover_freq['Deletion_set'] = min_cover_freq['Solution index'].apply(lambda x: sol_df[sol_df['Solution index'] == x]['Deletion_id'].values[0].split(', '))

fig = plt.figure(figsize=(4,3.5))
# min_cover_freq.plot(kind='barh', color=npj_hex[2])
plt.barh(min_cover_freq['Solution index'].astype(str), min_cover_freq['min_cover_freq'], color='royalblue', edgecolor='black', linewidth=1, alpha=0.8)
ax = plt.gca()
plt.xlabel('Frequency in all minimal covers')
plt.ylabel('Design index')
# plt.title('Frequency of Designs in Minimum Covers')
sns.despine()
plt.tight_layout()
fig.set_size_inches(4,3.5)
# plt.savefig(f'min_cover_frequency_{case_id}.png', dpi=300)
plt.show()

# %%
import seaborn as sns
import pandas as pd
import numpy as np
from scipy.cluster.hierarchy import linkage
from scipy.spatial.distance import pdist

# Build binary membership matrix directly from Solution_Indices.
covers = df['Solution_Indices'].apply(lambda x: [int(i) for i in x]).tolist()
cover_cols = [f'C{i}' for i in range(len(covers))]

# Use min_cover_freq order (already sorted by frequency from value_counts).
designs_sorted = min_cover_freq['Solution index'].astype(int).tolist()
matrix = pd.DataFrame(0, index=designs_sorted, columns=cover_cols, dtype=int)

for i, cover in enumerate(covers):
    matrix.loc[cover, f'C{i}'] = 1

# Transpose: covers as rows, designs as columns
matrix = matrix.T

# Column annotations (for designs) aligned by index
col_meta = (
    min_cover_freq[['Solution index', 'min_cover_freq', 'raw_comp']]
    .assign(**{'Solution index': lambda d: d['Solution index'].astype(int)})
    .set_index('Solution index')
    .reindex(matrix.columns)
)
freq_values = col_meta['min_cover_freq'].fillna(0).tolist()
compat_values = col_meta['raw_comp'].fillna(0).tolist()

# Normalize for color mapping
import matplotlib.colors as mcolors

freq_norm = [f/24 for f in freq_values]
compat_norm = [c/65 for c in compat_values]  # max compat = 65

freq_colors = [plt.cm.Reds(f) for f in freq_norm]
# compat_colors = [plt.cm.Oranges(c) for c in compat_norm]
compat_colors = [plt.cm.colors.LinearSegmentedColormap.from_list("", ["#ffffff", npj_hex[2]])(c) for c in compat_norm]

col_colors_df = pd.DataFrame({
    # 'Frequency': freq_colors,
    'Compat.': compat_colors
}, index=matrix.columns)

# Cluster rows (covers) by Jaccard similarity
row_dist = pdist(matrix.values, metric='jaccard')
row_linkage = linkage(row_dist, method='ward')

# Plot
g = sns.clustermap(matrix,
    row_linkage=row_linkage,    # Cluster covers by similarity
    col_cluster=False,          # Keep designs in sorted order
    cmap=['white', px_palette_pastel[5]],  # Binary colormap
    linewidths=0.5,
    linecolor='grey',
    figsize=(4, 3.5),
    col_colors=col_colors_df,
    cbar_pos=None,              # No colorbar needed for binary
    dendrogram_ratio=(0.1, 0.0),
    yticklabels=True,
    xticklabels=True
)
ax = g.ax_heatmap

# Make axis border lines visible
for side in ['left', 'bottom', 'right', 'top']:
    ax.spines[side].set_visible(True)
    ax.spines[side].set_linewidth(0.5)
    ax.spines[side].set_color('black')

# Set font size to 11
ax.tick_params(labelsize=11)
ax.xaxis.label.set_fontsize(11)
ax.yaxis.label.set_fontsize(11)

g.ax_heatmap.set_ylabel('Minimal cover sets')
g.ax_heatmap.set_xlabel('Design index')
# g.fig.suptitle('Design membership across 24 minimal covers', y=1.02)
# plt.tight_layout()
# plt.savefig(f'design_cover_heatmap_{case_id}.png', dpi=300, bbox_inches='tight')
plt.show()

# %%
import matplotlib.colors as mcolors

#  Build binary membership matrix 
covers = df['Solution_Indices'].apply(lambda x: [int(i) for i in x]).tolist()
cover_cols = [f'C{i}' for i in range(len(covers))]

designs_sorted = min_cover_freq['Solution index'].astype(int).tolist()
matrix = pd.DataFrame(0, index=designs_sorted, columns=cover_cols, dtype=int)
for i, cover in enumerate(covers):
    matrix.loc[cover, f'C{i}'] = 1
matrix = matrix.T

#  Column annotations 
col_meta = (
    min_cover_freq[['Solution index', 'min_cover_freq', 'raw_comp']]
    .assign(**{'Solution index': lambda d: d['Solution index'].astype(int)})
    .set_index('Solution index')
    .reindex(matrix.columns)
)
compat_norm = [c / 65 for c in col_meta['raw_comp'].fillna(0).tolist()]
compat_colors = [
    mcolors.LinearSegmentedColormap.from_list("", ["#ffffff", npj_hex[2]])(c)
    for c in compat_norm
]
col_colors_df = pd.DataFrame({'Compat.': compat_colors}, index=matrix.columns)

#  Cluster rows 
row_dist = pdist(matrix.values, metric='jaccard')
row_linkage = linkage(row_dist, method='ward')

col_dist = pdist(matrix.T.values, metric='jaccard')
col_linkage = linkage(col_dist, method='ward')

#  Clustermap 
g = sns.clustermap(
    matrix,
    row_linkage=row_linkage,
    col_cluster=False,
    cmap=['white', px_palette_pastel[5]],
    linewidths=0.45,
    linecolor='black',
    figsize=(4, 3.5),
    col_colors=col_colors_df,
    cbar_pos=None,
    dendrogram_ratio=(0.15, 0.1),
    yticklabels=False,
    xticklabels=True,
)

ax = g.ax_heatmap

#  Overlay dots 
row_order = g.dendrogram_row.reordered_ind
reordered_matrix = matrix.values[row_order, :]

# for row_i in range(reordered_matrix.shape[0]):
#     for col_j in range(reordered_matrix.shape[1]):
#         if reordered_matrix[row_i, col_j] == 1:
#             ax.scatter(
#                 col_j + 0.5, row_i + 0.5,
#                 s=30,
#                 color=px_palette_pastel[5],
#                 edgecolors='black',
#                 linewidths=0.4,
#                 zorder=3,
#                 clip_on=False
#             )

#  Axis borders 
for side in ['left', 'bottom', 'right', 'top']:
    ax.spines[side].set_visible(True)
    ax.spines[side].set_linewidth(0.5)
    ax.spines[side].set_color('black')

ax.tick_params(labelsize=11, left=False)
ax.set_yticks([])
ax.xaxis.label.set_fontsize(11)
ax.yaxis.label.set_fontsize(11)
ax.set_ylabel('Minimal cover sets')
ax.set_xlabel('Design index')

#  Resize col_colors row height 
# Draw first so positions are computed, then reposition
g.fig.canvas.draw()

col_colors_ax = g.ax_col_colors
pos = col_colors_ax.get_position()   # [x0, y0, width, height] in figure coords

new_height = pos.height * 2.0        #  increase multiplier to make it taller
new_y0 = pos.y0 + pos.height * 1.5 - new_height  # keep the top edge fixed

col_colors_ax.set_position([pos.x0, new_y0, pos.width, new_height])

# Remove the default "Compat." tick label on the left of col_colors
col_colors_ax.set_yticks([])
col_colors_ax.set_yticklabels([])

#  Add axis-style label to the LEFT of the col_colors bar 
# Use figure text positioned at the left edge of col_colors, vertically centered
pos_updated = col_colors_ax.get_position()
label_x = pos_updated.x0 + 0.425     # slightly left of the bar
label_y = pos_updated.y0 + pos_updated.height / 0.65  # vertically centered

g.fig.text(
    label_x, label_y,
    'Compatibility',
    ha='right',
    va='center',
    fontsize=11,
    color='black'
)

# plt.savefig(f'design_cover_heatmap_{case_id}.png', dpi=300, bbox_inches='tight')
plt.show()


# %%
# Create and save colorbar for column colors
fig, ax = plt.subplots(figsize=(2, 0.95))

# Create a colorbar using custom colormap with normalized values 0-65
norm = mcolors.Normalize(vmin=0, vmax=65)
cmap = plt.cm.colors.LinearSegmentedColormap.from_list("", ["#ffffff", npj_hex[2]])
sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
sm.set_array([])

cbar = plt.colorbar(sm, cax=ax, orientation='horizontal')
cbar.set_label('Compatibility', fontsize=11)
cbar.ax.tick_params(labelsize=11)

plt.tight_layout()
plt.savefig(f'design_compat_colorbar_{case_id}.png', dpi=300, bbox_inches='tight')
plt.show()

# %%
import numpy as np
import networkx as nx

n_covers = matrix.shape[1]
designs = matrix.index.tolist()

# 1. Find Essential Designs (appear in every cover)
row_sums = matrix.sum(axis=1)
essential = row_sums[row_sums == n_covers].index.tolist()
print("Essential (Always appear):", essential)

# Filter out essential designs for the next steps
non_essential = [d for d in designs if d not in essential]

# 2. Build a Graph of Mutually Exclusive (Interchangeable) Pairs
# We use a graph because interchangeable groups form "cliques" where every 
# design in the group is mutually exclusive with every other design in the group.
G = nx.Graph()
G.add_nodes_from(non_essential)

for i in range(len(non_essential)):
    for j in range(i + 1, len(non_essential)):
        d1 = non_essential[i]
        d2 = non_essential[j]
        
        row1 = matrix.loc[d1].values
        row2 = matrix.loc[d2].values
        
        # If dot product is 0, they NEVER appear together
        if np.dot(row1, row2) == 0:
            G.add_edge(d1, d2)

# Find all interchangeable groups (Cliques in the graph)
# We only want maximal cliques of size > 1
cliques = list(nx.find_cliques(G))
interchangeable_groups = [c for c in cliques if len(c) > 1]

# To ensure a design isn't put in multiple interchangeable groups, 
# you can greedily assign them starting from the largest group:
interchangeable_groups.sort(key=len, reverse=True)
assigned = set()
final_interchangeable = []

for group in interchangeable_groups:
    valid_members = [d for d in group if d not in assigned]
    if len(valid_members) > 1:
        final_interchangeable.append(valid_members)
        assigned.update(valid_members)

print("\nInterchangeable Groups (Never appear together):")
for i, group in enumerate(final_interchangeable, 1):
    print(f"  Group {i}: {group}")

# 3. Find The "Others" (Partial overlap, context-dependent)
# These are designs that are neither essential nor part of a strict interchangeable group
others = [d for d in non_essential if d not in assigned]
print("\nOthers (Partial/context-dependent overlap):", others)


# %%
# min_cover_freq.to_csv(f'min_cover_design_deletion_ids_{case_id}.csv', index=False)

# %%

# %%
def extract_cover_info(cover_df: "pd.DataFrame", threshold: float = 0.5) -> "pd.DataFrame":
    """Extract design/product compatibility summary from a cover table.

    Args:
        cover_df: DataFrame with one row per ModCell solution (design) and
            columns representing product objective/module scores. Values are
            wGCP values (unitless) used for compatibility decisions.
        threshold: wGCP compatibility threshold (unitless). A product is
            counted as compatible when its objective value is >= `threshold`.

    Returns:
        A DataFrame with columns:
            - Solution index (unitless identifier)
            - Deletion_id (string)
            - module_rxns (string)
            - Compatibility (int count of compatible products)
            - compatible_products (comma-separated product IDs)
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

# Apply the function to cover_df
cover_summary = extract_cover_info(cover_df=cover_df, threshold=0.5)
cover_summary.set_index('Solution index', inplace=True)
print("Cover summary:")
cover_summary

# %%
freq_cover = (
    cover_summary['Deletion_id']
    .str.split(", ", expand=False)   # Split on comma (returns lists)
    .explode()                     # Flatten lists into rows
    .str.strip()                   # Remove whitespace
    .value_counts()                # Count frequencies
)
freq_cover = pd.DataFrame(freq_cover/cover_summary.shape[0])
freq_cover

# %%
######## Verify that all products are covered ########
# Remove duplicates from the list - first split comma-separated strings, then get unique products
all_products = []
for product_string in cover_summary['compatible_products'].to_list():
    if product_string != '' and pd.notna(product_string):
        # Split by comma and strip whitespace from each product
        products = [p.strip() for p in product_string.split(',') if p.strip()]
        all_products.extend(products)

# Now get unique products
unique_products = list(set(all_products))
print(f"Total individual products found: {len(all_products)}")
print(f"Unique products: {len(unique_products)}")
# unique_products

# %%
cover_summary.to_csv(f'cover_summary_{case_id}.csv', index=True)

# %%
# --------------------------- Cytoscape CSV pipeline ---------------------------
from pathlib import Path
import re
from typing import Dict, Set, List


def _parse_precursor_ids(value: object) -> Set[str]:
    """Parse a `precursor_ids` field into a set of precursor categories.

    Args:
        value: Raw field content (unitless identifier) from the `precursor_ids` column. Expected to be either
            (a) a list-like string such as "['PFL', 'ACKr']" or
            (b) a comma-separated string such as "pyr, g3p, accoa".
            Missing/empty values are allowed.

    Returns:
        A set of trimmed precursor category strings. No units.
    """
    if value is None:
        return set()
    # Pandas often uses NaN; stringifying it gives 'nan'.
    if hasattr(value, "__class__") and str(value).strip().lower() == "nan":
        return set()

    s = str(value).strip()
    if not s:
        return set()

    # List-like: ['A', 'B']
    if s.startswith("[") and s.endswith("]"):
        tokens = re.findall(r"['\"]([^'\"]+)['\"]", s)
        if tokens:
            return {t.strip() for t in tokens if t and t.strip()}
        # Fallback: split on commas inside brackets.
        inner = s[1:-1]
        parts = [p.strip() for p in inner.split(",") if p.strip()]
        return set(parts)

    # Comma-separated or single token.
    parts = [p.strip() for p in s.split(",") if p.strip()]
    if len(parts) == 1:
        return {parts[0]}
    return set(parts)


def _parse_product_list(value: object) -> Set[str]:
    """Parse a compatible-products field into a set of product IDs.

    Args:
        value: Raw field content (unitless identifier) containing product IDs. Expected to be either a comma-
            separated string (possibly with spaces) or a list-like string.

    Returns:
        A set of trimmed product_id strings. No units.
    """
    if value is None:
        return set()
    if hasattr(value, "__class__") and str(value).strip().lower() == "nan":
        return set()

    s = str(value).strip()
    if not s:
        return set()

    if s.startswith("[") and s.endswith("]"):
        tokens = re.findall(r"['\"]([^'\"]+)['\"]", s)
        if tokens:
            return {t.strip() for t in tokens if t and t.strip()}
        inner = s[1:-1]
        parts = [p.strip() for p in inner.split(",") if p.strip()]
        return set(parts)

    # Compatibility outputs are typically comma-separated.
    parts = [p.strip() for p in s.split(",") if p.strip()]
    return set(parts)


output_dir = Path("cytoscape_input")
output_dir.mkdir(parents=True, exist_ok=True)

product_precursor_csv_path = Path("../input/pathway_table_gem148_updated.csv")
product_precursor_df = pd.read_csv(product_precursor_csv_path)

required_cols = {"id", "precursor_ids"}
missing_cols = required_cols - set(product_precursor_df.columns)
if missing_cols:
    raise ValueError(
        f"Missing columns in {product_precursor_csv_path}: {sorted(missing_cols)}."
    )

# Step 1: precursor -> products
precursor_products: Dict[str, Set[str]] = {}
product_ids_all: Set[str] = set()

for _, row in product_precursor_df.iterrows():
    pathway_product_id = str(row.get("id", "")).strip()
    if not pathway_product_id:
        continue

    precursors = _parse_precursor_ids(row.get("precursor_ids", None))
    if not precursors:
        # Keep going: a malformed/blank row shouldn't crash the whole pipeline.
        continue

    product_ids_all.add(pathway_product_id)
    for precursor in precursors:
        precursor_products.setdefault(precursor, set()).add(pathway_product_id)

union_products_from_precursors: Set[str] = set()
for ps in precursor_products.values():
    union_products_from_precursors |= ps

missing_products = product_ids_all - union_products_from_precursors
if missing_products:
    print(
        f"WARNING: {len(missing_products)} products did not map to any precursor "
        f"(showing up to 10): {sorted(list(missing_products))[:10]}"
    )

precursors_sorted = sorted(precursor_products.keys())
print(f"Unique precursor categories found in mapping: {len(precursors_sorted)}")

# Step 2: design -> compatible_products
# Use all minimal covers: start from the unique design IDs found in min_cover_freq
# (these are the 16 unique designs for the current case).
design_solution_indices = sorted(min_cover_freq["Solution index"].astype(int).unique().tolist())
print(f"Unique designs found across all minimal covers: {len(design_solution_indices)}")

obj_cols = [col for col in sol_df.columns if "(objective)" in col]
if not obj_cols:
    raise ValueError("No '(objective)' columns found in `sol_df`.")

compatible_products_by_design: Dict[int, Set[str]] = {}
for design_idx in design_solution_indices:
    design_rows = sol_df[sol_df["Solution index"] == design_idx]
    if design_rows.empty:
        raise ValueError(f"Design {design_idx} not found in `sol_df`.")

    design_row = design_rows.iloc[0]
    design_products: Set[str] = set()
    for col in obj_cols:
        value = design_row.get(col, np.nan)
        if pd.notna(value) and float(value) >= 0.5:
            product_name = col.replace("(objective)", "").strip()
            if product_name:
                design_products.add(product_name)

    compatible_products_by_design[design_idx] = design_products

# Design metadata (min_cover_freq)
min_cover_freq_indexed = min_cover_freq.copy()
min_cover_freq_indexed["Solution index"] = min_cover_freq_indexed["Solution index"].astype(int)
min_cover_freq_indexed = min_cover_freq_indexed.set_index("Solution index")

# Validate design compatibility sizes match raw_comp
for d in design_solution_indices:
    if d not in min_cover_freq_indexed.index:
        raise ValueError(f"Design {d} missing from `min_cover_freq` metadata table.")

raw_comp_mismatches: List[str] = []
for d in design_solution_indices:
    raw_comp = int(min_cover_freq_indexed.loc[d, "raw_comp"])
    n_compat = len(compatible_products_by_design.get(d, set()))
    if raw_comp != n_compat:
        raw_comp_mismatches.append(f"D{d}: raw_comp={raw_comp}, parsed_compatible_products={n_compat}")

if raw_comp_mismatches:
    print("WARNING: raw_comp mismatch for some designs (showing up to 5):")
    for msg in raw_comp_mismatches[:5]:
        print("  ", msg)

# Step 3/4: compute count/pct matrices and precursor summary
compatible_union_products: Set[str] = set()
for s in compatible_products_by_design.values():
    compatible_union_products |= s

# Node IDs
node_id_by_design: Dict[int, str] = {d: f"D{d}" for d in design_solution_indices}
node_ids_design = [node_id_by_design[d] for d in design_solution_indices]

count_df = pd.DataFrame(0, index=node_ids_design, columns=precursors_sorted, dtype=int)
pct_df = pd.DataFrame(0.0, index=node_ids_design, columns=precursors_sorted, dtype=float)

for d in design_solution_indices:
    source_node_id = node_id_by_design[d]
    design_compatible = compatible_products_by_design[d]

    for precursor in precursors_sorted:
        precursor_set = precursor_products.get(precursor, set())
        n_total = len(precursor_set)
        n_compatible = len(design_compatible & precursor_set)

        count_df.loc[source_node_id, precursor] = n_compatible
        pct_df.loc[source_node_id, precursor] = (n_compatible / n_total * 100.0) if n_total else 0.0

# precursor_summary.csv
precursor_summary_rows = []
for precursor in precursors_sorted:
    precursor_set = precursor_products[precursor]
    n_total_148 = len(precursor_set)
    n_compatible = len(precursor_set & compatible_union_products)
    n_incompatible_32 = n_total_148 - n_compatible
    pct_compatible = (n_compatible / n_total_148 * 100.0) if n_total_148 else 0.0

    precursor_summary_rows.append(
        {
            "precursor": precursor,
            "n_total_148": int(n_total_148),
            "n_compatible_116": int(n_compatible),
            "n_incompatible_32": int(n_incompatible_32),
            "pct_compatible": round(pct_compatible, 1),
        }
    )

precursor_summary_df = pd.DataFrame(precursor_summary_rows)

# Step 5/6: edges
# deletion_set_by_design uses the notebook's Deletion_set lists (already split).
deletions_set_by_design: Dict[int, List[str]] = {}
for d in design_solution_indices:
    deletion_list = min_cover_freq_indexed.loc[d, "Deletion_set"]
    if deletion_list is None or (isinstance(deletion_list, float) and pd.isna(deletion_list)):
        deletions_set_by_design[d] = []
    else:
        deletions_set_by_design[d] = [str(x).strip() for x in deletion_list if str(x).strip()]

# Responsible deletion uses Deletion_id strings; we store candidates as semicolon list.

def _responsible_deletions_for_negative_edge(
    design_idx: int, precursor: str
) -> str:
    """Infer responsible deletion(s) for a negative edge.

    Expected inputs:
        design_idx: Solution index of the current design (unitless identifier).
        precursor: Precursor category name (unitless identifier).

    Returns:
        Semicolon-separated deletion IDs, or "unknown" if no candidate.
    """
    # High-compatibility designs for this precursor.
    high_designs = [
        other_d
        for other_d in design_solution_indices
        if pct_df.loc[node_id_by_design[other_d], precursor] > 50.0
    ]

    high_deletions_union: Set[str] = set()
    for hd in high_designs:
        high_deletions_union |= set(deletions_set_by_design.get(hd, []))

    curr_deletions = deletions_set_by_design.get(design_idx, [])
    candidates = sorted(set([dlt for dlt in curr_deletions if dlt and dlt not in high_deletions_union]))
    return ";".join(candidates) if candidates else "unknown"


edges_rows = []
for d in design_solution_indices:
    source = node_id_by_design[d]
    for precursor in precursors_sorted:
        target = precursor
        n_compatible = int(count_df.loc[source, target])
        n_total = int(len(precursor_products[target]))
        pct_compatible = round(float(pct_df.loc[source, target]), 1)

        if n_compatible > 0:
            edge_type = "positive"
            responsible_deletion = ""
        else:
            edge_type = "negative"
            responsible_deletion = _responsible_deletions_for_negative_edge(d, target)

        show_edge = "FALSE"
        if pct_compatible >= 15.0:
            show_edge = "TRUE"
        elif n_compatible == 0:
            other_tradeoff = any(
                (
                    other_d != d
                    and float(pct_df.loc[node_id_by_design[other_d], target]) >= 40.0
                )
                for other_d in design_solution_indices
            )
            if other_tradeoff:
                show_edge = "TRUE"

        edges_rows.append(
            {
                "source": source,
                "target": target,
                "edge_type": edge_type,
                "n_compatible": n_compatible,
                "n_total": n_total,
                "pct_compatible": pct_compatible,
                "responsible_deletion": responsible_deletion,
                "show_edge": show_edge,
            }
        )

edges_df = pd.DataFrame(edges_rows)

# Step 7: nodes.csv
# Use the plan's grouping for these specific 16 designs.
expected_essential = {75, 103, 1116, 737}
expected_group_a = {809, 422}
expected_group_b = {472, 625, 66, 1048}
expected_group_c = {1460, 18, 44, 605, 54, 227}
expected_all = expected_essential | expected_group_a | expected_group_b | expected_group_c

if set(design_solution_indices) != expected_all:
    print(
        "WARNING: design solution indices differ from the plan's expected set.\n"
        f"  found: {design_solution_indices}\n"
        f"  expected: {sorted(list(expected_all))}"
    )

# Precompute n values for group_label strings.
label_by_group = {
    "Essential": f"Essential",
    "Group_A": f"Acetate/MDH (n={len(expected_group_a)})",
    "Group_B": f"FUM/THD2pp (n={len(expected_group_b)})",
    "Group_C": f"PPC/ATPS4rpp/POR5 (n={len(expected_group_c)})",
}


def _design_group(solution_idx: int) -> str:
    """Return the plan group name for a design solution index.

    Args:
        solution_idx: Design solution index (unitless identifier).

    Returns:
        Plan group name string (one of `Essential`, `Group_A`, `Group_B`, `Group_C`, or empty).
    """
    if solution_idx in expected_essential:
        return "Essential"
    if solution_idx in expected_group_a:
        return "Group_A"
    if solution_idx in expected_group_b:
        return "Group_B"
    if solution_idx in expected_group_c:
        return "Group_C"
    return ""


nodes_rows = []
for d in design_solution_indices:
    freq = float(min_cover_freq_indexed.loc[d, "min_cover_freq"])
    raw_comp = int(min_cover_freq_indexed.loc[d, "raw_comp"])
    deletions = deletions_set_by_design.get(d, [])
    deletions_list = ";".join([x for x in deletions if x])

    group = _design_group(d)
    group_label = label_by_group.get(group, "") if group else ""

    nodes_rows.append(
        {
            "id": node_id_by_design[d],
            "node_type": "design",
            "group": group,
            "group_label": group_label,
            "frequency": freq,
            "frequency_count": int(round(freq * 24)),
            "compatibility": raw_comp,
            "n_products": "",
            "n_products_total": "",
            "deletions_list": deletions_list,
        }
    )

for precursor in precursors_sorted:
    precursor_set = precursor_products[precursor]
    n_total_148 = int(len(precursor_set))
    n_compatible_116 = int(len(precursor_set & compatible_union_products))

    nodes_rows.append(
        {
            "id": precursor,
            "node_type": "precursor",
            "group": "",
            "group_label": "",
            "frequency": "",
            "frequency_count": "",
            "compatibility": "",
            "n_products": n_compatible_116,
            "n_products_total": n_total_148,
            "deletions_list": "",
        }
    )

nodes_df = pd.DataFrame(nodes_rows)

# Save outputs
nodes_df.to_csv(output_dir / "nodes.csv", index=False, encoding="utf-8")
edges_df.to_csv(output_dir / "edges.csv", index=False, encoding="utf-8")
precursor_summary_df.to_csv(output_dir / "precursor_summary.csv", index=False, encoding="utf-8")
count_df.to_csv(output_dir / "design_precursor_count_matrix.csv", index=True, encoding="utf-8")
pct_df.to_csv(output_dir / "design_precursor_pct_matrix.csv", index=True, encoding="utf-8")

print(f"Cytoscape CSVs written to: {output_dir.resolve()}")

# Verification checks (per plan)
# 1-2) node existence for edges
node_ids_set = set(nodes_df["id"].astype(str).str.strip())

if not edges_df["source"].astype(str).str.strip().map(lambda x: x in node_ids_set).all():
    raise AssertionError("Verification failed: some edges `source` ids are missing from nodes.csv")

if not edges_df["target"].astype(str).str.strip().map(lambda x: x in node_ids_set).all():
    raise AssertionError("Verification failed: some edges `target` ids are missing from nodes.csv")

# 3-4) expected row counts
expected_nodes = len(design_solution_indices) + len(precursors_sorted)
expected_edges = len(design_solution_indices) * len(precursors_sorted)

if len(nodes_df) != expected_nodes:
    raise AssertionError(f"Verification failed: nodes.csv row count {len(nodes_df)} != expected {expected_nodes}")

if len(edges_df) != expected_edges:
    raise AssertionError(
        f"Verification failed: edges.csv row count {len(edges_df)} != expected {expected_edges}"
    )

# 7) no duplicate source-target
if edges_df.duplicated(subset=["source", "target"]).any():
    raise AssertionError("Verification failed: duplicate source-target pairs detected in edges.csv")

# 5) design total compat count constraint
for d in design_solution_indices:
    source = node_id_by_design[d]
    design_total_n = int(count_df.loc[source, :].sum())
    raw_comp = int(min_cover_freq_indexed.loc[d, "raw_comp"])
    if design_total_n < raw_comp:
        raise AssertionError(
            f"Verification failed: design {d} sum(n_compatible across precursors)={design_total_n} < raw_comp={raw_comp}"
        )

# 6) precursor upper bound
for precursor in precursors_sorted:
    n_total = len(precursor_products[precursor])
    max_n_compatible = int(count_df[precursor].max())
    if max_n_compatible > n_total:
        raise AssertionError(
            f"Verification failed: precursor {precursor} max(n_compatible)={max_n_compatible} > n_total={n_total}"
        )

print("Cytoscape CSV verification passed.")

# %%
# Find unique products
df = pd.read_csv(f'cover_summary_{case_id}.csv')

# methods
def get_set(x, column='compatible_products'):
    products_str = df[column][x]
    if pd.isna(products_str) or products_str.strip() == '':
        return set()
    return set([p.strip() for p in products_str.split(',') if p.strip()])

for idx,row in df.iterrows():
    curr =  get_set(idx)
    others = [get_set(idx2) for idx2,row in df.iterrows() if idx2 != idx]
    unique = curr.difference(*others)
    print('Design',row['Solution index'], 'unique:', unique)

# %%
# Plot UpSet plot instead of Venn diagram

# get list of sets
sets = [get_set(idx) for idx,row in df.iterrows()]
set_labels = [f"Design {row['Solution index']}" for idx,row in df.iterrows()]

# Create all unique products across all sets
all_products = set()
for s in sets:
    all_products.update(s)

import upsetplot
from matplotlib import pyplot as plt

# Create membership DataFrame for UpSet plot
membership_data = []
for product in sorted(all_products):
    membership_row = {}
    for i, (label, design_set) in enumerate(zip(set_labels, sets)):
        membership_row[label] = product in design_set
    membership_row['product'] = product
    membership_data.append(membership_row)

membership_df = pd.DataFrame(membership_data)

# Set the design columns as the index (MultiIndex with boolean values)
design_cols = [col for col in membership_df.columns if col.startswith('Design')]
membership_df = membership_df.set_index(design_cols)

# Create the Series for UpSet plot - count of products for each intersection
# Group by the MultiIndex and count the products in each group
upset_data = membership_df.groupby(level=design_cols).size()

# Set font sizes before creating the plot
plt.rcParams['font.size'] = 8  # Base font size
plt.rcParams['axes.labelsize'] = 8  # Axis labels
plt.rcParams['axes.titlesize'] = 8  # Title
plt.rcParams['xtick.labelsize'] = 8  # X-axis tick labels
plt.rcParams['ytick.labelsize'] = 8  # Y-axis tick labels

# Create UpSet plot with sorted bars (largest to smallest)
# upsetplot.plot returns a dictionary of axes, we need to get the figure from matplotlib
upsetplot.plot(upset_data, sort_by='cardinality', show_counts=True, 
               facecolor=set2_hex[0],
               element_size=20,  # Control the size of intersection dots
               show_percentages=False)

# Adjust figure size - get the current figure
fig = plt.gcf()
fig.set_size_inches(9, 5)

# plt.title('Product Overlap Across Design Solutions', fontsize=14, pad=20)
plt.tight_layout()
plt.savefig(f'upset_plot_{case_id}_micro-glc.png', dpi=300, bbox_inches='tight')
plt.show()

# # Print some summary statistics
# print(f"\nTotal products: {len(all_products)}")
# print(f"Number of designs: {len(sets)}")
# for i, (label, design_set) in enumerate(zip(set_labels, sets)):
#     print(f"{label}: {len(design_set)} products")

# %%
import networkx as nx
from matplotlib.patches import Ellipse

# Create a bipartite network: designs and deletions
G = nx.Graph()

# Add nodes for designs and deletions
design_nodes = []
deletion_nodes = []

# Define deletion function if not already defined
def get_deletion_set(x: int, column: str = 'Deletion_id') -> set[str]:
    """Extract a deletion ID set for a design row.

    Args:
        x: Row index within `df` (unitless identifier).
        column: Column name containing the deletion identifier string
            (comma-separated; unitless).

    Returns:
        Set of deletion IDs (strings). No units.
    """
    if 'Deletion_id' in df.columns:
        deletion_str = df[column][x]
        if pd.isna(deletion_str) or deletion_str.strip() == '' or deletion_str == 'N/A':
            return set()
        return set([d.strip() for d in str(deletion_str).split(',') if d.strip()])
    else:
        # If no Deletion_id column, return empty set for now
        return set()

# Get all unique deletions across all designs first
all_deletions = set()
for idx, row in df.iterrows():
    deletion_set = get_deletion_set(idx)
    all_deletions.update(deletion_set)

# Add design nodes
for idx, row in df.iterrows():
    design_label = f"{row['Solution index']}"
    design_nodes.append(design_label)
    G.add_node(design_label, node_type='design')

# Add deletion nodes
for deletion in sorted(all_deletions):
    deletion_nodes.append(deletion)
    G.add_node(deletion, node_type='deletion')

# Add edges between designs and their deletions
for idx, row in df.iterrows():
    design_label = f"{row['Solution index']}"
    deletion_set = get_deletion_set(idx)
    for deletion in deletion_set:
        G.add_edge(design_label, deletion)

# print(f"Network created with:")
# print(f"  - Design nodes: {design_nodes}")
# print(f"  - Deletion nodes: {deletion_nodes}")
# print(f"  - Graph has {G.number_of_nodes()} nodes and {G.number_of_edges()} edges")

# Circular layout with compatibility information
plt.figure(figsize=(4.5, 4.5))
ax = plt.gca()

# Define missing functions for deletion analysis
def get_deletion_set(x: int, column: str = 'Deletion_id') -> set[str]:
    """Extract a deletion ID set for a design row.

    Args:
        x: Row index within `df` (unitless identifier).
        column: Column name containing the deletion identifier string
            (comma-separated; unitless).

    Returns:
        Set of deletion IDs (strings). No units.
    """
    if 'Deletion_id' in df.columns:
        deletion_str = df[column][x]
        if pd.isna(deletion_str) or deletion_str.strip() == '' or deletion_str == 'N/A':
            return set()
        return set([d.strip() for d in str(deletion_str).split(',') if d.strip()])
    else:
        # If no Deletion_id column, return empty set for now
        return set()

# Get all unique deletions across all designs
all_deletions = set()
for idx, row in df.iterrows():
    deletion_set = get_deletion_set(idx)
    all_deletions.update(deletion_set)

# Create circular layout
# pos_circular = nx.circular_layout(G, scale=1)
# pos_circular = nx.bipartite_layout(G, scale=1)
pos_circular = nx.shell_layout(G, scale=1)

# Draw deletion nodes (smaller, outer ring gets more space)
nx.draw_networkx_nodes(G, pos_circular, nodelist=deletion_nodes, 
                      node_color=set2_hex[1], node_size=1000, 
                      node_shape='o', alpha=1, edgecolors='black', linewidths=1)

# nx.draw_networkx_edges(G, pos_circular, alpha=0.8, width=1.5, edge_color='gray', 
#                        connectionstyle='arc3,rad=0.1')

# Draw deletion nodes as horizontal ovals
# for node in deletion_nodes:
#     x, y = pos_circular[node]
#     oval = Ellipse((x, y), width=0.35, height=0.1,
#                    facecolor=set2_hex[1], edgecolor='black',
#                    linewidth=1, alpha=0.7, zorder=3)
#     ax.add_patch(oval)



# Draw design nodes (larger, inner positions)
nx.draw_networkx_nodes(G, pos_circular, nodelist=design_nodes, 
                      node_color=set2_hex[0], node_size=1000, 
                      node_shape='o', alpha=1, edgecolors='black', linewidths=1)

# Draw edges
nx.draw_networkx_edges(G, pos_circular, alpha=0.8, width=1.5, edge_color='gray')

# Add node labels
nx.draw_networkx_labels(G, pos_circular, font_size=9)

# Add compatibility information above each design node
# for design in design_nodes:
#     if design in pos_circular:
#         # Extract design index to get compatibility
#         design_idx = int(design.split(' ')[1])  # Extract number from "Design X"
        
#         # Find the row with this solution index
#         matching_rows = df[df['Solution index'] == design_idx]
#         if not matching_rows.empty:
#             compatibility = matching_rows.iloc[0]['Compatibility']
            
#             # Position compatibility label above the design node
#             x, y = pos_circular[design]
#             offset_y = 0.25  # Move text above the node
            
#             plt.text(x, y + offset_y, f'Comp: {compatibility}', 
#                     ha='center', va='bottom', fontsize=10, color='black',
#                     bbox=dict(boxstyle="round,pad=0.2", facecolor='white', alpha=0.7))

# plt.title('Circular Network Layout with Compatibility Information', fontsize=14, pad=30)

# Create legend
from matplotlib.lines import Line2D
legend_elements = [
    Line2D([0], [0], marker='o', color='w', markerfacecolor=set2_hex[0], 
           markersize=10, alpha=0.9, label='Design Index', markeredgecolor='black'),
    Line2D([0], [0], marker='s', color='w', markerfacecolor=set2_hex[1], 
           markersize=8, alpha=0.9, label='Gene Deletions', markeredgecolor='black')
]
plt.legend(handles=legend_elements, loc='upper left', fontsize=9) #bbox_to_anchor=(1.05, 1), fontsize=10)

plt.axis('off')
plt.tight_layout()
plt.savefig(f'circular_network_with_compatibility_{case_id}.png', dpi=300, bbox_inches='tight')
plt.show()



# %%
# Check what's in design_nodes and deletion_nodes
print("design_nodes contains:", design_nodes)
print("deletion_nodes contains:", deletion_nodes)
print("Graph G has", G.number_of_nodes(), "nodes and", G.number_of_edges(), "edges")

# %%
# Visualize module reactions from cover_summary
import re
from collections import Counter

# Read the cover summary
df_summary = pd.read_csv(f'cover_summary_{case_id}.csv')

# Extract all module reactions
all_module_reactions = []

for idx, row in df_summary.iterrows():
    module_rxns_str = row['module_rxns']
    
    if pd.notna(module_rxns_str) and module_rxns_str.strip() != '':
        # Split by comma to get individual product(reactions) entries
        entries = [entry.strip() for entry in module_rxns_str.split(',') if entry.strip()]
        
        for entry in entries:
            # Extract reactions from parentheses
            # Pattern: product_name(reaction1, reaction2, ...)
            match = re.search(r'\((.*?)\)', entry)
            if match:
                reactions_str = match.group(1)
                # Split by comma if multiple reactions in parentheses
                reactions = [r.strip() for r in reactions_str.split(',') if r.strip()]
                all_module_reactions.extend(reactions)

# Count frequency of each reaction
reaction_counts = Counter(all_module_reactions)

# Create DataFrame for plotting
reaction_df = pd.DataFrame(reaction_counts.items(), columns=['Reaction', 'Frequency'])
reaction_df = reaction_df.sort_values('Frequency', ascending=True)

print(f"Total module reactions found: {len(all_module_reactions)}")
print(f"Unique module reactions: {len(reaction_counts)}")
print(f"\nTop 10 most frequent reactions:")
print(reaction_df.head(10))

# Create bar plot
fig, ax = plt.subplots(figsize=(3, 3))

# Plot top 20 reactions
top_n = min(20, len(reaction_df))
plot_df = reaction_df.head(top_n)

bars = ax.barh(range(len(plot_df)), plot_df['Frequency'], 
               color=npj_hex[1], edgecolor='black', linewidth=1)

# Customize plot
ax.set_yticks(range(len(plot_df)))
ax.set_yticklabels(plot_df['Reaction'], fontsize=9)
ax.set_xlabel('Frequency', fontsize=11)
ax.set_ylabel('Module Reactions', fontsize=11)
# ax.set_title(f'Top {top_n} Most Frequent Module Reactions', fontsize=12, fontweight='bold')

# Grid and styling
ax.grid(axis='x', alpha=0.3, linestyle='--')
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)

plt.tight_layout()
plt.savefig(f'module_reactions_frequency_{case_id}.png', dpi=300, bbox_inches='tight')
plt.show()

# Create a summary table showing which designs use which reactions
print("\n" + "="*70)
print("Module Reactions by Design:")
print("="*70)

for idx, row in df_summary.iterrows():
    design_idx = row['Solution index']
    module_rxns_str = row['module_rxns']
    
    if pd.notna(module_rxns_str) and module_rxns_str.strip() != '':
        # Extract unique reactions for this design
        design_reactions = set()
        entries = [entry.strip() for entry in module_rxns_str.split(',') if entry.strip()]
        
        for entry in entries:
            match = re.search(r'\((.*?)\)', entry)
            if match:
                reactions_str = match.group(1)
                reactions = [r.strip() for r in reactions_str.split(',') if r.strip()]
                design_reactions.update(reactions)
        
        print(f"\nDesign {design_idx}: {len(design_reactions)} unique reactions")
        print(f"  Reactions: {', '.join(sorted(design_reactions))}")

# %%
# Create Escher map with highlighted module reactions
import escher
from escher import Builder
import cobra

# Load E. coli model
model = cobra.io.load_model('iML1515')

# Get all module reactions from cover_summary
df_summary = pd.read_csv(f'cover_summary_{case_id}.csv')

# Extract all unique module reactions
all_module_reactions = []
for idx, row in df_summary.iterrows():
    module_rxns_str = row['module_rxns']
    
    if pd.notna(module_rxns_str) and module_rxns_str.strip() != '':
        entries = [entry.strip() for entry in module_rxns_str.split(',') if entry.strip()]
        
        for entry in entries:
            match = re.search(r'\((.*?)\)', entry)
            if match:
                reactions_str = match.group(1)
                reactions = [r.strip() for r in reactions_str.split(',') if r.strip()]
                all_module_reactions.extend(reactions)

# Get unique reactions
unique_module_rxns = list(set(all_module_reactions))
print(f"Found {len(unique_module_rxns)} unique module reactions")

# Define reactions to exclude (biomass, transport, exchange, etc.)
exclude_keywords = ['biomass', 'BIOMASS', 'EX_', 'DM_', 'sink', 'SINK', 'demand', 'DEMAND']

# Define reactions to keep (central carbon, energy, transhydrogenase)
keep_pathways = [
    # Glycolysis
    'GLCpts', 'PGI', 'PFK', 'FBA', 'TPI', 'GAPD', 'PGK', 'PGM', 'ENO', 'PYK',
    # TCA cycle
    'CS', 'ACONTa', 'ACONTb', 'ICDHyr', 'AKGDH', 'SUCOAS', 'SUCD1i', 'FUM', 'MDH',
    # Pentose phosphate pathway
    'G6PDH2r', 'PGL', 'GND', 'RPI', 'RPE', 'TKT1', 'TKT2', 'TALA',
    # Gluconeogenesis
    'FBP', 'PPS', 'PPCK',
    # Pyruvate metabolism
    'PDH', 'PFL', 'LDH_D', 'PPC', 'PPCK', 'ME1', 'ME2',
    # Electron transport chain & ATP synthesis
    'NADH16', 'NADH17', 'NADH18', 'CYTBD', 'CYTBDpp', 'ATPS4rpp', 'ATPM',
    'NADH5', 'NADH6', 'NADH7', 'NADH8', 'NADH9', 'NADH10',
    # Transhydrogenase
    'THD2', 'NADTRHD',
    # NAD/NADP metabolism
    'NADPPPS', 'NADS1', 'NNDPR',
]

# Create reaction data for Escher (color and size)
reaction_data = {}

for rxn_id in unique_module_rxns:
    # Check if reaction should be excluded
    if any(keyword in rxn_id for keyword in exclude_keywords):
        continue
        
    if rxn_id in [r.id for r in model.reactions]:
        # Count frequency and make module reactions larger
        frequency = all_module_reactions.count(rxn_id)
        # Use higher values to make reactions more prominent
        reaction_data[rxn_id] = frequency * 10  # Multiply to increase visibility

print(f"Matched {len(reaction_data)} reactions to the model (after filtering)")

# Try different map names - using e_coli_core maps which are more commonly available
try:
    # Option 1: Try e_coli_core.Core metabolism
    builder = Builder(
        map_name='e_coli_core.Core metabolism',
        model=model,
        reaction_data=reaction_data,
        reaction_scale=[
            {'type': 'min', 'color': '#f0f0f0', 'size': 12},
            {'type': 'median', 'color': npj_hex[4], 'size': 20},
            {'type': 'max', 'color': npj_hex[0], 'size': 30}
        ],
        reaction_styles=['color', 'size', 'abs', 'text'],
        reaction_no_data_color='#e8e8e8',
        reaction_no_data_size=3,
        # Hide biomass and other non-central metabolism reactions
        hide_secondary_metabolites=True,
        # Increase font sizes
        label_size=20,  # Metabolite label font size
        reaction_label_size=16,  # Reaction label font size
    )
    print("Using 'e_coli_core.Core metabolism' map")
except Exception as e:
    print(f"Could not load e_coli_core map: {e}")
    
    # Option 2: Create builder without a specific map (will create empty canvas)
    try:
        builder = Builder(
            model=model,
            reaction_data=reaction_data,
            reaction_scale=[
                {'type': 'min', 'color': '#f0f0f0', 'size': 12},
                {'type': 'median', 'color': npj_hex[4], 'size': 20},
                {'type': 'max', 'color': npj_hex[0], 'size': 30}
            ],
            reaction_styles=['color', 'size', 'abs', 'text'],
            reaction_no_data_color='#e8e8e8',
            reaction_no_data_size=3,
            # Increase font sizes
            label_size=20,  # Metabolite label font size
            reaction_label_size=16,  # Reaction label font size
        )
        print("Created builder without predefined map")
    except Exception as e2:
        print(f"Error creating builder: {e2}")
        builder = None

if builder:
    # Save the map as HTML
    builder.save_html(f'escher_map_module_reactions_{case_id}.html')
    print(f"\nEscher map saved to: escher_map_module_reactions_{case_id}.html")
    
    # Save the map as PNG with higher resolution
    try:
        builder.save_png(f'escher_map_module_reactions_{case_id}.png', dpi=300)
        print(f"Escher map saved as PNG: escher_map_module_reactions_{case_id}.png")
    except Exception as e:
        print(f"Could not save as PNG: {e}")
        print("You can open the HTML file and take a screenshot, or use browser tools to save as image")
    
    print("Module reactions are displayed in bold and larger size")
    print("Non-module reactions are shown in light gray and smaller size")
    print("\nNote: To adjust font sizes in the HTML file:")
    print("  1. Open the HTML file in a web browser")
    print("  2. Click on 'Settings' (gear icon)")
    print("  3. Adjust 'Reaction label size' and 'Metabolite label size' sliders")

# Print summary of reactions by pathway
print("\n" + "="*70)
print("Module Reactions Summary:")
print("="*70)
print(f"Total reactions: {len(all_module_reactions)}")
print(f"Unique reactions: {len(unique_module_rxns)}")
print(f"Reactions in model: {len(reaction_data)}")
print(f"Reactions not in model: {len(set(unique_module_rxns) - set(reaction_data.keys()))}")

# Show which reactions are not in the model
missing_rxns = set(unique_module_rxns) - set(reaction_data.keys())
if missing_rxns:
    print(f"\nReactions not found in model:")
    for rxn in sorted(missing_rxns):
        print(f"  - {rxn}")

# Create a detailed table showing reaction frequencies
reaction_freq_df = pd.DataFrame(
    [(rxn, all_module_reactions.count(rxn)) for rxn in unique_module_rxns],
    columns=['Reaction_ID', 'Frequency']
).sort_values('Frequency', ascending=False)

print("\nTop 20 reactions by frequency:")
print(reaction_freq_df.head(20).to_string(index=False))

# Save reaction frequency table
reaction_freq_df.to_csv(f'module_reaction_frequencies_{case_id}.csv', index=False)
print(f"\nReaction frequencies saved to: module_reaction_frequencies_{case_id}.csv")

# Alternative: Print available maps from Escher
print("\n" + "="*70)
print("Available Escher Maps:")
print("="*70)
try:
    from escher import list_available_maps
    available_maps = list_available_maps()
    print(f"Found {len(available_maps)} available maps:")
    for map_info in available_maps[:10]:  # Show first 10
        print(f"  - {map_info}")
except Exception as e:
    print(f"Could not list available maps: {e}")
    print("Common map names to try:")
    print("  - e_coli_core.Core metabolism")
    print("  - iJO1366.Central metabolism")
    print("  - RECON1.Glycolysis")

# %% [markdown]
# # Batch Processing: Calculate Min Cover for All CSV Files
#
# Use the helper script to process all CSV files and generate a summary dataframe with alpha, beta, and min_cover.

# %%
base_path = "/lustre/isaac24/proj/UTK0336/Modcell/Modcell_study_new/Cases/ecoli_gem_148"

# %%
# Import the helper module
import sys
import os
base_path = "/lustre/isaac24/proj/UTK0336/Modcell/Modcell_study_new/Cases/ecoli_gem_148"
sys.path.insert(0, os.path.join(base_path, 'Codes', 'helper'))
from calc_min_cover import process_folder

# Process all CSV files in the results folder
results_folder = os.path.join(base_path, 'Analysis/micro-glc/results')
min_cover_df = process_folder(
    folder_path=results_folder, 
    threshold=0.5,
    mc_setcover_path='/nfs/home/gkhan2/ModCell/modcell-hpc/tools/mc_setcover.py',
    solver='gurobi',
    max_sol=1,
    tol=1e-8,
    verbose=True,
    save_logs=True,
    log_dir=os.path.join(base_path, 'min_cover', 'logs')
)

# Display the results (only alpha, beta, min_cover columns)
print(f"\nProcessed {len(min_cover_df)} files")
print(f"Successful: {len(min_cover_df[min_cover_df['success']==True])}")
print(f"Failed: {len(min_cover_df[min_cover_df['success']==False])}")

print("\nMin Cover Summary (first 10 rows):")
display(min_cover_df[['alpha', 'beta', 'min_cover']].head(10))

# Save results
output_path = os.path.join(base_path, 'min_cover', 'min_cover_summary_micro_glc.csv')
min_cover_df.to_csv(output_path, index=False)
print(f"\nFull results saved to: {output_path}")

# Save simplified version
simple_output = os.path.join(base_path, 'min_cover', 'min_cover_summary_simple_micro_glc.csv')
min_cover_df[['alpha', 'beta', 'min_cover']].to_csv(simple_output, index=False)
print(f"Simplified results saved to: {simple_output}")

# %%
min_cover_df = pd.read_csv(os.path.join("min_cover_summary_micro_glc.csv"))
min_cover_df    

# %%
# Analyze products covered by each min cover solution
# Process each CSV file to extract product coverage information

products_df_list = []
results_folder = os.path.join(base_path, 'Analysis/micro-glc/results')
min_cover_df = pd.read_csv(os.path.join(base_path, "min_cover/min_cover_summary_micro_glc.csv"))
min_cover_df.solution_indices = min_cover_df.solution_indices.apply(lambda x: eval(x))

for idx, row in min_cover_df[min_cover_df['success']==True].iloc[:].iterrows():
    alpha = row['alpha']
    beta = row['beta']
    min_cover = row['min_cover']
    
    # Reconstruct CSV file path from alpha and beta
    csv_file = os.path.join(results_folder, f'a{int(alpha)}_b{int(beta)}.csv')
    
    print(f"Processing a{int(alpha)}_b{int(beta)} (alpha={alpha}, beta={beta}, min_cover={min_cover})...")
    
    # Read the solution file
    sol_df = pd.read_csv(csv_file)
    
    # Read the setcover results
    setcover_indices = row['solution_indices']

    cover_df = sol_df[sol_df['Solution index'].isin([int(i) for i in setcover_indices])]
    
    # Extract cover information using the same function as cell 9
    cover_summary = extract_cover_info(cover_df=cover_df, threshold=0.5)
    
    # Count unique products covered
    all_products = []
    for product_string in cover_summary['compatible_products'].to_list():
        if product_string != '' and pd.notna(product_string):
            products = [p.strip() for p in product_string.split(',') if p.strip()]
            all_products.extend(products)
    
    unique_products = list(set(all_products))
    total_products_covered = len(unique_products)
    
    print(f"  Min cover size: {min_cover}, Products covered: {total_products_covered}")
    
    # Store results
    products_df_list.append({
        'alpha': alpha,
        'beta': beta,
        'min_cover': min_cover,
        'total_products_covered': total_products_covered,
        'unique_products': unique_products
    })

# Create DataFrame with product coverage information
products_df = pd.DataFrame(products_df_list)

print("\n" + "="*70)
print("Product Coverage Summary:")
print("="*70)
display(products_df[['alpha', 'beta', 'min_cover', 'total_products_covered']].head(20))

# Save results
output_with_products = os.path.join(base_path, 'min_cover', 'min_cover_with_products_micro_glc.csv')
products_df.to_csv(output_with_products, index=False)
print(f"\nResults with product coverage saved to: {output_with_products}")

# %%

# %%

# %%
# Visualize min cover across different alpha and beta values
min_cover_df = pd.read_csv("min_cover_summary_micro_glc.csv")
successful_df = min_cover_df[min_cover_df['success']==True]

if len(successful_df) > 0:
    fig, ax = plt.subplots(figsize=(3.75, 3))
    
    # Create a pivot table for heatmap
    pivot_data = successful_df.pivot(index='beta', columns='alpha', values='min_cover')
    
    # Create heatmap
    sns.heatmap(pivot_data, annot=True, fmt='.0f', cmap='Reds', 
                cbar_kws={'label': 'Min Cover'}, linewidths=0.5, ax=ax,
                annot_kws={"fontsize": 10})
    
    ax.set_xlabel('Alpha')
    ax.set_ylabel('Beta')
    # ax.set_title('Minimum Cover Heatmap (Threshold = 0.5)', fontsize=14, fontweight='bold')
    
    plt.tight_layout()
    plt.savefig(os.path.join('min_cover_heatmap.png'), dpi=300, bbox_inches='tight')
    plt.show()
    
    # Summary statistics by alpha
    print("\nSummary by Alpha:")
    print(successful_df.groupby('alpha')['min_cover'].describe())
    
    print("\nSummary by Beta:")
    print(successful_df.groupby('beta')['min_cover'].describe())
else:
    print("No successful results to visualize")

# %%
# Visualize min cover across different alpha and beta values
successful_df =  pd.read_csv('min_cover_with_products_micro_glc.csv')

if len(successful_df) > 0:
    fig, ax = plt.subplots(figsize=(3.75, 3))
    
    # Create a pivot table for heatmap
    pivot_data = successful_df.pivot(index='beta', columns='alpha', values='total_products_covered')
    
    # Create heatmap
    sns.heatmap(pivot_data, annot=True, fmt='.0f', cmap='Reds', 
                cbar_kws={'label': 'total_products_covered'}, linewidths=0.5, ax=ax,
                annot_kws={"fontsize": 10})

    ax.set_xlabel('Alpha')
    ax.set_ylabel('Beta')
    # ax.set_title('Product coverage Heatmap (Threshold = 0.5)', fontsize=14, fontweight='bold')
    
    plt.tight_layout()
    plt.savefig('product_coverage_heatmap.png', dpi=300,)
    plt.show()
    
    # Summary statistics by alpha
    print("\nSummary by Alpha:")
    print(successful_df.groupby('alpha')['total_products_covered'].describe())

    print("\nSummary by Beta:")
    print(successful_df.groupby('beta')['total_products_covered'].describe())
else:
    print("No successful results to visualize")

# %%
successful_df.head()

# %%
# Visualize min cover across different alpha and beta values
successful_df =  pd.read_csv('min_cover_with_products_micro_glc.csv')
successful_df['product_per_deletion_set'] = successful_df['total_products_covered']/successful_df['min_cover']

if len(successful_df) > 0:
    fig, ax = plt.subplots(figsize=(3.75, 3))
    
    # Create a pivot table for heatmap
    pivot_data = successful_df.pivot(index='beta', columns='alpha', values='product_per_deletion_set')
    
    # Create heatmap
    sns.heatmap(pivot_data, annot=True, fmt='.0f', cmap='Reds', 
                cbar_kws={'label': 'Product covered\nper deletion set'}, linewidths=0.5, ax=ax,
                annot_kws={"fontsize": 10})

    ax.set_xlabel('Alpha')
    ax.set_ylabel('Beta')
    # ax.set_title('Product coverage Heatmap (Threshold = 0.5)', fontsize=14, fontweight='bold')
    
    plt.tight_layout()
    plt.savefig('product_coverage_per_setheatmap.png', dpi=300,)
    plt.show()
    
    # Summary statistics by alpha
    print("\nSummary by Alpha:")
    print(successful_df.groupby('alpha')['product_per_deletion_set'].describe())

    print("\nSummary by Beta:")
    print(successful_df.groupby('beta')['product_per_deletion_set'].describe())
else:
    print("No successful results to visualize")

# %%
# successful_df.unique_products = successful_df.unique_products.apply(lambda x: eval(x))
len(list(set(sum(successful_df['unique_products'].tolist(), []))))

# %%
import pandas as pd
import os
anaerobic_df = pd.read_csv(os.path.join(base_path, 'min_cover', 'min_cover_with_products.csv'))
microaerobic_df = pd.read_csv(os.path.join(base_path, 'min_cover', 'min_cover_with_products_micro_glc.csv'))
microaerobic_df = microaerobic_df[microaerobic_df['alpha'].isin([5])]
anaerobic_products = list(set(sum(anaerobic_df['unique_products'].apply(lambda x: eval(x)).tolist(), [])))
microaerobic_products = list(set(sum(microaerobic_df['unique_products'].apply(lambda x: eval(x)).tolist(), [])))
combined_products = set(anaerobic_products)-set(microaerobic_products)
combined_products

# %%
non_comp = []
