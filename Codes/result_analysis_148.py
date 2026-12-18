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

# %% [markdown]
# # Analyze the results from modcell designs
# + Compatibility distribution
# + Design pareto front wgcp for modules across designs
# + Tradeoff for different modules for single design
# + Performance loss calculation using average distance method
# + Performance loss vs compatibility comparison across designs and pareto front calculation
# + Correlation between loss and compatibility in pareto front
# + Biomodal distribution check
# + Deletion frequency plot
# + Insertion frequency plot
# + Compatibility for different threshold of objective (wgcp/sgcp)
# + max compatibility calculations for all designs for all parameters
#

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
np.set_printoptions(legacy='1.25')
import plotly.express as px

# customization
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

tab20 = [
    "#1f77b4", "#aec7e8","#ff7f0e", "#ffbb78","#2ca02c", "#98df8a","#d62728", "#ff9896","#9467bd", "#c5b0d5","#8c564b", "#c49c94","#e377c2", "#f7b6d2","#7f7f7f", "#c7c7c7","#bcbd22", "#dbdb8d","#17becf", "#9edae5"
]

plt.rcParams["patch.force_edgecolor"] = True # bar plot edges
# %matplotlib inline

# %%
### Use this for mapping id to name using pathway table, specifically for different pathway for single production module

# id_df = pd.read_csv(os.path.join(base_path, 'input', 'pathway_table.csv'))

# # The pattern means: Underscore + (Digits OR 'endo') + EndOfLine
# extracted = id_df['id'].str.extract(r'_(path_\d+|endo)$', expand=False)
# # Create mask for valid matches
# mask = extracted.notna()

# # Update name
# # For 'enzyme_1', it adds '_path_1'
# # For 'enzyme_endo', it adds '_path_endo'
# id_df.loc[mask, 'name'] = id_df.loc[mask, 'name'] + '_' + extracted[mask]

# id_df[['id','name']].to_csv('id2name.csv', index=False)

# pathway_id2name = pd.read_csv(pathway_table_path)
# pathway_id2name[['id','name']].to_csv('id2name.csv', index=False)

# %%
### Import design data and preprocessing

solution_id = 'a6_b2'

base_path = "/lustre/isaac24/proj/UTK0336/Modcell/Modcell_study_new/Cases/ecoli_gem_148"
pf_path = os.path.join(base_path,'Analysis/micro-glc/results','{}.csv'.format(solution_id))
pathway_table_path = os.path.join(base_path, 'input','pathway_table.csv')

# # product to name
reader = csv.DictReader(open(f'{base_path}/id2name.csv', 'r'))
with open(f'{base_path}/id2name.csv') as f:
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
### Only use this if wgcp designs which were reevaluated for ecGEM 
# wgcp_df = pd.read_csv("./resource_allocation/data/wgcp_ecgem_a6_b2.csv", index_col=0)
# df = wgcp_df.copy()

# %% [markdown]
# ### Design pareto front wgcp for modules across designs

# %%
### Mapping product precursors to color for row annotation
pt = pd.read_csv(pathway_table_path)
lut = dict(zip(pt.product_tags.unique(), tab20[0:len(pt.product_tags.unique())]))
id_to_col = dict(zip(pt.id, pt.product_tags.map(lut)))
row_colors = [id_to_col[id] for id in list(df.columns)]
lut

# %%
### Heatmap of wgcp objective values for different production modules across designs
## Rename the columns from product ids to names for better visualization
df_names = df.rename(prod_id2name, axis='columns')

## Plot options
show_dendrogram_row = True  # False removes row and column dendrograms
show_dendrogram_col = True  # False removes row and column dendrograms
dendrogram_ratio = (0.1, 0.0001)  # (row, col) fraction of figure; used only if show_dendrogram=True
heatmap_linewidths = 0  # must be 0 for dense heatmaps; grid lines otherwise cover cell colors

clustermap_kwargs = dict(
    data=df_names.T,
    row_colors=None,
    cmap="rocket_r",
    linewidths=heatmap_linewidths,
    vmin=0,
    vmax=1,
    figsize=(4.65, 4),
    row_cluster=show_dendrogram_row,
    col_cluster=show_dendrogram_col,
    xticklabels=False,
    yticklabels=False,
)
if show_dendrogram_row or show_dendrogram_col:
    clustermap_kwargs["dendrogram_ratio"] = dendrogram_ratio

## Plotting clustermap with row annotation for product types
g = sns.clustermap(**clustermap_kwargs)

# Remove colorbar from clustermap
if g.cax is not None:
    g.cax.remove()

# Remove axis labels and tick marks
g.ax_heatmap.set_xlabel('Design index', fontsize=11)
g.ax_heatmap.set_ylabel('Production modules', fontsize=11)
g.ax_heatmap.tick_params(labelsize=11)
g.ax_heatmap.set_xticks([])
g.ax_heatmap.set_yticks([])
if show_dendrogram_row or show_dendrogram_col:
    for ax in (g.ax_row_dendrogram, g.ax_col_dendrogram):
        ax.set_xticks([])
        ax.set_yticks([])

# product class legend
# legend_TN = [mpatches.Patch(color=c, label=l) for l, c in lut.items()]
# l2 = g.ax_heatmap.legend(loc=(0, 20), bbox_to_anchor=(1.01, 1.01), handles=legend_TN, frameon=True)
# l2.set_title(title='Product type', prop={'size': 11})

# save and show the heatmap
# g.savefig('.././Analysis/pf-{}.png'.format(solution_id), format='png', dpi=300, bbox_inches='tight')
plt.show()

# Create a separate colorbar figure
fig_cbar, ax_cbar = plt.subplots(figsize=(3, 0.95))
plt.rcParams['font.family'] = 'Arial'

# Create colorbar using a ScalarMappable
norm = plt.Normalize(vmin=0, vmax=1)
cmap = plt.get_cmap('rocket_r')
sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
sm.set_array([])

cbar = plt.colorbar(sm, cax=ax_cbar, orientation='horizontal', ticks=[0, 0.25, 0.5, 0.75, 1])
cbar.set_label('Objective value', fontsize=11)
cbar.ax.tick_params(labelsize=11)

plt.tight_layout()
# fig_cbar.savefig('.././Analysis/pf-{}-colorbar.png'.format(solution_id), format='png', dpi=300, bbox_inches='tight')
plt.show()

# %% [markdown]
# ### Compatibility distribution

# %%
# Compatibility analysis for different products across designs, using 0.5 as the compatibility threshold

cpf = df_names >= 0.5
comp = cpf.sum(axis=1)
compc = pd.DataFrame(cpf.sum(axis=0))
compc['norm'] = compc[0].map(lambda x: x/cpf.shape[0])
compc = compc.sort_values(0, ascending=False)

## Use this only for compatibility frequency plot across products
# sns.jointplot(x="x", y="y", data=df);
# fig = plt.figure(figsize=(10,4))
# plt.bar(x=range(len(compc.index)),height=compc['norm'], tick_label=list(compc.index),linewidth=0.5, color=set2_hex[0], edgecolor='black')
# ax = plt.gca()
# # Remove gap between first bar and y-axis
# ax.set_xlim(-0.6, len(compc.index) - 0.1)
# vals = ax.get_yticks()
# ax.set_yticklabels(['{:3.0f}%'.format(x*100) for x in vals])
# plt.xticks(rotation=90);
# plt.subplots_adjust(bottom=0.20)
# plt.ylabel('Compatible designs');
# plt.tight_layout()
# sns.despine()
# # ax.set_xticklabels(ax.get_xticklabels(), rotation = 50, ha="right")
# # plt.savefig('Analysis/product-compat-{}.png'.format(solution_id))
# # compc.to_csv('raw_compat_designs.csv')
# plt.show()

# %%
set(df_names.columns)- set(temp).union(set(temp_2))

# %%
temp = compc[compc['norm']>0].index

# %%
### Testing if they were compatible in previous studies

aerobic_klamt = pd.read_excel("/lustre/isaac24/proj/UTK0336/Modcell/Modcell_study_new/Cases/ecoli_gem_148/input/parse-targets/ncomms15956-s1.xlsx", sheet_name='E. coli aerobic', skiprows=2)
anaerobic_klamt = pd.read_excel("/lustre/isaac24/proj/UTK0336/Modcell/Modcell_study_new/Cases/ecoli_gem_148/input/parse-targets/ncomms15956-s1.xlsx", sheet_name='E. coli anaerobic')

aerobic_klamt.columns

# %%
non_cmp = {'(R)-Glycerate','1-Aminopropan-2-ol','2,3-Dihydro-2,3-dihydroxybenzoate',
 '2-Aminomalonate semialdehyde','2-Oxoglutarate','4-Aminobutanal',
 '4-Aminobutanoate','4-Hydroxybenzoate','Acetyl phosphate',
 'Aminoacetone','Branching glycogen','D-Galactose',
 'D-Glutamate','Fumarate','Gamma-glutamyl-putrescine',
 'Glycine','Glycogen C6H10O5','L-2-Amino-3-oxobutanoate',
 'L-Allo-threonine','L-Glutamate','L-Malate',
 'L-Serine','N-Acetyl-L-glutamate','N-Acetyl-L-glutamate 5-semialdehyde',
 'O-Acetyl-L-serine','Succinic semialdehyde_endo','Trehalose'}
ak = aerobic_klamt[aerobic_klamt['Metabolite name'].isin(non_cmp)][['Metabolite ID','Metabolite name','50% yield cMCS size',
       '50% yield cMCS knockouts',
       '50% yield cMCS size (after 10 minutes further minimization)',
       '50% yield cMCS knockouts (after 10 minutes further minimization)']]
ank = anaerobic_klamt[anaerobic_klamt['Metabolite name'].isin(non_cmp)][['Metabolite ID','Metabolite name','50% yield cMCS size',
       '50% yield cMCS knockouts',]]
ank[ank['Metabolite ID'].str.endswith('_c')]
# ak[ak['Metabolite ID'].str.endswith('_c')]

# %%
###  compatibility distribution across designs

data = comp[comp>0] # only plot the distribution of compatible designs, excluding those with 0 compatibility
plt.rcParams['font.size'] = 11
fig = plt.figure(figsize=(3.25,2.75))
plt.hist(data, bins=20, rwidth=1.0, linewidth=0.75, \
         color=npj_hex[1], edgecolor='black', alpha=0.75)
ax = plt.gca()
ax.set_xlim(0.2, data.max()+1)
plt.xlabel('Compatibility')
plt.ylabel('Count')
plt.tight_layout()
sns.despine()
plt.tight_layout()
fig.set_size_inches(3.25,3)
plt.savefig('.././Analysis/compat-distrib-{}-micro-glc.png'.format(solution_id), dpi=300)
# comp.to_csv('.././Analysis/raw_compatibility-{}.csv'.format(solution_id))
plt.show()


# %%
## Getting the design index with highest compatibility 
comp[comp == max(comp)]

# %% [markdown]
# ### Frequency analysis of module insertion reactions

# %%
### Analyze the frequently used modules in compatible designs

df_module = pd.read_csv(pf_path)
df_module.reset_index(inplace=True, drop=True)
# df.Deletion_id = df.Deletion_id.apply(lambda x: ', '.join(sorted(x.split(', '))))
df_module.drop_duplicates(subset=['Deletion_id']+list(df_module.filter(regex='(module)')), inplace=True)
df_module.set_index('Solution index', inplace=True)
df_module = df_module.loc[comp[comp >= 1].index]


# Filter for columns containing 'modules'
module_cols = df_module.filter(like='(module)')

# Stack, split, explode, strip, and count
element_counts = (
    module_cols
    .stack()                  # Flatten into a single Series, automatically dropping NaNs
    .astype(str)              # Ensure all values are strings
    .str.split(',')           # Split comma-separated strings into lists
    .explode()                # Expand lists into individual rows
    .str.strip()              # Clean leading/trailing spaces (e.g., ' A' -> 'A')
    .value_counts()           # Count the frequency of each unique element
)
print(module_cols.count().sum())

# frequency calculations
element_counts_df = pd.DataFrame(element_counts, index=element_counts.index)
element_counts_df['relative_frequency'] = element_counts_df['count'] / df_module.shape[0] 
element_counts_df['relative_frequency_pair'] = element_counts_df['count'] / module_cols.count().sum()


# %%
### bar plot code for horizontal (by default) ###

def create_bar_plot(data, threshold=0, bar_fill='navy', bar_edge='black', figsize=(4, 4), dpi=300, xlim=None, figure_name='bar_plot.png'):
    # Filter data based on threshold
    filtered_data = {k: v for k, v in data.sort_values(ascending=True).items() if v >= threshold}
    labels = list(filtered_data.keys())
    heights = list(filtered_data.values())

    # Set font properties
    # plt.rcParams['font.size'] = 9
    # plt.rcParams['font.family'] = 'Arial'

    # Create figure and axis
    fig, ax = plt.subplots(figsize=figsize)
    bars = ax.barh(labels, heights, color=bar_fill, edgecolor=bar_edge, zorder=3)

    # Customize axis ticks and remove gridlines
    ax.tick_params(axis='both', which='both', bottom=True, top=False, left=True, right=False)
    ax.grid(False)

    ax.set_xlabel('Frequency')
    ax.set_ylabel('Module insertions')
    ax.set_ylim(bottom=-1, top=len(labels))
    ax.set_xlim(right=xlim)
    ax.grid(axis='x', which='major', visible=True, zorder=0, linestyle='--', linewidth=0.5, color='lightgrey')
    ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda x, _: '{:.0%}'.format(x)))

    # Hide only the right and upper spines
    ax.spines['right'].set_visible(False)
    ax.spines['top'].set_visible(False)
    ax.spines['left'].set_color('black')
    ax.spines['bottom'].set_color('black')
    plt.tight_layout()
    fig.set_size_inches(figsize[0], figsize[1])

    plt.savefig(os.path.join('./Analysis', figure_name), dpi=dpi)

    plt.show()

### Create bar plot showing relative frequency of module insertionsacross compatible designs, using relative frequency based on total module insertions (relative_frequency_pair) for better representation of the distribution of module usage across designs, especially when the number of compatible designs is small.
create_bar_plot(element_counts_df['relative_frequency_pair'], threshold=0.01, bar_fill=npj_hex[6], bar_edge='black', 
                figsize=(4, 4), dpi=300, xlim=0.25, figure_name=f'module_insertion_frequency_bar_plot-design-pair-{solution_id}-micro-glc.png')

# %% [markdown]
# ### Tradeoff plot for specific design 

# %%
### Tradeoff plot for specific modular cell design
import matplotlib.patches as mpatches

# specify the design index and fetch the design
best_index = 84

sdf = pd.DataFrame(df_names.loc[best_index,:].sort_values(ascending=False)) # design row
maxdf = pd.DataFrame(df_names.max(0), columns=['max']) # max value across designs for each product

# Join them together for plotting
fdf = sdf.join(maxdf)
fdf=fdf[fdf[best_index]>0]
print(fdf[fdf[best_index]>=0.5].count())

# Reverse the order for horizontal plot (largest at top)
fdf = fdf.iloc[::-1]

# horizontal version plot
fig = plt.figure(figsize=(4,10))
ax = fig.gca()
yticks = np.arange(0,len(fdf))
ax.barh(y=yticks, width=fdf['max'], color='whitesmoke', zorder=1, linewidth=0.5, edgecolor='black')
ax.scatter(x=fdf[best_index], y=yticks, zorder=2, color=npj_hex[0], marker='d', s=25)
ax.plot(fdf[best_index].values, yticks, color=npj_hex[0])

# plot customization
ax.set_xlim((0,1.1))
ax.set_ylim(-0.6, len(fdf) - 0.4)
ax.set_yticks(yticks)
ax.set_yticklabels(fdf.index, fontsize=8)
ax.set_xlabel('Objective value', fontsize=12)

# Plot legend
bar_patch = mpatches.Patch(label='Maximum across designs', facecolor='whitesmoke', edgecolor='k',linewidth=0.5)
blue_line = mlines.Line2D([], [], color=npj_hex[0], marker='d',
                          markersize=5, label=f'{solution_id}-{best_index}')

ax.legend(handles=[bar_patch, blue_line], loc='upper center', bbox_to_anchor=(0.5, 1.05), fontsize=10, ncol=2, frameon=True)

# Final adjustments
plt.subplots_adjust(left=0.25, right=0.95, top=0.92)
sns.despine()
plt.tight_layout()
fig.set_size_inches(3.5,10)
# plt.savefig(f'Analysis/tradeoff-{solution_id}-{best_index}-horizontal.png', dpi=300, bbox_inches='tight')
plt.show()


# %% [markdown]
# ### Performance loss calculation using average distance method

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
### Identify the designs with min distance for different compatibilities

# Get the original indices of the rows with the minimum avg_distance per compatibility
min_indices = result_df_filtered.groupby('compatibility')['avg_distance'].idxmin()

# Use .loc to grab those exact rows from the original dataframe
min_distance_by_compat = result_df_filtered.loc[min_indices]
min_distance_by_compat.index

# %%
# Create scatter plot: Compatibility vs Average Distance from Max
# Show only the minimum distance for each compatibility level

# Calculate compatibility and average distance
threshold_list = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.91, 0.92, 0.93, 0.94, 0.95, 0.96, 0.97, 0.98, 0.99]
for threshold in threshold_list:
    result_df = calculate_avg_distance_from_max(df_names, threshold=threshold)

    # Remove designs with zero compatibility
    result_df_filtered = result_df[result_df['compatibility'] > 0]

    fig, ax = plt.subplots(figsize=(3.5, 3.5))
    plt.rcParams['font.family'] = 'Arial'

    # Calculate minimum distance for each compatibility level
    min_distance_by_compat = result_df_filtered.groupby('compatibility')['avg_distance'].min()

    # Create scatter plot with line
    ax.scatter(min_distance_by_compat.index, 
            min_distance_by_compat.values,
            #    c=min_distance_by_compat.index,
            c=npj_hex[0],
            s=50,
            alpha=0.8,
            edgecolors='black',
            linewidth=1,
            zorder=3)

    # Add connecting line
    # ax.plot(min_distance_by_compat.index, 
    #         min_distance_by_compat.values,
    #         color=npj_hex[0],
    #         linewidth=2,
    #         alpha=0.6,
    #         zorder=2)

    # Add colorbar
    # scatter = ax.scatter(min_distance_by_compat.index, 
    #                      min_distance_by_compat.values,
    #                      c=min_distance_by_compat.index,
    #                      cmap='viridis',
    #                      s=0)  # Invisible, just for colorbar
    # cbar = plt.colorbar(scatter, ax=ax)
    # cbar.set_label('Number of Compatible Products', fontsize=11)

    # Optional: Add linear regression fit
    # Uncomment the block below to show linear fit with equation
    try:
        from sklearn.linear_model import LinearRegression
        x_data = min_distance_by_compat.index.values
        y_data = min_distance_by_compat.values
        
        # Reshape x_data for sklearn (needs 2D array)
        X = x_data.reshape(-1, 1)
        
        # Perform linear regression
        model = LinearRegression(fit_intercept=True)
        model.fit(X, y_data)
        
        # Extract slope and intercept
        slope = model.coef_[0]
        intercept = model.intercept_
        
        # Calculate R²
        r_squared = model.score(X, y_data)
        
        # Generate line points
        x_fit = np.linspace(x_data.min(), x_data.max(), 100).reshape(-1, 1)
        y_fit = model.predict(x_fit)
        
        # Plot the fit line
        ax.plot(x_fit, y_fit, '--', color='gray', linewidth=1.5, alpha=0.7, label='Linear fit', zorder=2)
        
        # Add equation and R² to the plot
        equation_text = f'y = {slope:.4f}x + {intercept:.4f}\n$R^2$ = {r_squared:.3f}'
        ax.text(0.05, 0.95, equation_text, transform=ax.transAxes, 
                fontsize=9, verticalalignment='top',
                bbox=dict(boxstyle='round', facecolor='white', alpha=0.8, edgecolor='gray'))
        
    #  ax.legend(loc='upper right', fontsize=9, frameon=True)
    except (NameError, ValueError) as e:
        # If fitting code is commented or data is invalid, skip without error
        pass

    # Labels and title
    ax.set_xlabel('Compatible products')
    ax.set_ylabel('Minimum loss of performance')
    # ax.set_title(f'Best Design per Compatibility Level (Threshold = {threshold})', 
    #              fontsize=14, fontweight='bold')

    # Add grid for readability
    # ax.grid(True, alpha=0.3, linestyle='--', linewidth=0.5)

    # Remove top and right spines
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.set_xlim(right=int((len(min_distance_by_compat.index)+10)/10)*10)
    ax.set_ylim(top=min_distance_by_compat.max()*1.1)

    plt.tight_layout()
    fig.set_size_inches(3.5,3.5)
    plt.savefig(f'figures/distance-tradeoff/micro-glc/compatibility-vs-min-distance-{str(int(threshold*100))}-{solution_id}.png', dpi=300)
    plt.close()

    # Print summary
    print("\nMinimum Distance by Compatibility Level:")
    print(f"\nBest overall design: Compatibility = {min_distance_by_compat.idxmin()}, Distance = {min_distance_by_compat.min():.4f}")

# %%
# Create scatter and distribution plots: Compatibility vs Average Distance from Max
# with confidence interval shading based on linear regression

# Calculate compatibility and average distance
threshold_list = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.91, 0.92, 0.93, 0.94, 0.95, 0.96, 0.97, 0.98, 0.99]
for threshold in threshold_list:
    result_df = calculate_avg_distance_from_max(df_names, threshold=threshold)

    # Remove designs with zero compatibility
    result_df_filtered = result_df[result_df['compatibility'] > 0]

    fig, ax = plt.subplots(figsize=(3.5, 3.5))
    plt.rcParams['font.family'] = 'Arial'

    # Calculate minimum distance for each compatibility level
    min_distance_by_compat = result_df_filtered.groupby('compatibility')['avg_distance'].min()
    
    x_data = min_distance_by_compat.index.values
    y_data = min_distance_by_compat.values

    # Perform linear regression
    from sklearn.linear_model import LinearRegression
    from scipy import stats as scipy_stats
    
    # Reshape x_data for sklearn (needs 2D array)
    X = x_data.reshape(-1, 1)
    
    # Perform linear regression
    model = LinearRegression(fit_intercept=True)
    model.fit(X, y_data)
    
    # Extract slope and intercept
    slope = model.coef_[0]
    intercept = model.intercept_
    
    # Calculate R²
    r_squared = model.score(X, y_data)
    
    # Generate line points for plotting
    x_fit = np.linspace(x_data.min(), x_data.max(), 100)
    y_fit = slope * x_fit + intercept
    
    # Calculate prediction standard error and confidence interval
    # Predict values for all original x points
    y_pred = model.predict(X)
    
    # Calculate residuals and standard error
    residuals = y_data - y_pred.flatten()
    mse = np.sum(residuals**2) / (len(y_data) - 2)  # degrees of freedom = n - 2
    se = np.sqrt(mse)
    
    # Calculate confidence interval for the regression line
    confidence = 0.95
    t_val = scipy_stats.t.ppf((1 + confidence) / 2, len(y_data) - 2)
    
    # Standard error of prediction for each point on the fit line
    x_fit_reshaped = x_fit.reshape(-1, 1)
    x_mean = np.mean(x_data)
    sxx = np.sum((x_data - x_mean)**2)
    
    # Calculate confidence interval for each point on the line
    ci = t_val * se * np.sqrt(1/len(x_data) + (x_fit - x_mean)**2 / sxx)
    
    # Fill the confidence interval area
    ax.fill_between(x_fit, y_fit - ci, y_fit + ci, 
                     color=npj_hex[0], alpha=0.2, label='95% CI', zorder=1)
    
    # Plot the regression line
    ax.plot(x_fit, y_fit, '--', color='black', linewidth=1.5, alpha=0.8, label='Linear fit', zorder=2)
    
    # Create scatter plot with individual data points (minimum distance)
    ax.scatter(x_data, 
            y_data,
            c=npj_hex[0],
            s=50,
            alpha=0.8,
            edgecolors='black',
            linewidth=1,
            label='Minimum',
            zorder=3)

    # Add equation and R² to the plot
    equation_text = f'y = {slope:.4f}x + {intercept:.4f}\n$R^2$ = {r_squared:.3f}'
    ax.text(0.05, 0.95, equation_text, transform=ax.transAxes, 
            fontsize=9, verticalalignment='top',
            bbox=dict(boxstyle='round', facecolor='white', alpha=0.8, edgecolor='gray'))

    # Labels and title
    ax.set_xlabel('Compatible products')
    ax.set_ylabel('Minimum loss of performance')
    
    # Add legend
    # ax.legend(loc='upper left', fontsize=9, frameon=True)

    # Remove top and right spines
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.set_xlim(right=int((len(x_data)+10)/10)*10)
    ax.set_ylim(top=y_data.max()*1.2)

    plt.tight_layout()
    fig.set_size_inches(3.5,3.5)
    plt.savefig(f'figures/distance-tradeoff/micro-glc/compatibility-vs-distance-ci-{str(int(threshold*100))}-{solution_id}.png', dpi=300)
    plt.close()

    # Print summary
    print(f"\nThreshold: {threshold}")
    print(f"Linear regression: y = {slope:.4f}x + {intercept:.4f}, R² = {r_squared:.3f}")
    print(f"Best overall design: Compatibility = {min_distance_by_compat.idxmin()}, Distance = {min_distance_by_compat.min():.4f}")


# %%
# Create scatter plot: Compatibility vs Average Distance from Max
# Show only the minimum distance for each compatibility level
import scipy.stats
fig, ax = plt.subplots(figsize=(4, 3.5))

# Calculate minimum distance for each compatibility level
min_distance_by_compat = result_df_filtered.groupby('compatibility')['avg_distance'].min()

# Create scatter plot with line
ax.scatter(result_df_filtered['compatibility'], 
           result_df_filtered['avg_distance'],
           c=npj_hex[1],
           marker='o',
           s=15,
           alpha=0.8,
           edgecolors='black',
           linewidth=0.5,
           zorder=3)

# Labels and title
ax.set_xlabel('Compatible products')
ax.set_ylabel('Loss of performance')

# Remove top and right spines
sns.despine()
ax.set_xlim(right=80)
ax.set_ylim(-0.01,0.5)

plt.tight_layout()
fig.set_size_inches(4,3.5)
# plt.savefig(f'Analysis/compatibility-vs-avg-distance-{solution_id}.png', dpi=300)
plt.show()


# %%
# pareto front caluculations for compatibility and performance loss
import paretoset

mask = paretoset.paretoset(result_df_filtered[["compatibility", "avg_distance"]], sense=["max", "min"])

pareto_df = result_df_filtered[mask]
print(pareto_df.index)

pareto_sorted = pareto_df.sort_values('compatibility').reset_index(drop=True)

df_env = result_df_filtered.sort_values('compatibility').reset_index(drop=True)
df_env['rolling_min'] = df_env['avg_distance'].expanding().min()

min_distance_by_compat = result_df_filtered.groupby('compatibility')['avg_distance'].min()

# plot the compatibility vs average distance with all points, minimum points, and pareto front highlighted
fig, ax = plt.subplots(figsize=(4, 3.5))

ax.scatter(result_df_filtered['compatibility'], result_df_filtered['avg_distance'],
           color='gray', s=15, alpha=0.4, linewidths=0, zorder=2)

ax.scatter(min_distance_by_compat.index, min_distance_by_compat.values,
           color=npj_hex[1], s=20, alpha=0.7, edgecolors='black', linewidths=0.6, zorder=3)

ax.step(pareto_sorted['compatibility'], pareto_sorted['avg_distance'],
        where='post', color=npj_hex[3], linewidth=1.4, zorder=4)

ax.scatter(pareto_sorted['compatibility'], pareto_sorted['avg_distance'],
           color=npj_hex[0], s=30, zorder=5, edgecolors='black', linewidths=0.6)

# Manual legend full control over marker size
ax.legend(handles=[
    mlines.Line2D([], [], color='gray', marker='o', linestyle='None',
                  markersize=6, label='All designs'),
    mlines.Line2D([], [], color=npj_hex[1], marker='o', linestyle='None',
                  markersize=6, label='Min tradeoff'),
    mlines.Line2D([], [], color=npj_hex[3], marker='o', linestyle='-',
                  markersize=7, markerfacecolor=npj_hex[0],
                  markeredgecolor='black', markeredgewidth=0.6,
                  linewidth=1.4, label='Pareto front'),
], frameon=True, loc='upper right', framealpha=0.9, handlelength=1)

ax.set_xlabel('Compatibility')
ax.set_ylabel('Loss of performance')
ax.set_xlim(left=0, right=80)
ax.set_ylim(-0.01, 0.6)

sns.despine()
plt.tight_layout()
fig.set_size_inches(4,3.5)
# plt.savefig('Analysis/pareto_front_comp_vs_performance.png', dpi=300)
plt.show()


# %%
# Create scatter and distribution plots: Compatibility vs Average Distance from Max for pareto front
# with confidence interval shading based on linear regression

# Calculate compatibility and average distance
threshold_list = [0.5]
for threshold in threshold_list:
    result_df = calculate_avg_distance_from_max(df_names, threshold=threshold)

    # Remove designs with zero compatibility
    result_df_filtered = result_df[result_df['compatibility'] > 0]
#     pareto_df = pareto_df.sort_values('compatibility').reset_index(drop=True)

    fig, ax = plt.subplots(figsize=(3.5, 3.5))
    plt.rcParams['font.family'] = 'Arial'
    
    x_data = pareto_df['compatibility'].values
    y_data = pareto_df['avg_distance'].values

    # x_data = pareto_df[pareto_df['compatibility'] >= 5]['compatibility'].values
    # y_data = pareto_df[pareto_df['compatibility'] >= 5]['avg_distance'].values

    # Perform linear regression
    from sklearn.linear_model import LinearRegression
    from scipy import stats as scipy_stats
    
    # Reshape x_data for sklearn (needs 2D array)
    X = x_data.reshape(-1, 1)

    # Perform linear regression
    model = LinearRegression(fit_intercept=False)
    model.fit(X, y_data)
    
    # Extract slope and intercept
    slope = model.coef_[0]
    intercept = model.intercept_
    
    # Calculate RÂ²
    r_squared = model.score(X, y_data)
    
    # Generate line points for plotting
    x_fit = np.linspace(x_data.min(), x_data.max(), 100)
    y_fit = slope * x_fit + intercept
    
    # Calculate prediction standard error and confidence interval
    # Predict values for all original x points
    y_pred = model.predict(X)
    
    # Calculate residuals and standard error
    residuals = y_data - y_pred.flatten()
    mse = np.sum(residuals**2) / (len(y_data) - 2)  # degrees of freedom = n - 2
    se = np.sqrt(mse)
    
    # Calculate confidence interval for the regression line
    confidence = 0.95
    t_val = scipy_stats.t.ppf((1 + confidence) / 2, len(y_data) - 2)
    
    # Standard error of prediction for each point on the fit line
    x_fit_reshaped = x_fit.reshape(-1, 1)
    x_mean = np.mean(x_data)
    sxx = np.sum((x_data - x_mean)**2)
    
    # # Calculate confidence interval for each point on the line
    # ci = t_val * se * np.sqrt(1/len(x_data) + (x_fit - x_mean)**2 / sxx)
    
    # # Fill the confidence interval area
    # ax.fill_between(x_fit, y_fit - ci, y_fit + ci, 
    #                  color=npj_hex[0], alpha=0.2, label='95% CI', zorder=1)
    
    # Plot the regression line
    ax.plot(x_fit, y_fit, '--', color='black', linewidth=1.5, alpha=0.8, label='Linear fit', zorder=2)
    
    # Create scatter plot with individual data points (minimum distance)
    ax.scatter(x_data, 
            y_data,
            c=npj_hex[0],
            s=50,
            alpha=0.8,
            edgecolors='black',
            linewidth=1,
            label='Minimum',
            zorder=3)

    # Add equation and RÂ² to the plot
    equation_text = f'y = {slope:.4f}x + {intercept:.4f}\n$R^2$ = {r_squared:.3f}'
    ax.text(0.05, 0.95, equation_text, transform=ax.transAxes, 
            fontsize=9, verticalalignment='top',
            bbox=dict(boxstyle='round', facecolor='white', alpha=0.8, edgecolor='gray'))

    # Labels and title
    ax.set_xlabel('Compatible products')
    ax.set_ylabel('Loss of performance')
    
    # Add legend
    # ax.legend(loc='upper left', fontsize=9, frameon=True)

    # Remove top and right spines
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.set_xlim(right=80)
    ax.set_ylim(bottom=-0.01, top=0.25)

    plt.tight_layout()
    fig.set_size_inches(4,4)
    # plt.savefig(f'figures/distance-tradeoff/micro-glc/pareto_compatibility-vs-distance-ci-{str(int(threshold*100))}-{solution_id}.png', dpi=300)
    plt.show()

    # Print summary
    print(f"\nThreshold: {threshold}")
    print(f"Linear regression: y = {slope:.4f}x + {intercept:.4f}, R² = {r_squared:.3f}")
    print(f"Best overall design: Compatibility = {min_distance_by_compat.idxmin()}, Distance = {min_distance_by_compat.min():.4f}")


# %%
# Bimodal distribution of cmpatibility - check in designs 

from sklearn.mixture import GaussianMixture
gmm = GaussianMixture(n_components=2).fit(pd.DataFrame(df[df>=0.5].count(axis=1)))
labels = gmm.predict(pd.DataFrame(df[df>=0.5].count(axis=1)))
print("BIC for 1 vs 2 components:", gmm.bic(pd.DataFrame(df[df>=0.5].count(axis=1))), gmm.bic(pd.DataFrame(df[df>=0.5].count(axis=1))) * 0.5)

# %%
# Plot pareto front and perform regression with log scale
import numpy as np
import matplotlib.pyplot as plt
from sklearn.linear_model import LinearRegression
from scipy import stats as scipy_stats

# --- Data (make sure these are the same as in your regression) ---
x_data = pareto_df[pareto_df['compatibility'] >= 5]['compatibility'].values
y_original = pareto_df[pareto_df['compatibility'] >= 5]['avg_distance'].values

# Add tiny offset if needed (must match regression)
offset = 0.00001
if y_original.min() <= 0:
    y_adj = y_original + offset
else:
    y_adj = y_original

y_log = np.log(y_adj)  # this is what you regressed on

# --- Regression (must match your printed numbers) ---
X = x_data.reshape(-1, 1)

model = LinearRegression(fit_intercept=True)  # MUST be True as in your stats
model.fit(X, y_log)

slope = model.coef_[0]
intercept = model.intercept_
r_squared = model.score(X, y_log)

# --- Plot log(y) vs x ---
fig, ax = plt.subplots(figsize=(3.5, 3.5))
plt.rcParams['font.family'] = 'Arial'

# Scatter: log(y) on y-axis
ax.scatter(x_data, y_log,
           c=npj_hex[0],
           s=50,
           alpha=0.8,
           edgecolors='black',
           linewidth=1,
           label='Minimum',
           zorder=3)

# Regression line
x_fit = np.linspace(x_data.min(), x_data.max(), 100)
y_fit = slope * x_fit + intercept

ax.plot(x_fit, y_fit, '--', color='black', linewidth=1.5, alpha=0.8,
        label='Linear fit', zorder=2)

# Optional: 95% CI in log space
y_pred = model.predict(X)
residuals = y_log - y_pred.flatten()
mse = np.sum(residuals**2) / (len(y_log) - 2)
se = np.sqrt(mse)

confidence = 0.95
t_val = scipy_stats.t.ppf((1 + confidence) / 2, len(y_log) - 2)
x_mean = np.mean(x_data)
sxx = np.sum((x_data - x_mean)**2)

ci = t_val * se * np.sqrt(1/len(x_data) + (x_fit - x_mean)**2 / sxx)

ax.fill_between(x_fit, y_fit - ci, y_fit + ci,
                color=npj_hex[0], alpha=0.2, label='95% CI', zorder=1)

ax.set_xlabel('Compatible products')
ax.set_ylabel('log(Loss of performance)')  # clearly log scale

equation_text = (f'log(y) = {slope:.4f}x + {intercept:.4f}\n'
                 f'$R^2$ = {r_squared:.3f}')
ax.text(0.05, 0.95, equation_text, transform=ax.transAxes,
        fontsize=9, verticalalignment='top',
        bbox=dict(boxstyle='round', facecolor='white', alpha=0.8, edgecolor='gray'))

ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)

# Do NOT use set_yscale('log') here; y is already log-transformed
plt.tight_layout()
fig.set_size_inches(4, 4)
plt.show()

# %% [markdown]
# ### Compatibility vs performance tradeoff plot for best designs in terms of min loss

# %%
# Get rows with minimum avg_distance for each compatibility level
# save the results
min_idx = result_df_filtered.groupby('compatibility')['avg_distance'].idxmin()
result_df_filtered.loc[min_idx].to_csv(f'Analysis/lowest_tradeoff_designs_by_compatibility-50-{solution_id}.csv', index=True)

# %%
import matplotlib.patches as mpatches
import matplotlib.lines as mlines

for best_index in result_df_filtered.loc[min_idx].index:

    sdf = pd.DataFrame(df_names.loc[best_index,:].sort_values(ascending=False)) # design row
    maxdf = pd.DataFrame(df_names.max(0), columns=['max']) # max value across designs for each product

    # Merge them
    fdf = sdf.join(maxdf)
    fdf=fdf[fdf[best_index]>0]
    total_gcp = fdf.shape[0]
    compat_number = fdf[fdf[best_index]>=0.5].count()
    print(f"Design {best_index} : {compat_number['max']}")

    # Reverse the order for horizontal plot (largest at top)
    fdf = fdf.iloc[::-1]

    # Horizontal bar plot
    fig = plt.figure(figsize=(4,max((10/75)*total_gcp, 5)))
    plt.rcParams['font.family'] = 'Arial'
    ax = fig.gca()
    yticks = np.arange(0,len(fdf))
    ax.barh(y=yticks, width=fdf['max'], color='whitesmoke', zorder=1, linewidth=0.5)
    ax.scatter(x=fdf[best_index], y=yticks, zorder=2, color=npj_hex[0], marker='d', s=25)
    ax.plot(fdf[best_index].values, yticks, color=npj_hex[0])

    # Axis labels
    ax.set_xlim((0,1.1))
    ax.set_ylim(-0.6, len(fdf) - 0.4)
    ax.set_yticks(yticks)
    ax.set_yticklabels(fdf.index, fontsize=8)
    ax.set_xlabel('Objective value', fontsize=12)

    # Plot legends
    bar_patch = mpatches.Patch(label='Maximum across designs', facecolor='whitesmoke', edgecolor='k',linewidth=0.5)
    blue_line = mlines.Line2D([], [], color=npj_hex[0], marker='d',
                            markersize=5, label=f'{solution_id}-{best_index}-{compat_number["max"]}')

    ax.legend(handles=[bar_patch, blue_line], loc='upper right', bbox_to_anchor=(1.0, 1.1), fontsize=9)

    # Final adjustments
    plt.subplots_adjust(left=0.25, right=0.95)
    sns.despine()
    plt.tight_layout()
    # save plot
    plt.savefig(f'figures/Trade-offs/micro-glc/tradeoff-{solution_id}-{best_index}-{compat_number["max"]}-horizontal.png', dpi=300)
    plt.close(fig)
    # plt.show()


# %% [markdown]
# ### Compatibility change based on threshold

# %%
# Bar plot: Maximum number of compatible products at different thresholds
def plot_max_compatible_products_by_threshold(data, thresholds=[0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9], figsize=(4, 4)):
    """
    Create a bar plot showing the maximum number of products that any single design 
    can achieve above each threshold level
    """
    
    # Calculate compatibility counts for each threshold
    threshold_counts = []
    threshold_labels = []
    
    for threshold in thresholds:
        # For each threshold, check which products are above threshold for each design
        compatible_matrix = data >= threshold
        # Count products above threshold for each design, then take the maximum
        max_compatible_count = compatible_matrix.sum(axis=1).max()
        
        threshold_counts.append(max_compatible_count)
        threshold_labels.append(f'≥{threshold:.1f}')
    
    # Create the bar plot
    fig, ax = plt.subplots(figsize=figsize)
    plt.rcParams['font.family'] = 'Arial'
    
    bars = ax.bar(range(len(threshold_labels)), threshold_counts, 
                  color=set2_hex[1], edgecolor='black', linewidth=1, alpha=0.8)
    
    # Customize the plot
    ax.set_xticks(range(len(threshold_labels)))
    ax.set_xticklabels(threshold_labels)
    ax.set_xlabel('Performance Threshold', fontsize=12)
    ax.set_ylabel('Maximum Number of\nCompatible Products', fontsize=12)
    ax.set_title('Maximum Compatible Products per Design by Threshold', fontsize=14, fontweight='bold')
    
    # # Add value labels on top of bars
    # for i, (bar, count) in enumerate(zip(bars, threshold_counts)):
    #     height = bar.get_height()
    #     ax.text(bar.get_x() + bar.get_width()/2., height + 0.1,
    #             f'{int(count)}', ha='center', va='bottom', fontsize=10, fontweight='bold')
    
    # Set y-axis to start from 0 and add some padding
    ax.set_ylim(0, max(threshold_counts) * 1.2)
    
    # Remove top and right spines
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    
    plt.tight_layout()
    # plt.savefig(f'Analysis/max-compatible-by-threshold-{solution_id}.png', dpi=300, bbox_inches='tight')
    plt.show()
    
    # Print summary statistics
    print("Summary:")
    for threshold, count in zip(thresholds, threshold_counts):
        print(f"Threshold ≥{threshold:.1f}: Maximum {count} products can be achieved by a single design")
    
    return dict(zip(threshold_labels, threshold_counts))

# Create the plot
max_compat_stats = plot_max_compatible_products_by_threshold(df_names)

# %% [markdown]
# ### Deletion frquency analysis

# %%
# freq_data = pd.read_csv(os.path.join(base_path, 'Analysis/deletion_frequency.csv'), index_col=0)

# %%
### Get the cobra model iML1515 and reaction informations for reactions in freq_data

import cobra

parent_model = cobra.io.load_model("iML1515")
freq.columns = ['frequency']
freq['rxn_name'] = freq.index.map(lambda x: parent_model.reactions.get_by_id(x).name)
freq['rxn_eqn'] = freq.index.map(lambda x: parent_model.reactions.get_by_id(x).reaction)
freq.to_csv(os.path.join(base_path,"Analysis", "deletion_frequency-{solution_id}.csv"))
freq.head()


# %%
### Bar plot of deletion frequencies for reactions with frequency above threshold
### bar plot  code - horizontal by default ##########

def create_bar_plot(data, threshold=0, bar_fill='navy', bar_edge='black', figsize=(4, 4), dpi=300, xlim=None, figure_name='bar_plot.png'):
    # Filter data based on threshold
    filtered_data = {k: v for k, v in data.sort_values(ascending=True).items() if v >= threshold}
    labels = list(filtered_data.keys())
    heights = list(filtered_data.values())

    # Set font properties
    plt.rcParams['font.size'] = 9
    plt.rcParams['font.family'] = 'Arial'

    # Create figure and axis
    fig, ax = plt.subplots(dpi=dpi, figsize=figsize)
    bars = ax.barh(labels, heights, color=bar_fill, edgecolor=bar_edge, zorder=3)

    # Customize axis ticks and remove gridlines
    ax.tick_params(axis='both', which='both', bottom=True, top=False, left=True, right=False)
    ax.grid(False)

    ax.set_xlabel('Frequency', fontsize=12)
    ax.set_ylabel('Deletion reactions', fontsize=12)
    ax.set_ylim(bottom=-1, top=len(labels))
    ax.set_xlim(right=xlim)
    ax.grid(axis='x', which='major', visible=True, zorder=0, linestyle='--', linewidth=0.5, color='lightgrey')


    # Hide only the right and upper spines
    ax.spines['right'].set_visible(False)
    ax.spines['top'].set_visible(False)

    plt.savefig(os.path.join(base_path,'Analysis', figure_name), dpi=dpi, bbox_inches='tight')

    plt.show()

create_bar_plot(freq['frequency'], threshold=0.025, bar_fill="#fa9f7a", bar_edge='black', 
                figsize=(4, 12), dpi=100, xlim=1.01, figure_name=f'deletion_frequency_bar_plot-{solution_id}.png')

# %% [markdown]
# ### Batch Processing: Calculate Max Compatibility for All design CSV Files

# %%
# Import the helper module
import sys
sys.path.insert(0, os.path.join(base_path, 'Codes', 'helper'))
from calc_max_comp import process_folder

# Process all CSV files in the results folder
results_folder = os.path.join(base_path, 'Analysis/micro-glc/results')
compatibility_df = process_folder(
    results_folder, 
    thresholds=[0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9],
    verbose=True
)

# Display the results
print(f"\nProcessed {len(compatibility_df)} files")
print("\nCompatibility DataFrame (first 10 rows):")
display(compatibility_df.head(10))

# Save results
output_path = os.path.join(base_path, 'Analysis', 'max_compatibility_summary.csv')
compatibility_df.to_csv(output_path, index=False)
print(f"\nResults saved to: {output_path}")

# %%
compatibility_df =  pd.read_csv('.././Analysis/max_compatibility_summary.csv')

# Visualize max compatibility across different alpha and beta values
fig, ax = plt.subplots(figsize=(3.75, 3))
plt.rcParams['font.family'] = 'Arial'

# Create a pivot table for heatmap
pivot_data = compatibility_df.pivot(index='beta', columns='alpha', values='max_compatibility')

# Create heatmap
sns.heatmap(pivot_data, annot=True, fmt='.0f', cmap='Blues', 
            cbar_kws={'label': 'Max Compatibility', 'format': '%d'}, linewidths=0.5, ax=ax,
            annot_kws={"fontsize": 10})

ax.set_xlabel('Alpha', fontsize=12)
ax.set_ylabel('Beta', fontsize=12)
# ax.set_title('Maximum Compatibility Heatmap (Threshold = 0.5)', fontsize=14, fontweight='bold')


# save plot
plt.tight_layout()
plt.savefig(os.path.join(base_path, 'Analysis', 'max_compatibility_heatmap.png'), dpi=300)
plt.show()

# Summary statistics by alpha
print("\nSummary by Alpha:")
print(compatibility_df.groupby('alpha')['max_compatibility'].describe())

print("\nSummary by Beta:")
print(compatibility_df.groupby('beta')['max_compatibility'].describe())
