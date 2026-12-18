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
np.set_printoptions(legacy='1.25')

import seaborn as sns
from matplotlib.ticker import PercentFormatter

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

# %matplotlib inline

# %%
# from math import comb

# # Define total reactions (n) and the range of k
# n = 276
# ks = range(1, 11)
# combinations = [comb(n, k) for k in ks]

# # Plotting
# plt.figure(figsize=(4, 4))
# plt.plot(ks, combinations, marker='o', markersize=8, mfc='orange' ,markeredgecolor='black', c='black', alpha=0.5, linestyle='-', linewidth=1.5)
# plt.yscale('log', base=10)  # Use logarithmic scale because the numbers get very large
# plt.xlabel('Number of Reactions Chosen (k)')
# plt.ylabel('Number of Possible Combinations')
# plt.title('Combinations for Choosing Reactions from 256 Candidates')
# plt.grid(False)
# plt.xticks(ks)
# ax = plt.gca()
# ax.tick_params(axis='both', which='both', 
#                    bottom=True, top=False, left=True, right=False,)
# for spine in ax.spines.values():
#         spine.set_color('black')
#         spine.set_linewidth(1)
# # Format y-axis to show scientific notation (10^x format)
# from matplotlib.ticker import FuncFormatter
# def scientific_formatter(x, pos):
#     if x == 0:
#         return '0'
#     else:
#         exponent = int(np.log10(x))
#         return f'10$^{{{exponent}}}$'
# ax.yaxis.set_major_formatter(FuncFormatter(scientific_formatter))
# sns.despine()
# plt.show()

# %%
df = pd.read_csv("./resource_allocation/data/pathway_table_detailed.csv")
# df['formula'] = df['formula'].apply(lambda x: 'C6H8O4' if pd.isna(x) else x)
df_all = pd.read_csv("./pathway_table_all.csv")
df = pd.concat([df.set_index('id'), df_all.set_index('id')['hetero']], axis=1, join='inner')
print(df.shape)
df.head()

# %%
from pathlib import Path

import pandas as pd
import plotly.graph_objects as go
import seaborn as sns

PRECURSOR_COLOR = "#3C5488"
LINK_ALPHA = 0.35


def _hex_to_rgba(hex_color, alpha):
    h = hex_color.lstrip("#")
    r, g, b = (int(h[i : i + 2], 16) for i in (0, 2, 4))
    return f"rgba({r},{g},{b},{alpha})"


def _spread_y(n_nodes):
    if n_nodes == 1:
        return [0.5]
    return [0.01 + i * 0.98 / (n_nodes - 1) for i in range(n_nodes)]


# Build edges
rows = []
for _, row in df.iterrows():
    for prec in [p.strip() for p in str(row["precursor_ids"]).split(",")]:
        rows.append({"source": prec, "target": row["product_tags"]})

cnt = pd.DataFrame(rows).groupby(["source", "target"]).size().reset_index(name="value")

sources_only = sorted(set(cnt["source"]) - set(cnt["target"]))
targets_only = sorted(set(cnt["target"]) - set(cnt["source"]))
nodes = sources_only + targets_only
node_labels = [s.upper() for s in sources_only] + [t.title() for t in targets_only]
idx = {n: i for i, n in enumerate(nodes)}

product_color_map = dict(
    zip(targets_only, sns.color_palette("tab20", n_colors=len(targets_only)).as_hex())
)
node_colors = [PRECURSOR_COLOR] * len(sources_only) + [
    product_color_map[t] for t in targets_only
]
link_colors = [_hex_to_rgba(product_color_map[t], LINK_ALPHA) for t in cnt["target"]]

node_pos = {
    n: (0.001, y) for n, y in zip(sources_only, _spread_y(len(sources_only)))
}
node_pos.update(
    {n: (0.999, y) for n, y in zip(targets_only, _spread_y(len(targets_only)))}
)

fig = go.Figure(
    go.Sankey(
        arrangement="freeform",
        node=dict(
            label=node_labels,
            x=[node_pos[n][0] for n in nodes],
            y=[node_pos[n][1] for n in nodes],
            color=node_colors,
            pad=15,
            thickness=20,
        ),
        link=dict(
            source=cnt["source"].map(idx),
            target=cnt["target"].map(idx),
            value=cnt["value"],
            color=link_colors,
        ),
    )
)

fig.update_layout(
    width=700,
    height=500,
    font=dict(family="Arial", size=10),
    paper_bgcolor="rgba(0,0,0,0)",
    plot_bgcolor="rgba(0,0,0,0)",
)

html_file = Path("./figures/precursor_product_sankey.html")
fig.write_html(html_file, include_plotlyjs="cdn")
fig.show()

# %%
parent_model = cobra.io.load_model('iML1515') 

# %%
rxn_str_list = [r.reaction for r in parent_model.reactions]

# %%
# parent_rxn = pd.read_excel(r"D:\1. UTK PhD\1. Lab Works\Modcell\ModCell\ModCell2\problems\ecoli_gem_het20\parent-model-generation\parent_rxn_id.xlsx")
# parent_rxn.head()

# %%
base_path = r""

# %%
df_reactions_het_20['het_rxn'] = df_reactions_het_20['rxn_str'].apply(lambda x: True if x in rxn_str_list else False)
print(df_reactions_het_20['het_rxn'].value_counts())
df_reactions_het_20.head()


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

# Test the functions above with different strings for ethanol
assert(get_dor(get_molecule('C2H6O')) == 6)
assert(get_dor(get_molecule('OC2H6')) == 6)
assert(get_dor(get_molecule('C2H6O1')) == 6)

#weights = {'C':12.011, 'H':1.008"}
#def get_mw(molecule):


# %%
df.columns

# %%
df['c_atoms'] = df['formula'].map(lambda x: get_molecule(x)['C'])
df['h_atoms'] = df['formula'].map(lambda x: get_molecule(x).get('',0))
df['o_atoms'] = df['formula'].map(lambda x: get_molecule(x).get('O',0))
df['p_atoms'] = df['formula'].map(lambda x: get_molecule(x).get('P',0))
df['dor'] = df['formula'].map(lambda x: get_dor(get_molecule(x)))
# df['mw'] = df['id'].map(lambda x: get_mw(x))
df['rxns_new'] = df['rxns_new'].apply(lambda x: x.replace('[', '').replace(']', '').replace("'","").split(', '))
df['pathway_length'] = df['rxns_new'].apply(lambda x: len(x))
df.head()

# %%
non_comp = ['met_87755', 'met_M2P2TEN', 'ppa', '23ddhb', '2amsa', '2aobut', '4abut', '4abutn', '4hbz', 'aact', 'acg5sa', 'acglu', 'acser', 'actp', 'akg', 'appl', 'athr__L', 'bglycogen', 'fum', 'gal', 'ggptrc', 'ghb_endo', 'glu__D', 'glu__L', 'gly', 'glyc__R', 'glycogen', 'mal__L', 's7p', 'ser__L', 'sucsal_endo', 'tre']


# %%
# Create violin plot comparing DoR for products in non_comp list vs not in the list
fig, ax = plt.subplots(figsize=(3, 3))

# Create groups based on whether product is in non_comp list
df['in_non_comp'] = df['id'].isin(non_comp)
df['compatibility'] = df['in_non_comp'].map({True: 'Non-compatible', False: 'Compatible'})

# Create violin plot
parts = ax.violinplot([df[df['in_non_comp']]['dor'].dropna(), 
                       df[~df['in_non_comp']]['dor'].dropna()],
                      positions=[0, 1],
                      showmeans=True,
                      showmedians=True,
                      widths=0.7)

# Customize violin colors
for pc in parts['bodies']:
    pc.set_facecolor(npj_hex[4])
    pc.set_edgecolor('black')
    pc.set_alpha(0.7)

# Customize the means, medians, and other lines
parts['cmeans'].set_color(npj_hex[2])
parts['cmeans'].set_linewidth(2)
parts['cmedians'].set_color('black')
parts['cmedians'].set_linewidth(2)
parts['cbars'].set_color('black')
parts['cmaxes'].set_color('black')
parts['cmins'].set_color('black')

# Customize plot
ax.set_xticks([0, 1])
ax.set_xticklabels(['Non-compatible', 'Compatible'])
ax.set_ylabel('DoR')
ax.set_xlabel('Compatibility Status')
ax.grid(False)
ax.tick_params(axis='both', which='both', 
               bottom=True, top=False, left=True, right=False)
for spine in ax.spines.values():
    spine.set_color('black')
    spine.set_linewidth(1)

sns.despine()
plt.tight_layout()
# plt.savefig(os.path.join(r"./Analysis","dor_comparison_compatibility_violin.png"), dpi=300, bbox_inches='tight')
plt.show()

# %%
plt.figure(figsize=(3, 3), dpi=150)
plt.scatter(df['c_atoms'], df['dor'], s=25, edgecolors='black', c=npj_hex[6], alpha=0.7)
plt.grid(False)
plt.xlabel("C atoms")
plt.ylabel("DoR")
ax = plt.gca()
ax.tick_params(axis='both', which='both', 
                   bottom=True, top=False, left=True, right=False,)
for spine in ax.spines.values():
        spine.set_color('black')
        spine.set_linewidth(1)
ax.set_xlim(right=21)
# ax.set_ylim(top=18)
sns.despine()
# plt.savefig(os.path.join(r"D:\1. UTK PhD\1. Lab Works\Modcell\Models\stats\syl_sg\Figures","pathway_length_vs_yield_unzero.png"), dpi=300, bbox_inches='tight')
plt.show()


# %%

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
# data = df['Max_yield_GAM']
# ylabel = "Products"
# xlabel = "Max Cmol/Cmol yield"
# nrows = 1
# ncols = 1

# fig, ax = plt.subplots(nrows=nrows, ncols=ncols, figsize=(3,3))

# #plot_hist_discrete(data=df['p_atoms'], ax=ax, xlabel="Products", ylabel="P atoms")
# # plot_hist(data=df['mw'], ax=ax[0], xlabel="Molecular weight (g/mol)", ylabel="Products",bins=np.linspace(50, 900, 15))
# #ax[0].set_xlim(50,900)
# # ax[0].set_xticks(np.arange(50, 900, 200))

# #plot_hist(data=df['dor'], ax=ax[1], xlabel="DoR", ylabel="Products",bins=np.linspace(1, 7, 10))
# plot_hist(data=df['Max_yield_GAM'], ax=ax, xlabel="Max Cmol/Cmol yield", ylabel="Products",bins=None, bin_color=set2_hex[4], bin_edgecolor='black')

# #ax[1].set_xticks([2,3,4,5,6])

# #ax[0].text(-0.3, 1.05,  'B', transform=ax.transAxes, size=20)
# #ax[0].text(-.3,.2,  'b', size=20)
# plt.xlim(0, 1.0)
# plt.tight_layout()
# # plt.savefig("biochemical-native-bc.svgz")
# plt.savefig(os.path.join(r"D:\1. UTK PhD\1. Lab Works\Modcell\Models\stats\syl_sg\Figures","Cmol_yield_unzero.png"), dpi=300, bbox_inches=None)
# plt.show()

# %%
# data = df['p_atoms']
# ylabel = "Products"
# xlabel = "P atoms"
nrows = 1
ncols = 1

fig, ax = plt.subplots(nrows=nrows, ncols=ncols, figsize=(2,3))

#plot_hist_discrete(data=df['p_atoms'], ax=ax, xlabel="Products", ylabel="P atoms")
# plot_hist(data=df['mw'], ax=ax[0], xlabel="Molecular weight (g/mol)", ylabel="Products",bins=np.linspace(50, 900, 15))
#ax[0].set_xlim(50,900)
# ax[0].set_xticks(np.arange(50, 900, 200))

#plot_hist(data=df['dor'], ax=ax[1], xlabel="DoR", ylabel="Products",bins=np.linspace(1, 7, 10))
plot_hist(data=df['dor'], ax=ax, xlabel="DoR", ylabel="Products",bins=None, bin_color=px_palette_pastel[0], bin_edgecolor='black')

#ax[1].set_xticks([2,3,4,5,6])

#ax[0].text(-0.3, 1.05,  'B', transform=ax.transAxes, size=20)
#ax[0].text(-.3,.2,  'b', size=20)

plt.tight_layout()
# plt.xlim(0, 7)
# plt.savefig("biochemical-native-bc.svgz")
# plt.savefig(os.path.join(r"./Analysis","DOR_unzero.png"), dpi=300, bbox_inches=None)
plt.show()

# %%
fig, ax = plt.subplots(nrows=1, ncols=1, figsize=(3,3))

data = df['c_atoms'].astype(int)

# Cap values at 16 (values >16 become 16)
data_capped = np.where(data > 16, 16, data)

# Create bins from 0 to 17 (so 0-1, 1-2, ..., 15-16, 16-17 where 16-17 contains 16+)
bins = np.arange(0, 18)  # This creates [0, 1, 2, ..., 17]

# Plot the histogram
plot_hist(data=data_capped, ax=ax, xlabel="C atoms", ylabel="Products", bins=bins, 
          bin_color=set2_hex[1], bin_edgecolor='black')

# Set custom x-axis labels - show every other number and replace 16 with "16+"
tick_positions = np.arange(0, 17, 4)
tick_labels = [str(i) if i < 16 else '16+' for i in tick_positions]

ax.set_xticks(tick_positions)
ax.set_xticklabels(tick_labels)

plt.tight_layout()
# plt.savefig(os.path.join(r"./Analysis","C_atoms_unzero.png"), dpi=300, bbox_inches=None)
plt.show()

# %%
fig, ax = plt.subplots(nrows=1, ncols=1, figsize=(2, 3.5))

bins = np.arange(0, 18)
bin_centers = (bins[:-1] + bins[1:]) / 2

hetero_mask = df['hetero'].astype(bool)
c_atoms = df['c_atoms'].astype(int)
c_atoms_capped = np.where(c_atoms > 16, 16, c_atoms)

data_hetero = c_atoms_capped[hetero_mask]
data_endo = c_atoms_capped[~hetero_mask]

counts_hetero, _ = np.histogram(data_hetero, bins=bins)
counts_endo, _ = np.histogram(data_endo, bins=bins)
frac_hetero = counts_hetero / len(data_hetero)
frac_endo = counts_endo / len(data_endo)

bar_height = 0.8
ax.barh(bin_centers, -frac_hetero, height=bar_height, color=px_palette_pastel[2], edgecolor='black', label='Heterologous', alpha=0.7)
ax.barh(bin_centers, frac_endo, height=bar_height, color=px_palette_pastel[8], edgecolor='black', label='Endogenous', alpha=0.7)

ax.axvline(0, color='black', linewidth=0.8)
max_frac = max(frac_hetero.max(), frac_endo.max())
xtick_step = 0.1 if max_frac <= 0.25 else 0.1
xticks = np.arange(-np.ceil(max_frac / xtick_step) * xtick_step,
                   np.ceil(max_frac / xtick_step) * xtick_step + xtick_step / 2,
                   xtick_step)
ax.set_xticks(xticks)
ax.set_xticklabels([f'{abs(t) * 100:.0f}%' for t in xticks], rotation=45, ha='right')

tick_positions = np.arange(0, 17, 4)
tick_labels = [str(i) if i < 16 else '16+' for i in tick_positions]
ax.set_yticks(tick_positions)
ax.set_yticklabels(tick_labels)

ax.set_ylabel('C atoms in product')
ax.set_xlabel('Production modules')
ax.legend(frameon=False, loc='lower center', bbox_to_anchor=(0.5, -0.48))

ax.xaxis.grid(False)
ax.grid(which='major', axis='x', linestyle='-', color='grey', alpha=0.1)
# ax.tick_params(axis='both', which='both', bottom=True, top=False, left=True, right=False)
for spine in ax.spines.values():
    spine.set_color('black')
    spine.set_linewidth(1)
sns.despine()

ax.set_xlim(-0.26, 0.26)

# plt.tight_layout()
plt.savefig(os.path.join(r"./Analysis", "C_atoms_hetero_endo_diverging.png"), dpi=300, bbox_inches='tight')
plt.show()

# %%
fig, ax = plt.subplots(nrows=1, ncols=1, figsize=(2.5,3))

data=df['prot_length'].astype(int)
weights=np.ones(len(data)) / len(data)
bins = np.linspace(0, data.max(), data.max())

# plt.hist(data, bins, alpha=1, label='C',  weights=weights)
plot_hist(data=data, ax=ax, xlabel="Proteins in pathway", ylabel="Products",bins=bins, bin_color=set2_hex[2], bin_edgecolor='black')

plt.xlim(0, 20)
plt.tight_layout()
plt.savefig(os.path.join("./Analysis","protein_pathway_length_unzero.png"), dpi=300, bbox_inches=None)
plt.show()

# %%

# %%
fig, ax = plt.subplots(nrows=1, ncols=1, figsize=(2.5,3))

data=df['prot_length'].astype(int)
weights=np.ones(len(data)) / len(data)
bins = np.linspace(0, data.max(), data.max())

# plt.hist(data, bins, alpha=1, label='C',  weights=weights)
plot_hist(data=data, ax=ax, xlabel="Reactions in pathway", ylabel="Products",bins=bins, bin_color=set2_hex[2], bin_edgecolor='black')

plt.xlim(0, 20)
plt.tight_layout()
# plt.savefig(os.path.join(r"D:\1. UTK PhD\1. Lab Works\Modcell\Models\stats\syl_sg\Figures","pathway_length_unzero.png"), dpi=300, bbox_inches=None)
plt.show()


# %%
def create_bar_plot(data, threshold=0, bar_fill=npj_hex[0], bar_edge='black', figsize=(4, 3), dpi=100, 
                    xlim=None, figure_name='bar_plot.png', xlabel=None, ylabel=None, xrotation=0):
    # Filter data based on threshold
    filtered_data = {k: v for k, v in data.sort_values(ascending=False).items() if v >= threshold}
    labels = list(filtered_data.keys())
    heights = list(filtered_data.values())

    sorted_data = sorted(zip(heights, labels), reverse=True)
    heights, labels = zip(*sorted_data)

    # Create figure and axis
    fig, ax = plt.subplots(dpi=dpi, figsize=figsize)
    bars = ax.bar(labels, heights, color=bar_fill, edgecolor=bar_edge)
    ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))  # Format y axis as %

    # Customize axis ticks and remove gridlines
    ax.tick_params(axis='both', which='both', bottom=True, top=False, left=True, right=False)
    ax.grid(False)

    ax.set_xlabel(xlabel )
    ax.set_ylabel(ylabel )
    ax.grid(axis='y', which='major', linestyle='--', color='grey', alpha=0.5, visible=True, zorder=0)

    # Hide only the right and upper spines
    ax.spines['right'].set_visible(False)
    ax.spines['top'].set_visible(False)

    # plt.savefig(figure_name, dpi=dpi, bbox_inches='tight')

   
    ax.set_xticklabels(ax.get_xticklabels(), rotation=xrotation)
    ax.xaxis.grid(False)
    ax.grid(which='major', axis='y', linestyle='--', color='grey', alpha=0.5)
    ax.tick_params(axis='both', which='both', 
                   bottom=True, top=False, left=True, right=False,)
    for spine in ax.spines.values():
        spine.set_color('black')
        spine.set_linewidth(1)

    plt.tight_layout()

    plt.savefig(os.path.join(r"./Analysis",figure_name), dpi=300, bbox_inches=None)
    plt.show()


# %%
# fig, ax = plt.subplots(nrows=1, ncols=1, figsize=(5,3))

# # Split comma-separated values and flatten the list
elements = []
df['precursor_ids'] = df['precursor_ids'].apply(lambda x: x.replace('[', '').replace(']', '').replace("'",""))
for item in df['precursor_ids'].dropna():
    elements.extend([x.strip() for x in item.split(',')])

# Count occurrences of each value
from collections import Counter
value_counts = Counter(elements)
df_count = pd.DataFrame(value_counts.items(), columns=['precursor', 'count']).sort_values(by='count', ascending=False)
df_count['count'] = df_count['count']/df.shape[0]

create_bar_plot(data=df_count.set_index('precursor')['count'], threshold=0.00, bar_fill=npj_hex[0], bar_edge='black', figsize=(3, 3.5), dpi=100,
                xlim=0.5, figure_name='precursor_distribution_unzero.png', xlabel='Precursors', ylabel='Products', xrotation=90)


# %%
data_dict = {}
for precursor in df_count['precursor']:
    data_dict[precursor] = df[df['precursor_ids'].str.contains(precursor, na=False)]['pathway_length'].values
data = [data_dict[key] for key in data_dict]
labels = list(data_dict.keys())

plt.figure(figsize=(10, 5))
box = plt.boxplot(data, labels=labels, patch_artist=True)

# Set box fill color
for patch in box['boxes']:
    patch.set_facecolor('#e5c494')  # Change to your desired color

# Set outlier (fliers) marker face color
for flier in box['fliers']:
    flier.set(marker='o', color='#ff7f0e', alpha=0.7, markerfacecolor='#ff7f0e')

plt.xlabel('Precursors')
plt.ylabel('Cmol/Cmol yield')
# plt.title('Box Plots for Each List in the Dictionary')
plt.grid(False)
ax = plt.gca()
ax.tick_params(axis='both', which='both', 
                   bottom=True, top=False, left=True, right=False,)
for spine in ax.spines.values():
        spine.set_color('black')
        spine.set_linewidth(1)
sns.despine()
# plt.savefig(os.path.join(r"D:\1. UTK PhD\1. Lab Works\Modcell\Models\stats\syl_sg\Figures","precursors_vs_yield_unzero.png"), dpi=300, bbox_inches='tight')
plt.show()

# %%
df_count.count

# %%
df['product_tags'] = df['product_tags'].str.lower()
df_count = pd.DataFrame(df['product_tags'].value_counts(), columns=['count']).sort_values(by='count', ascending=False)
# df_count['count'] = df_count['count']/df.shape[0]

########## bar plot horizontal by default ##########

def create_barh_plot(data, threshold=0, bar_fill='navy', bar_edge='black', figsize=(4, 4), dpi=300, xlim=None, figure_name='bar_plot.png', xlabel=None, ylabel=None):
    # Filter data based on threshold
    filtered_data = {k: v for k, v in data.sort_values(ascending=False).items() if v >= threshold}
    labels = list(filtered_data.keys())
    heights = list(filtered_data.values())

    sorted_data = sorted(zip(heights, labels), reverse=False)
    heights, labels = zip(*sorted_data)


    # Set font properties
    plt.rcParams['font.size'] = 10
    plt.rcParams['font.family'] = 'Arial'

    # Create figure and axis
    fig, ax = plt.subplots(figsize=figsize)
    bars = ax.barh(labels, heights, color=bar_fill, edgecolor=bar_edge, zorder=3)

    # Customize axis ticks and remove gridlines
    ax.tick_params(axis='both', which='both', bottom=True, top=False, left=True, right=False)
    ax.grid(False)

    ax.set_xlabel(xlabel if xlabel else 'Frequency')
    ax.set_ylabel(ylabel if ylabel else 'Deletion reactions')
    # ax.xaxis.set_major_formatter(PercentFormatter(1, decimals=0))  # Format x axis as %
    # Hide only the right and upper spines
    ax.spines['right'].set_visible(False)
    ax.spines['top'].set_visible(False)
    
    # Grid setup
    ax.grid(axis='x', which='major', visible=True, zorder=0, linestyle='--', linewidth=0.5, color='grey', alpha=0.5)
    
    ax.tick_params(axis='both', which='both', 
                   bottom=True, top=False, left=True, right=False)
    
    for spine in ax.spines.values():
        spine.set_color('black')
        spine.set_linewidth(1)

    # Set xlim - use provided value or auto-calculate
    if xlim is not None:
        ax.set_xlim(0, xlim)
    else:
        ax.set_xlim(0, max(heights)*1.1)
    
    # Save figure - xlim is set before this
    plt.savefig(os.path.join(r"./Analysis",figure_name), dpi=300, bbox_inches='tight')

    plt.show()


create_barh_plot(data=df_count['count'], threshold=0.00, bar_fill=npj_hex[1], bar_edge='black', figsize=(3, 3.5), dpi=300,
                xlim=None, figure_name='product_class_distribution_unzero_horizontal.png', xlabel='Count of Products', ylabel='Product class')

# %%
df.product_tags

# %%
import pandas as pd
import re

# Example input dataframes (replace with your actual data)
# df_pathways: pathway, reaction_name
df_pathways = pd.read_csv(r"D:\1. UTK PhD\1. Lab Works\Modcell\Resource alloaction\modcell-resource-allocation\data\pathway_table.csv")
df_pathways['rxns'] = df_pathways['rxns'].apply(lambda x: x.replace("[","").replace("]","").replace("'","").split(", "))  # Convert string of reactions to list
df_reactions = pd.read_csv(r"D:\1. UTK PhD\1. Lab Works\Modcell\Resource alloaction\modcell-resource-allocation\data\reaction_table.csv")
cofactors = ['nadh_c', 'atp_c', 'nadph_c', 'gtp_c']
# Create a mapping from reaction_name to reaction_equation
reaction_eq_map = dict(zip(df_reactions['id'], df_reactions['rxn_str']))

# Function to extract cofactors from a single equation string
def get_cofactors_used(equation, cofactors):
    eq = equation.lower()
    found = []
    for cofactor in cofactors:
        if re.search(r'\b{}\b'.format(re.escape(cofactor)), eq):
            found.append(cofactor)
    return found

# For each pathway, collect all cofactors used in its reactions
result = []
for idx, row in df_pathways.iterrows():
    pathway = row['id']
    reactions = row['rxns']
    cofactors_found = []
    for rxn in reactions:
        eq = reaction_eq_map.get(rxn, "")
        cofactors_found.extend(get_cofactors_used(eq, cofactors))
    # Count each cofactor
    cofactor_counts = pd.Series(cofactors_found).value_counts().reindex(cofactors, fill_value=0)
    result.append({'pathway': pathway, **cofactor_counts.to_dict()})

# Create final dataframe
cofactor_usage = pd.DataFrame(result).set_index('pathway')
cofactor_usage
