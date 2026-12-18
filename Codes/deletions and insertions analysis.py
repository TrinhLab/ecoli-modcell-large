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
# # Deletion analysis for designs

# %%
import pandas as pd
import cobra as cb
from collections import Counter
import re

# Figure settings
import seaborn as sns
import matplotlib.pyplot as plt
import numpy as np
import plotly.express as px
from plotly.colors import convert_colors_to_same_type
sns.set_theme(style='ticks',font='Arial')
sns.set_context('notebook', font_scale=1.0)
sns.set_palette('pastel')
import os

set2_hex = [
    '#66c2a5', '#fc8d62', '#8da0cb',  '#e78ac3', '#a6d854', '#ffd92f', '#e5c494', '#b3b3b3']
npj_hex = [
    '#E64B35', '#4DBBD5', '#00A087', '#3C5488', '#F39B7F', '#8491B4', '#91D1C2', '#DC0000', '#7E6148', '#B09C85']
px_palette = [c if c.startswith('#') else '#{:02x}{:02x}{:02x}'.format(*map(int, re.findall(r'\d+', c)[:3])) for c in px.colors.qualitative.Prism]
px_palette_pastel = [c if c.startswith('#') else '#{:02x}{:02x}{:02x}'.format(*map(int, re.findall(r'\d+', c)[:3])) for c in px.colors.qualitative.Pastel]
px_palette_ant = [c if c.startswith('#') else '#{:02x}{:02x}{:02x}'.format(*map(int, re.findall(r'\d+', c)[:3])) for c in px.colors.qualitative.Antique]

# %matplotlib inline

# %%
#### Frequency calculations

design_param='a6_b2'

sol_df = pd.read_csv(f"../Analysis/micro-glc/results/{design_param}.csv")
freq = (
    sol_df['Deletion_id']
    .str.split(", ", expand=False)   # Split on comma (returns lists)
    .explode()                     # Flatten lists into rows
    .str.strip()                   # Remove whitespace
    .value_counts()                # Count frequencies
)
freq = pd.DataFrame(freq/sol_df.shape[0])
df = freq.copy()

# %%
### Use this only if you do not have subsystem informations.
### Caution: this may be slow
# model = cb.io.load_json_model('/lustre/isaac24/proj/UTK0336/Modcell/Modcell_study_new/Cases/ecoli_gem_148/input/parent-model-generation/iML1515.json')

# reaction_dict = {'ID': [], 'Name': [], 'Formula': [], 'Subsystem': []}
# for r in model.reactions:
#     reaction_dict['ID'].append(r.id)
#     reaction_dict['Name'].append(r.name)
#     reaction_dict['Formula'].append(r.reaction)
#     reaction_dict['Subsystem'].append(r.subsystem)
# reaction_df = pd.DataFrame(reaction_dict).set_index('ID')
# reaction_df.to_csv('../parent-model-generation/reaction_list_iML1515.csv', index=True)

# %%
# import reaction information
reaction_df = pd.read_csv('../parent-model-generation/reaction_list_iML1515.csv', index_col='ID')

# modify frequency dataframe
df = freq.copy()
df['ID'] = df.index
df.reset_index(drop=True, inplace=True)

# %%
top_n = 20

# get subsyem for reaction id
def get_subsystem(rxn_id):
    # Take rxn id and gives out the subsystem. If not found in model, look into reaction_df
    try:
        return model.reactions.get_by_id(rxn_id).subsystem
    except:
        return reaction_df.loc[rxn_id, 'Subsystem']

## Add subsystem, name, and formula information to the frequency dataframe
df['subsystem'] = df['ID'].map(get_subsystem)
try:
    df['Name'] = df['ID'].map(lambda x: model.reactions.get_by_id(x).name)
    df['Formula'] = df['ID'].map(lambda x: model.reactions.get_by_id(x).reaction)
except:
    df['Name'] = df['ID'].map(lambda x: reaction_df.loc[x, 'Name'])
    df['Formula'] = df['ID'].map(lambda x: reaction_df.loc[x, 'Formula'])

# %%
# Get usage information for top n deletions

usage = Counter(df.loc[0:top_n-1,'subsystem']).most_common()
labels = [x[0] for x in usage]
fraction = [x[1]/top_n for x in usage]

# %%
# Plot distribution of subsystems in top deletions

plt.close('all')
with plt.rc_context({'figure.figsize': (4, 4)}):
    fig, ax = plt.subplots()
    ax.pie(x=fraction, labels=labels, autopct='%1.0f%%')
    # plt.savefig(f'../Analysis/{design_param}_top_deletions_pie_micro-glc.png', dpi=300, bbox_inches='tight')
    plt.show()


# %% [markdown]
# ### Deletion frequency plot

# %%
########## bar plot horizontal by default ##########

def create_bar_plot(data, threshold=0, bar_fill='navy', bar_edge='black', figsize=(4, 4), dpi=300, xlim=None, figure_name='bar_plot.png'):
    # Filter data based on threshold
    filtered_data = {k: v for k, v in data.sort_values(ascending=True).items() if v >= threshold}
    labels = list(filtered_data.keys())
    heights = list(filtered_data.values())

    # Create figure and axis
    plt.rcParams['font.size'] = 11
    fig, ax = plt.subplots(figsize=figsize)
    bars = ax.barh(labels, heights, color=bar_fill, edgecolor=bar_edge, zorder=3)

    # Customize axis ticks and remove gridlines
    ax.tick_params(axis='both', which='both', bottom=True, top=False, left=True, right=False)
    ax.grid(False)

    ax.set_xlabel('Frequency')
    ax.set_ylabel('Deletion reactions')
    ax.set_ylim(bottom=-1, top=len(labels))
    ax.set_xlim(right=xlim)
    ax.tick_params(axis='y', which='major', labelsize=11)
    ax.set_xticks(np.arange(0, 0.9, 0.2))
    ax.grid(axis='x', which='major', visible=True, zorder=0, linestyle='--', linewidth=0.5, color='lightgrey')
    ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda x, _: '{:.0%}'.format(x)))

    # Hide only the right and upper spines
    ax.spines['right'].set_visible(False)
    ax.spines['top'].set_visible(False)
    ax.spines['left'].set_color('black')
    ax.spines['bottom'].set_color('black')
    plt.tight_layout()
    fig.set_size_inches(figsize[0], figsize[1])

    plt.savefig(os.path.join('../Analysis', figure_name), dpi=dpi)

    plt.show()

bar_top=top_n - 1
create_bar_plot(df.loc[0:bar_top][['ID','count']].set_index('ID')['count'], threshold=0.01, bar_fill=px_palette_pastel[2], bar_edge='black', 
                figsize=(3.25, 4), dpi=300, xlim=0.9, figure_name=f'deletion_frequency_bar_plot-{design_param}-micro-glc.png')

# %%
### Deletion frequency bar plot with subsystem information

import os
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.colors import to_rgba

def create_bar_plot(
    data,
    threshold=0,
    bar_edge='black',
    face_alpha=0.85,
    figsize=(4, 4),
    dpi=300,
    xlim=None,
    figure_name='bar_plot.png',
    id_col='ID',
    value_col='count',
    subsystem_col='subsystem',
    color_map=None
):
    filtered = (
        data[[id_col, value_col, subsystem_col]]
        .loc[data[value_col] >= threshold]
        .sort_values(by=value_col, ascending=True)
        .fillna({subsystem_col: 'Unknown'})
        .copy()
    )

    if color_map is None:
        subsystems = filtered[subsystem_col].unique()
        color_map = {s: npj_hex[i % len(npj_hex)] for i, s in enumerate(subsystems)}

    fig, ax = plt.subplots(figsize=figsize)
    ax.barh(
        filtered[id_col],
        filtered[value_col],
        color=[to_rgba(color_map[s], face_alpha) for s in filtered[subsystem_col]],
        edgecolor=bar_edge,
        linewidth=1.0,
        zorder=3
    )

    ax.set(xlabel='Frequency', ylabel='Deletion reactions',
           ylim=(-1, len(filtered)), xlim=(None, xlim))
    ax.grid(axis='x', which='major', visible=True, zorder=0,
            linestyle='--', linewidth=0.5, color='lightgrey')
    ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda x, _: f'{x:.0%}'))
    ax.tick_params(axis='both', which='both', bottom=True, top=False, left=True, right=False)

    sns.despine()

    # ax.legend(
    #     handles=[
    #         Patch(facecolor=to_rgba(c, face_alpha), edgecolor=bar_edge, label=s)
    #         for s, c in color_map.items() if s in filtered[subsystem_col].values
    #     ],
    #     title='Subsystem', bbox_to_anchor=(1.02, 1), loc='upper left', frameon=False
    # )

    plt.tight_layout()
    # plt.savefig(os.path.join('../Analysis', figure_name), dpi=dpi, bbox_inches='tight')
    plt.show()


bar_top = top_n - 1

create_bar_plot(
    df.loc[0:bar_top, ['ID', 'count', 'subsystem']],
    threshold=0.01,
    bar_edge='black',
    figsize=(4, 4),
    dpi=300,
    xlim=0.8,
    figure_name=f'deletion_frequency_bar_plot-{design_param}-micro-glc.png'
)


# %% [markdown]
# ### Module insertion frquency plot

# %%
solution_id = 'a6_b2'

base_path = "/lustre/isaac24/proj/UTK0336/Modcell/Modcell_study_new/Cases/ecoli_gem_148"
pf_path = os.path.join(base_path,'Analysis/micro-glc/results','{}.csv'.format(solution_id))

pathway_table_path = os.path.join(base_path, 'input','pathway_table.csv')

df = pd.read_csv(pf_path)
####
df.reset_index(inplace=True, drop=True)

df.drop_duplicates(subset=['Deletion_id']+list(df.filter(regex='(module)')), inplace=True)
df.set_index('Solution index', inplace=True)

df = df[df.columns.drop(list(df.filter(regex='(module)|(Deletion)|Unnamed')))] # Drop module columns and deletion columns
df = df.rename(lambda x: x.replace('(objective)', ''), axis='columns') # rename columns to product ids

df_module = pd.read_csv(pf_path)
####
df_module.reset_index(inplace=True, drop=True)
# df.Deletion_id = df.Deletion_id.apply(lambda x: ', '.join(sorted(x.split(', '))))
df_module.drop_duplicates(subset=['Deletion_id']+list(df_module.filter(regex='(module)')), inplace=True)
df_module.set_index('Solution index', inplace=True)

cpf = df >= 0.5
comp = cpf.sum(axis=1)

df_module = df_module.loc[comp[comp >= 1].index]

# 1. Filter for columns containing 'modules'
module_cols = df_module.filter(like='(module)')

# 2. Stack, split, explode, strip, and count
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
element_counts_df = pd.DataFrame(element_counts, index=element_counts.index)
element_counts_df['relative_frequency'] = element_counts_df['count'] / df_module.shape[0] 
element_counts_df['relative_frequency_pair'] = element_counts_df['count'] / module_cols.count().sum()
# element_counts_df.head(20)

########## bar plot horizontal by default ##########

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

    # plt.savefig(os.path.join('./Analysis', figure_name), dpi=dpi)

    plt.show()


create_bar_plot(element_counts_df['relative_frequency_pair'], threshold=0.01, bar_fill=npj_hex[6], bar_edge='black', 
                figsize=(4, 4), dpi=300, xlim=0.25, figure_name=f'module_insertion_frequency_bar_plot-design-pair-{solution_id}-micro-glc.png')

# %%
export_df = df.rename(columns={'count':'Count (%)'})
export_df = export_df[['ID','Name','Formula','subsystem','Count (%)']]
export_df.to_csv(f'../Analysis/{design_param}_deletion_frequencies_micro-glc.csv', index=False)

# %% [markdown]
# # Write escher

# %%
df.loc[0:top_n-1,['ID','count']].to_csv(f'../figures/escher/{design_param}_top_escher_input.csv', index=False)

# %%
