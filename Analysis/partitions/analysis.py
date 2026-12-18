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
import re
from scipy.stats import spearmanr, pearsonr

# Figure settings
import string
import seaborn as sns
import matplotlib.pyplot as plt
import plotly.express as px

sns.set_style("ticks", {'font.family': 'Arial',})
sns.set_context("notebook", font_scale=1.0)

set2_hex = [
    '#66c2a5', '#fc8d62', '#8da0cb',  '#e78ac3', '#a6d854', '#ffd92f', '#e5c494', '#b3b3b3']
npj_hex = [
    '#E64B35', '#4DBBD5', '#00A087', '#3C5488', '#F39B7F', '#8491B4', '#91D1C2', '#DC0000', '#7E6148', '#B09C85']

okabe_ito = [
    '#E69F00', '#56B4E9', '#009E73', '#F0E442', '#0072B2', '#D55E00', '#CC79A7', '#000000'  
]

px_palette = [c if c.startswith('#') else '#{:02x}{:02x}{:02x}'.format(*map(int, re.findall(r'\d+', c)[:3])) for c in px.colors.qualitative.Prism]

px_palette_ant = [c if c.startswith('#') else '#{:02x}{:02x}{:02x}'.format(*map(int, re.findall(r'\d+', c)[:3])) for c in px.colors.qualitative.Pastel]

# %matplotlib inline

# Directories
ANALYSIS_DIR = '../'


# %%
df_pathway = pd.read_csv("../../pathway_table_all.csv")
df_pathway.head()


# %%
def get_products(df):
    products = []
    for name in df.columns:
        if 'objective' in name:
            products.append(name.replace('(objective)',''))
    return products


# Obtain relevant info for a given case
def process_case(pid):

    apf = pd.read_csv(f'{ANALYSIS_DIR}/partitions/micro-glc/partition_{pid}_a/results/a6_b2.csv')
    bpf = pd.read_csv(f'{ANALYSIS_DIR}/partitions/micro-glc/partition_{pid}_b/results/a6_b2.csv')

    aprod = get_products(apf)
    bprod = get_products(bpf)

    # Load full solutions
    afpf = pd.read_csv(f'{ANALYSIS_DIR}/partitions/pf_partition_{pid}_a.csv')
    bfpf = pd.read_csv(f'{ANALYSIS_DIR}/partitions/pf_partition_{pid}_b.csv')

    # Only keep objectives that were recalculated:
    afpf = afpf.loc[:, ~afpf.columns.str.contains('objective_$')]
    bfpf = bfpf.loc[:, ~bfpf.columns.str.contains('objective_$')]

    ## Convert column names to original:
    def col_rename(name):
        # Names originally starting with numbers have an x inserted before,
        if 'objective' in name:
            prodid = re.search('(?:x|z)?(.*)_objective(_calc)?', name).group(1) #TODO: Is it x or z, or both (see safe_product_id method in matlab code)
            return f'{prodid}(objective)'
        else:
            return name

    afpf.rename(columns=col_rename, inplace=True)  
    bfpf.rename(columns=col_rename, inplace=True)
    
    # Compute unknown compatibility of each design
    compat_t = 0.5

    def find_compat(design_df, unknown_prod_id):
        odf = design_df[design_df.columns[design_df.columns.str.contains('(objective)', regex=False)]]
        odf.columns = odf.columns.str.replace('(objective)', '', regex=False)
        cdf = odf.round(2) >= compat_t
        return cdf[unknown_prod_id].sum(axis=1)

    a_uc = find_compat(afpf,bprod)
    b_uc = find_compat(bfpf,aprod)
    
    # Compute known compatibility
    a_c = find_compat(afpf,aprod)
    b_c = find_compat(bfpf,bprod)
    
    # Package return:
    info = {}
    info['a_uc'] = a_uc
    info['b_uc'] = b_uc
    info['a_c'] = a_c
    info['b_c'] = b_c
    
    info['afpf'] = afpf
    info['bfpf'] = bfpf
    
    return info

infos = {case:process_case(case) for case in [1,2,3]}


# %% [markdown]
# ## Compatibility distributions

# %%
import numpy as np
import matplotlib.ticker as mticker
from matplotlib.colors import to_rgba

col_a = to_rgba(npj_hex[1], 0.5)
col_b = to_rgba(npj_hex[4], 0.5)

def plot_hist_pair(ax, data_a, data_b, binwidth=1):
    all_data = np.concatenate([data_a.dropna().values, data_b.dropna().values])
    bins = np.arange(0, all_data.max() + binwidth + 1, binwidth)

    counts_a, edges = np.histogram(data_a.dropna(), bins=bins)
    counts_b, _     = np.histogram(data_b.dropna(), bins=bins)
    pct_a = counts_a / counts_a.sum() * 100
    pct_b = counts_b / counts_b.sum() * 100

    ax.bar(edges[:-1], pct_a, width=np.diff(edges),
           align='edge', color=col_a, edgecolor=col_a,
           linewidth=0.8, label='a', zorder=2)
    ax.bar(edges[:-1], pct_b, width=np.diff(edges),
           align='edge', color=col_b, edgecolor=col_b,
           linewidth=0.8, label='b', zorder=3)

    ax.set_xlim(left=0)
    ax.set_ylim(bottom=0)
    ax.grid(False)
    ax.set_xlabel('')
    ax.yaxis.set_major_formatter(mticker.FuncFormatter(lambda x, _: f'{x:.0f}%'))

ncols = 3
nrows = 2
fig, axs = plt.subplots(nrows=nrows, ncols=ncols, figsize=(3*ncols, 3*nrows))

for i in [1, 2, 3]:
    plot_hist_pair(axs[0, i-1], infos[i]['a_uc'], infos[i]['b_uc'])

for i in [1, 2, 3]:
    plot_hist_pair(axs[1, i-1], infos[i]['a_c'], infos[i]['b_c'])

axs[0, 1].set_title('Unknown Compatibility', y=-0.25, size=12)
axs[1, 1].set_title('Known Compatibility', y=-0.25, size=12)

fig.text(-0.01, 0.75, 'Percent (%)', va='center', rotation='vertical', size=12)
fig.text(-0.01, 0.25, 'Percent (%)', va='center', rotation='vertical', size=12)

for n, ax in enumerate(axs.flat):
    ax.text(-0.15, 1.05, string.ascii_uppercase[n], transform=ax.transAxes, size=12)

from matplotlib.patches import Patch
handles = [Patch(facecolor=col_a, edgecolor=col_a, label='a'),
           Patch(facecolor=col_b, edgecolor=col_b, label='b')]
axs[0, 0].legend(handles=handles, frameon=False)

sns.despine()
plt.tight_layout()
# plt.savefig('compat_hist.png', dpi=300, bbox_inches='tight')


# %%
# Plot as a compact box plot
plt.figure(figsize=(4,3.5))
# Create nice dataframe for seaborn: partition | compatibility (choose one type) | replicate
acases_list = []
for rep in [1,2,3]:
    for part in ['a','b']:
        casedf = infos[rep][f'{part}_uc']
        casedf.name = 'compatibility'
        casedf = casedf.to_frame()
        casedf['partition'] = part
        casedf['replicate'] = str(rep)
        acases_list.append(casedf)
acases = pd.concat(acases_list)

acases['compatibility'] = pd.to_numeric(acases['compatibility'])

ax = sns.boxplot(x="replicate", y="compatibility", data=acases, hue="partition",
                 palette={'a': npj_hex[1], 'b': npj_hex[4]},
                 boxprops=dict(alpha=0.7)
                 )

# Add number of observations
nobs =  acases.groupby(['partition','replicate']).apply(lambda x: 'n: {}'.format(len(x)))

for tick, label in enumerate(ax.get_xticklabels()):
    ax_replicate = label.get_text()

    for j, ax_partition in enumerate(ax.get_legend_handles_labels()[1]):
        x_offset = (j - 0.5) * 2/5
        med_val = 40 
        num = nobs[ax_partition, ax_replicate]

        ax.text(tick + x_offset, med_val + 0.1, num,
                horizontalalignment='center', size=8, color='gray', weight='semibold')


plt.yticks([0,10,20,30,40])
sns.despine()
plt.xlabel('Replicate')
plt.ylabel('Unknown compatibility')
plt.legend(loc='upper right', frameon=True)
plt.ylim(bottom=0, top=40)
plt.tight_layout()
plt.savefig('compat_distrb.png', dpi=300)


# %% [markdown]
# ## Correlation between known and unkown compatibility

# %%
# Do designs with high known compatibility tend to have higher unknown compatibility?
sns.set_style("ticks")
ncols=3
nrows=1
fig, axs = plt.subplots(nrows=nrows, ncols=ncols, figsize=(7,3), sharey=True)
ax = axs.flat

plt.setp(axs, xticks=[0,10,20,30,40], yticks=[0,10,20,30,40])

scatter_col = to_rgba(px_palette_ant[6], 0.9)

for i in [1,2,3]:  
    cax = ax[i-1]
    x = pd.concat([infos[i]['a_uc'], infos[i]['b_uc']])
    y = pd.concat([infos[i]['a_c'], infos[i]['b_c']])
    cax.scatter(x, y, color=scatter_col, edgecolors='black', linewidths=0.75, s=25)
    cax.grid(False)
    cax.set_xlim(left=0, right=40)
    cax.set_ylim(bottom=0, top=40)
    sns.despine()

fig.text(0.5, -0.05, 'Known Compatibility', ha='center', size=12)
fig.text(-0.02, 0.5, 'Unknown Compatibility', va='center', rotation='vertical', size=12)

# Add correlation coefficients
for n, ax in enumerate(axs.flat):
    i = n+1
    x = pd.concat([infos[i]['a_uc'], infos[i]['b_uc']])
    y = pd.concat([infos[i]['a_c'], infos[i]['b_c']])
    (srho,p) = spearmanr(x,y)
    ax.text(.1, .9, '$R^2$={:.2f}'.format(srho), transform=ax.transAxes, size=12)

# Add subplot labels
for n, ax in enumerate(axs.flat):
    ax.text(-0.05, 1.1, 'Replicate {}'.format(n+1), transform=ax.transAxes, size=12)

plt.tight_layout()
plt.subplots_adjust(wspace=0.15)
plt.tight_layout()
plt.savefig('compat_correl.png', dpi=300)


# %%
# Combined correlation: all replicates on one axes (hollow points, colored edges)
from matplotlib.colors import to_rgba

sns.set_style("ticks")
fig, ax = plt.subplots(figsize=(4, 4))

rep_edge = [to_rgba(npj_hex[i], 0.75) for i in [0, 1, 3]]

for i in [1, 2, 3]:
    x = pd.concat([infos[i]['a_uc'], infos[i]['b_uc']])
    y = pd.concat([infos[i]['a_c'], infos[i]['b_c']])
    srho, _ = spearmanr(x, y)
    ax.scatter(
        x, y,
        facecolors='none',
        edgecolors=rep_edge[i - 1],
        linewidths=0.75,
        s=25,
        label=f'R{i}, $R^2$={srho:.2f}',
    )

ax.set_xlim(0, 40)
ax.set_ylim(0, 40)
ax.set_xticks([0, 10, 20, 30, 40])
ax.set_yticks([0, 10, 20, 30, 40])
ax.set_xlabel('Known Compatibility')
ax.set_ylabel('Unknown Compatibility')
ax.grid(False)
sns.despine()
ax.legend(
    frameon=True, loc='upper left', ncol=1, handletextpad=0.01,
)

plt.tight_layout()
plt.savefig('compat_correl_combined.png', dpi=300)


# %%
# Analysis: Unknown compatibility by product type (heterologous vs endogenous)

# Classify products as heterologous or endogenous using df_pathway
het_products = set(df_pathway[df_pathway['hetero'] == True]['id'].values)
endo_products = set(df_pathway[df_pathway['hetero'] == False]['id'].values)

# Compute compatibility metrics for each design, broken down by product type
def compute_typed_compat(info_dict, compat_t=0.5):
    """
    For each case, compute:
    - known_het: # compatible heterologous products in known set
    - known_endo: # compatible endogenous products in known set
    - unknown_het: # compatible heterologous products in unknown set
    - unknown_total: total unknown compatibility
    """
    results = []
    
    for case_id in [1, 2, 3]:
        info = info_dict[case_id]
        
        # Process partition a (known = a products, unknown = b products)
        aprod = get_products(pd.read_csv(f'{ANALYSIS_DIR}/partitions/micro-glc/partition_{case_id}_a/results/a6_b2.csv'))
        bprod = get_products(pd.read_csv(f'{ANALYSIS_DIR}/partitions/micro-glc/partition_{case_id}_b/results/a6_b2.csv'))
        
        afpf = info['afpf']
        odf_a = afpf[afpf.columns[afpf.columns.str.contains('(objective)', regex=False)]]
        odf_a.columns = odf_a.columns.str.replace('(objective)', '', regex=False)
        cdf_a = odf_a.round(2) >= compat_t
        
        # Known compatibility (a products)
        a_het = [p for p in aprod if p in het_products]
        a_endo = [p for p in aprod if p in endo_products]
        known_het_a = cdf_a[a_het].sum(axis=1) if a_het else pd.Series(0, index=cdf_a.index)
        known_endo_a = cdf_a[a_endo].sum(axis=1) if a_endo else pd.Series(0, index=cdf_a.index)
        
        # Unknown compatibility (b products)
        b_het = [p for p in bprod if p in het_products]
        unknown_het_a = cdf_a[b_het].sum(axis=1) if b_het else pd.Series(0, index=cdf_a.index)
        unknown_total_a = info['a_uc']
        
        for idx in cdf_a.index:
            results.append({
                'case': case_id,
                'partition': 'a',
                'known_het': known_het_a.loc[idx],
                'known_endo': known_endo_a.loc[idx],
                'unknown_het': unknown_het_a.loc[idx],
                'unknown_total': unknown_total_a.loc[idx]
            })
        
        # Process partition b (known = b products, unknown = a products)
        bfpf = info['bfpf']
        odf_b = bfpf[bfpf.columns[bfpf.columns.str.contains('(objective)', regex=False)]]
        odf_b.columns = odf_b.columns.str.replace('(objective)', '', regex=False)
        cdf_b = odf_b.round(2) >= compat_t
        
        # Known compatibility (b products)
        b_het = [p for p in bprod if p in het_products]
        b_endo = [p for p in bprod if p in endo_products]
        known_het_b = cdf_b[b_het].sum(axis=1) if b_het else pd.Series(0, index=cdf_b.index)
        known_endo_b = cdf_b[b_endo].sum(axis=1) if b_endo else pd.Series(0, index=cdf_b.index)
        
        # Unknown compatibility (a products)
        a_het = [p for p in aprod if p in het_products]
        unknown_het_b = cdf_b[a_het].sum(axis=1) if a_het else pd.Series(0, index=cdf_b.index)
        unknown_total_b = info['b_uc']
        
        for idx in cdf_b.index:
            results.append({
                'case': case_id,
                'partition': 'b',
                'known_het': known_het_b.loc[idx],
                'known_endo': known_endo_b.loc[idx],
                'unknown_het': unknown_het_b.loc[idx],
                'unknown_total': unknown_total_b.loc[idx]
            })
    
    return pd.DataFrame(results)

# Compute the typed compatibility data
typed_compat = compute_typed_compat(infos)

# Figure 1: Unknown het compatibility vs. Known het compatibility
fig1, axes1 = plt.subplots(1, 3, figsize=(6, 3), sharey=True, sharex=True)
for i, case_id in enumerate([1, 2, 3]):
    ax = axes1[i]
    case_data = typed_compat[typed_compat['case'] == case_id]
    ax.scatter(case_data['known_het'], case_data['unknown_het'], 
               color=scatter_col, edgecolors='black', linewidths=0.75, s=25, alpha=0.6)
    ax.set_xlabel('Known het. compat.')
    if i == 0:
        ax.set_ylabel('Unknown het. compat.')
    ax.text(0.5, 1.05, f'Replicate {case_id}', 
            transform=ax.transAxes, size=12, ha='center')
    
    # Add correlation
    r, _ = pearsonr(case_data['known_het'], case_data['unknown_het'])
    ax.text(0.1, 0.9, f'$R^2$={r**2:.2f}', transform=ax.transAxes, size=12)
    ax.grid(False)
    sns.despine(ax=ax)

# Set consistent axis limits
plt.setp(axes1, xlim=(0, 20), ylim=(0, 20))
plt.tight_layout()
plt.savefig('compat_het_vs_het.png', dpi=300, bbox_inches='tight')
plt.show()

# Figure 2: Unknown het compatibility vs. Known endo compatibility
fig2, axes2 = plt.subplots(1, 3, figsize=(6, 3), sharey=True, sharex=True)
for i, case_id in enumerate([1, 2, 3]):
    ax = axes2[i]
    case_data = typed_compat[typed_compat['case'] == case_id]
    ax.scatter(case_data['known_endo'], case_data['unknown_het'], 
               color=scatter_col, edgecolors='black', linewidths=0.75, s=25, alpha=0.6)
    ax.set_xlabel('Known endo. compat.')
    if i == 0:
        ax.set_ylabel('Unknown het. compat.')
    ax.text(0.5, 1.05, f'Replicate {case_id}', 
            transform=ax.transAxes, size=12, ha='center')
    
    # Add correlation
    r, _ = pearsonr(case_data['known_endo'], case_data['unknown_het'])
    ax.text(0.1, 0.9, f'$R^2$={r**2:.2f}', transform=ax.transAxes, size=12)
    ax.grid(False)
    sns.despine(ax=ax)

# Set consistent axis limits
plt.setp(axes2, xlim=(0, 20), ylim=(0, 20))
plt.tight_layout()
plt.savefig('compat_het_vs_endo.png', dpi=300, bbox_inches='tight')
plt.show()

# Figure 3: Overall unknown compatibility vs. Known het compatibility
fig3, axes3 = plt.subplots(1, 3, figsize=(6, 3), sharey=True, sharex=True)
for i, case_id in enumerate([1, 2, 3]):
    ax = axes3[i]
    case_data = typed_compat[typed_compat['case'] == case_id]
    ax.scatter(case_data['known_het'], case_data['unknown_total'], 
               color=scatter_col, edgecolors='black', linewidths=0.75, s=25, alpha=0.6)
    ax.set_xlabel('Known het. compat.')
    if i == 0:
        ax.set_ylabel('Unknown total compat.')
    ax.text(0.5, 1.05, f'Replicate {case_id}', 
            transform=ax.transAxes, size=12, ha='center')
    
    # Add correlation
    r, _ = pearsonr(case_data['known_het'], case_data['unknown_total'])
    ax.text(0.1, 0.9, f'$R^2$={r**2:.2f}', transform=ax.transAxes, size=12)
    ax.grid(False)
    sns.despine(ax=ax)

# Set consistent axis limits
plt.setp(axes3, xlim=(0, 20), ylim=(0, 40))
plt.savefig('compat_total_vs_het.png', dpi=300, bbox_inches='tight')
plt.show()

print(f"Analysis complete. Processed {len(typed_compat)} designs across 3 replicates.")
print(f"Heterologous products identified: {len(het_products)}")
print(f"Endogenous products identified: {len(endo_products)}")


# %% [markdown]
#
# Estimate contribution of reaction deletions to unkown compatibility:
#
# uc contribution of Ri = sum of uc in designs where Ri appears / total designs 
#

# %%
# Get list of possible deletions
def get_del(del_series):
    deletions = []
    for dels in del_series:
        deletions.extend(dels.split(', '))
    return set(deletions) 

uniqdel = set()
for i in [1,2,3]: 
    dela = get_del(infos[i]['afpf']['Deletion_id'])
    delb = get_del(infos[i]['bfpf']['Deletion_id'])
    uniqdel = uniqdel.union(dela).union(delb)


# Obtain contributions:
def obtain_contrib(rxn_id, deldf):
    contrib = 0
    for idx,row in deldf.iterrows():
        if rxn_id in row['Deletion_id'].split(', '):
            contrib = contrib + row['uc']
    return contrib/deldf.shape[0]


contrib = pd.DataFrame()
contrib['id'] = list(uniqdel)

for i in [1,2,3]:
    auc = infos[i]['a_uc']
    auc.name = 'uc'
    dfa = pd.concat([infos[i]['afpf']['Deletion_id'],auc], axis=1)
    
    buc = infos[i]['b_uc']
    buc.name = 'uc'
    bfa = pd.concat([infos[i]['bfpf']['Deletion_id'],buc], axis=1)
    
    deldf = pd.concat([dfa,bfa])
    contrib[i] = contrib['id'].map(lambda x: obtain_contrib(x, deldf))

contrib['mean'] = contrib[[1,2,3]].mean(axis=1)
contrib['std'] = contrib[[1,2,3]].std(axis=1)
contrib = contrib.sort_values(by='mean', ascending=False)
contrib.head(10)

# %%
contrib.to_csv('ucc_deletion_contributions.csv', index=False)

# %% [markdown]
#
# ## SHAP Analysis on Gradient-Boosted Model
#
# Each design is encoded as a binary vector over all possible reaction deletions.
# An XGBoost regressor is trained to predict `uc`, then SHAP values (Shapley Additive exPlanations) fairly attribute each reaction's contribution to the model output — accounting for **deletion interaction effects** that the naive marginal approach misses.
#

# %%

# Build binary deletion feature matrix: rows = designs, columns = reactions (1 if deleted)
from sklearn.preprocessing import MultiLabelBinarizer
from sklearn.feature_selection import VarianceThreshold

all_rows = []
for i in [1, 2, 3]:
    for part in ['a', 'b']:
        fpf = infos[i][f'{part}fpf']
        uc_vals = infos[i][f'{part}_uc'].values
        del_lists = fpf['Deletion_id'].str.split(', ').tolist()
        for dl, uc_val in zip(del_lists, uc_vals):
            all_rows.append({'del_list': dl, 'uc': uc_val})

all_data = pd.DataFrame(all_rows)

mlb = MultiLabelBinarizer(classes=sorted(uniqdel))
X_full = pd.DataFrame(mlb.fit_transform(all_data['del_list']), columns=mlb.classes_)
y = all_data['uc'].values
print(f'Raw feature matrix: {X_full.shape[0]} designs × {X_full.shape[1]} reactions')

# --- Feature pruning ---
# 1. Remove zero-variance features (reactions that never appear or always appear in all designs)
sel = VarianceThreshold(threshold=0)
X_pruned = X_full.loc[:, sel.fit(X_full).get_support()]
print(f'After zero-variance removal: {X_pruned.shape[1]} reactions')

# 2. Remove highly correlated features (|r| > 0.99): keep the first of each correlated pair
corr_matrix = X_pruned.corr().abs()
upper = corr_matrix.where(np.triu(np.ones(corr_matrix.shape), k=1).astype(bool))
to_drop = [col for col in upper.columns if any(upper[col] > 0.99)]
X = X_pruned.drop(columns=to_drop)
print(f'After high-correlation removal (|r| > 0.99): dropped {len(to_drop)}, {X.shape[1]} reactions remain')
print(f'UC range: [{y.min()}, {y.max()}], mean: {y.mean():.2f}')

# %%
y

# %%

import xgboost as xgb
import shap
from sklearn.model_selection import RandomizedSearchCV, KFold, train_test_split

# --- Train/test split: hold out 20% for final evaluation ---
X_train, X_test, y_train, y_test = train_test_split(
    X, y, test_size=0.2, random_state=42, shuffle=True
)
print(f'Training set: {X_train.shape[0]} designs')
print(f'Test set:     {X_test.shape[0]} designs\n')

# --- Hyperparameter search with 5-fold CV on training set only ---
param_dist = {
    'n_estimators':      [100, 200, 300, 500],
    'max_depth':         [3, 4, 5, 6],
    'learning_rate':     [0.01, 0.05, 0.1, 0.2],
    'subsample':         [0.6, 0.8, 1.0],
    'colsample_bytree':  [0.6, 0.8, 1.0],
    'reg_alpha':         [0, 0.1, 0.5],
    'reg_lambda':        [1, 2, 5],
}

cv = KFold(n_splits=5, shuffle=True, random_state=42)
search = RandomizedSearchCV(
    xgb.XGBRegressor(random_state=42, n_jobs=1, verbosity=0),
    param_distributions=param_dist,
    n_iter=50,
    scoring='r2',
    cv=cv,
    random_state=42,
    n_jobs=-1,
    verbose=1,
    refit=True  # refits on full training set after search
)
search.fit(X_train, y_train)

print(f'Best CV R² (train): {search.best_score_:.3f}  ← from 5-fold CV on training set')
print(f'Test R²:            {search.best_estimator_.score(X_test, y_test):.3f}  ← held-out test set (most honest)')
print(f'Best params: {search.best_params_}\n')

# --- Refit on ALL data for SHAP (SHAP is descriptive, not predictive) ---
model = xgb.XGBRegressor(**search.best_params_, random_state=42, n_jobs=-1, verbosity=0)
model.fit(X, y)
print(f'Model refitted on full dataset ({X.shape[0]} designs) for SHAP analysis')

# Compute exact SHAP values via TreeExplainer (efficient for tree models)
explainer = shap.TreeExplainer(model)
shap_values = explainer(X)

# Global importance: mean and std of |SHAP value| per reaction across all designs
shap_importance = pd.DataFrame({
    'id': X.columns,
    'mean_abs_shap': np.abs(shap_values.values).mean(axis=0),
    'std_abs_shap':  np.abs(shap_values.values).std(axis=0)
}).sort_values('mean_abs_shap', ascending=False).reset_index(drop=True)

shap_importance.head(10)


# %%

top_n = 15
top_shap = shap_importance.head(top_n)
top_naive = contrib.head(top_n)

# SHAP importance bar chart
fig, ax = plt.subplots(figsize=(4, 4))
ax.barh(top_shap['id'][::-1], top_shap['mean_abs_shap'][::-1],
        xerr=top_shap['std_abs_shap'][::-1],
        color=npj_hex[0], edgecolor='black', linewidth=1.0,
        error_kw=dict(ecolor='black', elinewidth=0.8, capsize=3))
ax.set_xlabel('Mean |SHAP value|')
ax.set_title('SHAP Importance')
sns.despine()
plt.tight_layout()
# plt.savefig('shap_importance.png', dpi=300, bbox_inches='tight')
plt.show()

# Naive contribution bar chart
fig, ax = plt.subplots(figsize=(4, 4))
ax.barh(top_naive['id'][::-1], top_naive['mean'][::-1],
        xerr=top_naive['std'][::-1],
        color=npj_hex[1], edgecolor='black', linewidth=1.0,
        error_kw=dict(ecolor='black', elinewidth=0.8, capsize=3))
ax.set_xlabel('UCC score')
ax.set_title('UCC')
sns.despine()
plt.tight_layout()
plt.savefig('naive_contribution.png', dpi=300, bbox_inches='tight')
plt.show()

# SHAP beeswarm: beeswarm creates its own figure, resize and restyle after the call
shap.plots.beeswarm(shap_values, max_display=15, show=False)
fig = plt.gcf()
fig.set_size_inches(4, 4)
ax = plt.gca()
# Match font family and sizes to the rest of the notebook
for item in [ax.title, ax.xaxis.label, ax.yaxis.label]:
    item.set_fontfamily('Arial')
    item.set_fontsize(plt.rcParams['axes.labelsize'])
for item in ax.get_xticklabels() + ax.get_yticklabels():
    item.set_fontfamily('Arial')
    item.set_fontsize(plt.rcParams['xtick.labelsize'])

# Simplify y-tick labels: change "Sum of X other features" to "X others"
yticklabels = [label.get_text() for label in ax.get_yticklabels()]
new_labels = []
for text in yticklabels:
    if 'Sum of' in text and 'other features' in text:
        # Extract the number
        match = re.search(r'Sum of (\d+) other features', text)
        if match:
            num = match.group(1)
            new_labels.append(f'{num} others')
        else:
            new_labels.append(text)
    else:
        new_labels.append(text)
ax.set_yticklabels(new_labels, fontfamily='Arial', fontsize=plt.rcParams['xtick.labelsize'])

# Customize colorbar: replace "Low"/"High" with "0"/"1" for binary deletion features
cbar_ax = fig.axes[-1]  # colorbar is typically the last axes
cbar_ax.set_yticks([0, 1])
cbar_ax.set_yticklabels(['0', '1'])
cbar_ax.set_ylabel('Deletion', fontfamily='Arial', fontsize=plt.rcParams['axes.labelsize'])
for item in cbar_ax.get_yticklabels():
    item.set_fontfamily('Arial')
    item.set_fontsize(plt.rcParams['ytick.labelsize'])

ax.set_xlabel('SHAP impact on unknown compatibility')
sns.despine(ax=ax)
plt.tight_layout()
plt.savefig('shap_beeswarm.png', dpi=300)
plt.show()

# %%
# Add some useful info and write table out
# Utility functions
# def write_table(name, dataframe, index=False):
#     pd.set_option('display.max_colwidth', None) # Avoid truncating strings
#     with open(name, 'w') as tf:
#         tf.write(dataframe.to_latex(index=index).replace('-->',r'$\rightarrow$').replace('<==>',r'$\leftrightarrow$'))

#     pd.options.display.float_format = '{:.1f}'.format

# rxn_info = pd.read_csv(f'{ANALYSIS_DIR}/native/rxns.tsv',delimiter='\t',index_col='id')

# tout = contrib.set_index('id').join(rxn_info)
# tout = tout.iloc[0:10,[4,0,1,2,3]]

# #df = df[['mean', '0', '1', '2', '3']]
# write_table('uc_contrib.tex', tout,index=True)

# %%
# Thresholded compatibility SHAP (objective >= 0.5) with heterogeneous targets
import numpy as np
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
from sklearn.preprocessing import MultiLabelBinarizer
import xgboost as xgb
import shap

compat_t = 0.5

# --- Step 1: collect heterogeneous unknown-product objectives per design ---
all_rows_het = []
unknown_cols_by_source = {}

for i in [1, 2, 3]:
    apf = pd.read_csv(f'{ANALYSIS_DIR}/partitions/micro-glc/partition_{i}_a/results/a6_b2.csv')
    bpf = pd.read_csv(f'{ANALYSIS_DIR}/partitions/micro-glc/partition_{i}_b/results/a6_b2.csv')
    aprod = get_products(apf)
    bprod = get_products(bpf)

    unknown_prod_ids = {'a': bprod, 'b': aprod}

    for part in ['a', 'b']:
        source = f'{i}{part}'
        fpf = infos[i][f'{part}fpf']
        del_lists = fpf['Deletion_id'].str.split(', ').tolist()

        prod_cols = [
            f'{pid}(objective)'
            for pid in unknown_prod_ids[part]
            if f'{pid}(objective)' in fpf.columns
        ]
        unknown_cols_by_source[source] = prod_cols

        for row_idx, dl in enumerate(del_lists):
            entry = {'del_list': dl, 'source': source}
            for col in prod_cols:
                entry[col] = fpf.iloc[row_idx][col]
            all_rows_het.append(entry)

all_data_het = pd.DataFrame(all_rows_het)
wgcp_all_cols = sorted([c for c in all_data_het.columns if c.endswith('(objective)')])

# --- Step 2: build shared deletion matrix ---
mlb_het = MultiLabelBinarizer(classes=sorted(uniqdel))
X_full_het = pd.DataFrame(
    mlb_het.fit_transform(all_data_het['del_list']),
    columns=mlb_het.classes_
 )

# Reuse previously pruned reaction space from earlier cells
shared_cols = [c for c in X.columns if c in X_full_het.columns]
X_shared = X_full_het.loc[:, shared_cols].copy()

# --- Step 3: build overall unknown-compatibility target using threshold objective >= 0.5 ---
obj_df = all_data_het[wgcp_all_cols]
tested_mask = obj_df.notna()
compat_mask = obj_df.ge(compat_t) & tested_mask

n_tested_unknown = tested_mask.sum(axis=1)
unknown_compat_count = compat_mask.sum(axis=1)
unknown_compat_frac = unknown_compat_count / n_tested_unknown

y_overall = unknown_compat_frac.astype(float).values

print(f'Designs: {X_shared.shape[0]}')
print(f'Shared reactions: {X_shared.shape[1]}')
print(f'Unknown products total: {len(wgcp_all_cols)}')
print(f'Unknown products tested per design (min/median/max): {n_tested_unknown.min()}/{n_tested_unknown.median()}/{n_tested_unknown.max()}')
print(f'Unknown compatibility fraction range: [{y_overall.min():.3f}, {y_overall.max():.3f}]')

# --- Step 4: train model and compute SHAP ---
model_overall = xgb.XGBRegressor(
    n_estimators=400,
    max_depth=4,
    learning_rate=0.05,
    subsample=0.8,
    colsample_bytree=0.8,
    random_state=42,
    n_jobs=-1,
    verbosity=0
)
model_overall.fit(X_shared, y_overall)

explainer_overall = shap.TreeExplainer(model_overall)
shap_overall = explainer_overall(X_shared)
sv = shap_overall.values  # (n_designs, n_reactions)

# --- Step 5: reaction-level contributions for presence/absence in deletion set ---
deleted_mean_shap = []
not_deleted_mean_shap = []

for j, rxn in enumerate(X_shared.columns):
    mask_del = X_shared[rxn].values == 1
    mask_nodel = X_shared[rxn].values == 0
    deleted_mean_shap.append(sv[mask_del, j].mean() if mask_del.any() else np.nan)
    not_deleted_mean_shap.append(sv[mask_nodel, j].mean() if mask_nodel.any() else np.nan)

reaction_effect = pd.DataFrame({
    'reaction': X_shared.columns,
    'mean_abs_shap': np.abs(sv).mean(axis=0),
    'net_signed_shap': sv.mean(axis=0),
    'deleted_mean_shap': deleted_mean_shap,
    'not_deleted_mean_shap': not_deleted_mean_shap,
}).sort_values('mean_abs_shap', ascending=False).reset_index(drop=True)

reaction_effect['net_direction'] = np.where(
    reaction_effect['net_signed_shap'] > 0,
    'net increases unknown compatibility',
    'net decreases unknown compatibility'
)

display(reaction_effect.head(20))

# --- Plot A: SHAP beeswarm (color shows feature value: 0 absent, 1 present/deleted) ---
shap.plots.beeswarm(shap_overall, max_display=20, show=False)
fig = plt.gcf()
fig.set_size_inches(6, 5)
ax = plt.gca()
ax.set_xlabel('SHAP impact on overall unknown compatibility')
ax.set_title('Overall unknown compatibility SHAP (objective >= 0.5)')
sns.despine(ax=ax)
plt.tight_layout()
plt.show()

# --- Plot B: explicit presence vs absence contribution for top reactions ---
top_n = 15
top = reaction_effect.head(top_n).iloc[::-1].copy()
y_pos = np.arange(top.shape[0])

fig, ax = plt.subplots(figsize=(7, 5))
ax.barh(y_pos - 0.2, top['deleted_mean_shap'], height=0.35, color=npj_hex[0], label='Deleted (1)')
ax.barh(y_pos + 0.2, top['not_deleted_mean_shap'], height=0.35, color=npj_hex[1], label='Not deleted (0)')
ax.axvline(0, color='black', linewidth=0.8)
ax.set_yticks(y_pos)
ax.set_yticklabels(top['reaction'])
ax.set_xlabel('Mean SHAP contribution to overall unknown compatibility')
ax.set_title('Presence/absence contribution by reaction')
ax.legend(frameon=False, loc='lower right')
sns.despine(ax=ax)
plt.tight_layout()
plt.show()

# Optional export
reaction_effect.to_csv('reaction_shap_overall_unknown_compatibility.csv', index=False)

# %% [markdown]
# ## Interpretation
#
# ### SHAP Importance Bar Chart
# Each bar is the **mean absolute SHAP value** for a reaction across all designs. It answers: *"On average, how much does deleting this reaction move the predicted UC away from the baseline?"* Longer bar = stronger influence, regardless of direction. This is the interaction-aware replacement for the naive score.
#
# ---
#
# ### Naive Contribution Bar Chart
# Each bar is $\frac{\sum_{d: R_i \in d} \text{uc}_d}{N_\text{total}}$ â a raw marginal mean. It mixes two effects:
# - How frequently a reaction appears in designs (prevalence bias)
# - How much UC those designs tend to have
#
# So a reaction that appears in many mediocre designs can outscore a reaction that appears in fewer but highly compatible designs. **Compare this to the SHAP chart** â reactions that rank very differently between the two plots are ones where interaction effects or prevalence bias matter most.
#
# ---
#
# ### SHAP Beeswarm Plot
# This is the richest of the three. Each **dot is one design**, each **row is a reaction**:
#
# - **Horizontal position** = the SHAP value for that reaction in that design. Right of center (positive) means deleting this reaction *increased* UC; left (negative) means it *decreased* UC.
# - **Color** = feature value â red means the reaction is present (deleted = 1), blue means absent (deleted = 0). Since all features are binary, you'll see two clusters per row.
# - **Spread of dots** = how consistently the reaction behaves. A tight cluster means it has a predictable effect; wide spread means its effect is context-dependent (interacts with other deletions).
# - **Row ordering** = by mean |SHAP|, so the most globally influential reactions are at the top.
#
# A **red cluster on the right** means: deleting this reaction tends to increase UC. A **red cluster on the left** means: deleting it tends to hurt UC. Mixed colors at the same x-position signal strong interaction effects with other co-deleted reactions.
