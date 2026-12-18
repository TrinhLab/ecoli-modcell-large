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
## resource allocation for E. coli using ECGEM

# %%
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import os
import argparse
import sys
import math
import cobra
import scipy as sp
import geckopy
from geckopy.experimental.molecular_weights import extract_proteins
import re
import Bio
import Bio.SeqUtils
from collections import Counter
np.set_printoptions(legacy='1.25')

# Use Gurobi as the LP solver -- the fastest (~0.35s/solve). The Gurobi token
# server has a high seat limit (verified >=128 concurrent envs acquire tokens
# instantly), so parallel workers do NOT exhaust it. The earlier batch stalls
# were caused by the SOLVER running MULTIPLE THREADS PER SOLVE (workers observed
# at ~787% CPU): N workers x ~8 solver threads oversubscribes the node and every
# solve crawls. The fix is to force one thread per solve. That is done robustly
# via the GRB_THREADS=1 environment variable in the SLURM script (Gurobi always
# honors it, unlike the optlang configuration wrapper which did not take effect
# in the worker path). _limit_solver_threads below is kept as a secondary guard.
cobra.Configuration().solver = 'gurobi'


# %%
def protein_atp_cost(sequence, atp_cost_dict, include_polymerization=True, polymerization_cost_per_residue=4.2):
    """
    Calculate the total ATP cost of synthesizing a protein from its sequence.

    Parameters:
        sequence (str): Protein sequence (single-letter amino acid codes).
        atp_cost_dict (dict): Dictionary mapping amino acid (uppercase single-letter) to ATP cost for synthesis.
        include_polymerization (bool): Whether to include translation (polymerization) cost (default: True).
        polymerization_cost_per_residue (int or float): ATP cost per residue for polymerization (default: 4).

    Returns:
        total_cost (int or float): Total ATP cost.
    """
    sequence = sequence.upper()
    aa_counts = {aa: sequence.count(aa) for aa in atp_cost_dict.keys()}
    synthesis_cost = sum(atp_cost_dict[aa] * count for aa, count in aa_counts.items())
    if include_polymerization:
        polymerization_cost = len(sequence) * polymerization_cost_per_residue
    else:
        polymerization_cost = 0
    total_cost = synthesis_cost + polymerization_cost
    return total_cost


# ATP cost per amino acid for E. coli (Kaleta et al. 2013)(replace with organism-specific values as needed)
atp_cost_dict = {
    'A': -1, 'R': 0, 'N': 2, 'D': 0, 'C': 8, 'E': -7, 'Q': -6, 'G': -2, 'H': 3, 'I': 7, 'L': -9, 'K': 5, 'M': 18, 'F': 0, 'P': -2, 'S': -2, 'T': 6, 'W': -1, 'Y': -2, 'V': -2
}

protein_seq = "MAEITLGTYIFERLKQIDVKTIFGVPGDFNLALLDHIYEVEGMRWAGNANELNAAYAADGYSRVKSMAALITTFGVGELSAVNGIAGSFAEHVGLLHIVGVPAISSQEKKLLLHHTLGNGDFGVFKRVFKNVSKSANFISDINEAQDMIDSAIREAFIYQRPIYLGLPTNLVEMNVDRTRLNTPIDLKPVPNPVEAEEEALQSILELISKAAKPVILVDACASRHFCQKEVDQLIDITNFPVFVTPMGKGGVDEQKPQFGGAYVGSLSNPDITEFVEKADLVISVGALLSDFNTGSFSYSHSKNIVEFHSDYTQIRSAVFQGVQMKALLQKLLPLVGKASKHITAQVPPKIAPPIEKAANEDLTQDWLWSNISKFLRAGDVVITETGTSAFGIVQSRFPTHVSGISQVLWGSIGFSVGATLGAVCATEELDPNRRVILFVGDGSLQLTVQEISTMARWNLKPYLFILNNDGYTIERLIHGEKASYNDIQPWDHLKLLDTFKAKNSESTRVSTIGELTKLFKDQDFNKPDKIRVIEVMLETMDAPISLVKQAEITAKTNAA"
cost = protein_atp_cost(protein_seq, atp_cost_dict)
print(f"Protein sequence length: {len(protein_seq)}")
print(f"Total ATP cost for the protein: {cost}")

# %%
from pathlib import Path
import pandas as pd

# Target folder
problems_dir = Path("/lustre/isaac24/proj/UTK0336/Modcell/Modcell_study_new/Cases/ecoli_gem_148/Problems/micro-glc")

# Build mapping: new_model_ids -> og_model_ids
# Priority: existing in-memory `new_model_ids`; fallback to modelidmap.csv in target folder
if "new_model_ids" in globals():
    nm = new_model_ids
    if isinstance(nm, pd.DataFrame):
        if {"new_model_ids", "og_model_ids"}.issubset(nm.columns):
            id_map_df = nm[["new_model_ids", "og_model_ids"]].copy()
        else:
            raise ValueError("`new_model_ids` DataFrame must contain columns: new_model_ids, og_model_ids")
    elif isinstance(nm, dict):
        id_map_df = pd.DataFrame(list(nm.items()), columns=["new_model_ids", "og_model_ids"])
    elif isinstance(nm, pd.Series):
        id_map_df = nm.rename("og_model_ids").reset_index().rename(columns={"index": "new_model_ids"})
    else:
        raise TypeError("Unsupported `new_model_ids` type. Use DataFrame/dict/Series, or rely on modelidmap.csv")
else:
    id_map_df = pd.read_csv(problems_dir / "modelidmap.csv", usecols=["og_model_ids", "new_model_ids"])

id_map_df = id_map_df.drop_duplicates(subset=["new_model_ids"])

# Load rxnidmap.csv to map new_ids (elements in .ncand) to all_ids
rxn_map_df = pd.read_csv(problems_dir / "rxnidmap.csv", usecols=["new_ids", "all_ids"])
rxn_map_df = rxn_map_df.drop_duplicates(subset=["new_ids"])

# Function to map elements using rxnidmap
def map_ncand_elements(elements_list, rxn_map):
    """Map each element (new_id) to all_id via rxnidmap"""
    mapped = []
    rxn_map_dict = dict(zip(rxn_map['new_ids'], rxn_map['all_ids']))
    for elem in elements_list:
        mapped.append(rxn_map_dict.get(elem, elem))  # Use elem if not found in map
    return mapped

# Collect all elements from each .ncand file as a list
ncand_rows = []
for ncand_file in sorted(problems_dir.glob("*.ncand")):
    model_id = ncand_file.stem  # filename without .ncand
    elements = [line.strip() for line in ncand_file.read_text().splitlines() if line.strip()]
    # Map elements via rxnidmap
    mapped_elements = map_ncand_elements(elements, rxn_map_df)
    ncand_rows.append({"new_model_ids": model_id, "ncand": mapped_elements})

ncand_df = pd.DataFrame(ncand_rows)

# Map filename-based new_model_ids to og_model_ids and keep requested columns
df_og_ncand = (
    ncand_df
    .merge(id_map_df[["new_model_ids", "og_model_ids"]], on="new_model_ids", how="left")
    [["og_model_ids", "ncand"]]
)

# df_og_ncand['length_ncand'] = df_og_ncand['ncand'].apply(lambda x: len(x))
# df_og_ncand[df_og_ncand['length_ncand']>=1]
df_og_ncand

# %%
# Load iML1515 from the LOCAL SBML in the models folder rather than
# cobra.io.load_model("iML1515"). The web loader fetches over the network and
# caches via a SQLite (diskcache) store, which fails with "disk I/O error" on
# the Lustre/NFS filesystem used by the compute nodes (SQLite locking is
# unreliable there, and concurrent array tasks contend on the shared cache).
# The local BiGG iML1515 SBML is identical (2712 reactions, 1877 metabolites)
# and needs no network or cache.
parent_model = cobra.io.read_sbml_model(r"../models/iML1515.sbml")
parent_rxn_list = [rxn.id for rxn in parent_model.reactions]
parent_met_list = [met.id for met in parent_model.metabolites]
parent_model

# %%
df_pathway_old = pd.read_csv(r"../data/pathway_table_gem148_updated.csv")
df_pathway_old['rxns_new'] = df_pathway_old['rxns_new'].apply(lambda x: x.replace("'", "").replace("[", "").replace("]", "").replace(" ","").split(','))
df_pathway_old['rxns'] = df_pathway_old['rxns'].apply(lambda x: x.replace("'", "").replace("[", "").replace("]", "").replace(" ","").split(','))
df_pathway_old['rxns_new_minus_rxn'] = df_pathway_old[['rxns','rxns_new']].apply(lambda x: [i for i in x['rxns_new'] if i not in x['rxns']], axis=1)
df_pathway_old['rxns_new_minus_rxn'][0]

# %%
# Load files 
resource_data = ".." 
df_cost_prot   = pd.read_excel(resource_data + r"/data/ecoli_cost_sequence_merged.xlsx", engine='openpyxl')
df_pathways    = pd.read_csv(resource_data + r"/data/pathway_table_combined.csv")
df_reactions   = pd.read_csv(resource_data + r"/data/reaction_table_combined_kcat.csv")
df_reactions.rename(columns={'Sequence':'sequence'}, inplace=True)
df_metabolites = pd.read_csv(resource_data + r"/data/metabolite_table_combined.csv")
df_reactions_prot = df_reactions.copy()  # no second file read

# Parse pathway reaction lists
def clean_and_split(col):
    return col.str.replace(r"[\[\]' ]", "", regex=True).str.split(',')

df_pathways['rxns']     = clean_and_split(df_pathways['rxns'])
# df_pathways['rxns_new'] = clean_and_split(df_pathways['rxns_new'])

# Safe lookups: fail with pathway id if map is missing (avoid cryptic .values[0] IndexError)
_rxns_new_minus_map = (
    df_pathway_old.drop_duplicates(subset=['id']).set_index('id')['rxns_new_minus_rxn'].to_dict()
)
_ncand_map = (
    df_og_ncand.drop_duplicates(subset=['og_model_ids']).set_index('og_model_ids')['ncand'].to_dict()
)

def _lookup_pathway_list(pid, mapping, field_name):
    """Return list for pathway id from a dict map; raise with clear id if missing."""
    if pid not in mapping:
        raise KeyError(f"Pathway id '{pid}' missing from {field_name} map")
    val = mapping[pid]
    if isinstance(val, list):
        return val
    if pd.isna(val):
        return []
    return list(val)

df_pathways['rxns_new_minus_rxn'] = df_pathways['id'].apply(
    lambda x: _lookup_pathway_list(x, _rxns_new_minus_map, 'rxns_new_minus_rxn')
)
df_pathways['rxns_new'] = df_pathways[['rxns','rxns_new_minus_rxn']].apply(
    lambda x: list(set(x['rxns_new_minus_rxn']).union(x['rxns'])), axis=1
)
df_pathways['ncand'] = df_pathways['id'].apply(
    lambda x: _lookup_pathway_list(x, _ncand_map, 'ncand')
)

# Amino acid lookup dict 
aa_dict = {
    'A':'Ala','R':'Arg','N':'Asn','D':'Asp','C':'Cys','Q':'Gln','E':'Glu',
    'G':'Gly','H':'His','I':'Ile','L':'Leu','K':'Lys','M':'Met','F':'Phe',
    'P':'Pro','S':'Ser','T':'Thr','W':'Trp','Y':'Tyr','V':'Val'
}

def _is_valid_protein_sequence(seq) -> bool:
    """True if seq is a non-empty AA string (not nan/None/blank)."""
    if seq is None or (isinstance(seq, float) and pd.isna(seq)):
        return False
    s = str(seq).strip()
    if not s or s.lower() in ('nan', 'none', ''):
        return False
    # Reject tokens that are clearly not sequences
    if not re.fullmatch(r'[ACDEFGHIKLMNPQRSTVWYX]+', s.upper()):
        return False
    return True

def _safe_mw_kda(seq) -> float:
    """Protein MW in kDa from sequence (Biopython); NaN if sequence invalid."""
    if not _is_valid_protein_sequence(seq):
        return np.nan
    return Bio.SeqUtils.molecular_weight(str(seq).replace('X', ''), seq_type='protein') / 1000.0

def _safe_atp_cost(seq) -> float:
    """Total ATP cost; NaN if sequence invalid."""
    if not _is_valid_protein_sequence(seq):
        return np.nan
    return protein_atp_cost(str(seq).replace('X', ''), atp_cost_dict)

def _normalize_protein_uid(uniprot_id, reaction_id=None) -> str | None:
    """Stable protein key without 'prot_' prefix.

    Prefer uniprot_id (endogenous accession or heterologous prot_<rxn> token).
    If uniprot_id missing but reaction_id given, fall back to reaction_id so
    sequence-derived MW can still be keyed for pool / allocation lookups.
    """
    if uniprot_id is not None and not (isinstance(uniprot_id, float) and pd.isna(uniprot_id)):
        uid = str(uniprot_id).strip().replace('prot_', '')
        if uid and uid.lower() not in ('nan', 'none', ''):
            return uid
    if reaction_id is not None and not (isinstance(reaction_id, float) and pd.isna(reaction_id)):
        rid = str(reaction_id).strip().replace('prot_', '')
        if rid and rid.lower() not in ('nan', 'none', ''):
            return rid
    return None

def resolve_mw_kda(uid=None, sequence=None, mw_table=None, model_protein=None) -> float:
    """Resolve protein MW in kDa: table → Biopython(sequence) → model.mw → NaN."""
    if mw_table is not None and uid is not None:
        uid_key = str(uid).replace('prot_', '')
        if uid_key in mw_table.index:
            val = mw_table.loc[uid_key]
            if isinstance(val, pd.Series):
                val = val.dropna()
                val = val.iloc[0] if len(val) else np.nan
            if pd.notna(val) and float(val) > 0:
                return float(val)
    mw_seq = _safe_mw_kda(sequence)
    if pd.notna(mw_seq) and mw_seq > 0:
        return float(mw_seq)
    if model_protein is not None:
        mw_da = getattr(model_protein, 'mw', None)
        if mw_da is not None and pd.notna(mw_da) and float(mw_da) > 0:
            return float(mw_da) / 1000.0
    return np.nan

#  Pre-clean sequences (keep original; compute on cleaned valid AA only)
df_reactions_prot['sequence'] = df_reactions_prot['sequence'].astype(str)
seq_clean = df_reactions_prot['sequence'].str.replace("X", "", regex=False)
_valid_seq_mask = seq_clean.apply(_is_valid_protein_sequence)

#  Vectorized MW, Length, ATP cost (invalid sequences -> NaN / 0 length)
df_reactions_prot['MW'] = seq_clean.apply(_safe_mw_kda)
df_reactions_prot['Length'] = np.where(_valid_seq_mask, seq_clean.str.len(), np.nan)
df_reactions_prot['Total ATP cost'] = seq_clean.apply(_safe_atp_cost)

# Stable protein keys for endogenous + heterologous (never leave usable sequences unkeyed)
df_reactions_prot['protein_uid'] = [
    _normalize_protein_uid(uid, rid)
    for uid, rid in zip(df_reactions_prot['uniprot_id'], df_reactions_prot['id'])
]

#  Count all amino acids in a single pass per row 
def count_aa_all(seq):
    if not _is_valid_protein_sequence(seq):
        return {k: 0 for k in aa_dict}
    c = Counter(str(seq))
    return {k: c.get(k, 0) for k in aa_dict}

aa_counts_rxn = seq_clean.apply(count_aa_all).apply(pd.Series)
df_reactions_prot = pd.concat([df_reactions_prot, aa_counts_rxn], axis=1)

#  Build df_cost_prot_extended efficiently (hetero + any reaction-table proteins)
df_cost_prot_extended = pd.DataFrame({
    'ID'           : df_reactions_prot['protein_uid'],
    'Protein'      : df_reactions_prot['protein_uid'],
    'Name'         : df_reactions_prot['name'],
    'UniProt ID'   : df_reactions_prot['protein_uid'],
    'MW'           : df_reactions_prot['MW'],
    'Length'       : df_reactions_prot['Length'],
    'Total ATP cost': df_reactions_prot['Total ATP cost'],
    'Sequence'     : df_reactions_prot['sequence'],
    'Pathway'      : np.nan
})
# Drop rows with no usable protein key (no uniprot and no reaction id)
df_cost_prot_extended = df_cost_prot_extended[df_cost_prot_extended['UniProt ID'].notna()].copy()

#  Concatenate and add AA counts to full table 
df_cost_prot_full = pd.concat([df_cost_prot, df_cost_prot_extended], ignore_index=True)

# Fill any missing MW from Sequence (Biopython) for both native and heterologous
_mw_missing = df_cost_prot_full['MW'].isna() | (df_cost_prot_full['MW'] <= 0)
if _mw_missing.any():
    df_cost_prot_full.loc[_mw_missing, 'MW'] = (
        df_cost_prot_full.loc[_mw_missing, 'Sequence'].apply(_safe_mw_kda)
    )
    _still_missing = int((df_cost_prot_full['MW'].isna() | (df_cost_prot_full['MW'] <= 0)).sum())
    print(
        f"MW fill from sequence: attempted {_mw_missing.sum()}, "
        f"still missing/nonpositive={_still_missing}"
    )

# Prefer rows with valid MW when collapsing duplicate UniProt IDs
df_cost_prot_full = (
    df_cost_prot_full
    .assign(_mw_ok=lambda d: d['MW'].notna() & (d['MW'] > 0))
    .sort_values(['UniProt ID', '_mw_ok'], ascending=[True, False])
    .drop_duplicates(subset=['UniProt ID'], keep='first')
    .drop(columns='_mw_ok')
    .reset_index(drop=True)
)

seq_clean_full = df_cost_prot_full['Sequence'].astype(str).str.replace("X", "", regex=False)
aa_counts_full = seq_clean_full.apply(count_aa_all).apply(pd.Series)
df_cost_prot_full = pd.concat([df_cost_prot_full, aa_counts_full], axis=1)

# Fast MW / sequence lookups used by pool subscription and allocation
_MW_BY_UID = (
    df_cost_prot_full.dropna(subset=['UniProt ID'])
    .set_index('UniProt ID')['MW']
)
_SEQ_BY_UID = (
    df_cost_prot_full.dropna(subset=['UniProt ID'])
    .set_index('UniProt ID')['Sequence']
    .astype(str)
    .to_dict()
)
print(
    f"df_cost_prot_full: n={len(df_cost_prot_full)}, "
    f"MW>0={int((_MW_BY_UID.notna() & (_MW_BY_UID > 0)).sum())}"
)

#  Pathway Length: O(1) dict lookup instead of repeated DataFrame filters 
length_map = df_reactions_prot.set_index('id')['Length'].to_dict()
df_pathways['Length'] = df_pathways['rxns_new'].apply(
    lambda rxns: sum(length_map[r] for r in rxns if r in length_map and pd.notna(length_map[r]))
)

# %%
# df_pathways.to_csv('../data/pathway_table_detailed.csv', index=False)

# %%
ec_model = geckopy.io.read_sbml_ec_model(r"../models/eciML1515_heckman.xml")
mw_df_native = extract_proteins(ec_model)
for row in mw_df_native.itertuples():
    ec_model.proteins.get_by_id(row[2]).mw = row[3]
ec_model

# %%
# mw_df_native#.to_csv('../data/mw_protein_native.csv', index=False)

# %%
# native_prot_details = df_cost_prot_full[df_cost_prot_full['UniProt ID'].isin(mw_df_native['uniprot'])]
# native_prot_details.to_csv('../data/native_prot_details.csv', index=False)

# %%
ec_model_copy = ec_model.copy()

# %%
ec_model = ec_model_copy.copy()


# %%
def metabolite_addition(df_metabolites, df_pathways, ec_model_main, metadata=None, parent_model_name=None):
    pathway_row = df_pathways.iloc[0]
    parent_met_ids = {m.id for m in parent_model_name.metabolites}

    current_rxns = df_reactions[df_reactions['id'].isin(pathway_row['rxns_new'])]
    rxn_strings = " ".join(current_rxns['rxn_str'].tolist())
    involved_mets = set(re.findall(r'([a-zA-Z0-9_]+)(?:_c|_e|_p)', rxn_strings))
    involved_mets.add(pathway_row['product_id'])

    met_to_add = []
    for _, row in df_metabolites[df_metabolites['id'].isin(involved_mets)].iterrows():
        mid_c = row['id'] + '_c'
        if mid_c not in parent_met_ids and mid_c not in ec_model_main.metabolites:
            met_to_add.append(cobra.Metabolite(id=mid_c, name=row['name'], compartment='c', formula=row['formula'], charge=row['charge']))

        if row['id'] == pathway_row['product_id']:
            mid_e = row['id'] + '_e'
            if mid_e not in parent_met_ids and mid_e not in ec_model_main.metabolites:
                met_to_add.append(cobra.Metabolite(id=mid_e, name=row['name'], compartment='e', formula=row['formula'], charge=row['charge']))

    if met_to_add:
        ec_model_main.add_metabolites(met_to_add)
    return ec_model_main

def reaction_prot_addition(df_reactions, df_pathways, ec_model_main, metadata, parent_model_name=None, kcat_scale=1.0):
    """Add heterologous reactions/proteins for one pathway row (df_pathways.iloc[0]).

    If uniprot_id/kcat are missing, the reaction is still added enzyme-unconstrained
    (intentional for native/unmeasured steps in heterologous pathways).

    Args:
        kcat_scale (float): Multiplier applied to the heterologous kcat read from
            df_reactions (1.0 = table value, 10.0 = 10x, 0.1 = 1/10x). Only the
            newly added heterologous reactions are affected; native enzyme kcats
            are untouched.
    """
    pathway_row = df_pathways.iloc[0]
    parent_rxn_ids = {r.id for r in parent_model_name.reactions}
    current_pathway_rxns = set(pathway_row['rxns_new'])

    df_pathway_rxns = df_reactions[df_reactions['id'].isin(current_pathway_rxns)].copy()
    df_pathway_rxns['uniprot_id'] = df_pathway_rxns['uniprot_id'].apply(lambda x: str(x).replace("prot_",""))

    added_count = 0
    for _, row in df_pathway_rxns.iterrows():
        if 'EX_' in row['id']: continue

        if row['id'] not in parent_rxn_ids:
            if row['id'] in ec_model_main.reactions: 
                continue

            is_rev = '<=>' in row['rxn_str']
            rxn = geckopy.reaction.Reaction(id=row['id'], name=row['name'])
            ec_model_main.add_reactions([rxn])
            rxn.reaction = row['rxn_str'].replace("<=>", "->") if is_rev else row['rxn_str']
            rxn.bounds = (0, 1000)

            prot_id = f"prot_{row['uniprot_id']}"
            if row['uniprot_id'] not in ['nan', 'None'] and pd.notna(row['kcat']):
                if prot_id not in ec_model_main.proteins:
                    ec_model_main.add_proteins(geckopy.protein.Protein(id=prot_id, name=prot_id))
                rxn.add_protein(ec_model_main.proteins.get_by_id(prot_id), kcat=row['kcat'] * kcat_scale)
                added_count += 1
            else:
                print(
                    f"  [reaction_prot_addition] '{row['id']}' in pathway "
                    f"'{pathway_row['id']}': no uniprot_id/kcat → enzyme-unconstrained"
                )
                added_count += 1

            if is_rev:
                rev_id = f"{row['id']}_REV"
                rxn_rev = geckopy.reaction.Reaction(id=rev_id, name=row['name'] + " reverse")
                ec_model_main.add_reactions([rxn_rev])
                rxn_rev.reaction = " -> ".join(s.strip() for s in row['rxn_str'].split('<=>') [::-1])
                rxn_rev.bounds = (0, 1000)

                if row['uniprot_id'] not in ['nan', 'None'] and pd.notna(row['kcat']):
                    rxn_rev.add_protein(ec_model_main.proteins.get_by_id(prot_id), kcat=row['kcat'] * kcat_scale)

                added_count += 1

        elif "<=>" in row['rxn_str']:
            if parent_model_name.reactions.get_by_id(row['id']).lower_bound >= 0:
                isozymes = [r for r in ec_model_main.reactions if r.id.startswith(f"{row['id']}No")]
                for n, isozyme in enumerate(isozymes):
                    rev_id = f"{row['id']}_REVNo{n+1}"
                    if rev_id not in ec_model_main.reactions:
                        rxn_rev = geckopy.reaction.Reaction(id=rev_id, name=isozyme.name + " reverse")
                        ec_model_main.add_reactions([rxn_rev])
                        rxn_rev.reaction = " -> ".join(s.strip() for s in row['rxn_str'].split('<=>') [::-1])
                        for p in isozyme.proteins:
                            rxn_rev.add_protein(p, kcat=p.kcats[isozyme.id])
                        rxn_rev.bounds = (0, 1000)
                        added_count += 1

    # Add secretion exchange reaction (OUTSIDE the per-reaction loop)
    sec_id = pathway_row['secretion_id']
    if sec_id not in ec_model_main.reactions:
        ex_rxn = geckopy.reaction.Reaction(id=sec_id, name=f"Exchange_{pathway_row['name']}")
        ec_model_main.add_reactions([ex_rxn])
        # Use product_id_c as substrate for the exchange
        ex_rxn.reaction = f"{pathway_row['product_id']}_c => "
        ex_rxn.bounds = (0, 1000)
        added_count += 1
    else:
        # If it already exists, ensure it is open
        ec_model_main.reactions.get_by_id(sec_id).bounds = (0, 1000)

    print(f"Pathway {pathway_row['id']}: Added {added_count} reactions/isozymes.")
    return ec_model_main


# %%
import functools
from pathlib import Path

# ── ID maps loaded once (same Problems dir as ncand block above) ───────────────
_PROBLEMS_DIR = Path("/lustre/isaac24/proj/UTK0336/Modcell/Modcell_study_new/Cases/ecoli_gem_148/Problems/micro-glc")

_rxnidmap   = pd.read_csv(_PROBLEMS_DIR / "rxnidmap.csv")
_ec_to_mps: dict = dict(zip(_rxnidmap["all_ids"], _rxnidmap["new_ids"]))

_modelidmap = pd.read_csv(_PROBLEMS_DIR / "modelidmap.csv")
_og_to_new: dict  = dict(zip(_modelidmap["og_model_ids"], _modelidmap["new_model_ids"]))


@functools.lru_cache(maxsize=512)
def _parse_mps_ub(mps_path: str) -> dict:
    """Parse the BOUNDS section of an MPS file into {rxn_id: upper_bound}.

    Reactions absent from BOUNDS retain the MPS default upper bound of +inf
    and are therefore NOT included in the returned dict.

    Args:
        mps_path (str): Absolute or relative path to the .mps file (unitless).

    Returns:
        dict[str, float]: Mapping of reaction id to its explicit upper bound
            (mmol gDW⁻¹ h⁻¹ or problem units).
    """
    ub: dict = {}
    in_bounds = False
    with open(mps_path) as fh:
        for line in fh:
            s = line.strip()
            if s.startswith("BOUNDS"):
                in_bounds = True
                continue
            if in_bounds:
                if not s or s.startswith("ENDATA"):
                    break
                parts = s.split()
                if parts[0] == "UP" and len(parts) >= 4:
                    ub[parts[2]] = float(parts[3])
    return ub


def _mps_ub_positive(ec_rxn: str, ub_dict: dict) -> bool:
    """Return True if the ec_model reaction has a positive upper bound in the MPS.

    A reaction that is absent from the BOUNDS section has the MPS default
    upper bound of +inf, which is treated as positive.  A reaction not present
    in rxnidmap at all is not part of this MPS problem → returns False.

    Args:
        ec_rxn (str): ec_model reaction identifier (unitless).
        ub_dict (dict): Parsed upper-bound dict from :func:`_parse_mps_ub`.

    Returns:
        bool: True if the reaction can carry positive flux in this MPS problem.
    """
    mps_name = _ec_to_mps.get(ec_rxn)
    if mps_name is None:
        return False          # reaction not in this MPS problem
    if mps_name not in ub_dict:
        return True           # not listed in BOUNDS → default ub = +inf
    return ub_dict[mps_name] > 0


ec_rxn_list = [rxn.id for rxn in ec_model.reactions]


def secretion_id_update(row) -> str:
    """Choose the secretion exchange reaction from the module's MPS BOUNDS.

    Checks ``EX_{product_id}_e`` then ``EX_{product_id}_c`` using the
    rxnidmap (ec_model id → MPS id) and the corresponding MPS BOUNDS section.
    Prints a diagnostic if no candidate is found, but does not raise.

    Note: ``ec_rxn_list`` is intentionally NOT used to gate candidates because
    heterologous exchange reactions are added by ``metabolite_addition`` after
    this function runs.  Existence and upper-bound are determined solely from
    the rxnidmap and MPS file.

    Args:
        row: A row from ``df_pathways`` with fields ``id`` and ``product_id``
            (unitless string identifiers).

    Returns:
        str: ec_model exchange reaction identifier for product secretion.
    """
    product_id = row["product_id"]
    pathway_id = row["id"]
    new_id     = _og_to_new.get(pathway_id)

    if new_id is None:
        print(f"  [secretion_id_update] WARNING: pathway_id '{pathway_id}' not in modelidmap.csv")
        return f"EX_{product_id}_c"

    mps_path = _PROBLEMS_DIR / f"{new_id}.mps"
    if not mps_path.exists():
        print(f"  [secretion_id_update] WARNING: MPS file not found — "
              f"product_id='{product_id}', pathway_id='{pathway_id}', path={mps_path}")
        return f"EX_{product_id}_c"

    ub_dict = _parse_mps_ub(str(mps_path))
    for suffix in ("_e", "_c"):
        ex_id = f"EX_{product_id}{suffix}"
        if _mps_ub_positive(ex_id, ub_dict):
            return ex_id

    # Neither candidate found in rxnidmap with positive ub — print diagnostic
    for suffix in ("_e", "_c"):
        ex_id = f"EX_{product_id}{suffix}"
        mps_name = _ec_to_mps.get(ex_id, "<not in rxnidmap>")
        ub_val   = ub_dict.get(mps_name, "+inf (unlisted)")
        print(f"  [secretion_id_update] {ex_id} → MPS '{mps_name}' → ub={ub_val}")
    print(f"  [secretion_id_update] WARNING: no positive-ub exchange found for "
          f"product_id='{product_id}' (pathway_id='{pathway_id}', mps='{mps_path.name}')")
    return f"EX_{product_id}_c"


df_pathways['secretion_id'] = df_pathways.apply(secretion_id_update, axis=1)
# ec_model = metabolite_addition(df_metabolites, df_pathways, ec_model)
# ec_model = reaction_prot_addition(df_reactions, df_pathways, ec_model)

# %%
### Allow only biologically relevant exchange reactions
allow_ex_id = {'EX_ac_e','EX_co2_e','EX_etoh_e','EX_for_e','EX_h2o_e','EX_h_e','EX_lac__D_e','EX_meoh_e','EX_succ_e'}
all_ex_id = set([rxn.id for rxn in ec_model.reactions if (rxn.id.startswith('EX_') and ('_REV' not in rxn.id)) and ec_model.reactions.get_by_id(rxn.id).upper_bound > 0])
forbid_ex_id = all_ex_id - allow_ex_id
for rxn in forbid_ex_id:
    ec_model.reactions.get_by_id(rxn).bounds = (0,0)
    #print(rxn)
print(len(forbid_ex_id))
print(len(all_ex_id))
ec_model.reactions.get_by_id('EX_glc__D_e_REV').bounds = (0, 15)
ec_model.reactions.get_by_id('EX_o2_e_REV').bounds = (0, 2.25)
ec_model.reactions.EX_h_e_REV.bounds = (0, 1000)
ec_model.reactions.EX_sel_e_REV.bounds = (0, 1000)
ec_model.reactions.EX_co2_e_REV.bounds = (0, 1000)
ec_model.reactions.EX_slnt_e_REV.bounds = (0, 1000)
ec_model.reactions.EX_fe3_e_REV.bounds = (0, 1000)
ec_model.reactions.EX_h2o_e_REV.bounds = (0, 1000)
ec_model.reactions.EX_na1_e_REV.bounds = (0, 1000)
ec_model.reactions.EX_tungs_e_REV.bounds = (0, 1000)

# %%
# %%
# ── Parameter sweep configuration ─────────────────────────────────────────────
# Two parametric axes, run as the full 11 x 3 = 33 combinations below:
#   1. prot_pool upper bound (constrain_pool p_total, g protein / gDW).
#   2. heterologous kcat scaling (table kcat x factor); native kcats untouched.
# Each combo runs BOTH stages (pfba sweep + resource-allocation aggregation) and
# writes its own parameter-encoded output files (see PFBA_DIR/ALLOC_DIR builders).
#
# UNCONSTRAINED_P_TOTAL (100) is an effectively-unbounded pool: actual pool
# usage at the optimum is ~0.13 g/gDW, so any bound well above that is
# non-binding and gives identical (kcat-independent) fluxes that reproduce the
# pre-pool reference (verified: p=10/100/1000 give identical biomass/pool/flux).
# We use 100 rather than 1000 because a smaller (still non-binding) bound keeps
# the feasible flux space from becoming numerically degenerate, which with low
# kcats could make the pFBA L1 solve hang. First in the list, so array group
# order starts with the unconstrained combo.
UNCONSTRAINED_P_TOTAL = 100.0
P_TOTAL_SWEEP = [UNCONSTRAINED_P_TOTAL,
                 0.1, 0.125, 0.15, 0.175, 0.2, 0.225, 0.25, 0.275, 0.3, 0.32]
KCAT_SCALE_SWEEP = {"k1": 1.0, "k10": 10.0, "k0.1": 0.1}


def _combo_tag(p_total: float, kcat_label: str) -> str:
    """Filesystem-safe tag for a (p_total, kcat_scale) combo, e.g. 'p0.15_k10'."""
    return f"p{p_total:g}_{kcat_label}"


def available_cpus() -> int:
    """Number of CPUs actually allocated to this process.

    Resolution order (most to least authoritative):
      1. ``SLURM_CPUS_PER_TASK`` (set by SLURM for the task),
      2. ``len(os.sched_getaffinity(0))`` (respects cgroup/affinity, so it
         reflects the allocation rather than the whole node),
      3. ``os.cpu_count()`` (whole-node fallback for non-SLURM/interactive use).

    Using this instead of ``os.cpu_count()`` ensures workers never oversubscribe
    beyond the cores SLURM granted.

    Returns:
        int: usable CPU count (>= 1).
    """
    slurm_cpt = os.environ.get("SLURM_CPUS_PER_TASK")
    if slurm_cpt and slurm_cpt.isdigit() and int(slurm_cpt) > 0:
        return int(slurm_cpt)
    try:
        aff = len(os.sched_getaffinity(0))  # Linux: honors cgroup allocation
        if aff > 0:
            return aff
    except (AttributeError, OSError):
        pass
    return os.cpu_count() or 1


# %%
# Apply the medium/pool constraint at a given p_total and return a clean base
# model (no heterologous pathways). Called once per p_total value in the sweep.
def _limit_solver_threads(model, n_threads: int = 1) -> None:
    """Pin the model's LP solver to n_threads (default 1).

    The sweep runs many pfba workers in parallel (one per CPU). A solver that
    defaults to all cores per solve would, with N parallel workers each spawning
    N threads, oversubscribe the node by N^2. Pinning each solve to a single
    thread lets the process-level parallelism use the cores cleanly. Applies to
    the configured solver (CPLEX); a no-op if the attribute is absent.

    Args:
        model: geckopy/cobra model whose optlang solver is configured.
        n_threads (int): solver thread count per solve (default 1).
    """
    try:
        model.solver.configuration.threads = n_threads
    except Exception:
        # Solver lacks a threads attribute: nothing to limit.
        pass


def build_clean_model(p_total: float):
    """Return a clean base model (medium set, NO heterologous pathways) with the
    pool constrained at p_total.

    IMPORTANT: this copies ``ec_model_medium_base`` -- the pristine snapshot
    taken right after the medium was configured and BEFORE (a) the default pool
    constraint and (b) the universal pathway-stacking cell mutates the global
    ``ec_model``. Copying ``ec_model`` directly would include ~100 stacked
    heterologous pathways (their open product exchanges create free carbon/redox
    routes), which inflates WT growth to non-physiological values.

    Args:
        p_total (float): prot_pool upper bound (g protein / gDW).

    Returns:
        geckopy.Model: clean base model with the pool constraint applied.
    """
    m = ec_model_medium_base.copy()
    m.constrain_pool(
        p_total=p_total,
        sigma_saturation_factor=1,
        fn_mass_fraction_unmeasured_matched=1,
    )
    # One Gurobi thread per solve: parallelism is at the process (worker) level,
    # so per-solve multithreading would oversubscribe the node N-fold.
    _limit_solver_threads(m, 1)
    return m


# Pristine snapshot: medium configured, NO pool constraint yet, NO heterologous
# pathways. build_clean_model() copies this so each combo applies its own
# p_total to an unstacked model. Taken before the default constrain_pool below.
ec_model_medium_base = ec_model.copy()

# Default clean model (kept for the interactive/universal cells below that do not
# depend on the sweep). The sweep driver rebuilds this per p_total.
ec_model.constrain_pool(
    p_total=0.32,
    sigma_saturation_factor=1,
    fn_mass_fraction_unmeasured_matched=1
)
ec_model.protein_pool_exchange

# Clean base for pfba: medium + pool set, no heterologous pathways.
# Stacking below is only for universal S matrices; workers add one pathway each
# (Archive resource_allocation copy pipeline intent).
ec_model_clean = ec_model.copy()


# %%
def ec_matrix_maker(ec_model):
    """
    Create the stoichiometric matrix for the ec_model.

    Parameters:
        ec_model (cobra.Model): The ec model to create the stoichiometric matrix for.

    Returns:
        S_df (pd.DataFrame): The stoichiometric matrix as a DataFrame.
    """
    # Get list of metabolite and reaction IDs
    met_ids = [met.id for met in ec_model.metabolites]
    rxn_ids = [rxn.id for rxn in ec_model.reactions]

    # Initialize the stoichiometric matrix (rows = metabolites, columns = reactions)
    S = np.zeros((len(met_ids), len(rxn_ids)))

    # Populate the matrix:
    met_idx = {met_id: i for i, met_id in enumerate(met_ids)}
    rxn_idx = {rxn_id: j for j, rxn_id in enumerate(rxn_ids)}

    for j, rxn in enumerate(ec_model.reactions):
        for met, coeff in rxn.metabolites.items():
            # Only include if metabolite is actually registered in model.metabolites
            i = met_idx.get(met.id)
            if i is not None:
                S[i, j] = coeff

    # Create as DataFrame for easy viewing/export if you like:
    S_df = pd.DataFrame(S, index=met_ids, columns=rxn_ids)

    return S_df


# %%
def ec_model_prot_matrix_maker(ec_model):
    """
    Create the stoichiometric matrix for the protein-protein interactions in the ec_model.

    Parameters:
        ec_model (cobra.Model): The ec model to create the protein interaction matrix for.

    Returns:
        S_prot_df (pd.DataFrame): The stoichiometric matrix for proteins as a DataFrame.
    """

    # Get list of metabolite and reaction IDs
    prot_ids = [prot.id for prot in ec_model.proteins]
    rxn_ids = [rxn.id for rxn in ec_model.reactions]

    # Initialize the stoichiometric matrix (rows = metabolites, columns = reactions)
    S_prot = np.zeros((len(prot_ids), len(rxn_ids)))

    # Populate the matrix:
    prot_idx = {prot_id: i for i, prot_id in enumerate(prot_ids)}
    rxn_idx = {rxn_id: j for j, rxn_id in enumerate(rxn_ids)}

    for j, rxn in enumerate(ec_model.reactions):
        for prot, coeff in rxn.proteins.items():
            # Only include if metabolite is actually registered in model.metabolites
            i = prot_idx.get(prot.id)
            if i is not None:
                S_prot[i, j] = coeff

    # Create as DataFrame for easy viewing/export if you like:
    S_prot_df = pd.DataFrame(S_prot, index=prot_ids, columns=rxn_ids)

    return S_prot_df


# %%
# design_path = "/lustre/isaac24/proj/UTK0336/Modcell/Modcell_study_new/Cases/ecoli_gem_148/Analysis/micro-glc/results/a6_b2.csv"
solution_id = 'a6_b2'

base_path = "/lustre/isaac24/proj/UTK0336/Modcell/Modcell_study_new/Cases/ecoli_gem_148"
pf_path = os.path.join(base_path,f'Analysis/universal/results/{solution_id}_delmin.csv')
design_path = pf_path
index_to_analyze = 4
design_df = pd.read_csv(design_path)
design_df.reset_index(inplace=True, drop=True)
design_df.drop_duplicates(subset=['Deletion_id']+list(design_df.filter(regex='(module)')), inplace=True)
design_df.set_index('Solution index', inplace=True)
design_df['Deletion_id'] = design_df['Deletion_id'].apply(lambda x: x.split(', ') if isinstance(x, str) else [])
path_ids = [c.replace('(objective)','') for c in design_df.filter(regex='(objective)').columns]
for p in path_ids:
    design_df[f'{p}(module)'] = design_df[f'{p}(module)'].apply(lambda x: x.split(', ')if isinstance(x, str) else [])
df_full = design_df.copy()

# Filter columns that contain '(objective)'
objective_cols = design_df.filter(regex='(objective)').columns

# For a specific index (e.g., index_to_analyze = 60)
row_data = design_df.loc[index_to_analyze, objective_cols]

# Count how many values are >= 0.5
num_objectives_above_threshold = (row_data >= 0.5).sum()

print(f"Number of objective columns with value >= 0.5: {num_objectives_above_threshold}")
columns_above_threshold = row_data[row_data >= 0.5].index.tolist()
print(f"Columns meeting criteria: {columns_above_threshold}")

# %%
df_pathways_compat = df_pathways[df_pathways.id.isin([c.replace('(objective)','') for c in columns_above_threshold])]
df_pathways_compat.shape

# %%
pathway_indices = df_pathways_compat.index.tolist()

for i in pathway_indices:
    ec_model = metabolite_addition(df_metabolites, df_pathways_compat.loc[[i]], ec_model, parent_model_name=parent_model)
    ec_model = reaction_prot_addition(df_reactions, df_pathways_compat.loc[[i]], ec_model, metadata=None, parent_model_name=parent_model)

# %%
array_met_rxn = ec_matrix_maker(ec_model)
array_prot_rxn = ec_model_prot_matrix_maker(ec_model)
# array_met_rxn.to_csv('../data/array_met_rxn_universal.csv')
# array_prot_rxn.to_csv('../data/array_prot_rxn_universal.csv')
print(array_met_rxn.shape)
print(array_prot_rxn.shape)

# %%
# Export protein details for downstream analysis (native + heterologous).
# Include every protein keyed in df_cost_prot_full that appears in the GECKO
# protein–reaction matrix OR has a valid MW from UniProt/sequence.
_array_uids = {
    str(i).replace('prot_', '')
    for i in array_prot_rxn.index.tolist()
    if str(i).startswith('prot_')
}
_export = df_cost_prot_full[
    df_cost_prot_full['UniProt ID'].astype(str).isin(_array_uids)
    | (df_cost_prot_full['MW'].notna() & (df_cost_prot_full['MW'] > 0)
       & df_cost_prot_full['UniProt ID'].isin(df_reactions_prot['protein_uid'].dropna()))
].drop_duplicates(subset=['UniProt ID'], keep='first').copy()
_export_path = '../data/ec_protein_details.csv'
_export.to_csv(_export_path, index=False)
_missing_in_export = sorted(_array_uids - set(_export['UniProt ID'].astype(str)))
print(
    f"Wrote {_export_path}: n={len(_export)}, "
    f"array proteins covered={len(_array_uids) - len(_missing_in_export)}/{len(_array_uids)}"
)
if _missing_in_export:
    print(f"  WARNING: {len(_missing_in_export)} array proteins still missing from export "
          f"(e.g. {_missing_in_export[:8]})")


# %%
def run_pfba(model, primary_objective, obj_dir='max'):
    """
    Run pfba on the model with primary objective and protein pool exchange as secondary objective.
    """
    with model:
        model.objective = {
                model.reactions.get_by_id('BIOMASS_Ec_iML1515_core_75p37M'): 1,
                model.reactions.get_by_id(primary_objective): -0.0001
            }
        sol_rxn = cobra.flux_analysis.pfba(model, fraction_of_optimum=0.99999)
        S_prot_df = ec_model_prot_matrix_maker(model)
        if sol_rxn.status != 'infeasible':
            sol_rxn_df = pd.DataFrame(sol_rxn.fluxes)
        else:
            sol_rxn_df = pd.DataFrame(
                np.zeros(len(sol_rxn.fluxes)),
                index=sol_rxn.fluxes.index,
                columns=['fluxes'],
            )
        prot_dot = S_prot_df.loc[:, S_prot_df.columns != 'prot_pool_exchange'].dot(
            sol_rxn_df.loc[sol_rxn_df.index != 'prot_pool_exchange']
        )
        prot_dot = abs(prot_dot)

    return sol_rxn, prot_dot


# %%
## pfba for deletions and insertions-latest
import os
import traceback
import multiprocessing as mp
from tqdm.notebook import tqdm
import pandas as pd
import numpy as np
import cobra

# ── Output paths (per sweep combo) ──────────────────────────────────────────────────────────
# Base dir holds one subfolder per (p_total, kcat_scale) combo so the 30 runs do
# not overwrite each other. The interactive cells further below still read the
# default 'sol_rxn_design_pfba_delins.h5' name inside whichever combo dir is set.
PFBA_BASE_DIR = '../data/pfba_universal'
os.makedirs(PFBA_BASE_DIR, exist_ok=True)


def _pfba_paths(combo_tag: str) -> dict:
    """Return the per-combo pfba output paths, creating the combo dir.

    Args:
        combo_tag (str): e.g. 'p0.15_k10' from :func:`_combo_tag`.

    Returns:
        dict: keys 'dir', 'rxn_h5', 'prot_h5', 'log_csv'.
    """
    d = os.path.join(PFBA_BASE_DIR, combo_tag)
    os.makedirs(d, exist_ok=True)
    return {
        'dir': d,
        'rxn_h5': os.path.join(d, 'sol_rxn_design_pfba_delins.h5'),
        'prot_h5': os.path.join(d, 'sol_prot_design_pfba_delins.h5'),
        'log_csv': os.path.join(d, 'design_pathway_log.csv'),
    }


BIOMASS_ID = 'BIOMASS_Ec_iML1515_core_75p37M'

# Heterologous kcat multiplier read by _build_prod_ec_model in forked workers.
# Overwritten per combo by the sweep driver cell; default 1.0 = table kcat.
KCAT_SCALE_CURRENT = 1.0


def _get_isozyme_ids(base_id, ec_rxn_id_list):
    """All reaction ids that are isozymes (fwd or rev) of base_id, including arm reactions."""
    return [
        r for r in ec_rxn_id_list
        if r == base_id
        or r == f'arm_{base_id}'
        or r == f'arm_{base_id}_REV'
        or r == f'{base_id}_REV'
        or r.startswith(f'{base_id}No')
        or r.startswith(f'{base_id}_REVNo')
    ]


def _build_prod_ec_model(ec_model_ctx, pathway_series, kcat_scale=1.0):
    """
    Add heterologous metabolites, reactions, and proteins for one pathway.
    Sets MW (Da) for new heterologous proteins and subscribes them to
    prot_pool with coefficient = MW_kDa so pathway mass counts toward the pool.

    Args:
        kcat_scale (float): Multiplier for heterologous kcats (passed to
            reaction_prot_addition). Native kcats are untouched.
    """
    # Track proteins present before pathway addition — only NEW proteins need
    # pool subscription (natives were already subscribed in constrain_pool).
    proteins_before = {p.id for p in ec_model_ctx.proteins}

    pathway_row_df = df_pathways[df_pathways['id'] == pathway_series['id']].copy()
    ec_mod = metabolite_addition(df_metabolites, pathway_row_df, ec_model_ctx,
                                 parent_model_name=parent_model)
    ec_mod = reaction_prot_addition(df_reactions, pathway_row_df, ec_mod,
                                    metadata=None, parent_model_name=parent_model,
                                    kcat_scale=kcat_scale)

    # Set MW + subscribe new heterologous proteins to the common pool.
    # Use full rxns_new (not just rxns): heterologous steps live in the union.
    # Without suscribe_to_pool, sol_prot×MW is counted in module_prot_frac but
    # never appears in prot_pool_exchange → fraction can exceed 1.
    has_pool = hasattr(ec_mod, 'common_protein_pool')
    if 'rxns_new' in pathway_series.index and (
        isinstance(pathway_series['rxns_new'], (list, tuple, set))
        or (isinstance(pathway_series['rxns_new'], str) and pathway_series['rxns_new'])
    ):
        pathway_rxn_ids = pathway_series['rxns_new']
    else:
        pathway_rxn_ids = pathway_series['rxns']
    if isinstance(pathway_rxn_ids, str):
        pathway_rxn_ids = [
            x.strip()
            for x in pathway_rxn_ids.replace('[', '').replace(']', '').replace("'", '').split(',')
            if x.strip()
        ]

    assigned = 0
    skipped = []
    for _, rxn_row in df_reactions[df_reactions['id'].isin(pathway_rxn_ids)].iterrows():
        uid = _normalize_protein_uid(rxn_row.get('uniprot_id'), rxn_row.get('id'))
        if uid is None:
            continue
        prot_id = f'prot_{uid}'
        if prot_id not in ec_mod.proteins:
            continue
        seq = rxn_row.get('Sequence', rxn_row.get('sequence', None))
        mw_kda = resolve_mw_kda(
            uid=uid,
            sequence=seq,
            mw_table=_MW_BY_UID,
            model_protein=ec_mod.proteins.get_by_id(prot_id),
        )
        if pd.isna(mw_kda) or mw_kda <= 0:
            skipped.append(prot_id)
            continue
        prot = ec_mod.proteins.get_by_id(prot_id)
        prot.mw = mw_kda * 1000  # Da (geckopy convention)
        if has_pool and prot_id not in proteins_before:
            prot.suscribe_to_pool(mw_kda)  # pool draw = mmol × kDa = g/gDW
        assigned += 1
    if skipped:
        print(
            f"  [_build_prod_ec_model] {pathway_series['id']}: "
            f"no MW for {len(skipped)} proteins (e.g. {skipped[:3]})"
        )
    return ec_mod


def _run_pfba_direct(ec_prod, sec_id=None):
    """
    Evaluate design exactly like Modcell does for iML1515:
    1. Maximize Biomass to find mu_max.
    2. Fix Biomass lb to mu_max.
    3. Minimize Product Secretion to get the Weak-Coupled Growth-Coupled Production minimum limit.
    """
    S_prot_df = ec_model_prot_matrix_maker(ec_prod)
    # Ensure single-threaded solve (copies may not inherit the thread setting).
    _limit_solver_threads(ec_prod, 1)
    with ec_prod:
        obj_dict = {
            ec_prod.reactions.get_by_id('BIOMASS_Ec_iML1515_core_75p37M'): 1,
            ec_prod.reactions.prot_pool_exchange: -0.0001
        }
        if sec_id:
            obj_dict[ec_prod.reactions.get_by_id(sec_id)] = -0.0001

        ec_prod.objective = obj_dict

        ec_prod.objective_direction = 'max'
        sol_rxn = cobra.flux_analysis.pfba(ec_prod, fraction_of_optimum=1)

        # If optimize returns an object with status attribute, handle infeasible
        if getattr(sol_rxn, 'status', None) != 'infeasible' and sol_rxn is not None:
            sol_rxn_df = pd.DataFrame(sol_rxn.fluxes)
            prot_dot = S_prot_df.loc[:, S_prot_df.columns != 'prot_pool_exchange'].dot(sol_rxn_df.loc[sol_rxn_df.index!='prot_pool_exchange'])

        else:
            # Create zero-filled solution frame
            sol_rxn_df = pd.DataFrame(np.zeros(len(ec_prod.reactions)), index=[r.id for r in ec_prod.reactions], columns=['fluxes'])
            prot_dot = S_prot_df.loc[:, S_prot_df.columns != 'prot_pool_exchange'].dot(sol_rxn_df.loc[sol_rxn_df.index!='prot_pool_exchange'])

        prot_dot = abs(prot_dot)
    return sol_rxn_df['fluxes'] if 'fluxes' in sol_rxn_df.columns else sol_rxn_df.iloc[:,0], prot_dot


def _pfba_worker_pathway(pathway_idx):
    try:
        pathway_row = df_pathways.loc[pathway_idx]
        pid = pathway_row['id']
        sec_id = pathway_row['secretion_id']

        # Normalize ncand to a set
        raw_ncand = pathway_row.get('ncand', [])
        ncand_set = set(raw_ncand) if isinstance(raw_ncand, (list, tuple, set)) else set(str(raw_ncand).split(', '))

        # Archive copy pipeline: clean copy + add ONLY this pathway (not stacked universal).
        # Per-design deletions use ``with ec_base`` context (fast bound restore).
        # ec_model_clean and KCAT_SCALE_CURRENT are module globals set per sweep
        # combo (inherited by fork).
        ec_base = _build_prod_ec_model(ec_model_clean.copy(), pathway_row,
                                       kcat_scale=KCAT_SCALE_CURRENT)
        all_rxn_ids = [r.id for r in ec_base.reactions]
        S_prot = ec_model_prot_matrix_maker(ec_base)

        rxn_dict, prot_dict, log_entries = {}, {}, []

        for design_idx, design_row in design_df.iterrows():
            # Normalise deletion candidates and module insertions to sets
            raw_del = design_row.get('Deletion_id', [])
            del_candidates = set(raw_del) if isinstance(raw_del, (list, tuple, set)) else set(str(raw_del).split(', '))

            raw_mod = design_row.get(f"{pid}(module)", [])
            insertion_set = set(raw_mod) if isinstance(raw_mod, (list, tuple, set)) else set(str(raw_mod).split(', '))

            # Only delete if it's not requested as an insertion, is not in ncand, and is not in native 'rxns'
            to_delete_base = del_candidates - insertion_set - ncand_set
            # (per-design counts are recorded in log_entries -> the log CSV)

            log_entries.append({
                'pathway_id': pid,
                'design_id': design_idx,
                'deletions': ', '.join(sorted(del_candidates)),
                'insertions': ', '.join(sorted(insertion_set)),
                'ncand': ', '.join(sorted(ncand_set)),
                'applied_deletions': ', '.join(sorted(to_delete_base))
            })

            # Use the ec_base context manager for per-design evaluation (ec_base handles temp state internally).
            with ec_base:
                # Apply this design's deletions only on the ec_base context.
                for base_rxn in to_delete_base:
                    for iso_id in _get_isozyme_ids(base_rxn, all_rxn_ids):
                        if iso_id in ec_base.reactions:
                            ec_base.reactions.get_by_id(iso_id).bounds = (0, 0)

                if pid == 'met_88764':
                    ec_base.reactions.EX_etoh_e.bounds = (0, 0)

                flux_series, prot_df = _run_pfba_direct(ec_base, sec_id)
                # Ensure series and DataFrame are named by pathway id for later concatenation
                rxn_dict[design_idx] = flux_series.rename(pid)

                # Make sure prot_df is squeezed to series before rename
                if isinstance(prot_df, pd.DataFrame):
                    prot_dict[design_idx] = prot_df.iloc[:,0].rename(pid)
                else:
                    prot_dict[design_idx] = prot_df.rename(pid)

                ec_base.reactions.EX_etoh_e.bounds = (0, 1000)

        return pathway_idx, pid, rxn_dict, prot_dict, log_entries, None

    except Exception:
        return pathway_idx, None, None, None, [], traceback.format_exc()


def run_pfba_sweep(combo_tag: str) -> dict:
    """Run the full pfba sweep for the current sweep combo and write its H5 files.

    Reads the module globals ``ec_model_clean`` (built at the combo's p_total) and
    ``KCAT_SCALE_CURRENT`` (the combo's heterologous kcat multiplier), both
    inherited by forked workers. Writes per-combo flux/prot H5 and the log CSV.

    Args:
        combo_tag (str): e.g. 'p0.15_k10' from :func:`_combo_tag`.

    Returns:
        dict: the per-combo path dict from :func:`_pfba_paths`.
    """
    paths = _pfba_paths(combo_tag)

    # ── Calculate Biomass for wild-type (uses current ec_model_clean) ─────────
    print(f"[{combo_tag}] Calculating WT Biomass growth (no additions/deletions)...")
    flux_biomass_wt, prot_biomass_wt = _run_pfba_direct(ec_model_clean.copy(), sec_id=None)
    flux_biomass_wt = flux_biomass_wt.rename('Biomass')
    if isinstance(prot_biomass_wt, pd.DataFrame):
        prot_biomass_wt = prot_biomass_wt.iloc[:, 0].rename('Biomass')
    else:
        prot_biomass_wt = prot_biomass_wt.rename('Biomass')

    # ── Parallel driver ───────────────────────────────────────────────────────
    pathway_indices = df_pathways.index.tolist()
    design_indices = design_df.index.tolist()

    n_workers = min(available_cpus(), len(pathway_indices))
    print(f"[{combo_tag}] pfba workers: {n_workers} (allocated CPUs: {available_cpus()})")
    ctx = mp.get_context('fork')
    failures = {}
    all_logs = []

    rxn_by_design = {d_idx: [] for d_idx in design_indices}
    prot_by_design = {d_idx: [] for d_idx in design_indices}

    with ctx.Pool(processes=n_workers) as pool:
        for pathway_idx, pid, dict_rxn, dict_prot, log_entries, err in tqdm(
            pool.imap_unordered(_pfba_worker_pathway, pathway_indices),
            total=len(pathway_indices), desc=f'FBA [{combo_tag}]'
        ):
            if err:
                failures[pathway_idx] = err
                tqdm.write(f'[FAIL] {combo_tag} pathway_idx={pathway_idx}: {err.splitlines()[-1]}')
            else:
                all_logs.extend(log_entries)
                for d_idx in design_indices:
                    rxn_by_design[d_idx].append(dict_rxn[d_idx])
                    prot_by_design[d_idx].append(dict_prot[d_idx])

    print(f"[{combo_tag}] Saving design-pathway log to {paths['log_csv']}...")
    pd.DataFrame(all_logs).to_csv(paths['log_csv'], index=False)

    print(f"[{combo_tag}] Constructing final HDF5 files...")
    with pd.HDFStore(paths['rxn_h5'], mode='w', complevel=5, complib='blosc') as rxn_store, \
         pd.HDFStore(paths['prot_h5'], mode='w', complevel=5, complib='blosc') as prot_store:
        for d_idx in tqdm(design_indices, desc=f'Saving H5 [{combo_tag}]'):
            key = f'design_{d_idx}'
            if len(rxn_by_design[d_idx]) > 0:
                df_rxn_all = pd.concat([flux_biomass_wt] + rxn_by_design[d_idx], axis=1).fillna(0.0)
                df_prot_all = pd.concat([prot_biomass_wt] + prot_by_design[d_idx], axis=1).fillna(0.0)
                rxn_store[key] = df_rxn_all
                prot_store[key] = df_prot_all

    print(f"[{combo_tag}] Done – Saved {len(design_indices)} designs.")
    print(f"  Flux -> {paths['rxn_h5']}")
    print(f"  Prot -> {paths['prot_h5']}")
    print(f"  Log  -> {paths['log_csv']}")
    if failures:
        print(f"  {len(failures)} pathways failed: {list(failures.keys())}")
    return paths

# %%
design_subset = design_df.copy()
# design_indices = list(design_subset.index)
index_list = design_subset.index.tolist()
print(f"Available design indices: {len(index_list)}")

def get_resource_allocation_pfba(ec_model, df_cost_prot_full, df_pathways, df_prot, aa_dict, df_rxn):
    # ── Protein index setup ───────────────────────────────────────────────────
    # Since ec_model may no longer contain all proteins (heterologous proteins are added dynamically in the new system),
    # we use the unified index of df_prot to figure out which proteins exist across all designs/pathways.
    ec_proteins_set = {str(p).replace("prot_", "") for p in df_prot.index if str(p).startswith("prot_")}

    df_aa_count = (
        df_cost_prot_full[df_cost_prot_full['UniProt ID'].isin(ec_proteins_set)]
        .drop_duplicates(subset='UniProt ID')
        .copy()
    )
    df_aa_count['UniProt ID'] = 'prot_' + df_aa_count['UniProt ID']
    df_aa_count = df_aa_count.set_index('UniProt ID').sort_index()

    df_atp_cost  = df_aa_count[['Total ATP cost']]
    df_aa_count  = df_aa_count[list(aa_dict.keys())]

    df_prot_frac = (df_prot / df_prot.sum()).sort_index()

    # ensure aligned indices
    shared_atp_idx = df_atp_cost.index.intersection(df_prot.index)
    atp_demand = df_atp_cost.loc[shared_atp_idx].T.dot(df_prot.loc[shared_atp_idx])

    shared_aa_idx = df_aa_count.index.intersection(df_prot_frac.index)
    aa_frac    = df_aa_count.loc[shared_aa_idx].T.dot(df_prot_frac.loc[shared_aa_idx])
    aa_frac    = aa_frac / aa_frac.sum()

    aa_frac_change = aa_frac.copy()
    for _, row in df_pathways.iterrows():
        pid = row['id']
        if 'Biomass' in aa_frac_change.columns and pid in aa_frac_change.columns:
            aa_frac_change[pid] = (aa_frac_change[pid] - aa_frac_change['Biomass']) / aa_frac_change['Biomass']

    if 'Biomass' in aa_frac_change.columns:
        aa_frac_change.drop(columns=['Biomass'], inplace=True)

    # ── Pre-build fast lookups ────────────────────────────────────────────────
    # Map base rxn_id → [prot_ids] for GECKO isoenzyme reactions (e.g. ABCNo1, ABC_REVNo1)
    ec_rxn_prot_map = {}
    for r in ec_model.reactions:
        r_id = r.id
        if '_REVNo' in r_id:
            base = r_id[:r_id.index('_REVNo')]
        elif 'No' in r_id:
            base = r_id[:r_id.rindex('No')]
        else:
            continue
        for prot in r.proteins:
            ec_rxn_prot_map.setdefault(base, []).append(prot.id)

    # UniProt ID → Length/MW for fast lookups (endogenous + heterologous)
    length_lookup = df_cost_prot_full.set_index('UniProt ID')['Length'].to_dict()
    mw_lookup_series = (
        df_cost_prot_full.drop_duplicates(subset='UniProt ID')
        .set_index('UniProt ID')['MW']
    )
    mw_lookup = mw_lookup_series.to_dict()
    seq_lookup = (
        df_cost_prot_full.drop_duplicates(subset='UniProt ID')
        .set_index('UniProt ID')['Sequence']
        .astype(str)
        .to_dict()
    )
    rxn_kcat_lookup = df_reactions.set_index('id')[['kcat', 'uniprot_id']]

    def get_prot_list(rxn_list):
        prots = []
        for rxn_id in rxn_list:
            if rxn_id in rxn_kcat_lookup.index:
                rxn_row = rxn_kcat_lookup.loc[rxn_id]
                if isinstance(rxn_row, pd.DataFrame):  # handle duplicate ids
                    rxn_row = rxn_row.iloc[0]
                if pd.notnull(rxn_row['kcat']) and str(rxn_row['uniprot_id']) not in ['nan', 'None']:
                    prots.append('prot_' + str(rxn_row['uniprot_id']).replace('prot_', ''))
                    continue
            prots.extend(ec_rxn_prot_map.get(rxn_id, []))
        return list({p.replace('prot_prot_', 'prot_') for p in prots})

    def get_mw(prot_id):
        """MW in kDa: cost table → Biopython(sequence) → model → 0.0."""
        uid = prot_id.replace('prot_', '')
        model_prot = ec_model.proteins.get_by_id(prot_id) if prot_id in ec_model.proteins else None
        mw = resolve_mw_kda(
            uid=uid,
            sequence=seq_lookup.get(uid),
            mw_table=mw_lookup_series,
            model_protein=model_prot,
        )
        return float(mw) if pd.notna(mw) and mw > 0 else 0.0

    # ── Annotate pathways ─────────────────────────────────────────────────────
    df_pathways['prot_list']   = df_pathways['rxns_new'].apply(
        lambda x: get_prot_list(x) if len(x) > 0 else []
    )
    df_pathways['prot_length'] = df_pathways['prot_list'].apply(len)
    df_pathways['aa_length']   = df_pathways['prot_list'].apply(
        lambda prots: sum(
            length_lookup[p.replace('prot_', '')]
            for p in prots
            if p.replace('prot_', '') in length_lookup
            and pd.notna(length_lookup[p.replace('prot_', '')])
        )
    )
    # -- Protein concentration in g/gDCW. Resolve MW for every protein in df_prot
    # (native UniProt + heterologous prot_<rxn>), never leave NaN for sequenced proteins.
    keys = df_prot.index.to_series().str.removeprefix('prot_')
    mw_vals = [
        resolve_mw_kda(
            uid=uid,
            sequence=seq_lookup.get(uid),
            mw_table=mw_lookup_series,
            model_protein=(
                ec_model.proteins.get_by_id(f'prot_{uid}')
                if f'prot_{uid}' in ec_model.proteins else None
            ),
        )
        for uid in keys
    ]
    ec_prot_mw = pd.DataFrame({'MW': mw_vals}, index=df_prot.index)
    n_missing_mw = int(ec_prot_mw['MW'].isna().sum() + (ec_prot_mw['MW'] <= 0).sum())
    if n_missing_mw:
        print(f"WARNING: {n_missing_mw}/{len(ec_prot_mw)} proteins still lack MW>0 in df_prot_mass")
    ec_prot_mw['MW'] = ec_prot_mw['MW'].fillna(0.0)
    df_prot_mass = df_prot.mul(ec_prot_mw['MW'], axis=0)

    # ── Per-module resource allocation ────────────────────────────────────────
    atp_cost_dict  = {}
    prot_frac_dict = {}
    prot_frac_dict_overall = {}
    aa_frac_list   = []

    for _, row in df_pathways.iterrows():
        pid       = row['id']
        prot_list = [p for p in row['prot_list'] if p in df_prot.index]

        if len(prot_list) > 0 and pid in df_prot.columns:
            valid_atp_idx = [p for p in prot_list if p in df_atp_cost.index]
            atp_cost_dict[pid] = df_atp_cost.loc[valid_atp_idx].T.dot(df_prot.loc[valid_atp_idx])[pid].sum()

            valid_aa_idx = [p for p in prot_list if p in df_aa_count.index and p in df_prot_frac.index]
            if len(valid_aa_idx) > 0:
                aa_tmp = pd.DataFrame(
                    df_aa_count.loc[valid_aa_idx].T.dot(df_prot_frac.loc[valid_aa_idx])[pid],
                    columns=[pid]
                )
                aa_frac_list.append(aa_tmp / aa_tmp.sum())
            else:
                aa_frac_list.append(aa_frac[[pid]])

            # sol_prot is mmol/gDW; MW is kDa → mass g/gDW. Denominator is
            # prot_pool_exchange (g/gDW), which includes pathway proteins once
            # they are subscribed in _build_prod_ec_model.
            prot_mass = sum(
                float(df_prot.loc[p, pid]) * get_mw(p)
                for p in prot_list
            )
            pool_mass = float(df_rxn.loc['prot_pool_exchange', pid])
            prot_frac_dict[pid] = prot_mass / (pool_mass + 1e-12)
            prot_frac_dict_overall[pid] = prot_mass
        else:
            atp_cost_dict[pid]  = 0
            prot_frac_dict[pid] = 0
            prot_frac_dict_overall[pid] = 0
            if pid in aa_frac.columns:
                aa_frac_list.append(aa_frac[[pid]])

    module_atp_cost  = pd.DataFrame.from_dict(atp_cost_dict,  orient='index', columns=['Total ATP cost'])
    module_prot_frac = pd.DataFrame.from_dict(prot_frac_dict, orient='index', columns=['prot_frac'])
    module_prot_frac_overall = pd.DataFrame.from_dict(prot_frac_dict_overall, orient='index', columns=['prot_frac_overall'])
    pathway_ids = [pid for pid in df_pathways['id'].unique() if pid in aa_frac.columns]

    # Safely concat biomass component instead of relying on exact index locations
    if 'Biomass' in aa_frac.columns:
        if len(aa_frac_list) > 0:
            module_aa_frac = pd.concat([aa_frac[['Biomass']]] + aa_frac_list, axis=1)
        else:
            module_aa_frac = aa_frac[['Biomass']]
        # Reorder keeping only ones that were added without failing
        valid_cols = ['Biomass'] + [c for c in pathway_ids if c in module_aa_frac.columns]
        module_aa_frac = module_aa_frac[valid_cols]
    else:
        if len(aa_frac_list) > 0:
            module_aa_frac = pd.concat(aa_frac_list, axis=1)
        else:
            module_aa_frac = pd.DataFrame()

    module_aa_frac_change = module_aa_frac.copy()
    if 'Biomass' in module_aa_frac_change.columns:
        for _, row in df_pathways.iterrows():
            pid = row['id']
            if pid in module_aa_frac_change.columns:
                module_aa_frac_change[pid] = (
                    (module_aa_frac_change[pid] - module_aa_frac_change['Biomass'])
                    / module_aa_frac_change['Biomass']
                )
        module_aa_frac_change.drop(columns=['Biomass'], inplace=True)

    module_atp_cost.fillna(0, inplace=True)
    module_aa_frac.fillna(0, inplace=True)
    module_aa_frac_change.fillna(0, inplace=True)
    module_prot_frac.fillna(0, inplace=True)
    module_prot_frac_overall.fillna(0, inplace=True)

    return atp_demand, aa_frac, aa_frac_change, module_atp_cost, module_aa_frac, module_aa_frac_change, module_prot_frac, module_prot_frac_overall, df_prot_mass


# atp_demand, aa_frac, aa_frac_change, module_atp_cost, module_aa_frac, module_aa_frac_change, module_prot_frac = \
#     get_resource_allocation_pfba(ec_model, df_cost_prot_full, df_pathways, df_prot, aa_dict, df_rxn)

# %%
import os, traceback, multiprocessing as mp
from tqdm.notebook import tqdm

# ── Paths (per sweep combo) ─────────────────────────────────────────────────────
ALLOC_BASE_DIR = '../data/alloc_universal/'
os.makedirs(ALLOC_BASE_DIR, exist_ok=True)

# Per-combo H5 inputs/outputs are set as module globals before each Pool so the
# forked alloc workers read the correct files.
RXN_H5 = None
PROT_H5 = None
OUT_H5 = None

# 9 metric names – must match the return order of get_resource_allocation_pfba
METRIC_NAMES = [
    'atp_demand', 'aa_frac', 'aa_frac_change',
    'module_atp_cost', 'module_aa_frac', 'module_aa_frac_change', 'module_prot_frac','module_prot_frac_overall', 'prot_mass'
]

# ── Worker (inherits ec_model, df_cost_prot_full, df_pathways, aa_dict, and the
#     per-combo RXN_H5/PROT_H5 globals via fork)
def _alloc_worker(sol_idx):
    import pandas as pd, traceback
    key = f'design_{sol_idx}'
    try:
        df_rxn_  = pd.read_hdf(RXN_H5,  key=key)
        df_prot_ = pd.read_hdf(PROT_H5, key=key)
        results  = get_resource_allocation_pfba(
            ec_model, df_cost_prot_full, df_pathways, df_prot_, aa_dict, df_rxn_
        )
        return sol_idx, results, None
    except Exception:
        return sol_idx, None, traceback.format_exc()


def run_alloc_sweep(combo_tag: str, pfba_paths: dict) -> str:
    """Run the resource-allocation aggregation for one combo and write its H5.

    Sets the module globals RXN_H5/PROT_H5/OUT_H5 to this combo's files (read by
    forked workers), then aggregates across all designs in ``index_list``.

    Args:
        combo_tag (str): e.g. 'p0.15_k10'.
        pfba_paths (dict): path dict returned by :func:`run_pfba_sweep`.

    Returns:
        str: path to the written resource-allocation H5.
    """
    global RXN_H5, PROT_H5, OUT_H5
    RXN_H5 = pfba_paths['rxn_h5']
    PROT_H5 = pfba_paths['prot_h5']
    out_h5 = os.path.join(ALLOC_BASE_DIR, f'resource_allocation_all_{combo_tag}.h5')
    OUT_H5 = out_h5

    alloc_failures = {}
    n_workers = min(available_cpus(), len(index_list))
    print(f"[{combo_tag}] alloc workers: {n_workers} (allocated CPUs: {available_cpus()})")
    ctx = mp.get_context('fork')

    with ctx.Pool(processes=n_workers) as pool, \
         pd.HDFStore(out_h5, mode='w', complevel=5, complib='blosc') as store:
        for sol_idx, results, err in tqdm(
            pool.imap_unordered(_alloc_worker, index_list),
            total=len(index_list), desc=f'Alloc [{combo_tag}]'
        ):
            if err is not None:
                alloc_failures[sol_idx] = err
                tqdm.write(f'[FAILED] {combo_tag} sol_idx={sol_idx}: {err.splitlines()[-1]}')
            else:
                for name, df in zip(METRIC_NAMES, results):
                    store[f'sol_{sol_idx}/{name}'] = df

    print(f'[{combo_tag}] Done – {len(index_list) - len(alloc_failures)} / {len(index_list)} solutions → {out_h5}')
    if alloc_failures:
        print(f'  {len(alloc_failures)} failed: {list(alloc_failures.keys())}')
    return out_h5


# %%
# ── One combo runner (used by the smoke test, the full sweep, and batch jobs) ──
KCAT_SCALE_CURRENT = 1.0  # module global read by _build_prod_ec_model in workers


def run_one_combo(p_total: float, kcat_label: str) -> dict:
    """Run both stages (pfba + alloc) for a single (p_total, kcat_scale) combo.

    Rebuilds the clean base model at ``p_total``, sets the heterologous kcat
    multiplier global, runs the pfba sweep then the alloc aggregation, and
    returns a manifest row. Safe to call from a batch job after the notebook's
    preprocessing cells have run.

    Args:
        p_total (float): prot_pool upper bound.
        kcat_label (str): key into KCAT_SCALE_SWEEP ('k1', 'k10', 'k0.1').

    Returns:
        dict: manifest row for this combo.
    """
    global ec_model_clean, KCAT_SCALE_CURRENT
    kcat_scale = KCAT_SCALE_SWEEP[kcat_label]
    ec_model_clean = build_clean_model(p_total)
    KCAT_SCALE_CURRENT = kcat_scale
    tag = _combo_tag(p_total, kcat_label)
    print(f"\n================  combo {tag}  (p_total={p_total}, kcat x{kcat_scale})  ================")
    pfba_paths_combo = run_pfba_sweep(tag)
    alloc_out = run_alloc_sweep(tag, pfba_paths_combo)
    return {
        'combo': tag, 'p_total': p_total, 'kcat_scale': kcat_scale,
        'rxn_h5': pfba_paths_combo['rxn_h5'], 'prot_h5': pfba_paths_combo['prot_h5'],
        'alloc_h5': alloc_out,
    }


# %%
# ── SMOKE TEST: one combo, tiny workload ──────────────────────────────────────
# Validates the full pipeline end-to-end on a reduced problem before launching
# all 30 combos. Temporarily shrinks the pathway set and design set, runs ONE
# combo, then restores the full sets. Set RUN_SMOKE_TEST = True to execute.
RUN_SMOKE_TEST = False
if RUN_SMOKE_TEST:
    _full_pathways, _full_design = df_pathways, design_df
    _full_index = index_list
    try:
        # Shrink: first 2 pathways, first 2 designs.
        df_pathways = _full_pathways.head(2).copy()
        design_df = _full_design.head(2).copy()
        index_list = design_df.index.tolist()
        smoke = run_one_combo(0.32, "k1")
        print("\n[smoke] OK:", smoke)
        # Sanity: outputs exist and are readable.
        _r = pd.read_hdf(smoke['rxn_h5'], key=f"design_{index_list[0]}")
        _a = pd.read_hdf(smoke['alloc_h5'], key=f"sol_{index_list[0]}/prot_mass")
        print(f"[smoke] rxn H5 shape {_r.shape}; alloc prot_mass shape {_a.shape}")
    finally:
        df_pathways, design_df, index_list = _full_pathways, _full_design, _full_index


# %%
# ── Full parameter sweep: 10 p_total x 3 kcat_scale = 30 combos ───────────────
# Interactive sequential run of ALL combos. For batch execution, use
# run_sweep_combo.py (SLURM array) instead; see that script's header.
# Set RUN_FULL_SWEEP = True to run all 30 combos here in the notebook.
RUN_FULL_SWEEP = False
if RUN_FULL_SWEEP:
    sweep_manifest = []
    for _p_total in P_TOTAL_SWEEP:
        for _kcat_label in KCAT_SCALE_SWEEP:
            sweep_manifest.append(run_one_combo(_p_total, _kcat_label))
    pd.DataFrame(sweep_manifest).to_csv(
        os.path.join(ALLOC_BASE_DIR, 'sweep_manifest.csv'), index=False
    )
    print(f"\nSweep complete: {len(sweep_manifest)} combos. Manifest -> "
          f"{os.path.join(ALLOC_BASE_DIR, 'sweep_manifest.csv')}")

# ── How to access the results ──────────────────────────────────────────────────
# Read one metric for one solution (fastest – direct key lookup):
#   df = pd.read_hdf(OUT_H5, key='sol_461/atp_demand')
#
# Read all 7 metrics for one solution at once:
#   with pd.HDFStore(OUT_H5, mode='r') as store:
#       sol = {name: store[f'sol_461/{name}'] for name in METRIC_NAMES}
#
# List every key in the file:
#   with pd.HDFStore(OUT_H5, mode='r') as store:
#       print(store.keys())



# %%
