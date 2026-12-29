#!/usr/bin/env python3
"""Run CatPred using already-prepared input with `SMILES`, `sequence`, `pdbpath`.

Notes:
- CatPred still needs `sequence` and `SMILES` even if `pdbpath` is present.
- `pdbpath` should be treated as a fixed identifier from the prepared input.
- Do NOT reassign/normalize `pdbpath` inside this script.
- Input is split into batches of BATCH_SIZE rows; each batch is predicted separately
  then concatenated. ESM embedding cache goes to scratch (not $HOME) via CATPRED_CACHE_PATH.
"""

from __future__ import annotations

import glob
import math
import os
import shutil
import subprocess
import sys
from datetime import datetime
from pathlib import Path

import pandas as pd
from rdkit import Chem

# -----------------------------------------------------------------------------
# Paths (edit only these as needed)
# -----------------------------------------------------------------------------
def require_env_path(name: str, description: str) -> str:
    """Return an absolute path from a required environment variable."""
    value = os.environ.get(name)
    if not value:
        raise EnvironmentError(f'Set {name} to {description}.')
    return os.path.abspath(value)


BASE_DIR = str(Path(__file__).resolve().parent)
INPUT = f'{BASE_DIR}/catpred_input_combined_reactants.csv'
INPUT_FIXED = f'{BASE_DIR}/catpred_input_for_catpred.csv'
BATCH_DIR = f'{BASE_DIR}/output/catpred_batches'
LOG_FILE = f'{BASE_DIR}/catpred_run.log'
MERGED_OUTPUT = f'{BASE_DIR}/catpred_input_for_catpred_input_output.csv'

# External CatPred install (github.com/maranasgroup/CatPred, commit fbb5ef0 + catpred_args.patch)
# Weights: CatPred production/kcat ensemble (10 .pt), data/pretrained/production/kcat.
CATPRED = require_env_path('CATPRED_DIR', 'the CatPred repository folder')
CATPRED_PYTHON = require_env_path('CATPRED_PYTHON', 'the python executable of the CatPred environment')
CHECKPOINT_DIR = require_env_path('CATPRED_CHECKPOINT_DIR', 'the CatPred data/pretrained/production/kcat folder')
RESULTS_DIR = os.path.realpath(f'{CATPRED}/../results')

BATCH_SIZE = 2048
ESM_MAX_AA = 2048  # CatPred ESM truncates beyond this; warn + truncate explicitly

# Torch / HF weights cache (separate from ESM embedding cache)
CACHE_DIR = require_env_path('CATPRED_MODEL_CACHE', 'a writable folder for Torch / Hugging Face weights')
# ESM embedding torch.save cache — must NOT use $HOME (quota); use scratch
ESM_CACHE_DIR = require_env_path('CATPRED_ESM_CACHE', 'a writable scratch folder for ESM embeddings')

os.makedirs(CACHE_DIR, exist_ok=True)
os.makedirs(ESM_CACHE_DIR, exist_ok=True)
os.makedirs(BATCH_DIR, exist_ok=True)

os.environ['TORCH_HOME'] = CACHE_DIR
os.environ['HF_HOME'] = CACHE_DIR
os.environ['TRANSFORMERS_CACHE'] = CACHE_DIR
os.environ['CATPRED_CACHE_PATH'] = ESM_CACHE_DIR
os.environ['CUDA_VISIBLE_DEVICES'] = '0'

_pt_files = glob.glob(f'{CHECKPOINT_DIR}/**/*.pt', recursive=True)
if not _pt_files:
    raise FileNotFoundError(
        f'No .pt checkpoints under CHECKPOINT_DIR={CHECKPOINT_DIR}. '
        f'Expected production ensemble weights (e.g. fold_0/model_*/model.pt).'
    )
print(f'[0/4] Checkpoint OK: {len(_pt_files)} .pt files in {CHECKPOINT_DIR}')
print(f'      ESM cache (CATPRED_CACHE_PATH): {ESM_CACHE_DIR}')
print(f'      Batch size: {BATCH_SIZE}')


def clean_amino_acid_sequence(seq: str) -> str:
    """Remove non-standard amino acid codes from sequence.

    Keeps only standard 20 amino acids: ACDEFGHIKLMNPQRSTVWY
    (removes X, U, O, B, Z, J and any other characters)
    """
    seq = str(seq).upper()
    standard_aas = set('ACDEFGHIKLMNPQRSTVWY')
    cleaned = ''.join(c for c in seq if c in standard_aas)
    return cleaned


def validate_smiles_preflight(df: pd.DataFrame) -> None:
    """Fail-fast SMILES check with RDKit (same as CatPred inference)."""
    problems = []
    for i, row in df.iterrows():
        smi = str(row.get('SMILES', '') or '').strip()
        pdb = str(row.get('pdbpath', '') or '')
        if not smi or smi.lower() in ('nan', 'none'):
            problems.append(f'  row {i} [{pdb}]: EMPTY SMILES')
        elif any(ch in smi for ch in ('\n', '\r', '\t')):
            problems.append(
                f'  row {i} [{pdb}]: SMILES contains control character (newline/tab): {repr(smi[:80])}'
            )
        elif Chem.MolFromSmiles(smi) is None:
            problems.append(f'  row {i} [{pdb}]: RDKit-invalid SMILES: {smi!r}')
    if problems:
        raise ValueError(
            f'Preflight FAILED — {len(problems)} invalid SMILES detected '
            f'(fix these before re-running):\n' + '\n'.join(problems)
        )


def validate_pdbpath_integrity(df: pd.DataFrame) -> None:
    """Validate `pdbpath` assignments without changing them."""
    grp = df.groupby('pdbpath')['sequence'].nunique(dropna=False)
    bad = grp[grp > 1]
    if not bad.empty:
        bad_ids = ', '.join(map(str, bad.index.tolist()[:20]))
        raise ValueError(
            f'Invalid input: {len(bad)} pdbpath IDs map to multiple sequences. '
            f'Sample pdbpath IDs: {bad_ids}'
        )


def build_catpred_cmd(input_file: str) -> str:
    """Shell command to run CatPred demo_run on one input CSV."""
    return (
        f'export PATH={os.path.dirname(CATPRED_PYTHON)}:$PATH && '
        f'cd {CATPRED} && '
        f'export CUDA_VISIBLE_DEVICES=0 && '
        f'export TORCH_HOME={CACHE_DIR} && '
        f'export HF_HOME={CACHE_DIR} && '
        f'export TRANSFORMERS_CACHE={CACHE_DIR} && '
        f'export CATPRED_CACHE_PATH={ESM_CACHE_DIR} && '
        f'export CATPRED_TRUSTED_DESERIALIZATION_ROOTS={CHECKPOINT_DIR} && '
        f'{CATPRED_PYTHON} demo_run.py '
        f'--parameter kcat '
        f'--input_file {input_file} '
        f'--checkpoint_dir {CHECKPOINT_DIR} '
        f'--use_gpu'
    )


def run_cmd(cmd: str, log) -> int:
    """Run bash -lc cmd; stream stdout/stderr to console + log. Return exit code."""
    log.write(f'# CMD: {cmd}\n')
    log.flush()
    proc = subprocess.Popen(
        ['bash', '-lc', cmd],
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        bufsize=1,
    )
    assert proc.stdout is not None
    for line in proc.stdout:
        sys.stdout.write(line)
        sys.stdout.flush()
        log.write(line)
    return proc.wait()


def find_batch_output(batch_stem: str, after_mtime: float) -> str:
    """Locate CatPred *_output.csv for this batch stem written after after_mtime."""
    result_files = glob.glob(f'{RESULTS_DIR}/**/*_output.csv', recursive=True)
    preferred = [
        p for p in result_files
        if batch_stem in os.path.basename(p) and os.path.getmtime(p) >= after_mtime - 1.0
    ]
    if preferred:
        return max(preferred, key=os.path.getmtime)
    # Fallback: any matching stem
    preferred = [p for p in result_files if batch_stem in os.path.basename(p)]
    if preferred:
        return max(preferred, key=os.path.getmtime)
    raise FileNotFoundError(
        f'No CatPred output for batch stem={batch_stem!r} under {RESULTS_DIR}'
    )


print('[1/4] Loading prepared CatPred input...')
if not os.path.exists(INPUT):
    raise FileNotFoundError(f'Input not found: {INPUT}')

cat_df = pd.read_csv(INPUT)
required = {'SMILES', 'sequence', 'pdbpath'}
missing_cols = required.difference(cat_df.columns)
if missing_cols:
    raise ValueError(f'Missing required columns in input: {sorted(missing_cols)}')

cat_df = cat_df[['SMILES', 'sequence', 'pdbpath']].copy()
cat_df['SMILES'] = cat_df['SMILES'].astype(str).str.strip()
cat_df['pdbpath'] = cat_df['pdbpath'].astype(str).str.strip()

cat_df['sequence'] = cat_df['sequence'].astype(str).apply(lambda x: ''.join(x.split()))
cat_df['sequence'] = cat_df['sequence'].apply(clean_amino_acid_sequence)

cat_df = cat_df[
    (cat_df['SMILES'] != '')
    & (cat_df['sequence'].str.len() > 10)
    & (cat_df['pdbpath'] != '')
]
validate_smiles_preflight(cat_df)
validate_pdbpath_integrity(cat_df)

n_long = int((cat_df['sequence'].str.len() > ESM_MAX_AA).sum())
if n_long:
    print(f'      Truncating {n_long} sequences to {ESM_MAX_AA} AA (ESM max)')
    cat_df['sequence'] = cat_df['sequence'].str.slice(0, ESM_MAX_AA)

print(f'      Rows: {len(cat_df)}')
print(f'      Unique sequences: {cat_df["sequence"].nunique()}')
print(f'      Unique pdbpath IDs: {cat_df["pdbpath"].nunique()}')

print('\n[2/4] Writing full cleaned input + batch CSVs...')
cat_df.to_csv(INPUT_FIXED, index=False)
print(f'      Saved full: {INPUT_FIXED}')

n_batches = max(1, math.ceil(len(cat_df) / BATCH_SIZE))
batch_paths = []
for b in range(n_batches):
    start = b * BATCH_SIZE
    end = min((b + 1) * BATCH_SIZE, len(cat_df))
    batch_path = os.path.join(BATCH_DIR, f'catpred_batch_{b:03d}_of_{n_batches:03d}.csv')
    cat_df.iloc[start:end].to_csv(batch_path, index=False)
    batch_paths.append(batch_path)
    print(f'      Batch {b + 1}/{n_batches}: rows {start}:{end} -> {batch_path}')

print(f'\n[3/4] Running CatPred on {n_batches} batch(es)...')
print(f'      Log: {LOG_FILE}')

batch_outputs = []
with open(LOG_FILE, 'w', encoding='utf-8') as log:
    log.write(f'# CatPred batched run started {datetime.now().isoformat()}\n')
    log.write(f'# parameter=kcat\n')
    log.write(f'# input_file={INPUT}\n')
    log.write(f'# batch_size={BATCH_SIZE}\n')
    log.write(f'# n_batches={n_batches}\n')
    log.write(f'# n_rows={len(cat_df)}\n')
    log.write(f'# checkpoint_dir={CHECKPOINT_DIR}\n')
    log.write(f'# CATPRED_CACHE_PATH={ESM_CACHE_DIR}\n\n')
    log.flush()

    for b, batch_path in enumerate(batch_paths):
        stem = Path(batch_path).stem
        print(f'\n----- Batch {b + 1}/{n_batches}: {batch_path} -----')
        log.write(f'\n# ===== Batch {b + 1}/{n_batches} {batch_path} =====\n')
        t0 = datetime.now().timestamp()
        ret = run_cmd(build_catpred_cmd(batch_path), log)
        log.write(
            f'\n# Batch {b + 1}/{n_batches} finished {datetime.now().isoformat()} exit_code={ret}\n'
        )
        log.flush()
        if ret != 0:
            print(f'CatPred batch {b + 1}/{n_batches} failed with exit code {ret} (see {LOG_FILE})')
            sys.exit(ret)
        out_path = find_batch_output(stem, after_mtime=t0)
        local_batch_out = os.path.join(BATCH_DIR, f'{stem}_output.csv')
        shutil.copy2(out_path, local_batch_out)
        batch_outputs.append(local_batch_out)
        print(f'      Batch output: {out_path} -> {local_batch_out}')

print('\n[4/4] Merging batch outputs...')
merged = pd.concat([pd.read_csv(p) for p in batch_outputs], ignore_index=True)
merged.to_csv(MERGED_OUTPUT, index=False)
print(f'      Merged rows: {len(merged)} -> {MERGED_OUTPUT}')
print(merged.head(3).to_string())
print('Done.')
