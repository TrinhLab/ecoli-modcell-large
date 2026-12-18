#!/usr/bin/env python
"""Batch runner: execute ONE (p_total, kcat_scale) combo of the sweep.

Design
------
The heavy preprocessing in ``resource_allocation_gem148.py`` (load iML1515 and
eciML1515_heckman, assign protein MWs, build reaction/metabolite/pathway tables,
parse designs, set the medium, build S-matrix helpers, define all pipeline
functions) is identical for every combo. This runner imports that module once
(which runs the preprocessing, with the interactive RUN_SMOKE_TEST /
RUN_FULL_SWEEP guards left False so no combo auto-runs), then executes exactly
one combo via ``run_one_combo(p_total, kcat_label)``.

The module is imported *by name* (not runpy'd under a fake name) so that the
pipeline functions have ``__module__ == 'resource_allocation_gem148'``. This is
required: the pfba/alloc stages use multiprocessing, which pickles the worker
functions by (module, qualname) reference; a synthetic module name makes the
workers fail to unpickle ("import of module 'pipeline' failed").

Usage
-----
  # GROUPED (default for batch): one kcat label x all 11 p_total values per task.
  # 3 groups cover all 33 combos -> SLURM --array=0-2 (fits the 'short' 18-array cap).
  python run_sweep_combo.py --group $SLURM_ARRAY_TASK_ID

  # single explicit combo
  python run_sweep_combo.py --p-total 0.15 --kcat-label k10

  # single combo by flat sweep index 0..(N-1)
  python run_sweep_combo.py --index 7

Each combo writes only its own per-combo files, so groups/combos are independent.
"""
from __future__ import annotations

import argparse
import os
import sys
from itertools import product

HERE = os.path.dirname(os.path.abspath(__file__))
MODULE_NAME = "resource_allocation_gem148"


def _import_pipeline():
    """Import the pipeline module by name (runs preprocessing once).

    Ensures the code dir is on sys.path and is the cwd so the module's relative
    data paths ('../data', '../models') resolve. Returns the imported module.
    """
    if HERE not in sys.path:
        sys.path.insert(0, HERE)
    os.chdir(HERE)
    import importlib
    return importlib.import_module(MODULE_NAME)


def _combo_from_index(pipeline, index: int):
    """Map a flat index to (p_total, kcat_label) over the sweep grid."""
    grid = list(product(pipeline.P_TOTAL_SWEEP, pipeline.KCAT_SCALE_SWEEP.keys()))
    if not (0 <= index < len(grid)):
        raise IndexError(f"index {index} out of range 0..{len(grid) - 1}")
    return grid[index]


def _group_from_index(pipeline, group_index: int):
    """Map a group index to one kcat_label and ALL p_total values.

    Groups the 33-combo sweep by kcat scale so each SLURM array task runs the
    11 p_total combos for a single kcat label. group_index 0..(n_kcat-1) selects
    the kcat label; the 'short' partition caps concurrent array tasks, so 3
    groups (one per kcat scale) cover all combos in 3 tasks.

    Args:
        pipeline: imported pipeline module.
        group_index (int): index into KCAT_SCALE_SWEEP keys (0-based).

    Returns:
        tuple[str, list[float]]: (kcat_label, list of p_total values).
    """
    kcat_labels = list(pipeline.KCAT_SCALE_SWEEP.keys())
    if not (0 <= group_index < len(kcat_labels)):
        raise IndexError(f"group {group_index} out of range 0..{len(kcat_labels) - 1}")
    return kcat_labels[group_index], list(pipeline.P_TOTAL_SWEEP)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--group", type=int, default=None,
                    help="group index 0..(n_kcat-1); runs all 11 p_total combos "
                         "for one kcat label (use for SLURM --array=0-2)")
    ap.add_argument("--index", type=int, default=None,
                    help="flat sweep index 0..(N-1) for a SINGLE combo")
    ap.add_argument("--p-total", type=float, default=None, help="prot_pool upper bound")
    ap.add_argument("--kcat-label", type=str, default=None,
                    help="one of the KCAT_SCALE_SWEEP keys (k1, k10, k0.1)")
    args = ap.parse_args()

    pipeline = _import_pipeline()

    # Grouped mode: one kcat label x all p_total values (11 combos per task).
    if args.group is not None:
        kcat_label, p_totals = _group_from_index(pipeline, args.group)
        print(f"[runner] group {args.group}: kcat_label={kcat_label}, "
              f"{len(p_totals)} p_total combos: {p_totals}", flush=True)
        for i, p_total in enumerate(p_totals, 1):
            print(f"[runner] --- combo {i}/{len(p_totals)}: "
                  f"p_total={p_total}, kcat={kcat_label} ---", flush=True)
            row = pipeline.run_one_combo(p_total, kcat_label)
            print(f"[runner] combo done: {row}", flush=True)
        print(f"[runner] group {args.group} ({kcat_label}) complete: "
              f"{len(p_totals)} combos.", flush=True)
        return 0

    # Single-combo mode (interactive / debugging).
    if args.index is not None:
        p_total, kcat_label = _combo_from_index(pipeline, args.index)
    elif args.p_total is not None and args.kcat_label is not None:
        p_total, kcat_label = args.p_total, args.kcat_label
    else:
        ap.error("provide --group, or --index, or both --p-total and --kcat-label")

    if kcat_label not in pipeline.KCAT_SCALE_SWEEP:
        ap.error(f"kcat-label '{kcat_label}' not in {list(pipeline.KCAT_SCALE_SWEEP)}")

    print(f"[runner] combo: p_total={p_total}, kcat_label={kcat_label}", flush=True)
    manifest_row = pipeline.run_one_combo(p_total, kcat_label)
    print(f"[runner] done: {manifest_row}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
