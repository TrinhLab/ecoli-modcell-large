#!/usr/bin/env python
"""Sanity check: the unconstrained-pool combo must reproduce the old reference.

Rationale
---------
With the protein pool effectively unbounded (``UNCONSTRAINED_P_TOTAL`` = 1000),
the pool never limits flux, so the predicted metabolic / secretion fluxes are
independent of the kcat values and should match the pre-pool reference
(``Analysis/mps_eval/sol_rxn_universal.h5``). This validates that the refactored
pipeline (model build, reaction/pathway addition, deletions, pfba) is still
numerically faithful, independent of the pool-sweep and kcat-scaling changes.

What it does
------------
1. Imports the pipeline module (runs preprocessing once).
2. Runs ONLY the unconstrained combo (p_total=1000, kcat label from --kcat-label,
   default 'k1') -- both pfba and alloc stages, via run_one_combo.
3. Compares ONLY growth (biomass) and product secretion fluxes in design_0
   against the reference H5 -- internal fluxes are intentionally ignored --
   and reports any value differing by more than --tol (default 5%).

Usage
-----
  python sanity_check_unconstrained.py                 # p=1000, k1, tol=0.05
  python sanity_check_unconstrained.py --tol 0.01
  python sanity_check_unconstrained.py --keep-outputs  # don't delete combo files

Exit code 0 if all compared pathways agree within tol, 1 otherwise.
"""
from __future__ import annotations

import argparse
import importlib
import os
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
MODULE_NAME = "resource_allocation_gem148"
REFERENCE_H5 = ("/lustre/isaac24/proj/UTK0336/Modcell/Modcell_study_new/Cases/"
                "ecoli_gem_148/Analysis/mps_eval/sol_rxn_universal.h5")
REFERENCE_KEY = "design_0"


def _import_pipeline():
    if HERE not in sys.path:
        sys.path.insert(0, HERE)
    os.chdir(HERE)
    return importlib.import_module(MODULE_NAME)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--kcat-label", default="k1",
                    help="kcat scale label for the unconstrained run (default k1)")
    ap.add_argument("--tol", type=float, default=0.05,
                    help="relative tolerance for the flux comparison (default 0.05)")
    ap.add_argument("--keep-outputs", action="store_true",
                    help="keep the combo's H5 outputs (default: delete after check)")
    args = ap.parse_args()

    import pandas as pd

    if not os.path.exists(REFERENCE_H5):
        print(f"[sanity] reference not found: {REFERENCE_H5}")
        return 1

    pipeline = _import_pipeline()
    p_total = pipeline.UNCONSTRAINED_P_TOTAL

    print(f"[sanity] running unconstrained combo p_total={p_total}, "
          f"kcat={args.kcat_label} (both stages)...", flush=True)
    row = pipeline.run_one_combo(p_total, args.kcat_label)
    new_h5 = row["rxn_h5"]

    df_old = pd.read_hdf(REFERENCE_H5, key=REFERENCE_KEY)
    df_new = pd.read_hdf(new_h5, key=REFERENCE_KEY)

    biomass_id = pipeline.BIOMASS_ID

    def _rel_diff(vo: float, vn: float) -> float:
        """Relative difference |new/old - 1| with a zero-safe denominator."""
        return abs(vn / (vo + 1e-9) - 1.0)

    # We compare ONLY growth (biomass) and product secretion fluxes -- not
    # internal fluxes. Under an unconstrained pool these should match the
    # reference regardless of kcat values.
    print(f"\n[sanity] comparing GROWTH + PRODUCT fluxes (key={REFERENCE_KEY}), "
          f"tol={args.tol:.0%}:")
    n_cmp = n_diff = 0
    for _, r in pipeline.df_pathways.iterrows():
        pid, sec = r["id"], r["secretion_id"]
        if pid not in df_old.columns or pid not in df_new.columns:
            continue
        # Growth (biomass) flux for this pathway column.
        if biomass_id in df_old.index and biomass_id in df_new.index:
            vo = float(df_old.loc[biomass_id, pid])
            vn = float(df_new.loc[biomass_id, pid])
            n_cmp += 1
            if _rel_diff(vo, vn) > args.tol and (abs(vo) > 1e-6 or abs(vn) > 1e-6):
                print(f"  DIFF growth  [{pid}] {biomass_id}: old={vo:.4f} new={vn:.4f}")
                n_diff += 1
        # Product secretion flux for this pathway.
        if sec in df_old.index and sec in df_new.index:
            vo = float(df_old.loc[sec, pid])
            vn = float(df_new.loc[sec, pid])
            n_cmp += 1
            if _rel_diff(vo, vn) > args.tol and (abs(vo) > 1e-6 or abs(vn) > 1e-6):
                print(f"  DIFF product [{pid}] {sec}: old={vo:.4f} new={vn:.4f}")
                n_diff += 1

    print(f"\n[sanity] compared {n_cmp} growth/product values; {n_diff} differ > {args.tol:.0%}.")
    ok = (n_diff == 0 and n_cmp > 0)
    print("[sanity] PASS" if ok else "[sanity] FAIL / differences found")

    if not args.keep_outputs:
        shutil.rmtree(os.path.dirname(new_h5), ignore_errors=True)
        if os.path.exists(row["alloc_h5"]):
            os.remove(row["alloc_h5"])
        print("[sanity] removed combo outputs (use --keep-outputs to retain)")

    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
