# ModCell_tool provenance (ecoli_gem_148)

Snapshot date: 2026-12-18. Contains only the sources and scripts needed to build and run (no tests, benchmarks, cases, binaries or object files).

## Run -> code mapping
| Step | Script (Codes/scripts) | Code used | Folder here |
|---|---|---|---|
| Evolution (MPI, GLPK) | `ecoli_gem_pipeline_gem150.sh` | `$MODCELLHPC_PATH/src/modcell` | `modcell-hpc/` |
| csv/pop conversion, popmerge | pipeline + `module_min_uni.sh` | `$MODCELLHPC_PATH/io/*` | `modcell-hpc/io/` |
| Module minimization (`--minimize_modules`) | `module_min_uni.sh` | `$MODCELLHPC_PATH/src/modcell` | `modcell-hpc/` |
| coalesce / shiftindex | `module_min_uni.sh` | `$MODCELLHPC_PATH/tools/mc_{coalesce_modules,shiftindex}.py` | `modcell-hpc/tools/` |
| Deletion minimization | `del_min_uni.sh` | `modcell-hpc3/src/modcell3 --deletion_minimizer` | `modcell-hpc3_*` |

`MODCELLHPC_PATH=/nfs/home/gkhan2/ModCell/modcell-hpc` (from `paths`).

## modcell-hpc (C, mpicc, GLPK 4.65)
- Git HEAD: `08ed19575718f27215c79863f4e627beb43b7167` (`HEAD_commit.txt`, "error corrected and code updated", 2026-12-18). It commits the previously uncommitted working-tree edits on top of `b0b7ef6`. The copied files are identical to HEAD (checked 2026-12-18). `diff_vs_b0b7ef6.diff` = changes vs `b0b7ef6`.
- Original binary built 2025-02-10 (embeds `b0b7ef6`), sha256 in `original_binary_sha256.txt`. Sources edited after the build: comment-only docs (`functions.c`, `mcutils.h`), `extern` globals fix (`modcell.h`, `moea.c`), Makefile GLPK paths, `csv2pop.py -c` option, `pop2csv.py` `drop_duplicates(keep='last')`. These changes are not expected to affect the optimization engine; `pop2csv.py keep='last'` changes which duplicate row is kept (not which designs) - verify if exact row order matters.
- Makefile bug: `GLPK_INC=$(GLPK_DIR)` but `glpk.h` is in `$(GLPK_DIR)/src`. Left unchanged (provenance). Build with `make GLPK_INC=/nfs/home/gkhan2/ModCell/glpk-4.65/src` (or edit).
- Build: `module load openmpi; cd modcell-hpc/src; make` (inside a git repo, else `MODCELL_V_STRING` is empty).
- `libdom.so` not shipped; build via `io/libdom/Makefile`.

## modcell-hpc3 (C++, mpic++, OpenMP in main)
- `modcell-hpc3_076fac3_may2026/`: commit 076fac3 (2026-03-19), last commit before the 2026-05-22 deletion-minimization run (`Analysis/universal/results/a6_b2_delmin.csv`). Closest recoverable state; the exact May binary no longer exists (modcell3 rebuilt 2026-08-25). Makefile auto-detects SCIP/Gurobi/CPLEX/HiGHS/MOSEK.
- `modcell-hpc3_main_2bdf46d/`: main HEAD (2026-09-21), includes `solver_params/` (runtime solver parameter files). Deletion minimizer differs from the May state (rewritten 2026-07/08).
- Current main binary sha256: `hpc3_current_binary_sha256.txt`.
- Build: `module load openmpi; cd <folder>/src; make` -> `modcell3` (needs `git rev-parse` for version string; run inside a git repo or pass `MODCELL_V_STRING`).
- Solver stack paths in Makefiles are absolute under `/lustre/isaac24/proj/UTK0336/Modcell/virtual_env_modcell/` (Gurobi 13.0.1, CPLEX 22.1.2, HiGHS rebuilt, MOSEK 11.1, Clp, SCIP 10.0.1 for 076fac3). Unchanged.

## Verification done
- All `.c` (modcell-hpc, with `-I$GLPK/src`) and key `.cpp` (both hpc3 folders) compile with `-fsyntax-only`. A full build and link has not been run.
- Scripts in `Codes/scripts` still reference original paths (not repointed).
