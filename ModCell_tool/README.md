# ModCell_tool: rebuild and re-run the ecoli_gem_148 (micro-glc) pipeline

Source code and instructions to recompile ModCell and reproduce the results of `Cases/ecoli_gem_148`.
No binaries are stored here. Everything is built and written **outside** this folder and outside the original study folders.
Which ModCell (ModCell2 / modcell-hpc / modcell3) is used where: see `VERSIONS.md`. Exact commits and caveats: see `PROVENANCE.md`.

## Contents
| Path | Purpose |
|---|---|
| `modcell-hpc/` | C code (`src/`), I/O scripts (`io/`), python tools (`tools/`). Commit `08ed195`. Builds `modcell` (evolution + module minimization). |
| `modcell-hpc3_076fac3_may2026/` | C++ code, commit `076fac3`. Closest recoverable state of `modcell3` used for the 2026-05-22 deletion minimization. |
| `modcell-hpc3_main_2bdf46d/` | C++ code, main HEAD `2bdf46d` (newer deletion minimizer; may give different `_delmin` results). |
| `scripts/` | Path-parametrized copies of `ecoli_gem_pipeline_gem150.sh`, `module_min_uni.sh`, `del_min_uni.sh` + `run_file_template.csv`. |
| `reproduce.sh` | Master script: `build`, `evolve`, `modmin`, `delmin`. |

## Pipeline (what produced `a6_b2_delmin.csv`)
```
Problems/micro-glc (MPS + maps)
  -> [evolve]  modcell (MPI, 48 ranks, wGCP, alpha=6 beta=2, pop 200/rank, 1e8 gens, 54000 s)   -> Results/micro-glc/modcell_148/wGCP-6-2_200_100000000{.pop,-nd.csv}
  -> [modmin]  pop2csv/csv2pop -> modcell --minimize_modules -> mc_coalesce_modules -> mc_shiftindex -> Analysis/universal/results/a6_b2.csv
  -> [delmin]  modcell3 --deletion_minimizer                                                       -> Analysis/universal/results/a6_b2_delmin.csv
```
Evolution parameters are fixed in `scripts/ecoli_gem_pipeline_gem150.sh` (crossover 0.8, mutation 0.05, migration fraction 0.3, interval 25, topology 0, policy 0, `--max_run_time=54000`). The original study ran every (alpha, beta) pair listed in `Codes/scripts/run_files_micro_glc/` as separate Slurm array tasks; the universal set used a6_b2.

## Requirements
- ISAAC: `module load openmpi` (used: OpenMPI 4.1.8 built with gcc 13.4.0). C++11 and OpenMP supported by that gcc.
- GLPK 4.65, already built as static lib: `/nfs/home/gkhan2/ModCell/glpk-4.65/src/.libs/libglpk.a` (set `GLPK_DIR` if elsewhere). Download/build GLPK 4.65 from GNU if lost: `./configure && make` in the source tree.
- Optional solvers for `modcell3` (auto-detected by its Makefile, only GLPK is mandatory): Gurobi 13.0.1, CPLEX 22.1.2, HiGHS, MOSEK 11.1, Clp (and SCIP 10.0.1 for `076fac3`). Their paths are absolute in `modcell-hpc3_*/src/Makefile` (`/lustre/.../virtual_env_modcell/...`). Missing solvers are skipped at build time; the default `--solver` is `glpk` in all three codebases and no run passed `--solver`, so none are needed for reproduction.
- Python env (rule file): `conda activate /lustre/isaac24/proj/UTK0336/Modcell/virtual_env_modcell/gpy/` (numpy, pandas, matplotlib; see `modcell-hpc/tools/requirements.txt` for old pins). `libdom` is built by `reproduce.sh build`.
- Input problem folder (read-only copy, ~100 MB, produced earlier by `io/create_input/*.m` from the production networks and not regenerated here):
  `cp -r <original>/Problems/micro-glc  $CASE_DIR/Problems/micro-glc`.

## Quick start
```bash
module load openmpi
conda activate /lustre/isaac24/proj/UTK0336/Modcell/virtual_env_modcell/gpy/
export BUILD_ROOT=/lustre/isaac24/scratch/$USER/modcell_build        # compiled code goes here
export CASE_DIR=/lustre/isaac24/scratch/$USER/ecoli_gem_148_repro     # new case folder (never the original)
mkdir -p $CASE_DIR/Problems && cp -r <original ecoli_gem_148>/Problems/micro-glc $CASE_DIR/Problems/
cd /path/to/ModCell_tool

bash reproduce.sh build                  # HPC3_VARIANT=may2026 (default) or main
salloc -n 48 -t 16:00:00 ...             # or wrap in sbatch (see below), then:
bash reproduce.sh evolve 6 2             # -> $CASE_DIR/Results/micro-glc/modcell_148/wGCP-6-2_200_100000000{.pop,-nd.csv}
bash reproduce.sh modmin $CASE_DIR/Results/micro-glc/modcell_148/wGCP-6-2_200_100000000-nd.csv
bash reproduce.sh delmin                 # -> $CASE_DIR/Analysis/universal/results/*_delmin.{pop,csv}
```
`reproduce.sh` aborts if `BUILD_ROOT` or `CASE_DIR` is inside the original case folder or `ModCell_tool`.
Slurm template for evolution: `#SBATCH --ntasks=48 --cpus-per-task=1 --time=16:00:00` (original: partition `campus`/`long-bigmem`, account `ISAAC-UTK0336`) then `bash reproduce.sh evolve 6 2`.

## What changed in the scripts (vs `Codes/scripts`, originals untouched)
| Script | Original (hard-coded) | Reproduction version |
|---|---|---|
| `ecoli_gem_pipeline_gem150.sh` | `/nfs/home/gkhan2/ModCell/modcell-hpc/io/{popmerge.sh,pop2csv.py}`; `srun -n 48`; unused `previous_output`/`init_pop_path` under `/lustre/.../Cases/ecoli_gem_148` | `${MODCELLHPC_PATH}/io/...`; `srun -n "${NTASKS:-48}"`; unused lines removed. Evolution parameters unchanged. |
| `module_min_uni.sh` | python `/lustre/.../virtual_env_modcell/gpy/bin/python` | `python` (use the activated env). All logic unchanged. |
| `del_min_uni.sh` | `RESULTS_DIR`, `PROBLEM_DIR`, `MODCELL_BIN=/lustre/.../modcell-hpc3/src/modcell3` | read from environment (set by `reproduce.sh delmin`). Logic unchanged (still `--alpha=20 --beta=10 --population_size=6`). |
| run files (`run_files_micro_glc/*.csv`) | absolute `problem_folder`/`output_folder` | `scripts/run_file_template.csv` with `@CASE_DIR@`, filled by `reproduce.sh evolve`. |
Also: the original Slurm scripts call `hpc_scripts/ecoli_gem_pipeline_gem150.sh`, which does not exist; the real file is `Codes/scripts/ecoli_gem_pipeline_gem150.sh`.
If you run the original scripts instead, set `MODCELLHPC_PATH` (see `modcell-hpc/paths`, which has the original absolute paths) and replace every hard-coded path above.

## Build details (done by `reproduce.sh build`; manual equivalent)
```bash
# C code
cp -r modcell-hpc $BUILD_ROOT/ && cd $BUILD_ROOT/modcell-hpc/src && mkdir -p obj
make GLPK_DIR=$GLPK_DIR GLPK_INC=$GLPK_DIR/src MODCELL_V_STRING="'\"08ed195...\"'"
# C++ code
cp -r modcell-hpc3_076fac3_may2026 $BUILD_ROOT/modcell-hpc3 && cd $BUILD_ROOT/modcell-hpc3/src && mkdir -p obj
make GLPK_DIR=$GLPK_DIR MODCELL_V_STRING="'\"076fac3\"'"
# python helper
make -C $BUILD_ROOT/modcell-hpc/io/libdom
```
Notes: (1) The `modcell-hpc` Makefile has `GLPK_INC=$(GLPK_DIR)` but `glpk.h` is in `$(GLPK_DIR)/src`, hence the `GLPK_INC` override (Makefile left unchanged). (2) Makefiles run `git rev-parse HEAD` for the version string; copies outside git have none, so the hash is passed explicitly. (3) `obj/` must exist.

## Caveats
- **Not exactly reproducible bit-for-bit:** the MOEA is stochastic and parallel (48 MPI ranks, migration); a rerun gives a different but statistically equivalent Pareto set. Default `--seed=0` (actual seed = 0 + rank) was used since no run passed `--seed`; but the runs are time-limited (`--max_run_time=54000`) with asynchronous migration, so results are not deterministic.
- **`modcell` original binary** (built 2025-02-10) predates the committed edits (comments, `extern` globals fix, GLPK path in Makefile, `csv2pop -c`, `pop2csv keep='last'`); engine logic is unchanged but not binary-verified.
- **Deletion minimizer:** the May 2026 `modcell3` build is not recoverable. `may2026` (076fac3) is the closest commit; `main` is a later rewrite. Compare both against `Analysis/universal/results/a6_b2_delmin.csv`.
- **`del_min_uni.sh`** derives `--objective_type` from the filename prefix before the first `-`; for `a6_b2.csv` that is `a6_b2` (an unknown type; main's code treats anything but `sgcp` as wGCP, 076fac3 not verified). Check this if you change file names.
- `del_min_uni.sh` processes every `*.pop` and every non-`_delmin` `*.csv` in `Analysis/universal/results/`; keep only the intended input there.
- `module_min_uni.sh` takes alpha/beta from the file name (`aA_bB.csv` or `*-A-B_*`) or `--alpha/--beta`; use absolute csv paths. Beta=0 skips module minimization.
- `reproduce.sh` has not yet been tested end to end; only syntax checks (`bash -n`, `gcc -fsyntax-only`) have been run. Test `build` first in a scratch `BUILD_ROOT`.
- Downstream analysis (`Codes/*.ipynb`, `Codes/*.py`, `Codes/utils`) is not part of this package.
