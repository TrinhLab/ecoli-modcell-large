# ModCell_tool: rebuild and re-run the ecoli_gem_148 (micro-glc) pipeline

Frozen sources + instructions to recompile ModCell and reproduce the results of `Cases/ecoli_gem_148`.
No binaries are stored here. Everything is built and written **outside** this folder and outside the repository.
Exact versions and caveats: see `PROVENANCE.md`.

## Contents
| Path | Purpose |
|---|---|
| `modcell-hpc/` | C code (`src/`), I/O scripts (`io/`), python tools (`tools/`). Commit `08ed195`. Builds `modcell` (evolution + module minimization). |
| `modcell-hpc3_076fac3_may2026/` | C++ code + MATLAB input converters (`io/create_input/`), commit `076fac3`. Closest recoverable state of `modcell3` used for the 2026-05-22 deletion minimization. |
| `modcell-hpc3_main_2bdf46d/` | C++ code + MATLAB input converters (`io/create_input/`), main HEAD `2bdf46d` (newer deletion minimizer; may give different `_delmin` results). |
| `scripts/` | Path-parametrized copies of `ecoli_gem_pipeline_gem150.sh`, `module_min_uni.sh`, `del_min_uni.sh` + `run_file_template.csv`. |
| `modcell2_create_production_networks.patch` | Local ModCell2 change needed to rebuild production networks (see `VERSIONS.md`). |
| `reproduce.sh` | Master script: `build`, `evolve`, `modmin`, `delmin`. |

## Pipeline (what produced `a6_b2_delmin.csv`)
```
Problems/micro-glc (MPS + maps)
  -> [evolve]  modcell (MPI, 48 ranks, wGCP, alpha=6 beta=2, pop 200/rank, 1e8 gens, 54000 s)   -> Results/micro-glc/modcell_148/wGCP-6-2_200_100000000{.pop,-nd.csv}
  -> [see ../README.md section 5] processing, set cover, universal merge                         -> Analysis/universal/a6_b2.csv
  -> [modmin]  pop2csv/csv2pop -> modcell --minimize_modules -> mc_coalesce_modules -> mc_shiftindex -> Analysis/universal/results/a6_b2.csv
  -> [delmin]  modcell3 --deletion_minimizer                                                       -> Analysis/universal/results/a6_b2_delmin.csv
```
Evolution parameters are fixed in `scripts/ecoli_gem_pipeline_gem150.sh` (crossover 0.8, mutation 0.05, migration fraction 0.3, interval 25, topology 0, policy 0, `--max_run_time=54000`). The original study ran every (alpha, beta) pair listed in `Codes/scripts/run_files_micro_glc/` as separate Slurm array tasks; the universal set used a6_b2.

## Requirements
- ISAAC: `module load openmpi` (used: OpenMPI 4.1.8 built with gcc 13.4.0). C++11 and OpenMP supported by that gcc.
- GLPK 4.65, already built as static lib (`$GLPK_DIR/src/.libs/libglpk.a`). `GLPK_DIR` is required (ISAAC: `/nfs/home/gkhan2/ModCell/glpk-4.65`). Download/build GLPK 4.65 from GNU if lost: `./configure && make` in the source tree.
- Optional solvers for `modcell3` (auto-detected by its Makefile, only GLPK is mandatory): Gurobi 13.0.1, CPLEX 22.1.2, HiGHS, MOSEK 11.1, Clp (and SCIP 10.0.1 for `076fac3`). Their default paths in `modcell-hpc3_*/src/Makefile` point to `/lustre/.../virtual_env_modcell/...`; override them by exporting `GUROBI_DIR`, `CPLEX_DIR`, `HIGHS_DIR`, `MOSEK_DIR`, `CLP_DIR` (`main`) or `SCIP_DIR` (`may2026`) before building. Missing solvers are skipped with a `[✗]` message; the default `--solver` is `glpk` in all three codebases and no run passed `--solver`, so none are needed for reproduction.
- Python env: create and activate `../environment.yml` (`conda activate ecoli_gem_148`). `libdom` is built by `reproduce.sh build`.
- Input problem folder (read-only copy, ~100 MB, produced by `../prodnet2problem_conv_micro_glc.m` from the production networks and not regenerated here):
  `cp -r ../Problems/micro-glc  $CASE_DIR/Problems/micro-glc`.

## MATLAB input converters (`io/create_input/`)
Put only one of these folders on the MATLAB path at a time, since `prodnet2txt_new.m` and `mcBuildMPS.m` share names across versions.
| Folder | Converter | Output |
|---|---|---|
| `modcell-hpc/io/create_input/` | `prodnet2txt.m` + `mcBuildMPS.m` + `SaveMPS.m` | Truncated, salted IDs; fixed MPS. Matches `Problems/micro-glc`. |
| `modcell-hpc3_076fac3_may2026/io/create_input/` | `prodnet2txt_new.m` + `mcBuildMPS.m` + `SaveMPS.m` | Same as above plus `max_prod_non_growth` and `bio_rxn_name` in `.param`. Matches `Problems/micro-glc-ext` (called by `prodnet2problem_conv.m`). |
| `modcell-hpc3_main_2bdf46d/io/create_input/` | `prodnet2txt_new.m` + `mcBuildMPS.m` | Full-length IDs; free MPS. `mcBuildMPS_legacy.m` (+ `SaveMPS.m`) is the old builder, kept for reference. |

Caution: the main (`2bdf46d`) `prodnet2txt_new.m` writes `modelidmap.csv` with columns `all_ids,new_ids`. `pop2csv.py` and `csv2pop.py` read `og_model_ids,new_model_ids`, so they fail on that output.

## Quick start
```bash
module load openmpi
conda activate ecoli_gem_148
cd /path/to/ModCell_tool
export GLPK_DIR=/path/to/glpk-4.65
export BUILD_ROOT=/scratch/modcell_build          # compiled code goes here
export CASE_DIR=/scratch/ecoli_gem_148_repro      # new case folder outside the repository
mkdir -p $CASE_DIR/Problems && cp -r ../Problems/micro-glc $CASE_DIR/Problems/

bash reproduce.sh build                  # HPC3_VARIANT=may2026 (default) or main
salloc -n 48 -t 16:00:00 ...             # or wrap in sbatch (see below), then:
bash reproduce.sh evolve 6 2             # -> $CASE_DIR/Results/micro-glc/modcell_148/wGCP-6-2_200_100000000{.pop,-nd.csv}
bash reproduce.sh modmin $CASE_DIR/Analysis/universal/a6_b2.csv   # universal designs (see ../README.md 5.4-5.5)
bash reproduce.sh delmin                 # -> $CASE_DIR/Analysis/universal/results/*_delmin.{pop,csv}
```
`reproduce.sh` aborts if `BUILD_ROOT` or `CASE_DIR` is inside the repository.
Slurm template for evolution: `#SBATCH --ntasks=48 --cpus-per-task=1 --time=16:00:00` (original: partition `campus`/`long-bigmem`, account `ISAAC-UTK0336`) then `bash reproduce.sh evolve 6 2`.

## Scripts
The copies in `Codes/scripts/` use the same settings as `scripts/`.
| Script | Configuration |
|---|---|
| `ecoli_gem_pipeline_gem150.sh` | `MODCELLHPC_PATH`; `NTASKS` (default 48). Relative run-file folders are resolved against `CASE_ROOT` (default: repository root). |
| `module_min_uni.sh` | `MODCELLHPC_PATH`; removes its temporary `.pop` files. |
| `del_min_uni.sh` | `RESULTS_DIR`, `PROBLEM_DIR`, `MODCELL_BIN`, `MODCELLHPC_PATH`. Keeps `--alpha=20 --beta=10 --population_size=6`. |
| `run_file_template.csv` | `@CASE_DIR@` is filled in by `reproduce.sh evolve`. `Codes/scripts/run_files_micro_glc/` stores repository-relative folders. |
All of them call `python` from the active environment.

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
# io/ and tools/ beside modcell3 for runs that call them from the modcell-hpc3 build
cp -rn $BUILD_ROOT/modcell-hpc/io/. $BUILD_ROOT/modcell-hpc3/io/
cp -r $BUILD_ROOT/modcell-hpc/tools $BUILD_ROOT/modcell-hpc3/tools
```
Notes: (1) The `modcell-hpc` Makefile has `GLPK_INC=$(GLPK_DIR)` but `glpk.h` is in `$(GLPK_DIR)/src`, hence the `GLPK_INC` override (Makefile left unchanged). (2) Makefiles run `git rev-parse HEAD` for the version string; copies outside git have none, so the hash is passed explicitly. (3) `obj/` must exist.

## Caveats (read before comparing numbers)
- **Not exactly reproducible bit-for-bit:** the MOEA is stochastic and parallel (48 MPI ranks, migration); a rerun gives a different but statistically equivalent Pareto set. Default `--seed=0` (actual seed = 0 + rank) was used since no run passed `--seed`; but the runs are time-limited (`--max_run_time=54000`) with asynchronous migration, so results are not deterministic.
- **`modcell` original binary** (built 2025-02-10) predates the committed edits (comments, `extern` globals fix, GLPK path in Makefile, `csv2pop -c`, `pop2csv keep='last'`); engine logic is unchanged but not binary-verified.
- **Deletion minimizer:** the May 2026 `modcell3` build is not recoverable. `may2026` (076fac3) is the closest commit; `main` is a later rewrite. Compare both against `Analysis/universal/results/a6_b2_delmin.csv`.
- **`del_min_uni.sh`** derives `--objective_type` from the filename prefix before the first `-`. Both modcell3 versions treat anything other than `sgcp` as wGCP.
- `del_min_uni.sh` processes every `*.pop` and every non-`_delmin` `*.csv` in `Analysis/universal/results/`; keep only the intended input there.
- `module_min_uni.sh` takes alpha/beta from the file name (`aA_bB.csv` or `*-A-B_*`) or `--alpha/--beta`; use absolute csv paths. Beta=0 skips module minimization.
- `reproduce.sh` has only been syntax-checked and has not been run end to end. Test `build` first in a scratch `BUILD_ROOT`.
- Downstream analysis (`Codes/*.ipynb`, `Codes/*.py`, `Codes/utils`) is not part of this package.
