# Universal Modular Cell Design in *E. coli* (ecoli_gem_148)

This repository holds the models, ModCell optimization runs and analyses for 148 production networks in *E. coli* iML1515. Repository: `https://github.com/TrinhLab/ecoli-modcell-large.git`.

All paths below are relative to the folder containing this file. Commands assume that folder is the working directory (`CASE_ROOT`) unless they first `cd` somewhere else.

> **Before running anything:** the pipeline steps overwrite the published results stored in this repository. Run reproductions in a separate clone or copy. Remaining limitations are listed in section 8.

## 1. Workflow overview

```
parent-model-generation/  + input/
  -> create_prodnets.m                      -> prodnet-known-l-micro-glc.mat
  -> prodnet2problem_conv_micro_glc.m       -> Problems/micro-glc/
  -> ecoli_gem_pipeline_gem150.sh (MOEA)    -> Results/micro-glc/modcell_148/wGCP-<a>-<b>_200_100000000.pop
  -> process_parallel (module min)          -> Analysis/micro-glc/results/a<a>_b<b>.csv
  -> mc_setcover.py / min_cover/            -> min_cover/setcover_results_formatted_a6_b2.csv
  -> Codes/universal_designer               -> Analysis/universal/a6_b2.csv
  -> module_min_uni.sh                      -> Analysis/universal/results/a6_b2.csv
  -> del_min_uni.sh                         -> Analysis/universal/results/a6_b2_delmin.csv
  -> downstream analyses (Codes/, resource_allocation/, Mapping/, ...)
```

`<a>` (alpha) is the maximum number of deletions and `<b>` (beta) the maximum number of module reactions per product. The universal design is built from `a6_b2`.

| Folder | Contents |
|---|---|
| `input/` | Model input tables, `parameters.csv`, target parsing, heterologous modules, SBML production models |
| `parent-model-generation/` | iML1515 and the configured parent models |
| `Problems/` | MPS optimization problems (`micro-glc`, `micro-glc-ext`) |
| `Results/` | Raw ModCell output (`.pop`, `-nd.csv`) |
| `Analysis/` | Processed designs, figures and metrics |
| `min_cover/` | Minimal set cover of designs |
| `Codes/` | Analysis notebooks/scripts, pipeline scripts in `Codes/scripts/` |
| `ModCell_tool/` | Frozen ModCell source code and build instructions |
| `partitions/`, `partition_problems/` | Product-partition study |
| `resource_allocation/`, `protein_and_kcat/` | Enzyme-constrained analysis and protein/kcat data |
| `Mapping/` | Escher metabolic maps |
| `Lit_val/` | Literature validation data from ELISER |

## 2. Get the repository

Large data files are stored with Git LFS.

```bash
git lfs install
git clone https://github.com/TrinhLab/ecoli-modcell-large.git
cd ecoli-modcell-large
git lfs pull
export CASE_ROOT="$PWD"
```

## 3. Environment

### System software

- Linux, GCC (13.4.0 used), OpenMPI (4.1.8 used), `make`
- Slurm for the HPC runs
- GLPK 4.65 built from source, so that `src/glpk.h` and `src/.libs/libglpk.a` exist
- Gurobi with a valid license (set `GRB_LICENSE_FILE`) for set cover and the analysis notebooks
- MATLAB R2023a, COBRA Toolbox and [ModCell2](https://github.com/TrinhLab/ModCell2) for model construction only. Check out ModCell2 commit `f583ea3` and apply the local change to its network builder:
  `git -C /path/to/ModCell2 apply "$CASE_ROOT/ModCell_tool/modcell2_create_production_networks.patch"`

### Python

`environment.yml` pins the packages used (converted from the recorded `pyenv_requirements.txt`): Python 3.12.9, numpy 2.3.3, pandas 2.3.2, scipy 1.16.1, cobra 0.29.1, gurobipy 12.0.3, pyomo 6.9.5, matplotlib 3.10.6, seaborn 0.13.2, plotly 6.6.0, networkx 3.5, jupytext 1.19.3.

```bash
conda env create -f environment.yml
conda activate ecoli_gem_148
```

Activate this environment before running any script or submitting a Slurm job. On the ISAAC cluster the original environment is `conda activate /lustre/isaac24/proj/UTK0336/Modcell/virtual_env_modcell/gpy`.

### Build ModCell

Build outside `ModCell_tool/` so the source folder stays free of binaries:

```bash
module load openmpi                      # or provide mpicc / mpic++
export GLPK_DIR=/path/to/glpk-4.65
export BUILD_ROOT="$CASE_ROOT/../ecoli_gem_148_build"
bash ModCell_tool/reproduce.sh build     # HPC3_VARIANT=may2026 (default) or main

export MODCELLHPC_PATH="$BUILD_ROOT/modcell-hpc"
```

The pipeline scripts add `$MODCELLHPC_PATH/io/libdom` to `PYTHONPATH` themselves.

`BUILD_ROOT` must be outside the repository. Use an absolute path so that `MODCELLHPC_PATH` is absolute too. Details are in `ModCell_tool/README.md` and `ModCell_tool/PROVENANCE.md`.

For the commercial solvers of `modcell3`, export their installation folders before building (`GUROBI_DIR`, `CPLEX_DIR`, `HIGHS_DIR`, `MOSEK_DIR`, `CLP_DIR`, `SCIP_DIR`). The main pipeline uses GLPK. Do not source `ModCell_tool/modcell-hpc/paths`; it points back to the original location.

## 4. Model and problem construction (MATLAB)

Skip this section to reuse the supplied problems in `Problems/micro-glc/`.

Start MATLAB in `CASE_ROOT` with COBRA and ModCell2 initialized (`initModCell2`). The stored production networks record GLPK as their ModCell2 LP solver.

1. **Parent model.** From `parent-model-generation/`:
   ```matlab
   cd parent-model-generation
   create_iML1515_parent('known', 'l')   % writes parent-known-l-micro-glc.mat
   cd ..
   ```

   Settings: lower bounds `EX_o2_e = -2.25` and `EX_glc__D_e = -15` mmol/gDW/h, minimal medium, secretion limited to acetate, CO2, ethanol, formate, H2O, H+, D-lactate, methanol and succinate.
2. **Production networks.** `create_prodnets.m` reads `input/` (`parameters.csv`, `pathway_table.csv`, `reaction_table.csv`, `metabolite_table.csv`, `secrection_constraints.csv`). It loads `parent-model-generation/parent-known-l-micro-glc.mat` and writes `prodnet-known-l-micro-glc.mat`. If that file already exists, ModCell2 saves a numbered copy.
3. **Problem files.** `prodnet2problem_conv_micro_glc.m` writes `Problems/micro-glc/` with the converter in `ModCell_tool/modcell-hpc/io/create_input/`. This gives one `.mps`, `.ncand` and `.param` file per model, plus `cand`, `modelidmap.csv` and `rxnidmap.csv`. `prodnet2problem_conv.m` writes `Problems/micro-glc-ext/` with the converter in `ModCell_tool/modcell-hpc3_076fac3_may2026/io/create_input/` (see `ModCell_tool/README.md`). Each script adds its converter to the MATLAB path.
   The converters leave MATLAB in their output folder, so return to `CASE_ROOT` before calling the next script.
4. **SBML export (optional).** `run('Codes/prodnet2sbml.m')` exports `prodnet-known-l-micro-glc.mat` to `input/prod_models/`.

## 5. Main ModCell pipeline

### 5.1 Evolution

`Codes/scripts/run_files_micro_glc/run_file_{1..40}.csv` define 40 (alpha, beta) pairs. Each run uses population 200 per MPI rank, 1e8 generations and is capped by `--max_run_time=54000` s on 48 ranks. MOEA settings: crossover 0.8, mutation 0.05, migration fraction 0.3, migration interval 25, topology 0, policy 0, seed 0 plus rank.

Folders in the run files are relative to `CASE_ROOT`. With the Python environment active and `MODCELLHPC_PATH` exported as in section 3, submit from `CASE_ROOT`. The seven batches are:

```bash
sbatch Codes/scripts/hpc_scripts/gem150_array_case_micro.sh
for i in 2 3 4 5 6 7; do
  sbatch "Codes/scripts/hpc_scripts/gem150_array_case_micro$i.sh"
done
```

`gem150_array_case_micro8.sh` to `gem150_array_case_micro12.sh` rerun selected files. Each task works in its own `work/<job id>_<task id>/` folder and logs its runtime in `work/time_logs/`. To run one file inside an allocation with 48 MPI tasks (one node, 16 h):

```bash
mkdir -p "$CASE_ROOT/work" && cd "$CASE_ROOT/work"    # popmerge.sh writes a temporary file here
NTASKS=48 bash "$CASE_ROOT/Codes/scripts/ecoli_gem_pipeline_gem150.sh" \
  "$CASE_ROOT/Codes/scripts/run_files_micro_glc/run_file_1.csv" "$CASE_ROOT/work/run_file_1.log"
```

Output per pair: `Results/micro-glc/modcell_148/wGCP-<a>-<b>_200_100000000.pop` and the filtered `-nd.csv`.

### 5.2 Module minimization

Use one node with 32 cores (10 h in the original) and an empty `Analysis/micro-glc/results/`, because existing `a<a>_b<b>.csv` files are skipped:

```bash
cd "$CASE_ROOT" && sbatch Codes/scripts/hpc_scripts/gem150_module_min.sh
# or inside an allocation:
mkdir -p "$CASE_ROOT/work" && cd "$CASE_ROOT/work" && bash "$CASE_ROOT/process_parallel" "$CASE_ROOT"
```

Steps per population: drop duplicates and dominated designs, run `modcell --minimize_modules`, filter again, coalesce modules and shift the solution index.

### 5.3 Minimal set cover

```bash
cd "$CASE_ROOT/min_cover"
python ../ModCell_tool/modcell-hpc/tools/mc_setcover.py ../Analysis/micro-glc/results/a6_b2.csv \
  -t=0.5 --max_sol=100 --tol=1e-6 --solver=gurobi > mc_setcover_run_a6_b2.log
python format_setcover.py a6_b2
```

`format_setcover.py` parses the log into `setcover_results_formatted_a6_b2.csv`. `min_cover_summary_micro_glc.csv` comes from the batch cell near the end of `min_cover/min_cover.py` (`max_sol=1`, `tol=1e-8`) through `Codes/helper/calc_min_cover.py`.

### 5.4 Universal designs

Run `Codes/universal_designer.ipynb` (or the paired `.py`) from `Codes/` up to the `all_setcovers_to_microglc` call. Each cover is merged into one design at compatibility threshold 0.5, as described in `Codes/universal_design_set_merge_pseudocode.md`. Output: `Analysis/universal/a6_b2.csv`. The cells after that call need the output of 5.6.

### 5.5 Module minimization of universal designs

```bash
mkdir -p "$CASE_ROOT/work" && cd "$CASE_ROOT/work"
bash "$CASE_ROOT/ModCell_tool/scripts/module_min_uni.sh" "$CASE_ROOT" "$CASE_ROOT/Analysis/universal/a6_b2.csv"
```

Writes `Analysis/universal/results/a6_b2.csv`. **Note:** the published results have 6 designs, one for each of the 6 unique deletion sets among the 24 designs in `Analysis/universal/a6_b2.csv`. The 6 inputs used for them are kept in `Analysis/universal/a6_b2_published_input.csv`. Their modules are smaller (about 4.6 reactions per product versus 10.5) and their objective values differ, so they are not a direct subset of the 24 and likely came from an earlier processing pass that was not saved. To rerun from those 6 inputs:

```bash
bash "$CASE_ROOT/ModCell_tool/scripts/module_min_uni.sh" "$CASE_ROOT" --alpha 6 --beta 2 \
  "$CASE_ROOT/Analysis/universal/a6_b2_published_input.csv"
```

### 5.6 Deletion minimization

```bash
RESULTS_DIR="$CASE_ROOT/Analysis/universal/results/" \
PROBLEM_DIR="$CASE_ROOT/Problems/micro-glc/" \
MODCELL_BIN="$BUILD_ROOT/modcell-hpc3/src/modcell3" \
bash "$CASE_ROOT/ModCell_tool/scripts/del_min_uni.sh"
```

This processes every `.pop` and non-`_delmin` `.csv` in `RESULTS_DIR` and writes `a6_b2_delmin.csv`. The script passes `--alpha=20 --beta=10 --population_size=6`, which matches the 6 published designs. With more designs, raise `--population_size` in the script. It leaves `a6_b2_interm.pop` and `a6_b2_delmin.pop` in `RESULTS_DIR`, so remove them before rerunning it there.

## 6. Downstream analyses

Run each notebook or paired `.py` file from its own folder, because their relative paths such as `../Analysis` assume that.

| Location | Analysis |
|---|---|
| `Codes/result_analysis_148` | Design results and compatibility |
| `Codes/analysis_gem148.ipynb` | Module usage and clustering |
| `Codes/deletion_module_analysis.ipynb`, `Codes/deletions and insertions analysis` | Deletion and insertion frequencies |
| `Codes/interface_analysis.ipynb` | Resource-allocation exploration with an ecGEM |
| `Codes/production_pathway_analysis.ipynb` | Pathway comparison (creates `Analysis/Network/`) |
| `Codes/pfba_gem148.ipynb`, `Codes/mps_lp_eval.py` | Flux evaluation of designs (`Analysis/pfba/`, `Analysis/mps_eval/`) |
| `Codes/universal_designer` (later cells) | Universal design metrics and figures (`Analysis/universal/`) |
| `Codes/helper/`, `Codes/utils/` | Shared helper modules |
| `min_cover/` | Cover statistics, heatmaps, Sankey plots |
| `Mapping/map_maker.ipynb` | Escher maps |
| `input/parse-targets/parse_targets` | Literature cMCS targets |
| `input/heterologous_production_modules/` | Lumped and screened heterologous pathways |
| `exploratory_analysis_modules` | Exploration of the pathway and reaction tables |

For paired files, edit the `.py` or `.ipynb` consistently; `jupytext --sync file.py` updates both.

### Literature validation

`Lit_val/ELISER-StrainDesignDB/` holds one data file from the external ELISER database. Its source and citation are in `Lit_val/README.md`. `Codes/universal_designer` reads this file to compute literature hit counts.

### Protein and kcat data

See `protein_and_kcat/METHODS.md`. Order: `run_protein_pipeline.py` (needs internet; set `NCBI_EMAIL`), `postfilter_huge_reaction_proteins.py` (needs `names.dmp` and `nodes.dmp` from the [NCBI taxdump](https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz) in `protein_and_kcat/output/ncbi_taxdump/`), `run_catpred.py`, `build_reaction_table_kcat.py`.

```bash
cd "$CASE_ROOT"
export NCBI_EMAIL=you@example.org
bash protein_and_kcat/run_protein_pipeline.sh

mkdir -p protein_and_kcat/output/ncbi_taxdump
# extract names.dmp and nodes.dmp from taxdump.tar.gz into protein_and_kcat/output/ncbi_taxdump/
python protein_and_kcat/postfilter_huge_reaction_proteins.py

# CatPred: install github.com/maranasgroup/CatPred at commit fbb5ef0, then patch it
git -C /path/to/CatPred apply "$CASE_ROOT/protein_and_kcat/catpred_args.patch"
export CATPRED_DIR=/path/to/CatPred
export CATPRED_PYTHON=/path/to/catpred-env/bin/python
export CATPRED_CHECKPOINT_DIR=/path/to/data/pretrained/production/kcat
export CATPRED_MODEL_CACHE=/path/to/scratch/model_cache
export CATPRED_ESM_CACHE=/path/to/scratch/esm_cache
python protein_and_kcat/run_catpred.py
python protein_and_kcat/build_reaction_table_kcat.py
```

`CATPRED_CHECKPOINT_DIR` is part of the CatPred data capsule described in the CatPred README.

### Resource allocation

Run from `resource_allocation/code/`. Data and models are in `resource_allocation/data/` and `resource_allocation/models/`. `build_prod_networks_gem148.ipynb` builds production networks in Python, `ec_model_calibration` and `proteome_prediction_benchmark` calibrate and test the enzyme-constrained model, `resource_allocation_gem148` runs the allocation and `resource_analysis_gem148` analyzes it. The sweep is submitted with `sbatch run_sweep.slurm` from `resource_allocation/code/`. `sanity_check_unconstrained.py` compares against `Analysis/mps_eval/sol_rxn_universal.h5`.

## 7. Partition study

1. `partition_manager.ipynb` (from `CASE_ROOT`) prepares the partition inputs and run files.
2. `create_prodnets_partition.m` builds `partitions/micro-glc/<partition>/prodnet-known-l.mat` from the micro-glc parent model. The script was reconstructed from the stored files. Partition inputs have no `secrection_constraints.csv`.
3. `prodnet2problem_conv_partition.m` converts them to `partition_problems/micro-glc/<partition>/` with `prodnet2txt.m`.
4. Evolution uses `Codes/scripts/ecoli_gem_pipeline_gem_partition.sh` with `Codes/scripts/run_files_partition/run_file_{1..6}.csv` (32 ranks, `--max_run_time=36000`, 1e7 generations). Jobs, submitted from `CASE_ROOT`: `Codes/scripts/hpc_scripts/gem150_part_array_case{1..4}.sh`, each submitted with its own `sbatch`.
5. Processing: `sbatch Codes/scripts/hpc_scripts/gem150_module_min_part.sh`, or `bash "$CASE_ROOT/process_partitions_parallel" "$CASE_ROOT"` from inside `work/`, writes `Analysis/partitions/micro-glc/<partition>/results/`.
6. `Analysis/partitions/compute_unknown.m` (run with `Analysis/partitions/` as the MATLAB working folder) and `compute_unknown_obj.ipynb` evaluate each design on unseen products; `Analysis/partitions/analysis` makes the figures.

## 8. Configuration and known gaps

In Slurm headers, set the `ISAAC-UTK0336` account, partition and QoS to your cluster's values, and replace `module load openmpi` if your cluster provides MPI differently. `Codes/helper/calc_min_cover.py` defaults to the bundled `ModCell_tool/modcell-hpc/tools/mc_setcover.py`. The frozen Makefiles and `paths` file in `ModCell_tool/` keep their original paths for provenance; `reproduce.sh` overrides what it needs.

| File | Known gap |
|---|---|
| `input/heterologous_production_modules/single_product_screening/` | Exploratory screening notebooks that read and write other studies, and run files that do not match the stored `Results_raw/`. Not runnable as is. |
| `Analysis/partitions/compute_unknown.m` | Loads `prodnet-known-l.mat`, which lacks the -2.25 oxygen bound of the micro-glc partitions. |
| `Codes/analysis_gem148.ipynb` | One cell reads `Analysis/ecoli_gem_148/results` (38 earlier result files), which is not present. The published `Analysis/max_compatibility_summary.csv` is produced by `Codes/result_analysis_148`. |
| `Codes/interface_analysis.ipynb`, `resource_allocation/code/sequence_blast.ipynb` | Refer to data that is not included. |
| `process`, `process_micro`, `process_partitions`, `Codes/scripts/hpc_scripts/gem150_module_min_micro.sh` | Legacy scripts for folders that are not in this repository. |

## 9. Reproducibility notes

- The evolution runs stop on wall-clock time and use MPI migration, so reruns will not reproduce the same designs exactly.
- Plots with random jitter do not set a seed.
- `ModCell_tool/reproduce.sh` reruns single steps in a new folder. Its `modmin` step only applies module minimization to the file you give it; follow section 5 for the full chain.
