#!/bin/bash
# Submission script: resource-allocation parameter sweep as a SLURM array.
# 11 p_total (incl. unconstrained p=1000) x 3 kcat_scale = 33 combos.
# GROUPED by kcat scale: each array task runs ALL 11 p_total combos for ONE
# kcat label, so 3 tasks (array 0-2) cover everything. This fits the 'short'
# partition's limit of <=18 concurrent array tasks.
#   array 0 -> kcat k1   x 11 p_total
#   array 1 -> kcat k10  x 11 p_total
#   array 2 -> kcat k0.1 x 11 p_total
# Each task imports the pipeline ONCE (shared preprocessing) then loops its 11
# combos; each combo writes its own per-combo outputs. Tasks are independent.
#SBATCH -J ra_sweep                          # job name
#SBATCH --account ISAAC-UTK0336              # project account to charge
#SBATCH --array=0-2                          # 3 groups (one kcat scale each)
#SBATCH --ntasks=1                           # one task per array element
#SBATCH --cpus-per-task=20                   # cores per task; drives worker count
#SBATCH --nodes=1                            # task stays on a single node
#SBATCH --partition=short
#SBATCH --qos=short
#SBATCH --time=3:00:00                       # wall time hh:mm:ss (11 combos/task)
#SBATCH --error=/lustre/isaac24/proj/UTK0336/Modcell/Modcell_study_new/Cases/ecoli_gem_148/resource_allocation/logs/ra_sweep_%A_%a.e
#SBATCH --output=/lustre/isaac24/proj/UTK0336/Modcell/Modcell_study_new/Cases/ecoli_gem_148/resource_allocation/logs/ra_sweep_%A_%a.o

# Submit from the code directory:
#   sbatch run_sweep.slurm
# Run a single combo interactively instead:
#   python run_sweep_combo.py --p-total 0.15 --kcat-label k10

set -euo pipefail

CODE_DIR="/lustre/isaac24/proj/UTK0336/Modcell/Modcell_study_new/Cases/ecoli_gem_148/resource_allocation/code"
PYENV="/lustre/isaac24/proj/UTK0336/Modcell/virtual_env_modcell/gpy"

cd "$CODE_DIR"

# Gurobi license: use the global token-server license (floating, served by
# LICMGR1.UTK). Set GRB_LICENSE_FILE explicitly so the batch job does not rely
# on SLURM inheriting the submitting shell's environment. The file lives on NFS
# and the token server is reachable from compute nodes, so this works on any
# node. Override by exporting GRB_LICENSE_FILE before sbatch if needed.
export GRB_LICENSE_FILE="${GRB_LICENSE_FILE:-/nfs/home/gkhan2/gurobi.lic}"

# One Gurobi thread per solve. THIS IS THE KEY FIX: by default Gurobi uses many
# threads per solve, so N parallel pfba workers x ~8 solver threads each
# oversubscribes the node and every solve crawls (workers were seen at ~787%
# CPU). GRB_THREADS=1 is honored by Gurobi directly, independent of the optlang
# wrapper. With this set, each of the N workers runs a single-threaded ~0.35s
# solve and the node is not oversubscribed.
export GRB_THREADS=1

# BLAS/OMP single-threaded so the Python multiprocessing workers (which the
# script sizes to SLURM_CPUS_PER_TASK) get the allocated cores without
# oversubscription.
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

hostname
echo "Array group ${SLURM_ARRAY_TASK_ID}: ${SLURM_CPUS_PER_TASK} CPUs, start $(date)"
"$PYENV/bin/python" -u run_sweep_combo.py --group "${SLURM_ARRAY_TASK_ID}"
echo "Array group ${SLURM_ARRAY_TASK_ID} done $(date)"
