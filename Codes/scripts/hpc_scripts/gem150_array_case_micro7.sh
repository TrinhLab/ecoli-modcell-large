#!/bin/bash
#This file is a submission script to request the ISAAC resources from Slurm 
#SBATCH -J modcell150_micro			       #The name of the job
#SBATCH --account ISAAC-UTK0336              # The project account to be charged
#SBATCH --array=36-40
#SBATCH --ntasks=48          # cpus per node
#SBATCH --cpus-per-task=1           # Number of cpus per task
#SBATCH --partition=campus-gpu,campus-gpu-large,campus-gpu-bigmem            # If not specified then default is "campus"
#SBATCH --time=16:00:00             # Wall time (days-hh:mm:ss)
#SBATCH --error=job_%A_%a.e   # FIXED: Use %A_%a for array jobs
#SBATCH --output=job_%A_%a.o  # FIXED: Use %A_%a for array jobs
#SBATCH --qos=campus-gpu
#SBATCH --gpus=0

# Now list your executable command/commands.
# Example for code compiled with a software module:
module load openmpi

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK}

# Submit from the repository root, or export CASE_ROOT before sbatch
CASE_ROOT="${CASE_ROOT:-$SLURM_SUBMIT_DIR}"
[ -d "$CASE_ROOT/Codes/scripts" ] || { echo "ERROR: CASE_ROOT=$CASE_ROOT is not the repository root" >&2; exit 1; }
export CASE_ROOT
# export SLURM_ACCOUNT="ISAAC-UTK0336"

# Construct CSV filename using task ID
CSV_FILE="$CASE_ROOT/Codes/scripts/run_files_micro_glc/run_file_${SLURM_ARRAY_TASK_ID}.csv"

# Construct log filename using task ID
LOG_FILE="$CASE_ROOT/work/time_logs/modcell148_micro_glc/run_file_${SLURM_ARRAY_TASK_ID}.log"

hostname
sleep 5
work_dir="$CASE_ROOT/work/${SLURM_JOB_ID:-$$}_${SLURM_ARRAY_TASK_ID:-0}"
mkdir -p "$work_dir"
cd "$work_dir" || exit 1
bash "$CASE_ROOT/Codes/scripts/ecoli_gem_pipeline_gem150.sh" "$CSV_FILE" "$LOG_FILE"
