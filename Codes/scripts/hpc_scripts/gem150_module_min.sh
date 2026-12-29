#!/bin/bash
#This file is a submission script to request the ISAAC resources from Slurm 
#SBATCH -J modcell150_min			       #The name of the job
#SBATCH --account ISAAC-UTK0336              # The project account to be charged
#SBATCH --ntasks=1        # cpus per node
#SBATCH --cpus-per-task=32           # Number of cpus per task
#SBATCH --partition=campus            # If not specified then default is "campus"
#SBATCH --time=10:00:00             # Wall time (days-hh:mm:ss)
#SBATCH --error=job_%A.e   # FIXED: Use %A_%a for array jobs
#SBATCH --output=job_%A.o  # FIXED: Use %A_%a for array jobs
#SBATCH --qos=campus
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

hostname

work_dir="$CASE_ROOT/work/${SLURM_JOB_ID:-$$}"
mkdir -p "$work_dir"
cd "$work_dir" || exit 1
bash "$CASE_ROOT/process_parallel" "$CASE_ROOT"
