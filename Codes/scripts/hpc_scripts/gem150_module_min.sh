#!/bin/bash
#This file is a submission script to request the ISAAC resources from Slurm 
#SBATCH -J modcell150_min			       #The name of the job
#SBATCH --account ISAAC-UTK0336              # The project account to be charged
#SBATCH --ntasks=1        # cpus per node
#SBATCH --cpus-per-task=32           # Number of cpus per task
#SBATCH --partition=campus            # If not specified then default is "campus"
#SBATCH --time=10:00:00             # Wall time (days-hh:mm:ss)
#SBATCH --error=/lustre/isaac24/scratch/gkhan2/modcell_temp/job_%A.e   # FIXED: Use %A_%a for array jobs
#SBATCH --output=/lustre/isaac24/scratch/gkhan2/modcell_temp/job_%A.o  # FIXED: Use %A_%a for array jobs
#SBATCH --qos=campus
#SBATCH --gpus=0

# Now list your executable command/commands.
# Example for code compiled with a software module:
module load openmpi

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK}
# export SLURM_ACCOUNT="ISAAC-UTK0336"

hostname

bash /lustre/isaac24/proj/UTK0336/Modcell/Modcell_study_new/Cases/ecoli_gem_148/process_parallel /lustre/isaac24/proj/UTK0336/Modcell/Modcell_study_new/Cases/ecoli_gem_148