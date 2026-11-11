#!/bin/bash
#SBATCH --job-name microGWAS
#SBATCH --output=/storage/homefs/jb25u082/logs/meningitis_all.out
#SBATCH --error=/storage/homefs/jb25u082/logs/meningitis_all.err
#SBATCH --nodes 1
#SBATCH --ntasks-per-node 1
#SBATCH --cpus-per-task 64
#SBATCH --mem-per-cpu=10G
#SBATCH --time=10-00:00:00
#SBATCH --qos=job_cpu_long
#SBATCH --account=paygo
#SBATCH --wckey=
#SBATCH --mail-type=end,fail
#SBATCH --mail-user=judit.burgayaventura@unibe.ch

echo "Launched at $(date)"
echo "Job ID: ${SLURM_JOBID}"
echo "Node list: ${SLURM_NODELIST}"
echo "Submit dir.: ${SLURM_SUBMIT_DIR}"
echo "Numb. of cores: ${SLURM_CPUS_PER_TASK}"

module load Anaconda3
eval "$(conda shell.bash hook)"

conda activate microGWAS

./snakemake.sh

conda deactivate
