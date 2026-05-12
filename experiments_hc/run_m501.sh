#!/bin/bash
# #SBATCH --time=36:00:00
# #SBATCH --mem=8G
# #SBATCH --account=<HIDDEN>
# #SBATCH --job-name=yeast
# #SBATCH --array=1-10
# #SBATCH --output=/<HIDDEN>/CEDAR/experiments_hc/log/yeast/yeast_%a.out
# #SBATCH --error=/<HIDDEN>/CEDAR/experiments_hc/log/yeast/yeast_%a.err

# module load StdEnv/2023  gcc/12.3  openmpi/4.1.5 raxml-ng/1.2.0 python/3.11.5

source  ~/miniforge3/etc/profile.d/conda.sh
conda activate oldHOP

# CEDAR_DIR=/<HIDDEN>/CEDAR
# EXP_DIR=${CEDAR_DIR}/experiments_hc

for i in {1..10}; do
       export SLURM_ARRAY_TASK_ID=$i

       RES_OUT=results/m501/m501_${SLURM_ARRAY_TASK_ID}.tsv
       TREE_DIR=tree_folder/m501/run_${SLURM_ARRAY_TASK_ID}

       rm -rf  ${RES_OUT} ${TREE_DIR}
       mkdir -p ${TREE_DIR}

       python ../src/CEDAR.py HOP_hc \
              --fasta_path data/m501.fasta \
              --DNA_model "GTR" \
              --tree_folder_path ${TREE_DIR} \
              --out_file_path ${RES_OUT} \
              --seed ${SLURM_ARRAY_TASK_ID}
done