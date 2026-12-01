#!/bin/bash
#SBATCH --job-name=glia_crossval_nb
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=00:30:00
#SBATCH --output=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/st_exploration/PD_striatal_xenium/notebooks/6_reviewer_response_figures/_scratch/execute_nb_slurm_out.txt
#SBATCH --error=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/st_exploration/PD_striatal_xenium/notebooks/6_reviewer_response_figures/_scratch/execute_nb_slurm_err.txt
#SBATCH --partition=cpu_p
#SBATCH --qos=cpu_normal
#SBATCH --nice=10000

export PYTHONNOUSERSITE=1
/home/icb/sergio.salas/miniconda3/envs/troutpy2/bin/python \
  /ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/st_exploration/PD_striatal_xenium/notebooks/6_reviewer_response_figures/_scratch/minimal_nb_executor.py \
  /ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/st_exploration/PD_striatal_xenium/notebooks/6_reviewer_response_figures/6_1_glia_subtype_crossvalidation_sc_vs_xenium.ipynb
