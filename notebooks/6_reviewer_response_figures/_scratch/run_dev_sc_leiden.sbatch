#!/bin/bash
#SBATCH --job-name=sc_leiden_dev
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=00:30:00
#SBATCH --output=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/st_exploration/PD_striatal_xenium/notebooks/6_reviewer_response_figures/_scratch/dev_sc_leiden_out.txt
#SBATCH --error=/ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/st_exploration/PD_striatal_xenium/notebooks/6_reviewer_response_figures/_scratch/dev_sc_leiden_err.txt
#SBATCH --partition=cpu_p
#SBATCH --qos=cpu_normal
#SBATCH --nice=10000

export PYTHONNOUSERSITE=1
/home/icb/sergio.salas/miniconda3/envs/troutpy2/bin/python \
  /ictstr01/home/icb/sergio.salas/notebooks/pd_striatum/st_exploration/PD_striatal_xenium/notebooks/6_reviewer_response_figures/_scratch/dev_sc_leiden_region.py
