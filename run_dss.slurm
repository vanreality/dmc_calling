#!/usr/bin/bash
#SBATCH -J dss
#SBATCH --partition=cn-long
#SBATCH -o dss.log
#SBATCH -e dss.log
#SBATCH --cpus-per-task=32

singularity exec -B /lustre1,/lustre2,/appsnew /lustre1/cqyi/syfan/images/dss_2.50.1.sif \
Rscript dss.R --in_dir="bam_rmdup" --out_dmc="DMC_filtered_results.tsv" --p_thresh="1e-3"