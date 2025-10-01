conda activate snakemake; 
module load singularitypro; 
export SINGULARITY_TMPDIR=/scratch/$USER/job_$SLURM_JOBID
export SINGULARITY_CACHEDIR=/scratch/$USER/job_$SLURM_JOBID
unset SLURM_JOB_ID
cd /tscc/nfs/home/hsher/projects/ENCODE/2_RBP_mutation/RBP_variants
snakemake -s variants.smk \
    --profile profiles/tscc2_single \
    --configfile config/config.yaml \
    -n