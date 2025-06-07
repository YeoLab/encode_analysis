#conda activate snakemake; 
module load singularitypro; cd ~/projects/skipper
export SINGULARITY_TMPDIR=/scratch/$USER/job_$SLURM_JOBID
export SINGULARITY_CACHEDIR=/scratch/$USER/job_$SLURM_JOBID
unset SLURM_JOB_ID
# 4 configs, 2 for ENCODE, 2 for ENCORE
CONFIGs=(/tscc/nfs/home/hsher/projects/skipper/encore_configs/Skipper_config_K562_20230620.yaml \
/tscc/nfs/home/hsher/projects/skipper/encode_configs/encode_pe_rules_config_HepG2_20230620.yaml \
/tscc/nfs/home/hsher/projects/skipper/encode_configs/encode_pe_rules_config_K562_20230929.yaml \
/tscc/nfs/home/hsher/projects/skipper/encore_configs/Skipper_config_HepG2_20230620.yaml \
# /tscc/nfs/home/hsher/projects/skipper/encode_configs/Skipper_config_HepG2_failed_20230620.yaml \
# /tscc/nfs/home/hsher/projects/skipper/encode_configs/Skipper_config_K562_failed_20230620.yaml
)


for CONFIG in "${CONFIGs[@]}";
do
    echo $CONFIG
    snakemake -kps Skipper.py \
        --configfile $CONFIG \
        --profile profiles/tscc2_snakemake9 "ml_benchmark_done.txt"
    # snakemake -kps Skipper.py \
    #     --configfile $CONFIG \
    #     --profile profiles/tscc2_snakemake9 --delete-temp-output 

    # --show-failed-logs
done