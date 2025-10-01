#conda activate snakemake; 
module load singularitypro; cd ~/projects/skipper
export SINGULARITY_TMPDIR=/scratch/$USER/job_$SLURM_JOBID
export SINGULARITY_CACHEDIR=/scratch/$USER/job_$SLURM_JOBID
unset SLURM_JOB_ID
# 4 configs, 2 for ENCODE, 2 for ENCORE
CONFIGs=(/tscc/nfs/home/hsher/projects/ENCODE/configs/Skipper_config_ENCODE3_HepG2_failed.yaml \
/tscc/nfs/home/hsher/projects/ENCODE/configs/Skipper_config_ENCODE3_K562_failed.yaml \
/tscc/nfs/home/hsher/projects/ENCODE/configs/Skipper_config_ENCORE_HepG2_failed.yaml \
/tscc/nfs/home/hsher/projects/ENCODE/configs/Skipper_config_ENCORE_K562_failed.yaml
)



for CONFIG in "${CONFIGs[@]}";
do
    echo $CONFIG
    snakemake -kps Skipper.py \
        --configfile $CONFIG \
        --until rbpnet_seqlet \
        --profile profiles/tscc2_snakemake9 "basic_done.txt" 
    # snakemake -kps Skipper.py \
    #     --configfile $CONFIG \
    #     --profile profiles/tscc2_snakemake9 --delete-temp-output 

    # snakemake -kps Skipper.py \
    #     --configfile $CONFIG \
    #     --profile profiles/tscc2_snakemake9 --list-untracked -n

    # --show-failed-logs
done