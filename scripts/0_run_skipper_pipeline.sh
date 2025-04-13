conda activate snakemake738; module load singularitypro; cd ~/projects/skipper
#export TMPDIR=/scratch/$USER/job_$SLURM_JOBID
export SINGULARITY_TMPDIR=/scratch/$USER/job_$SLURM_JOBID
export SINGULARITY_CACHEDIR=/scratch/$USER/job_$SLURM_JOBID

# 4 configs, 2 for ENCODE, 2 for ENCORE
CONFIGs=(/tscc/nfs/home/hsher/projects/skipper/encore_configs/Skipper_config_K562_20230620.yaml,
/tscc/nfs/home/hsher/projects/skipper/encode_configs/encode_pe_rules_config_HepG2_20230620.yaml,
/tscc/nfs/home/hsher/projects/skipper/encode_configs/encode_pe_rules_config_K562_20230929.yaml,
/tscc/nfs/home/hsher/projects/skipper/encore_configs/Skipper_config_HepG2_20230620.yaml)

for CONFIG in CONFIGS:
do
    snakemake -kps Skipper.py \
        --configfile $CONFIG \
        --profile profiles/tscc2 --until rbpnet_prepare_data

    # Perform training, validation and seqlet finding using GPU
    snakemake -kps Skipper.py \
        --configfile $CONFIG \
        --profile profiles/tscc2_gpu --until rbpnet_seqlet

    # Finish the remaining using CPU
    snakemake -kps Skipper.py \
        --configfile $CONFIG \
        --profile profiles/tscc2
done