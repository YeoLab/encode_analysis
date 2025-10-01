#conda activate snakemake; 
module load singularitypro; cd ~/projects/skipper
export SINGULARITY_TMPDIR=/scratch/$USER/job_$SLURM_JOBID
export SINGULARITY_CACHEDIR=/scratch/$USER/job_$SLURM_JOBID
unset SLURM_JOB_ID
# 4 configs, 2 for ENCODE, 2 for ENCORE
CONFIGs=(/tscc/nfs/home/hsher/projects/ENCODE/configs/encode_pe_rules_config_HepG2_20230620.yaml \
/tscc/nfs/home/hsher/projects/ENCODE/configs/encode_pe_rules_config_K562_20230929.yaml \
/tscc/nfs/home/hsher/projects/ENCODE/configs/Skipper_config_HepG2_20230620.yaml \
/tscc/nfs/home/hsher/projects/ENCODE/configs/Skipper_config_K562_20230620.yaml \
)

# clean directory
rm ~/scratch/ENCO*/.snakemake -rf
rm ~/scratch/ENCO*/stdout -rf
rm ~/scratch/ENCO*/stderr -rf
rm ~/scratch/ENCO*/output/tmp -rf


for CONFIG in "${CONFIGs[@]}";
do
    echo $CONFIG
    # run it until ML benchmark is done
    snakemake -kps Skipper.py \
        --configfile $CONFIG \
        --profile profiles/tscc2_snakemake9 "ml_benchmark_done.txt"
    # run it until basic peak calling
    snakemake -kps Skipper.py \
        --configfile $CONFIG \
        --profile profiles/tscc2_snakemake9 "basic_done.txt" \
        --until finemap_windows
    # cleanup help
    # snakemake -kps Skipper.py \
    #     --configfile $CONFIG \
    #     --profile profiles/tscc2_snakemake9 --delete-temp-output 

    # snakemake -kps Skipper.py \
    #     --configfile $CONFIG \
    #     --profile profiles/tscc2_snakemake9 --list-untracked -n
done