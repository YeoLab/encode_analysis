conda activate snakemake
cd /tscc/nfs/home/hsher/projects/ENCODE/2_eCLIP_jaccard/
module load singularitypro
snakemake -s ~/projects/ENCODE/2_eCLIP_jaccard/jaccard.smk --profile /tscc/nfs/home/hsher/projects/ENCODE/2_eCLIP_jaccard/tscc2_single -n

# run downsample experiment to see how number of peaks affects the mean and std of a jaccard index
snakemake -s jaccard_downsample_experiment.smk --profile /tscc/nfs/home/hsher/projects/ENCODE/2_eCLIP_jaccard/tscc2_single -n