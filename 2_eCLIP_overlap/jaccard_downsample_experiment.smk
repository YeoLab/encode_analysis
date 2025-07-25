from pathlib import Path
import itertools
"""
conda activate snakemake
cd /tscc/nfs/home/hsher/projects/ENCODE/2_eCLIP_jaccard/
module load singularitypro
snakemake -s jaccard_downsample_experiment.smk --profile /tscc/nfs/home/hsher/projects/ENCODE/2_eCLIP_jaccard/tscc2_single -n
"""
workdir: '/tscc/nfs/home/hsher/ps-yeolab5/encode_jaccard'

peaks = []
for cline in ['K562', 'HepG2']:
    indir = Path(f'/tscc/nfs/home/hsher/scratch/ENCODE3_{cline}/output')
    peaks += list(indir.glob('finemapping/mapped_sites/*finemapped_windows.bed.gz'))
    indir = Path(f'/tscc/nfs/home/hsher/scratch/ENCORE_{cline}/output')
    peaks += list(indir.glob('finemapping/mapped_sites/*finemapped_windows.bed.gz'))

exp2file = dict(zip([f.name.split('.')[0] for f in peaks],peaks))
print(exp2file)

rule all:
    input:
         expand("downsample/jaccard/{fraction}/{exp1}.{exp2}.{iteration}.jaccard.tsv", 
         exp1=['ZNF800_HepG2_ENCSR685AUR', 'SF3A3_HepG2_ENCSR331MIC', 'U2AF1_HepG2_ENCSR328LLU'], 
         exp2=['SF3B4_HepG2_ENCSR279UJF', 'U2AF2_HepG2_ENCSR202BFN'],
         fraction=[0.01, 0.05, 0.1, 0.2, 0.5, 0.75], iteration=list(range(30))),

rule downsample_bed:
    input:
        bed = lambda wildcards: exp2file[wildcards.exp],
    output:
        "downsample/beds/{fraction}/{exp}.{iteration}.downsampled.bed.gz"
    shell:
        """
        zcat {input.bed} | awk 'BEGIN{{srand()}} rand()<{wildcards.fraction}' | gzip > {output}
        """

# /tscc/nfs/home/hsher/scratch/ENCODE3_HepG2/output/finemapping/mapped_sites/ZNF800_HepG2_ENCSR685AUR.finemapped_windows.bed.gz
rule jaccard_from_downsample:
    input:
        b1 = "downsample/beds/{fraction}/{exp1}.{iteration}.downsampled.bed.gz",
        b2 = "downsample/beds/{fraction}/{exp2}.{iteration}.downsampled.bed.gz"
    output:
        "downsample/jaccard/{fraction}/{exp1}.{exp2}.{iteration}.jaccard.tsv"
    container:
        "docker://howardxu520/skipper:bigwig_1.0"
    shell:
        """
        bedtools jaccard -a {input.b1} -b {input.b2} -f 0.5 -F 0.5 -s > {output}
        """