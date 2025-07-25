from pathlib import Path
import itertools
"""
snakemake -s jaccard.smk --profile ~/projects/skipper/profiles/tscc2_single -n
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
        lambda wildcards: [f"{exp1}.{exp2}.jaccard.tsv" for exp1, exp2 in itertools.combinations(exp2file.keys(), 2)]
    output:
        "jaccard.tsv"
    run:
        import pandas as pd
        dfs = []
        for f in input:
            df = pd.read_csv(f, sep = '\t')
            df['RBP1'] = f.split('.')[0]
            df['RBP2'] = f.split('.')[1]
        dfs = pd.concat(dfs, axis = 0)
        dfs.to_csv(output[0], sep = '\t')

rule jaccard:
    input:
        b1 = lambda wildcards: exp2file[wildcards.exp1],
        b2 = lambda wildcards: exp2file[wildcards.exp2]
    output:
        "{exp1}.{exp2}.jaccard.tsv"
    container:
        "docker://howardxu520/skipper:bigwig_1.0"
    shell:
        """
        bedtools jaccard -a {input.b1} -b {input.b2} -f 0.5 -F 0.5 -s > {output}
        """