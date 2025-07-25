
from pathlib import Path
import pandas as pd
from collections import defaultdict

import numpy as np


"""
unset SLURM_JOB_ID
cd /tscc/nfs/home/hsher/projects/ENCODE/2_eCLIP_jaccard/
snakemake -s enrichment_test.smk --profile ~/projects/skipper/profiles/tscc2_snakemake9 -n -j 100
"""
workdir: '/tscc/nfs/home/hsher/ps-yeolab5/encode_overlap_pvalue'
SCRIPT_PATH = '/tscc/nfs/home/hsher/projects/ENCODE/2_eCLIP_jaccard/scripts'
rule all:
    input:
        expand( 'output/final_result/{name}.tsv.gz', name = ['K562', 'HepG2']),


rule concat_reproducible_and_make_chunk:
    output:
        expand('output/{name}/reproducible_enriched_windows.tsv.gz', name = ['K562', 'HepG2']),
        expand('output/{name}/chunk/{i}.csv', name= ['K562', 'HepG2'], i = range(1000)),
    resources:
        mem_mb = 320000,
        time = '30m',
    shell:
        """
        python {SCRIPT_PATH}/split_chunk.py 
        """
        
rule compute_overlap_pvalue:
    input:
        windows = 'output/{name}/reproducible_enriched_windows.tsv.gz',
        chunk = 'output/{name}/chunk/{i}.csv',
    output:
        'output/{name}/overlap_pvalue/{i}.tsv.gz',
    resources:
        mem_mb = 80000,
        time = '30m',
    shell:
        """
        python {SCRIPT_PATH}/overlap_pvalue.py \
            {input.windows} \
            {input.chunk} \
            {output}
        """

rule combine:
    input:
        lambda wildcards: expand('output/{name}/overlap_pvalue/{i}.tsv.gz', name = [wildcards.name], i = range(1000)),
    output:
        'output/final_result/{name}.tsv.gz'
    run:
        # CONCAT ALL INPUT CSV
        dfs = []
        for f in input:
            df = pd.read_csv(f, sep = '\t', compression='gzip')
            dfs.append(df)
        dfs = pd.concat(dfs, axis=0)
        dfs.to_csv(output[0], sep="\t", index=False, compression="gzip") 
                          