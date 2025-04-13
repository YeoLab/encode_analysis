import pandas as pd
manifest = pd.read_csv('/tscc/nfs/home/hsher/projects/ENCODE/2_RNAseq/CCLE_RNAseq.csv')
workdir: '/tscc/projects/ps-yeolab5/hsher/ccle_datasets/rnaseq_fastq'

"""
snakemake -s download_sra.smk \
    -j 6 \
    --cluster "sbatch -t {params.run_time} -e {params.error_file} -o {params.out_file} -p gold -q hcg-csd792 -A csd792 --mem {params.memory} --tasks-per-node {params.cores} -J {rule}" \
    --conda-prefix /tscc/nfs/home/hsher/snakeconda \
    --use-conda \
    {SRR8615717,SRR8616129,SRR8615627}_pass_1.fastq.gz \
    -n
"""
try:
    os.mkdir('error_files')
except:
    pass

try:
    os.mkdir('stdout')
except:
    pass

rule all:
    input:
        expand("{srr}_pass_{n}.fastq.gz", srr = manifest['Run'].tolist(), n = [1,2])

# rule prefetch:
#     output:
#         "{srr}/{srr}.sra.vdbcache"
#     params:
#         error_file = "error_files/prefetch.{srr}",
#         out_file = "stdout/prefetch.{srr}",
#         run_time = "8:40:00",
#         cores = "1",
#         memory = 20000,
#     conda:
#         "sra-tools.yaml"
#     shell:
#         """
#         prefetch {wildcards.srr} 
#         """

# rule fastq_dump:
#     input:
#         "{srr}/{srr}.sra.vdbcache"
#     output:
#         fq1 = temp("{srr}_pass_1.fastq"),
#         fq2 = temp("{srr}_pass_2.fastq"),
#     params:
#         error_file = "error_files/fastqdump.{srr}",
#         out_file = "stdout/fastqdump.{srr}",
#         run_time = "8:40:00",
#         cores = "1",
#         memory = 20000,
#     conda:
#         "sra-tools.yaml"
#     shell:
#         """
#         fasterq-dump {wildcards.srr} \
#             --skip-technical  \
#             --split-3 
#         """

# rule gzip:
#     input:
#         "{anything}.fastq"
#     output:
#         "{anything}.fastq.gz"
#     params:
#         error_file = "error_files/gzip.{srr}",
#         out_file = "stdout/gzip.{srr}",
#         run_time = "40:00",
#     shell:
#         "gzip {input}"

rule get_fastq_pe_gz:
    output:
        # the wildcard name must be accession, pointing to an SRA number
        "{accession}_1.fastq.gz",
        "{accession}_2.fastq.gz",
    log:
        "error_files/{accession}.gz.log"
    params:
        extra="--skip-technical --split-3",
        error_file = "error_files/smkwrap.{accession}",
        out_file = "stdout/smkwrap.{accession}",
        run_time = "3:40:00",
        cores = "1",
        memory = 160000,
    threads: 6  # defaults to 6
    resources:
        tmpdir = "~/scratch",
    wrapper:
        "v3.3.3/bio/sra-tools/fasterq-dump"

