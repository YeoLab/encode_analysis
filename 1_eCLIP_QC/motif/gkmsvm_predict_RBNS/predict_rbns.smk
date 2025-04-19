import pandas as pd
rbns_manifest = pd.read_csv('/tscc/nfs/home/hsher/seqdata/rbns_raw/RBNS_fastq_manifest.csv', index_col = 0)
eclip_models = pd.read_csv('/tscc/nfs/home/hsher/projects/ENCODE/0_eCLIP_QC/motif/gkmsvm_predict_RBNS/eCLIP_models.csv')
rbns_manifest['RBP'] = rbns_manifest['RBP_official'].str.split('-', expand = True)[0]
rbns_manifest['concentration'] =rbns_manifest['concentration'].astype(str)
rbns_manifest['RBP_official'] =rbns_manifest['RBP_official'].astype(str)
workdir: '/tscc/nfs/home/hsher/scratch/gkmsvm_predict_RBNS'
"""
snakemake -s predict_rbns.smk \
    --profile tscc2_single \
    output/gkmsvm/RBFOX2_HepG2_ENCSR987FTF/RBFOX2-human.{0,1,4,14,40,121,365,1100}.score
"""

# find common
common = set(rbns_manifest['RBP']).intersection(set(eclip_models['RBP_official']))

print(rbns_manifest.dtypes)
print(rbns_manifest.loc[(rbns_manifest['RBP_official'] == 'RBFOX2-human'), 'concentration'].unique())
# eCLIP experiments
eclip_experiments = eclip_models[eclip_models['RBP_official'].isin(common)]

rule fastq_gz_to_fastq:
    input:
        fq = lambda wildcards: rbns_manifest.loc[(rbns_manifest['RBP_official'] == wildcards.rbp)&
        (rbns_manifest['concentration'] == wildcards.concentration), 'filename'].values[0]
    output:
        temp("output/fasta/{rbp}_{concentration}.fasta")
    params:
        error_file = "stderr/fa2tq.{rbp}_{concentration}",
        out_file = "stdout/fa2tq.{rbp}_{concentration}",
        run_time = "00:20:00",
        cores = 1,
        memory = 40000, #320000 is ceiling of gold slow
    shell:
        """
        set +o pipefail; zcat {input.fq} | head -n 40000 | sed -n '1~4s/^@/>/p;2~4p' > {output}
        """

rule score_variants: 
    input:
        model = lambda wildcards: eclip_models.loc[eclip_models['experiment'] == wildcards.experiment, 'model_path'].values[0],
        fa="output/fasta/{rbp}_{concentration}.fasta"
    output:
        score = "output/gkmsvm/{experiment}/{rbp}.{concentration}.score",
    threads: 2
    params:
        error_file = "stderr/score_RBNS.{experiment}.{rbp}_{concentration}",
        out_file = "stdout/score_RBNS.{experiment}.{rbp}_{concentration}",
        run_time = "4:00:00",
        cores = 1,
        memory = 40000, #320000 is ceiling of gold slow
    container:
        "docker://shl198/lsgkm:0.1.1"
    shell:
        """
        /bin/gkmpredict -T 16 {input.fa} {input.model} {output.score}
        """