import pandas as pd
locals().update(config)
# fetch GnomAD, ClinVar and cancer somatic mutations in RBP binding sites and prepare sequence for ML inference
CLINVAR_VCF='/tscc/projects/ps-yeolab5/hsher/clinvar/clinvar.vcf.gz'
COSMIC_CODING_VCF='/tscc/projects/ps-yeolab5/hsher/cosmic_data/Cosmic_GenomeScreensMutant_Normal_v98_GRCh38.vcf.gz'
COSMIC_NONCODING_VCF='/tscc/projects/ps-yeolab5/hsher/cosmic_data/Cosmic_NonCodingVariants_Normal_v98_GRCh38.vcf.gz'
GFF='/tscc/nfs/home/hsher/gencode_coords/gencode.v40.primary_assembly.annotation.gff3'
ALPHA_MISSENSE='/tscc/nfs/home/hsher/ps-yeolab5/alphamissense/AlphaMissense_hg38.tsv.gz'
VEP_CACHEDIR='/tscc/nfs/home/hsher/scratch/vep_cache/'
SCRIPT_PATH='/tscc/nfs/home/hsher/projects/RBP_annot/RBP_variants/scripts/'
ROULETTE_DIR=Path('/tscc/nfs/home/hsher/ps-yeolab5/roulette/')
GNOMAD_DIR=Path('/tscc/nfs/home/hsher/ps-yeolab5/gnomAD/v4/')
# singularity exec --bind /tscc vep.sif INSTALL.pl -c /tscc/nfs/home/hsher/scratch/vep_cache -s homo_sapiens
workdir: '/tscc/projects/ps-yeolab5/hsher/RBP_mutation'

# RBP 	RBP_official 	transcript_id 	uniprot_id 	gene_name 	hydra_uniprot_id 	Gene_Name_corrected 	RBP_flag 	Category 	chrom 	start 	end 	transcript_id_canonical 	length 	strand 	gene_id 	gene_name_canonical
ID_conversion = pd.read_csv(
    '/tscc/nfs/home/hsher/projects/RBP_annot/RBP_variants/ID_conversion.csv',
    index_col = 0
    )
gene_list = ID_conversion['RBP_official'].to_list()
w_alphamissense = ID_conversion.loc[(~ID_conversion['transcript_id'].isnull())&(~ID_conversion['hydra_uniprot_id'].isnull()), 'RBP_official'].to_list()
w_roulette = ID_conversion.loc[(ID_conversion['chrom']!='chrX')&(~ID_conversion['hydra_uniprot_id'].isnull()), 'RBP_official'].to_list()

import os
try:
    os.mkdir('stderr')
    os.mkdir('stdout')
except:
    pass
'''
snakemake -s variants.smk \
    --profile profiles/tscc2_single \
    -n
'''

rule all:
    input:
        expand("output/variants/clinvar/{gene_name}.vep.tsv", gene_name = gene_list),
        expand("output/variants/cosmic_coding/{gene_name}.vep.tsv", gene_name = gene_list),
        expand("output/variants/cosmic_noncoding/{gene_name}.vep.tsv", gene_name = gene_list),
        expand("output/variants/alphamissense/{gene_name}.tsv.gz", gene_name = gene_list),
        expand("output/variants_analysis/{gene_name}.clinvar.pathogenic.id.csv", gene_name = gene_list),
        expand("output/variants_analysis/{gene_name}.hydra_oe.csv", gene_name = w_roulette),
        expand("output/variants_analysis/{gene_name}.alphamissense_raw_data.csv", gene_name = w_alphamissense),
        expand("output/variants/clinvar_mondo/{gene_name}.clinvar_mondo_tagged.csv", gene_name = gene_list),
        "clinvar_mondo_cnt.txt"

rule find_RBP_coordinate:
    input:
        gff = GFF,
    output:
        "output/annotation/{gene_name}.bed"
    threads: 2
    params:
        error_file = "stderr/find_RBP_coordinate",
        out_file = "stdout/find_RBP_coordinate",
        run_time = "00:20:00",
        cores = 1,
        memory = 10000,
    run:
        ID_conversion.loc[ID_conversion['RBP_official']==wildcards.gene_name, ['chrom', 'start', 'end']].to_csv(
            output[0], sep = '\t', header = False, index = False)

rule fetch_gnomAD_SNP:
    ''' fetch gnomAD variants from database '''
    input:
        finemapped_windows = "output/annotation/{gene_name}.bed"
    output:
        temp("output/variants/gnomAD/{gene_name}.vcf")
    threads: 2
    params:
        error_file = "stderr/fetch_snp.{gene_name}",
        out_file = "stdout/fetch_snp.{gene_name}",
        run_time = "13:20:00",
        cores = 1,
        memory = 40000,
    container:
        "docker://brianyee/bcftools:1.17"
    shell:
        """
        chrom=$(head -n 1 {input.finemapped_windows} | awk '{{print $1}}' | sed --e 's/chr//g' )
        if [ ${{chrom}} == "X" ] || [ ${{chrom}} == "Y" ]; then
            #Roulette does not have mutation rate for XY chromosome
            touch {output}
        else
            bcftools query -R {input.finemapped_windows} -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%INFO/AC\t%INFO/AN\t%INFO/MR\t%INFO/AR\t%INFO/MG\t%INFO/MC\n' \
            {ROULETTE_DIR}/${{chrom}}_rate_v5.2_TFBS_correction_all.header.filtered.rename.annotated.vcf.gz \
            > {output}
        fi
        """


rule reannotate_vcf:
# contig 1 -> chr1
    input:
        vcf="{anything}.vcf.gz",
        rename="/home/hsher/projects/oligoCLIP/utils/rename_chr.txt"
    output:
        "{anything}.rename.vcf.gz",
    threads: 2
    params:
        error_file = "stderr/rename_chr",
        out_file = "stdout/rename_chr",
        run_time = "3:20:00",
        cores = 1,
        memory = 60000,
    container:
        "docker://brianyee/bcftools:1.17"
    shell:
        """
        bcftools annotate --rename-chrs {input.rename} \
            {input.vcf} -Oz -o {output}
        bcftools index {output}
        """



rule fetch_Clinvar_SNP:
    input:
        finemapped_windows = "output/annotation/{gene_name}.bed",
        vcf = CLINVAR_VCF.replace('.vcf.gz', '.rename.vcf.gz')
    output:
        "output/variants/clinvar/{gene_name}.vcf"
    threads: 2
    params:
        error_file = "stderr/fetch_clinvar_snp.{gene_name}",
        out_file = "stdout/fetch_clinvar_snp.{gene_name}",
        run_time = "3:20:00",
        cores = 1,
        memory = 60000,
    container:
        "docker://brianyee/bcftools:1.17"
    shell:
        """
        bcftools query -R {input.finemapped_windows} \
            -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%INFO/CLNDN\t%INFO/CLNVC\t%INFO/CLNSIG\t%INFO/CLNDISDB\t%INFO/AF_ESP\t%INFO/AF_EXAC\t%INFO/AF_TGP\t%INFO/ALLELEID\n' \
            {input.vcf} > {output}
        """


rule fetch_COSMIC_SNP:
    input:
        finemapped_windows = "output/annotation/{gene_name}.bed",
        vcf = COSMIC_CODING_VCF.replace('.vcf.gz', '.rename.vcf.gz')
    output:
        "output/variants/cosmic_coding/{gene_name}.vcf"
    threads: 2
    params:
        error_file = "stderr/fetch_cosmic_snp.{gene_name}",
        out_file = "stdout/fetch_cosmic_snp.{gene_name}",
        run_time = "6:20:00",
        cores = 1,
        memory = 60000,
    container:
        "docker://brianyee/bcftools:1.17"
    shell:
        """
        bcftools query -R {input.finemapped_windows} \
            -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%INFO/AA\t%INFO/SAMPLE_COUNT\t%INFO/TIER\n' \
            {input.vcf} > {output}
        """

rule fetch_COSMIC_NONCODING_SNP:
    input:
        finemapped_windows = "output/annotation/{gene_name}.bed",
        vcf = COSMIC_NONCODING_VCF.replace('.vcf.gz', '.rename.vcf.gz')
    output:
        "output/variants/cosmic_noncoding/{gene_name}.vcf"
    params:
        error_file = "stderr/fetch_cosmic_snp.{gene_name}",
        out_file = "stdout/fetch_cosmic_snp.{gene_name}",
        run_time = "3:20:00",
        cores = 1,
        memory = 60000,
    threads: 2
    container:
        "docker://brianyee/bcftools:1.17"
    shell:
        """
        bcftools query -R {input.finemapped_windows} \
            -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%INFO/SAMPLE_COUNT\t%INFO/TIER\n' \
            {input.vcf} > {output}
        """

def get_transcript_id(wildcards):
    row = ID_conversion.loc[ID_conversion['RBP_official']==wildcards.gene_name]
    print(row)
    if row['transcript_id'].isnull().all():
        return row['transcript_id_canonical'].values[0].split('.')[0]
    else:
        return row['transcript_id'].values[0].split('.')[0]

rule fetch_alphamissense:
    input:
        alphamissense = ALPHA_MISSENSE
    output:
        "output/variants/alphamissense/{gene_name}.tsv.gz"
    threads: 2
    params:
        error_file = "stderr/fetch_alphamissense.{gene_name}",
        out_file = "stdout/fetch_alphamissense.{gene_name}",
        run_time = "3:20:00",
        cores = 1,
        memory = 60000,
        transcript_id=lambda wildcards: get_transcript_id(wildcards)
    shell:
        """
        zcat {ALPHA_MISSENSE} | grep {params.transcript_id} | gzip > {output} || true
        """

rule vep:
    input:
        "{anything}.vcf"
    output:
        "{anything}.vep.tsv"
    threads: 2
    params:
        error_file = "stderr/vep.{wildcards.gene_name}",
        out_file = "stdout/vep.{wildcards.gene_name}",
        run_time = "3:20:00",
        cores = 1,
        memory = 60000,
    container:
        "docker://ensemblorg/ensembl-vep:latest"
    shell:
        """
        if [ -s {input} ]; then
            vep \
            -i {input} \
            --force_overwrite \
            -o {output} -offline --cache {VEP_CACHEDIR}
        else
            echo "empty file" > {output}
        fi
        """

rule integrate:
    input:
        clinvar = "output/variants/clinvar/{gene_name}.vep.tsv",
        cosmic_coding = "output/variants/cosmic_coding/{gene_name}.vep.tsv",
    output:
        "output/variants_analysis/{gene_name}.cosmic_alpha_cnt.csv",
        "output/variants_analysis/{gene_name}.clinvar.pathogenic.id.csv"
    threads: 1
    params:
        error_file = "stderr/integrate.{gene_name}",
        out_file = "stdout/integrate.{gene_name}",
        run_time = "3:20:00",
        cores = 1,
        memory = 60000,
    conda:
        "envs/metadensity.yaml"
    shell:
        """
        python {SCRIPT_PATH}/integrate.py . {wildcards.gene_name} output/variants_analysis/
        """

rule test_alphamissense_domain:
    input:
        alphamissense = "output/variants/alphamissense/{gene_name}.tsv.gz",
    output:
        "output/variants_analysis/{gene_name}.alphamissense_pvalues.csv",
        "output/variants_analysis/{gene_name}.alphamissense_raw_data.csv",
    threads: 1
    params:
        error_file = "stderr/test_alpha.{gene_name}",
        out_file = "stdout/test_alpha.{gene_name}",
        run_time = "3:20:00",
        cores = 1,
        memory = 60000,
        hydra_uniprot_id=lambda wildcards: ID_conversion.loc[ID_conversion['RBP_official']==wildcards.gene_name,'hydra_uniprot_id'].iloc[0],
    conda:
        "envs/metadensity.yaml"
    shell:
        """
        python {SCRIPT_PATH}/test_alphamissense_domain.py {wildcards.gene_name} . {params.hydra_uniprot_id}
        """

rule test_gnomAD_domain:
    input:
        gnomAD = "output/variants/gnomAD/{gene_name}.vcf",
        vep = "output/variants/gnomAD/{gene_name}.vep.tsv",
    output:
        "output/variants_analysis/{gene_name}.hydra_oe.csv",
        "output/variants_analysis/{gene_name}.oe_pvalues.csv",
        "output/variants_analysis/{gene_name}.oe_diff.csv",
        "output/variants_analysis/{gene_name}.raw_data.csv"
    threads: 1
    params:
        error_file = "stderr/test_gnomAD.{gene_name}",
        out_file = "stdout/test_gnomAD.{gene_name}",
        run_time = "3:20:00",
        cores = 1,
        memory = 60000,
        hydra_uniprot_id=lambda wildcards: ID_conversion.loc[ID_conversion['RBP_official']==wildcards.gene_name,'hydra_uniprot_id'].iloc[0],
        transcript_id_canonical=lambda wildcards:ID_conversion.loc[ID_conversion['RBP_official']==wildcards.gene_name,'transcript_id_canonical'].iloc[0].split('.')[0]
    conda:
        "envs/metadensity.yaml"
    shell:
        """
        python {SCRIPT_PATH}/test_gnomAD_domain.py {wildcards.gene_name} . {params.hydra_uniprot_id} {params.transcript_id_canonical}
        """
rule count_clinvar_bg:
    input:
        vcf = CLINVAR_VCF
    output:
        "clinvar_mondo_cnt.txt"
    threads: 1
    params:
        error_file = "stderr/count_clinvar",
        out_file = "stdout/count_clinvar",
        run_time = "3:20:00",
        cores = 1,
        memory = 60000,
    container:
        "docker://brianyee/bcftools:1.17"
    shell:
        """
        bcftools view {input} |\
             grep -E -o "MONDO:MONDO:.{{0,7}}" | sort | uniq -c > {output}
        """

rule clinvar_mondo:
    input:
        bg_counts = "clinvar_mondo_cnt.txt",
        clinvar = "output/variants/clinvar/{gene_name}.vep.tsv",
        alpha = "output/variants/alphamissense/{gene_name}.tsv.gz"
    output:
        "output/variants/clinvar_mondo/{gene_name}.clinvar_mondo_tagged.csv",
        "output/variants/clinvar_mondo/{gene_name}.clinvar_mondo_stats.csv"
    threads: 1
    params:
        error_file = "stderr/clinvar_mondo.{gene_name}",
        out_file = "stdout/clinvar_mondo.{gene_name}",
        run_time = "3:20:00",
        cores = 1,
        memory = 60000,
    conda:
        "/tscc/nfs/home/hsher/projects/skipper/rules/envs/mondo.yaml"
    shell:
        """
        python {SCRIPT_PATH}/clinvar_mondo_analysis.py \
            . \
            {wildcards.gene_name} \
            output/variants/clinvar_mondo/{wildcards.gene_name}
        """
# # singularity exec --bind /tscc vep.sif vep \
#     -i /tscc/nfs/home/hsher/ps-yeolab5/RBP_mutation/output/variants/clinvar/RBM22.vcf \
#     -o /tscc/nfs/home/hsher/scratch/veptest.txt -offline --cache /tscc/nfs/home/hsher/scratch/vep_cache/


# bed=~/ps-yeolab5/RBP_mutation/output/annotation/RBM22.bed
# chrom=$(awk '{{print $1}}' $bed)
# start=$(awk '{{print $2}}' {input.finemapped_windows})
# end=$(awk '{{print $3}}' {input.finemapped_windows})
# zcat /tscc/nfs/home/hsher/ps-yeolab5/alphamissense/AlphaMissense_hg38.tsv.gz \
#     | awk -v chrom="$chrom" -v start="$start" -v end="$end" \
#     '$1==chrom && $2>=start && $2<=end {print}'

# count MONDO in clinvar
#bcftools view /tscc/projects/ps-yeolab5/hsher/clinvar/clinvar.vcf.gz | grep -E -o "MONDO:MONDO:.{0,7}" | sort | uniq -c > /tscc/projects/ps-yeolab5/hsher/RBP_mutation/clinvar_mondo_cnt.txt