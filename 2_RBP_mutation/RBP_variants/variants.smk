import pandas as pd
import os
locals().update(config)

workdir: WORKDIR

# RBP 	RBP_official 	transcript_id 	uniprot_id 	gene_name 	hydra_uniprot_id 	Gene_Name_corrected 	RBP_flag 	Category 	chrom 	start 	end 	transcript_id_canonical 	length 	strand 	gene_id 	gene_name_canonical
ID_conversion = pd.read_csv(
    ID_CONVERSION,
    index_col = 0
    )
gene_list = ID_conversion['RBP_official'].to_list()
w_alphamissense = ID_conversion.loc[(~ID_conversion['transcript_id'].isnull())&(~ID_conversion['hydra_uniprot_id'].isnull()), 'RBP_official'].to_list()
w_roulette = ID_conversion.loc[(ID_conversion['chrom']!='chrX')&(~ID_conversion['hydra_uniprot_id'].isnull()), 'RBP_official'].to_list()


'''
snakemake -s variants.smk \
    --profile profiles/tscc2_single \
    --configfile config/config.yaml \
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
    resources:
        runtime=20,
        mem_mb=10000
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
    resources:
        runtime="3h",
        mem_mb=40000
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
    ''' rename chromosome names in VCF files '''
    input:
        vcf="{anything}.vcf.gz",
        rename=RENAME
    output:
        "{anything}.rename.vcf.gz",
    threads: 2
    resources:
        runtime="3h",
        mem_mb=80000
    container:
        "docker://brianyee/bcftools:1.17"
    shell:
        """
        bcftools annotate --rename-chrs {input.rename} \
            {input.vcf} -Oz -o {output}
        bcftools index {output}
        """



rule fetch_Clinvar_SNP:
    ''' fetch ClinVar variants from database '''
    input:
        finemapped_windows = "output/annotation/{gene_name}.bed",
        vcf = CLINVAR_VCF.replace('.vcf.gz', '.rename.vcf.gz')
    output:
        "output/variants/clinvar/{gene_name}.vcf"
    threads: 2
    resources:
        runtime=30,
        mem_mb=80000
    container:
        "docker://brianyee/bcftools:1.17"
    shell:
        """
        bcftools query -R {input.finemapped_windows} \
            -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%INFO/CLNDN\t%INFO/CLNVC\t%INFO/CLNSIG\t%INFO/CLNDISDB\t%INFO/AF_ESP\t%INFO/AF_EXAC\t%INFO/AF_TGP\t%INFO/ALLELEID\n' \
            {input.vcf} > {output}
        """


rule fetch_COSMIC_SNP:
    ''' fetch COSMIC variants from database '''
    input:
        finemapped_windows = "output/annotation/{gene_name}.bed",
        vcf = COSMIC_CODING_VCF.replace('.vcf.gz', '.rename.vcf.gz')
    output:
        "output/variants/cosmic_coding/{gene_name}.vcf"
    threads: 2
    resources:
        runtime=30,
        mem_mb=80000
    container:
        "docker://brianyee/bcftools:1.17"
    shell:
        """
        bcftools query -R {input.finemapped_windows} \
            -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%INFO/AA\t%INFO/SAMPLE_COUNT\t%INFO/TIER\n' \
            {input.vcf} > {output}
        """

rule fetch_COSMIC_NONCODING_SNP:
    ''' fetch COSMIC non-coding variants from database '''
    input:
        finemapped_windows = "output/annotation/{gene_name}.bed",
        vcf = COSMIC_NONCODING_VCF.replace('.vcf.gz', '.rename.vcf.gz')
    output:
        "output/variants/cosmic_noncoding/{gene_name}.vcf"
    resources:
        runtime=30,
        mem_mb=80000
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
    ''' fetch AlphaMissense variants from database '''
    input:
        alphamissense = ALPHA_MISSENSE
    output:
        "output/variants/alphamissense/{gene_name}.tsv.gz"
    threads: 1
    resources:
        runtime=30,
        mem_mb=80000
    params:
        transcript_id=lambda wildcards: get_transcript_id(wildcards)
    shell:
        """
        zcat {ALPHA_MISSENSE} | grep {params.transcript_id} | gzip > {output} || true
        """

rule vep:
    ''' Run VEP on the input VCF files to annotate variants '''
    input:
        "{anything}.vcf"
    output:
        "{anything}.vep.tsv"
    threads: 2
    resources:
        runtime="3h",
        mem_mb=80000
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
    ''' Integrate ClinVar and COSMIC data with AlphaMissense and gnomAD data '''
    input:
        clinvar = "output/variants/clinvar/{gene_name}.vep.tsv",
        cosmic_coding = "output/variants/cosmic_coding/{gene_name}.vep.tsv",
    output:
        "output/variants_analysis/{gene_name}.cosmic_alpha_cnt.csv",
        "output/variants_analysis/{gene_name}.clinvar.pathogenic.id.csv"
    threads: 1
    resources:
        runtime=30,
        mem_mb=80000
    conda:
        "envs/metadensity.yaml"
    shell:
        """
        python {SCRIPT_PATH}/integrate.py . {wildcards.gene_name} output/variants_analysis/
        """

rule test_alphamissense_domain:
    ''' Test AlphaMissense variants against RBP domain'''
    input:
        alphamissense = "output/variants/alphamissense/{gene_name}.tsv.gz",
    output:
        "output/variants_analysis/{gene_name}.alphamissense_pvalues.csv",
        "output/variants_analysis/{gene_name}.alphamissense_raw_data.csv",
    threads: 1
    resources:
        runtime=30,
        mem_mb=80000
    params:
        hydra_uniprot_id=lambda wildcards: ID_conversion.loc[ID_conversion['RBP_official']==wildcards.gene_name,'hydra_uniprot_id'].iloc[0],
    conda:
        "envs/metadensity.yaml"
    shell:
        """
        python {SCRIPT_PATH}/test_alphamissense_domain.py {wildcards.gene_name} . {params.hydra_uniprot_id}
        """

rule test_gnomAD_domain:
    ''' Test gnomAD variants against RBP domain '''
    input:
        gnomAD = "output/variants/gnomAD/{gene_name}.vcf",
        vep = "output/variants/gnomAD/{gene_name}.vep.tsv",
    output:
        "output/variants_analysis/{gene_name}.hydra_oe.csv",
        "output/variants_analysis/{gene_name}.oe_pvalues.csv",
        "output/variants_analysis/{gene_name}.oe_diff.csv",
        "output/variants_analysis/{gene_name}.raw_data.csv"
    threads: 1
    resources:
        runtime=30,
        mem_mb=80000
    params:
        hydra_uniprot_id=lambda wildcards: ID_conversion.loc[ID_conversion['RBP_official']==wildcards.gene_name,'hydra_uniprot_id'].iloc[0],
        transcript_id_canonical=lambda wildcards:ID_conversion.loc[ID_conversion['RBP_official']==wildcards.gene_name,'transcript_id_canonical'].iloc[0].split('.')[0]
    conda:
        "envs/metadensity.yaml"
    shell:
        """
        python {SCRIPT_PATH}/test_gnomAD_domain.py {wildcards.gene_name} . {params.hydra_uniprot_id} {params.transcript_id_canonical}
        """
rule count_clinvar_bg:
    ''' Count MONDO terms in ClinVar VCF file '''
    input:
        vcf = CLINVAR_VCF
    output:
        "clinvar_mondo_cnt.txt"
    threads: 1
    resources:
        runtime=30,
        mem_mb=80000
    container:
        "docker://brianyee/bcftools:1.17"
    shell:
        """
        bcftools view {input} |\
             grep -E -o "MONDO:MONDO:.{{0,7}}" | sort | uniq -c > {output}
        """

rule clinvar_mondo:
    ''' Count MONDO terms in enrichment ClinVar pathogenic OR alphamissense pathogenic'''
    input:
        bg_counts = "clinvar_mondo_cnt.txt",
        clinvar = "output/variants/clinvar/{gene_name}.vep.tsv",
        alpha = "output/variants/alphamissense/{gene_name}.tsv.gz"
    output:
        "output/variants/clinvar_mondo/{gene_name}.clinvar_mondo_tagged.csv",
        "output/variants/clinvar_mondo/{gene_name}.clinvar_mondo_stats.csv"
    threads: 1
    resources:
        runtime=30,
        mem_mb=80000
    conda:
        "/tscc/nfs/home/hsher/projects/skipper/rules/envs/mondo.yaml"
    shell:
        """
        if grep -q "empty file" {input.clinvar}; then
            echo "empty clinvar file, skip"
            touch {output[0]}
            touch {output[1]}
            exit 0
        else
            python {SCRIPT_PATH}/clinvar_mondo_analysis.py \
                . \
                {wildcards.gene_name} \
                output/variants/clinvar_mondo/{wildcards.gene_name}
        fi
        """