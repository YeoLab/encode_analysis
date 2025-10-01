import sys
from pathlib import Path
import pandas as pd

if __name__ == "__main__":
    rbp = sys.argv[2]
    indir = Path(sys.argv[1])
    outdir = Path(sys.argv[3])

    print(outdir)

    # In[2]:

    alpha = pd.read_csv(
        indir / f"output/variants/alphamissense/{rbp}.tsv.gz",
        sep="\t",
        names=[
            "CHROM",
            "POS",
            "REF",
            "ALT",
            "genome",
            "uniprot_id",
            "transcript_id",
            "protein_variant",
            "am_pathogenicity",
            "am_class",
        ],
    )
    clinvar = pd.read_csv(
        indir / f"output/variants/clinvar/{rbp}.vcf",
        sep="\t",
        names=[
            "CHROM",
            "POS",
            "ID",
            "REF",
            "ALT",
            "INFO/CLNDN",
            "INFO/CLNVC",
            "INFO/CLNSIG",
            "INFO/CLNDISDB",
            "INFO/AF_ESP",
            "INFO/AF_EXAC",
            "INFO/AF_TGP",
            "INFO/ALLELEID",
        ],
    )
    #'%CHROM\t%POS\t%ID\t%REF\t%ALT\t%INFO/AA\t%INFO/SAMPLE_COUNT\t%INFO/TIER\n'
    cosmic = pd.read_csv(
        indir / f"output/variants/cosmic_coding/{rbp}.vcf",
        sep="\t",
        names=[
            "CHROM",
            "POS",
            "ID",
            "REF",
            "ALT",
            "INFO/AA",
            "INFO/SAMPLE_COUNT",
            "INFO/TIER",
        ],
    )

    # In[3]:

    vep_cols = [
        "Uploaded_variation",
        "Location",
        "Allele",
        "Gene",
        "Feature",
        "Feature_type",
        "Consequence",
        "cDNA_position",
        "CDS_position",
        "Protein_position",
        "Amino_acids",
        "Codons",
        "Existing_variation",
        "Extra",
    ]
    cosmic_vep = pd.read_csv(
        indir / f"output/variants/cosmic_coding/{rbp}.vep.tsv",
        sep="\t",
        comment="#",
        names=vep_cols,
    )
    clinvar_vep = pd.read_csv(
        indir / f"output/variants/clinvar/{rbp}.vep.tsv",
        sep="\t",
        comment="#",
        names=vep_cols,
    )

    # annotate
    if not cosmic.empty:
        cosmic_lof = cosmic_vep.loc[
            (cosmic_vep["Consequence"].str.contains("stop_gained"))
            | (cosmic_vep["Consequence"].str.contains("frameshift_variant"))
        ]
        cosmic["is_LoF"] = cosmic["ID"].isin(cosmic_lof["Uploaded_variation"])
    else:
        cosmic["is_LoF"] = False

    # annotate
    if not clinvar.empty:
        clinvar_lof = clinvar_vep.loc[
            (clinvar_vep["Consequence"].str.contains("stop_gained"))
            | (clinvar_vep["Consequence"].str.contains("frameshift_variant"))
        ]
        clinvar["is_LoF"] = clinvar["ID"].isin(clinvar_lof["Uploaded_variation"])
    else:
        clinvar["is_LoF"] = False

    # annotate

    # In[9]:

    clinvar["INFO/CLNSIG"] = (
        clinvar["INFO/CLNSIG"]
        .replace("Likely_benign", "Benign/Likely_benign")
        .replace("Benign", "Benign/Likely_benign")
        .replace("Pathogenic", "Pathogenic/Likely_pathogenic")
        .replace("Likely_pathogenic", "Pathogenic/Likely_pathogenic")
        .replace(
            "Conflicting_interpretations_of_pathogenicity", "Uncertain_significance"
        )
    )
    clinvar["INFO/CLNSIG"] = pd.Categorical(
        clinvar["INFO/CLNSIG"],
        categories=[
            "Benign/Likely_benign",
            "Uncertain_significance",
            "Pathogenic/Likely_pathogenic",
        ],
        ordered=True,
    )

    # In[10]:

    clinvar["INFO/CLNVC"].value_counts()

    # In[11]:

    cancer_mut_census = pd.read_csv(
        "/tscc/nfs/home/hsher/ps-yeolab5/cosmic_data/CancerMutationCensus_AllData_v98_GRCh38.tsv.gz",
        sep="\t",
    )

    # In[12]:

    cosmic.head()

    # In[13]:

    alpha["am_class"].value_counts()

    # In[14]:

    clinvar_merged = clinvar.merge(
        alpha,
        left_on=["CHROM", "POS", "REF", "ALT"],
        right_on=["CHROM", "POS", "REF", "ALT"],
    )

    # In[15]:

    pd.pivot_table(
        clinvar_merged, index="INFO/CLNSIG", columns="am_class", aggfunc="size"
    )

    # In[16]:

    pd.pivot_table(
        clinvar_merged, index="INFO/CLNSIG", columns="is_LoF", aggfunc="size"
    )

    # In[17]:

    import re

    clinvar_merged["CLNDN_parsed"] = clinvar_merged["INFO/CLNDN"].str.split("|")
    clinvar_merged["CLNDISDB_parsed"] = (
        clinvar_merged["INFO/CLNDISDB"].str.replace("|", ",").str.split(",")
    )

    # In[18]:

    clinvar_pathogenic = (
        clinvar_merged.loc[
            clinvar_merged["INFO/CLNSIG"] == "Pathogenic/Likely_pathogenic"
        ]
        .explode("CLNDN_parsed")["CLNDN_parsed"]
        .value_counts()
    )

    # In[19]:

    clinvar_lof_id = (
        clinvar_merged.loc[clinvar_merged["is_LoF"]]
        .explode("CLNDISDB_parsed")["CLNDISDB_parsed"]
        .value_counts()
    )

    # In[36]:

    # In[37]:

    clinvar_lof_id.to_csv(outdir / f"{rbp}.clinvar.LoF.id.csv")

    # In[21]:

    clinvar_pathogenic_id = (
        clinvar_merged.loc[
            clinvar_merged["INFO/CLNSIG"] == "Pathogenic/Likely_pathogenic"
        ]
        .explode("CLNDISDB_parsed")["CLNDISDB_parsed"]
        .value_counts()
    )

    # In[38]:

    clinvar_pathogenic_id.to_csv(outdir / f"{rbp}.clinvar.pathogenic.id.csv")

    # In[23]:

    alpha_pathogenic_id = clinvar_merged["CLNDN_parsed"] = (
        clinvar_merged.loc[clinvar_merged["am_class"] == "likely_pathogenic"]
        .explode("CLNDISDB_parsed")["CLNDISDB_parsed"]
        .value_counts()
    )

    # In[39]:

    alpha_pathogenic_id.to_csv(outdir / f"{rbp}.clinvar.alphamissense.id.csv")

    cosmic = cosmic.merge(
        cancer_mut_census, left_on="ID", right_on="GENOMIC_MUTATION_ID"
    )

    # In[27]:

    cosmic_merged = cosmic.merge(
        alpha,
        left_on=["CHROM", "POS", "REF", "ALT"],
        right_on=["CHROM", "POS", "REF", "ALT"],
    )

    # In[28]:

    cosmic_alpha_count = cosmic_merged.groupby(by="am_class")[
        "COSMIC_SAMPLE_TESTED", "COSMIC_SAMPLE_MUTATED"
    ].sum()

    # In[ ]:

    # In[41]:

    cosmic_alpha_count["COSMIC_SAMPLE_MUTATED"] / cosmic_alpha_count.sum(axis=1)

    # In[42]:

    cosmic_alpha_count.to_csv(outdir / f"{rbp}.cosmic_alpha_cnt.csv")

    # In[30]:

    cosmic_lof_count = cosmic.groupby(by="is_LoF")[
        "COSMIC_SAMPLE_TESTED", "COSMIC_SAMPLE_MUTATED"
    ].sum()

    # In[43]:

    cosmic_lof_count.to_csv(outdir / f"{rbp}.cosmic_LoF_cnt.csv")

    # In[44]:

    cosmic_lof_count["COSMIC_SAMPLE_MUTATED"] / cosmic_lof_count.sum(axis=1)

    # In[48]:

    pd.pivot_table(
        cosmic_merged,
        index="MUTATION_SIGNIFICANCE_TIER",
        columns="am_class",
        aggfunc="size",
    )

    # In[50]:

    pd.pivot_table(
        cosmic, index="MUTATION_SIGNIFICANCE_TIER", columns="is_LoF", aggfunc="size"
    )

    # In[ ]:
