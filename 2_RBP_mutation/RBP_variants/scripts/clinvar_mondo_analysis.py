from pathlib import Path
import numpy as np
from nxontology.imports import from_file
import seaborn as sns
import warnings
import networkx as nx
import pandas as pd
import sys
from scipy.stats import fisher_exact, chisquare
import numpy as np

warnings.filterwarnings("ignore")
from collections import defaultdict


def get_level(i):
    try:
        level = nx.shortest_path_length(nxo.graph, "MONDO:0700096", i)
    except:
        level = -1

    return level


def propagated_values(subset_df):
    values = defaultdict(lambda: 0)
    for index, row in subset_df.iterrows():
        query = row["index"][6:]

        upstream_edges = list(nx.edge_dfs(nxo.graph, query, orientation="reverse"))
        for e in upstream_edges:
            values[e[0]] += row["value"]

    return values


def propagate_term(query):
    terms = set()
    upstream_edges = list(nx.edge_dfs(nxo.graph, query, orientation="reverse"))
    for e in upstream_edges:
        terms.add(e[0])

    return terms


def testing(df):
    """perform fisher exact or chisq given contingency table"""
    if df.shape != (2, 2):
        # some outcomes are unobserved
        print(df.shape)
        print("no binding is observed in")
        return 1, np.nan
    if df.le(5).any().any():
        odds_ratio, pvalue = fisher_exact(df)
    else:
        chi, pvalue = chisquare(
            df.loc[True], (df.loc[True].sum()) * df.loc[False].div(df.loc[False].sum())
        )
        odds_ratio = (df.loc[True, True] / df.loc[True, False]) / (
            df.loc[False, True] / df.loc[False, False]
        )
    return pvalue, odds_ratio


def is_coding(s):
    if "missense" in s or "stop" in s or "start" in s or "frame" in s:
        return True
    else:
        return False


def propagate_counts(df, name):
    df["CLNDISDB_parsed"] = df["INFO/CLNDSDB"].str.replace("|", ",").str.split(",")
    df.reset_index(inplace=True)
    df.drop("index", axis=1, inplace=True)

    df["variant_index"] = df.index
    assert not df["variant_index"].duplicated().any()

    exploded_df = df.explode("CLNDISDB_parsed")
    exploded_df["CLNDISDB_parsed"] = exploded_df["CLNDISDB_parsed"].fillna("")
    subset = exploded_df.loc[exploded_df["CLNDISDB_parsed"].str.contains("MONDO")]
    need_mapping = exploded_df.loc[
        ~exploded_df["CLNDISDB_parsed"].str.contains("MONDO")
    ]
    mapped = need_mapping.merge(
        xref_mapping, left_on="CLNDISDB_parsed", right_on="xref"
    )
    subset = pd.concat(
        [subset.rename({"CLNDISDB_parsed": "MONDO"}, axis=1), mapped],
        axis=0,
        ignore_index=True,
    )
    subset["MONDO_term"] = subset["MONDO"].str[6:]
    subset["terms"] = subset["MONDO_term"].apply(propagate_term)
    variant_to_mondo_set = subset.groupby(by=["variant_index"])["terms"].agg(
        lambda d: list(set().union(*d))
    )
    df["mondo_set"] = df["variant_index"].map(variant_to_mondo_set)
    return df


if __name__ == "__main__":
    nxo = from_file("/tscc/nfs/home/hsher/ontology/mondo/mondo.owl")
    xref_mapping = pd.read_csv(
        "/tscc/nfs/home/hsher/ontology/mondo/mondo_href.csv", index_col=0
    )
    xref_mapping["xref"] = (
        xref_mapping["xref"]
        .str.replace("MESH:", "MeSH:")
        .str.replace("MEDGEN:", "MedGen:")
    )
    background = pd.read_csv(
        "clinvar_mondo_cnt.txt",
        sep=r"\s+",
        names=["value", "index"],
    )
    background_propagated = pd.Series(propagated_values(background))

    indir = Path(sys.argv[1])
    rbp = Path(sys.argv[2])
    out_prefix = Path(sys.argv[3])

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
            "INFO/CLNDSDB",
            "INFO/AF_ESP",
            "INFO/AF_EXAC",
            "INFO/AF_TGP",
            "INFO/ALLELEID",
        ],
    )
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

    clinvar_vep = pd.read_csv(
        indir / f"output/variants/clinvar/{rbp}.vep.tsv",
        sep="\t",
        comment="#",
        names=vep_cols,
    )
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
    clinvar["Consequence"] = clinvar["ID"].map(
        clinvar_vep.groupby(by="Uploaded_variation")["Consequence"].agg(
            lambda x: ",".join(list(set(",".join(x).split(","))))
        )
    )
    clinvar["is_coding"] = (
        clinvar["Consequence"].fillna("").apply(lambda x: is_coding(x))
    )
    clinvar_merged = clinvar.merge(
        alpha[
            [
                "CHROM",
                "POS",
                "REF",
                "ALT",
                "protein_variant",
                "am_pathogenicity",
                "am_class",
            ]
        ],
        left_on=["CHROM", "POS", "REF", "ALT"],
        right_on=["CHROM", "POS", "REF", "ALT"],
        how="left",
    )
    clinvar_merged["bad"] = (clinvar_merged["am_class"].eq("likely_pathogenic")) | (
        clinvar_merged["INFO/CLNSIG"].eq("Pathogenic/Likely_pathogenic")
    )

    df = propagate_counts(clinvar_merged, rbp)
    print(df["bad"].value_counts())
    print(df.query("bad==True")["mondo_set"])
    df.to_csv(f"{out_prefix}.clinvar_mondo_tagged.csv")

    if not df.dropna(subset=["mondo_set"])["bad"].any():
        print("no pathogenic variants found")
        pd.DataFrame().to_csv(f"{out_prefix}.clinvar_mondo_stats.csv")
        sys.exit(0)

    # counting
    cnts = pd.pivot_table(
        df.explode("mondo_set"), index="mondo_set", columns="bad", aggfunc="size"
    ).fillna(0)
    cnts["background"] = background_propagated

    cnts["level"] = pd.Series(cnts.index).apply(get_level).tolist()
    cnts = cnts.loc[cnts["level"] > 0]
    background_propagated_df = background_propagated.to_frame()
    background_propagated_df.columns = ["n"]
    background_propagated_df["level"] = (
        pd.Series(background_propagated_df.index).apply(get_level).tolist()
    )

    # restrict cnts to those present in background
    cnts.dropna(subset=["background"], inplace=True)

    # iterate through levels
    stats = []

    for name, group in cnts.groupby(by="level"):
        for index, row in group.iterrows():
            print(group.head())
            total = group[True].sum()
            bg_total = background_propagated_df.loc[
                background_propagated_df["level"] == name, "n"
            ].sum()
            residual = total - row[True]
            bg_residual = bg_total - row["background"]
            pivot_table = pd.DataFrame(
                [[row[True], residual], [row["background"], bg_residual]],
                index=[True, False],
                columns=[True, False],
            )
            pv, odds_ratio = testing(pivot_table)

            # need to smooth out odds_ratio for a count of 0
            pseudo_count_total = 10
            bg_fraction = row["background"] / bg_total
            odds_ratio = (
                (row[True] + pseudo_count_total * bg_fraction)
                / (residual + pseudo_count_total * (1 - bg_fraction))
            ) / ((row["background"]) / (bg_residual))

            # save data
            stats.append([index, pv, odds_ratio])
    stats = pd.DataFrame(stats, columns=["term", "pvalue", "odds_ratio"])
    stats = stats.merge(cnts, left_on="term", right_index=True)
    stats.to_csv(f"{out_prefix}.clinvar_mondo_stats.csv")
