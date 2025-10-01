from pathlib import Path
import pandas as pd
from scipy.stats import mannwhitneyu
import seaborn as sns
import matplotlib.pyplot as plt
import sys
import numpy as np
import warnings


def groupby_bootstrap(df, by=["occlusion_score_bins"], n=30, ratio=0.8):
    data = []
    for name, group in df.groupby(by=by):
        sample_size = group.shape[0]
        for i in range(n):
            n_sampled = int(sample_size * ratio)
            sampled = group.sample(n_sampled)
            sampled_oe = sampled["observed"].sum() / sampled["INFO/MR"].sum()
            if type(name) == tuple:
                data.append(list(name) + [sampled_oe, n_sampled, sample_size])
            else:
                data.append([name, sampled_oe, n_sampled, sample_size])
    data = pd.DataFrame(data, columns=by + ["o/e", "n", "total"])
    return data


if __name__ == "__main__":
    rbp = sys.argv[1]
    indir = Path(sys.argv[2])
    cID = sys.argv[3]  # hydra_uniprot_id
    transcript_id = sys.argv[4]  # canonical_transcript_id

    # read roulette
    roulette = pd.read_csv(
        indir / f"output/variants/gnomAD/{rbp}.vcf",
        sep="\t",
        names=[
            "CHROM",
            "POS",
            "ID",
            "REF",
            "ALT",
            "INFO/AC",
            "INFO/AN",
            "INFO/MR",
            "INFO/AR",
            "INFO/MG",
            "INFO/MC",
        ],
        na_values=".",
    )
    if roulette.empty:
        warnings.warn("No Roulette Outputs")
        sys.exit()
    roulette["observed"] = ~roulette["INFO/AC"].isnull()
    # VEP
    vep = pd.read_csv(
        indir / f"output/variants/gnomAD/{rbp}.vep.tsv",
        sep="\t",
        comment="#",
        na_values="-",
        names=[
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
        ],
    )
    vep["POS"] = vep["Location"].str.split(":", expand=True)[1].astype(int)
    # filter for canonical
    if vep["Feature"].str.contains(transcript_id).any():
        pass
    else:
        # if canonical not exist, pick longest transcript
        transcript_id = (
            vep.groupby(by="Feature")["POS"].max()
            - vep.groupby(by="Feature")["POS"].min()
        ).idxmax()

    vep = vep.loc[vep["Feature"].str.contains(transcript_id)]
    print(vep.head())

    pos2aa = (
        vep[["POS", "Protein_position"]].set_index("POS")["Protein_position"].to_dict()
    )

    roulette["aa_pos"] = roulette["POS"].map(
        pos2aa,
    )
    roulette = roulette.merge(
        vep[["POS", "Allele", "Consequence"]],
        left_on=["POS", "ALT"],
        right_on=["POS", "Allele"],
    )

    # hydra stuffs
    domain_dir = Path(
        "/tscc/nfs/home/wjin/data2/RBP_pred/RBP_identification/Domain_search_uniprot_output_collapsed/"
    )
    rbd = pd.read_csv(
        domain_dir / f"{cID}_longest.domain.out.colapsed.out",
        sep="\t",
        names=[
            "Domain name",
            "length",
            "uniprot",
            "protein_length",
            "pvalue",
            "aa_start",
            "aa_end",
            "protein_start",
            "protein_end",
            "e-value",
        ],
    )
    occl_map = pd.read_csv(
        f"/tscc/nfs/home/wjin/projects/Toys/test/HydRa2.0_occlusion_maps/{cID}_Occlusion_score_matrix_full_aac_addZscoresProtLenWiseFib_pvalues_centerAA.csv",
        index_col=0,
    )

    # merged
    roulette["occlusion_score"] = roulette["aa_pos"].map(
        occl_map.set_index("center_pos")[
            "avg_zscore_deltaSVM_deltaDNN_deltaProteinBERT"
        ]
    )
    roulette["occlusion_score_bins"] = pd.cut(
        roulette["occlusion_score"],
        bins=[-np.inf, 0, np.inf],
        labels=["Occlusion Score <0", "Occlusion Score >0"],
    )
    print(roulette["occlusion_score_bins"].value_counts())

    # record results
    pvalues = {}
    diff = {}
    # bootstrap hydra
    bootstrap = groupby_bootstrap(roulette, by=["occlusion_score_bins"])
    bootstrap.to_csv(indir / f"output/variants_analysis/{rbp}.hydra_oe.csv")

    _, p = mannwhitneyu(
        bootstrap.loc[bootstrap["occlusion_score_bins"] == "Occlusion Score <0", "o/e"],
        bootstrap.loc[bootstrap["occlusion_score_bins"] == "Occlusion Score >0", "o/e"],
        alternative="less",
    )
    medians = bootstrap.groupby(by="occlusion_score_bins")["o/e"].median()
    diff["hydra"] = medians["Occlusion Score <0"] - medians["Occlusion Score >0"]
    pvalues["hydra"] = p

    # add domain annotation
    for index, row in rbd.iterrows():
        roulette.loc[
            (roulette["aa_pos"] >= row["protein_start"])
            & (roulette["aa_pos"] <= row["protein_end"]),
            row["Domain name"],
        ] = True

        roulette[row["Domain name"]].fillna(False, inplace=True)

    domain_bootstrap = []
    for domain in rbd["Domain name"].unique():
        bootstrap = groupby_bootstrap(roulette, by=[domain])
        bootstrap.to_csv(
            indir / f"output/variants_analysis/{rbp}.{domain}.domain_oe.csv"
        )
        # sns.boxplot(data = bootstrap, x = domain, y = 'o/e')

        try:
            _, pvalue = mannwhitneyu(
                bootstrap.loc[bootstrap[domain], "o/e"],
                bootstrap.loc[~bootstrap[domain], "o/e"],
                alternative="less",
            )
            # plt.title(f'p={pvalue}')
            medians = bootstrap.groupby(by=domain)["o/e"].median()
            pvalues[domain] = pvalue
            diff[domain] = medians[True] - medians[False]
        except Exception as e:
            print(e)
        plt.show()

    pd.Series(pvalues).to_csv(indir / f"output/variants_analysis/{rbp}.oe_pvalues.csv")
    pd.Series(diff).to_csv(indir / f"output/variants_analysis/{rbp}.oe_diff.csv")
    roulette.to_csv(indir / f"output/variants_analysis/{rbp}.raw_data.csv")
