from pathlib import Path
import pandas as pd
from scipy.stats import mannwhitneyu
import seaborn as sns
import matplotlib.pyplot as plt
import sys
import numpy as np
import warnings

if __name__ == "__main__":
    rbp = sys.argv[1]
    indir = Path(sys.argv[2])
    cID = sys.argv[3]  # hydra_uniprot_id

    # read alphamissense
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

    alpha["aa_pos"] = alpha["protein_variant"].apply(lambda x: int(x[1:-1]))
    if alpha.empty:
        warnings.warn("No AlphaMissense Outputs")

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

    # add domain annotation
    for index, row in rbd.iterrows():
        alpha.loc[
            (alpha["aa_pos"] >= row["protein_start"])
            & (alpha["aa_pos"] <= row["protein_end"]),
            row["Domain name"],
        ] = True

        alpha[row["Domain name"]].fillna(False, inplace=True)

    # add occlusion map
    alpha["occlusion_score"] = alpha["aa_pos"].map(
        occl_map.set_index("center_pos")[
            "avg_zscore_deltaSVM_deltaDNN_deltaProteinBERT"
        ]
    )
    alpha["occlusion_score_bins"] = pd.cut(
        alpha["occlusion_score"],
        bins=[-np.inf, 0, np.inf],
        labels=["Occlusion Score <0", "Occlusion Score >0"],
    )

    alpha.to_csv(indir / f"output/variants_analysis/{rbp}.alphamissense_raw_data.csv")

    pvalues = {}
    oe_diff = {}
    for domain in rbd["Domain name"].unique():
        # sns.violinplot(data = alpha, x = domain, y = 'am_pathogenicity')
        try:
            _, pvalue = mannwhitneyu(
                alpha.loc[alpha[domain], "am_pathogenicity"],
                alpha.loc[~alpha[domain], "am_pathogenicity"],
                alternative="greater",
            )
            plt.title(f"p={pvalue}")
            pvalues[domain] = pvalue
        except Exception as e:
            print(e)
        # plt.show()

    # test hydra
    _, pvalue = mannwhitneyu(
        alpha.loc[
            alpha["occlusion_score_bins"] == "Occlusion Score <0", "am_pathogenicity"
        ],
        alpha.loc[
            alpha["occlusion_score_bins"] == "Occlusion Score >0", "am_pathogenicity"
        ],
        alternative="greater",
    )

    pd.Series(pvalues).to_csv(
        indir / f"output/variants_analysis/{rbp}.alphamissense_pvalues.csv"
    )
