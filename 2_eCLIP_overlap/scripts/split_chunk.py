import pandas as pd
import numpy as np
from itertools import combinations
from pathlib import Path

files = list(
    Path("/tscc/projects/ps-yeolab5/rbp-portal/").glob(
        "enco*/eclip/Skipper/1.99.0/*/output/reproducible_enriched_windows/*.reproducible_enriched_windows.tsv.gz"
    )
)


reproducible_windows = []
for f in files:
    try:
        od = pd.read_csv(f, sep="\t")
        od["Experiment"] = f.name.split(".")[0]
        od["Cell"] = "K562" if "K562" in f.name else "HepG2"
        reproducible_windows.append(od)
    except Exception as e:
        print(e, f)
reproducible_windows = pd.concat(reproducible_windows, axis=0)


def split_combinations(to_consider, n_cpu):
    combs = list(combinations(to_consider, 2))
    chunks = np.array_split(combs, n_cpu)
    return [chunk.tolist() for chunk in chunks]


n_cpu = 1000
# save reproducible_windows by cell line, one csv per cell line
for name, group in reproducible_windows.groupby(by="Cell"):
    group.to_csv(
        f"output/{name}/reproducible_enriched_windows.tsv.gz",
        sep="\t",
        index=False,
        compression="gzip",
    )
    # also make chunks
    chunks = split_combinations(group["Experiment"].unique().tolist(), n_cpu)
    # save to file
    for i, c in enumerate(chunks):
        pd.DataFrame(c).to_csv(f"output/{name}/chunk/{i}.csv")
