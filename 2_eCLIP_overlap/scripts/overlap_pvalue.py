# sampling
from itertools import chain
import pandas as pd
import numpy as np
import sys


def make_bg(exp2name, exp1, exp2):
    cnt = pd.Series(
        chain(*[exp2name[e] for e in list(exp2name) if e != exp1 and e != exp2])
    ).value_counts()

    return cnt / cnt.sum()


def percentile_rank(value, data):
    data = np.array(data)
    return np.mean(data <= value)


def overlap_pvalue_fast(exp2name, exp1, exp2, n_iter=100):
    e1 = exp2name[exp1]
    e2 = exp2name[exp2]
    e2_size = len(e2)
    bg = make_bg(exp2name, exp1, exp2)
    names = bg.index.tolist()
    probs = bg.values.tolist()

    n_overlap = len(e2.intersection(e1))

    null_cnt = []
    for _i in range(n_iter):
        sampled = np.random.choice(a=names, p=probs, size=e2_size, replace=False)
        n_overlap_null = len(set(sampled).intersection(e1))
        null_cnt.append(n_overlap_null)
    percentile = percentile_rank(n_overlap, null_cnt)
    return 1 - percentile, n_overlap, np.mean(null_cnt), null_cnt


def compute_combination_chunks(data, combination, outf, peak_cnt):
    stat = []

    for exp1, exp2 in combination:
        if peak_cnt[exp1] < peak_cnt[exp2]:
            p, n_overlap, null_overlap, _ = overlap_pvalue_fast(exp2name, exp2, exp1)
        else:
            p, n_overlap, null_overlap, _ = overlap_pvalue_fast(exp2name, exp1, exp2)
        stat.append([exp1, exp2, n_overlap, p, null_overlap])

    stat = pd.DataFrame(
        stat,
        columns=[
            "Experiment1",
            "Experiment2",
            "n_overlap",
            "p-value",
            "null_overlap",
        ],
    )
    stat["fold"] = stat["n_overlap"] / stat["null_overlap"]
    stat.to_csv(outf, index=False)


if __name__ == "__main__":
    # python scripts/compute_overlap_pvalue.py \
    #         {input.windows} \
    #         {input.chunk} \
    #         {output}
    data = pd.read_csv(sys.argv[1], sep="\t", index_col=0)
    peak_cnt = data["Experiment"].value_counts()
    exp2name = {k: set(v["name"]) for k, v in data.groupby("Experiment")}
    chunk = pd.read_csv(sys.argv[2], sep=",", index_col=0)
    # make chunk into list()
    chunk = [chunk.loc[i].tolist() for i in chunk.index]
    compute_combination_chunks(data, chunk, sys.argv[3], peak_cnt)
