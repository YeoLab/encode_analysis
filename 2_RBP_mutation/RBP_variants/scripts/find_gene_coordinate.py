from pybedtools import BedTool
import sys
import pandas as pd

if __name__ == "__main__":
    gff = BedTool(sys.argv[1])
    rbp = sys.argv[2]
    outbed = sys.argv[3]

    coords = gff.filter(lambda r: r.attrs["gene_name"] == rbp and r[2] == "gene")[0]

    with open(outbed, "w") as f:
        f.write(
            "\t".join(coords.chrom, coords.start, coords.end, rbp, 0, coords.strand)
        )
