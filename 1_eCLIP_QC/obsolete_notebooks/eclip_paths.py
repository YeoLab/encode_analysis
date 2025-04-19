encore_path = (
    "/tscc/projects/ps-yeolab5/rbp-portal/encore/eclip/Skipper/bb63a25/v2/output/"
)
encore2_path = (
    "/tscc/projects/ps-yeolab5/rbp-portal/encore2/eclip/Skipper/bb63a25/v1/output/"
)
# encode_path='/projects/ps-yeolab5/rbp-portal/encode3/eclip/Skipper/bb63a25/encode_v1/output'
failed_path = "/projects/ps-yeolab5/rbp-portal/encode3/eclip/Skipper/bb63a25/encode_failed_v1/output/"

encode_path = (
    "/projects/ps-yeolab5/rbp-portal/encode3/eclip/Skipper/bb63a25/encode_v2/output"
)

k562_window = "/projects/ps-yeolab4/software/skipper/bb63a25/bin/skipper/annotations/gencode.v40.annotation.k562_totalrna.gt1.tiled_partition.features.tsv.gz"
hepg2_window = "/projects/ps-yeolab4/software/skipper/bb63a25/bin/skipper/annotations/gencode.v40.annotation.hepg2_totalrna.gt1.tiled_partition.features.tsv.gz"
repeat_window = "/projects/ps-yeolab4/software/skipper/bb63a25/bin/skipper/annotations/repeatmasker.grch38.tsv.gz"
blacklist = "/projects/ps-yeolab4/software/skipper/bb63a25/bin/skipper/annotations/encode3_eclip_blacklist.bed"

# manifest
# failed /projects/ps-yeolab5/encode/processing/rerun_failed/ the K562 manifest uses HepG2 windows
# /projects/ps-yeolab5/encore/processing/
from pathlib import Path

outdir = Path("/home/hsher/scratch/0_eCLIP_QC")
