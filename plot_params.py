from pathlib import Path
import matplotlib.pyplot as plt

try:
    plt.style.use("seaborn-ticks")
except:
    plt.style.use("seaborn-v0_8-ticks")
import seaborn as sns

plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["image.cmap"] = "Dark2"
plt.rcParams["axes.prop_cycle"] = plt.cycler(color=plt.cm.Dark2.colors)

figdir = Path("/tscc/nfs/home/hsher/scratch/encode_fig/")
# tabledir=Path('/tscc/nfs/home/hsher/ps-yeolab5/ENCODE_paper_tables')
tabledir = (Path(__file__).parent.resolve()) / "tables"
supp_tabledir = Path("/tscc/nfs/home/hsher/scratch/encode_supp_table/")
