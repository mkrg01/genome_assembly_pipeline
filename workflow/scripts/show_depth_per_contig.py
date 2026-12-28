import argparse
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

from plot_style import apply_matplotlib_style

apply_matplotlib_style()

parser = argparse.ArgumentParser(description="Extract target contig read depth and generate plot.")
parser.add_argument("--mapping_tsv", type=Path, required=True, help="")
parser.add_argument("--contig_names", type=Path, required=True, help="")
parser.add_argument("--outdir", type=Path, required=True, help="")
parser.add_argument("--prefix", type=Path, required=True, help="")
args = parser.parse_args()

with open(args.contig_names, "r") as f:
    contig_name_list = [line.strip() for line in f.readlines()]
contig_df = pd.read_csv(args.mapping_tsv, sep="\t", dtype={"#rname": str}, keep_default_na=False)
contig_df = contig_df[contig_df["#rname"].isin(contig_name_list)]
contig_df["length"] = contig_df["endpos"] - contig_df["startpos"] + 1

args.outdir.mkdir(parents=True, exist_ok=True)

contig_df.to_csv(args.outdir / f"{args.prefix}_contig_info.tsv", sep="\t", index=False)

fig, ax = plt.subplots()
if contig_df.empty:
    if contig_name_list:
        raise ValueError("None of the requested contig IDs match the depth table")
    ax.text(0.5, 0.5, "No contigs selected", ha="center", va="center")
    ax.set_axis_off()
else:
    ax.scatter(contig_df["length"], contig_df["meandepth"], alpha=0.5, color='black')
    rough_average_depth = sum(contig_df["meandepth"] * contig_df["length"]) / sum(contig_df["length"])
    ax.axhline(rough_average_depth, color='red', linestyle='dashed', linewidth=1, label=f'Average depth: {rough_average_depth:.0f}×')
    ax.legend()
    ax.set_xscale("log")
ax.set_xlabel("Contig length (bp)")
ax.set_ylabel("Read depth (×)")
plt.savefig(args.outdir / f"{args.prefix}_contig_depth.pdf", dpi=300)
plt.close()
