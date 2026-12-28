from snakemake.script import snakemake
import pandas as pd
from pycirclize import Circos
from matplotlib.patches import Patch
from collections import OrderedDict

from plot_style import (
    BASE_FONT_SIZE,
    SMALL_FONT_SIZE,
    TITLE_FONT_SIZE,
    apply_matplotlib_style,
    multiline_organism_name,
)

apply_matplotlib_style()

OUTER_TRACK_RADIUS = 95
INNER_TRACK_RADIUS = 20
SECTOR_LABEL_RADIUS = 108

def load_gene_coverage_df():
    cols = ["contig", "start", "end", "n_feature", "n_base", "window_size", "coverage"]
    df = pd.read_csv(snakemake.input.gene, sep="\t", header=None, names=cols, dtype={"contig": str}, keep_default_na=False)
    return df[["contig", "start", "end", "n_feature"]].rename(columns={"n_feature": "count"})

def load_repeat_coverage_df(repeat_class):
    cols = ["contig", "start", "end", "n_feature", "n_base", "window_size", "coverage"]
    df = pd.read_csv(snakemake.input[repeat_class], sep="\t", header=None, names=cols, dtype={"contig": str}, keep_default_na=False)
    return df[["contig", "start", "end", "n_feature"]].rename(columns={"n_feature": "count"})

def load_tidk_df():
    df = pd.read_csv(snakemake.input.tidk, sep="\t", dtype={"id": str}, keep_default_na=False)
    df = df.rename(columns={"id": "contig"})
    window_size = df["window"][0]
    df["end"] = df["window"]
    df["start"] = (df["end"] - 1) // window_size * window_size
    df["count"] = df["forward_repeat_number"] + df["reverse_repeat_number"]
    return df[["contig", "start", "end", "count"]]

def load_track_df(track_cfg):
    track_id = track_cfg["id"]
    if track_id == "gene":
        return load_gene_coverage_df()
    if track_id in {"LTR", "Copia", "Gypsy", "LINE", "SINE", "DNA_transposon", "satellite"}:
        return load_repeat_coverage_df(track_id)
    if track_id == "tidk":
        return load_tidk_df()
    raise ValueError(f"Unsupported track id: {track_id}")

def track_height(
    idx,
    n_tracks,
    outer_r=OUTER_TRACK_RADIUS,
    inner_r=INNER_TRACK_RADIUS,
):
    height = (outer_r - inner_r) / n_tracks
    r2 = outer_r - idx * height
    r1 = r2 - height * 0.9
    return r1, r2

def add_hist_track_for_df(circos, coverage_df, track_cfg, idx, n_tracks, y_max_global=None, gap_name="__gap__"):
    r1, r2 = track_height(idx, n_tracks)
    
    if y_max_global is None:
        all_y_for_track = coverage_df["count"].to_numpy()
        if len(all_y_for_track) > 0:
            y_max_global = max(1, max(all_y_for_track) * 1.1)
        else:
            y_max_global = 1
    
    for sector in circos.sectors:
        track = sector.add_track((r1, r2))
        if sector.name == gap_name:
            track.axis(fc="none", ec="none")
            track.text(str(idx + 1), x=sector.size * 0.5, r=(r1 + r2) / 2, size=BASE_FONT_SIZE, orientation="horizontal")
            continue
        track.axis(fc="none", ec="none")
        coverage_contig_df = coverage_df[coverage_df["contig"] == sector.name]
        x = ((coverage_contig_df["start"] + coverage_contig_df["end"]) / 2).to_numpy()
        y = coverage_contig_df["count"].to_numpy()
        track.fill_between(x, y, color=track_cfg["color"], linewidth=0.1, alpha=0.7, vmin=0, vmax=y_max_global)
        if idx == 0:
            track.xticks_by_interval(interval=snakemake.config["circos_plot_x_minor_tick_interval"], outer=True, show_bottom_line=False, show_endlabel=False, label_formatter=lambda x: "", tick_length=0.5)
            track.xticks_by_interval(interval=snakemake.config["circos_plot_x_major_tick_interval"], outer=True, show_bottom_line=False, show_endlabel=True, label_formatter=lambda x: f"{int(x/1_000_000)} Mb", label_size=SMALL_FONT_SIZE, tick_length=1, label_orientation="vertical")

contig_df = pd.read_csv(snakemake.input.contig, sep="\t", header=None, names=["contig", "length"], dtype={"contig": str}, keep_default_na=False)
if contig_df.empty:
    raise ValueError("No contigs to plot. Check min_long_contig_length.")

gap_name = "__gap__"
gap_frac = 0.01
total_len = int(contig_df["length"].sum())
gap_len = max(1, int(total_len * gap_frac))

base_sectors = OrderedDict(zip(contig_df["contig"], contig_df["length"]))
sectors = OrderedDict(base_sectors)
sectors[gap_name] = gap_len

circos = Circos(sectors, space=1)
circos.text(
    multiline_organism_name(snakemake.wildcards.assembly_name),
    size=TITLE_FONT_SIZE,
    fontstyle="italic",
    fontweight="bold",
)
for sector in circos.sectors:
    if sector.name == gap_name:
        continue
    sector.text(
        sector.name,
        r=SECTOR_LABEL_RADIUS,
        size=BASE_FONT_SIZE,
        orientation="vertical",
    )

circos_tracks = [track for track in snakemake.config["circos_plot_tracks"]]
n_tracks = len(circos_tracks)

track_y_max = {}
for track_cfg in circos_tracks:
    coverage_df = load_track_df(track_cfg)
    all_y_for_track = coverage_df["count"].to_numpy()
    if len(all_y_for_track) > 0:
        track_y_max[track_cfg["id"]] = max(1, max(all_y_for_track) * 1.1)
    else:
        track_y_max[track_cfg["id"]] = 1

for idx, track_cfg in enumerate(circos_tracks):
    coverage_df = load_track_df(track_cfg)
    add_hist_track_for_df(circos, coverage_df, track_cfg, idx, n_tracks, y_max_global=track_y_max[track_cfg["id"]], gap_name=gap_name)

fig = circos.plotfig()
legend_handles = [Patch(facecolor=track_cfg["color"], edgecolor="none", alpha=0.7) for track_cfg in circos_tracks]
legend_labels = [f"{idx + 1}. {track_cfg['label']}" for idx, track_cfg in enumerate(circos_tracks)]
fig.legend(handles=legend_handles, labels=legend_labels, loc="lower left", fontsize=BASE_FONT_SIZE, frameon=False, labelcolor="black")

fig.savefig(snakemake.output[0], dpi=300, bbox_inches="tight")
