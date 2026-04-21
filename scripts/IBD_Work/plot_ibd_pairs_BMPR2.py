"""
plot_ibd_pairs.py
-----------------
Plots IBD status across chromosome 2 for sibling pairs, using output from
IBIS

For each pair in the sib-pair list, produces a figure with a single
chromosome track (IBIS), coloured by IBD state:
    IBD2 = red
    IBD1 = blue
    IBD0 = grey

"""

import os
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.backends.backend_pdf import PdfPages

#BMPR2 gene interval on hg38 chr2
BMPR2_START = 202_376_327
BMPR2_END = 202_567_749

#Plot settings
FIG_WIDTH = 2.25
FIG_HEIGHT = 1.125
DPI       = 300

#Set plot colors for IBD0, IBD1, and IBD2 segments
COL = {"IBD2": "#B85C38", "IBD1": "#5B8DB8", "IBD0": "#F1EFE8"}

#I/O helpers
def load_ibis(path: str) -> pd.DataFrame:
    """Load IBIS .seg file (no header)."""
    col_names = [
        "sample1", "sample2", "chrom",
        "phys_start_pos", "phys_end_pos", "IBD_type",
        "genetic_start_pos", "genetic_end_pos",
        "genetic_seg_length", "marker_count",
        "error_count", "error_density",
    ]
    df = pd.read_csv(path, sep="\t", header=None, names=col_names)
    df = df[df["chrom"] == 2].copy()
    return df


def load_pairs(path: str) -> list[tuple[str, str]]:
    """Load sib-pair list (tab-delimited, header: Sib1 / Sib2)."""
    df = pd.read_csv(path, sep="\t")
    return list(zip(df["Sib1"].astype(str), df["Sib2"].astype(str)))


def load_chr2_bounds(path: str) -> tuple[int, int]:
    """Return (chr2_start, chr2_end) physical positions from the gmap file."""
    df = pd.read_csv(path, sep="\t")
    pos = df["Position(bp)"]
    return int(pos.iloc[0]), int(pos.iloc[-1])


#Pair filtering
def filter_ibis_pair(df: pd.DataFrame, s1: str, s2: str) -> pd.DataFrame:
    """Return IBIS rows for a given pair (order-insensitive)."""
    mask = (
        ((df["sample1"] == s1) & (df["sample2"] == s2)) |
        ((df["sample1"] == s2) & (df["sample2"] == s1))
    )
    return df[mask].copy()



#IBD interval builders
def merge_segments(
    segments: list[tuple[int, int]],
    chr_start: int,
    chr_end: int,
    ibd_type: str,
) -> list[tuple[int, int, str]]:
    """
    Merge overlapping/adjacent segments of one IBD type, clamped to chr bounds.
    Returns (start, end, ibd_type) tuples. Gaps are NOT filled here.
    """
    if not segments:
        return []
    segs = sorted(segments)
    merged = [list(segs[0])]
    for s, e in segs[1:]:
        if s <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], e)
        else:
            merged.append([s, e])
    return [
        (max(s, chr_start), min(e, chr_end), ibd_type)
        for s, e in merged
    ]


def ibis_to_ibd_intervals(
    pair_df: pd.DataFrame,
    chr_start: int,
    chr_end: int,
) -> list[tuple[int, int, str]]:
    """
    Convert IBIS segments into IBD0/IBD1/IBD2 intervals.
    IBIS explicitly labels IBD1 or IBD2; gaps become IBD0.
    """
    if pair_df.empty:
        return [(chr_start, chr_end, "IBD0")]

    ibd1_segs = merge_segments(
        [(int(r.phys_start_pos), int(r.phys_end_pos))
         for _, r in pair_df[pair_df["IBD_type"] == "IBD1"].iterrows()],
        chr_start, chr_end, "IBD1",
    )
    ibd2_segs = merge_segments(
        [(int(r.phys_start_pos), int(r.phys_end_pos))
         for _, r in pair_df[pair_df["IBD_type"] == "IBD2"].iterrows()],
        chr_start, chr_end, "IBD2",
    )

    all_segs = sorted(ibd1_segs + ibd2_segs, key=lambda x: x[0])

    # Fill gaps with IBD0
    filled: list[tuple[int, int, str]] = []
    cursor = chr_start
    for s, e, st in all_segs:
        if s > cursor:
            filled.append((cursor, s, "IBD0"))
        filled.append((s, e, st))
        cursor = e
    if cursor < chr_end:
        filled.append((cursor, chr_end, "IBD0"))

    return filled



#Plotting
def draw_track(
    ax: plt.Axes,
    intervals: list[tuple[int, int, str]],
    chr_start: int,
    chr_end: int,
    track_label: str,
) -> None:
    """Draw one IBD track with coloured bars and the BMPR2 marker."""
    ax.set_xlim(chr_start, chr_end)
    ax.set_ylim(0, 1)

    #IBD coloured bars
    for s, e, state in intervals:
        ax.barh(
            y=0.5, width=e - s, left=s, height=0.7,
            color=COL[state], linewidth=0,
        )

    #BMPR2 marker as a thick black line at the start position
    ax.axvline(
        BMPR2_START,
        color="black", linewidth=0.5, zorder=3,
    )

    #Track label above the bars on the left
    x_pad = (chr_end - chr_start) * 0.01
    ax.text(
        chr_start + x_pad, 0.85, track_label,
        fontsize=4, va="bottom", ha="left", color="black",
    )
    ax.set_yticks([])
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.spines["bottom"].set_visible(False)
    ax.set_xticks([])


def plot_pair(
    s1: str,
    s2: str,
    ibis_intervals: list[tuple[int, int, str]],
    chr_start: int,
    chr_end: int,
) -> plt.Figure:
    """Create a single-track IBD figure for one sib pair."""
    def track_label_with_ibd2(
        base_label: str,
        intervals: list[tuple[int, int, str]],
    ) -> str:
        for s, e, state in intervals:
            if state == "IBD2" and s <= BMPR2_START <= e:
                return f"{base_label} {s}-{e}"
        return base_label

    fig, ax = plt.subplots(
        nrows=1, ncols=1,
        figsize=(FIG_WIDTH, FIG_HEIGHT),
        gridspec_kw={"hspace": 0.05},
    )

    draw_track(
        ax, ibis_intervals, chr_start, chr_end,
        track_label_with_ibd2("IBIS", ibis_intervals),
    )

    #x-axis ticks on bottom track only
    ax.spines["bottom"].set_visible(True)
    ax.spines["bottom"].set_linewidth(0.5)
    #Ticks every 25 Mb through chr_end, plus chr_start/chr_end if needed
    x_ticks = list(range(25_000_000, chr_end + 1, 25_000_000))
    if chr_start not in x_ticks:
        x_ticks = [chr_start] + x_ticks
    if chr_end not in x_ticks:
        x_ticks.append(chr_end)
    x_ticks = sorted(set(x_ticks))
    ax.set_xticks(x_ticks)
    ax.tick_params(axis="x", width=0.5)
    ax.set_xticklabels(
        [f"{int(t / 1e6)}" for t in x_ticks],
        fontsize=3,
    )
    ax.set_xlabel("chr2 position (mb, hg38)", fontsize=3)


    return fig

#Main
def main() -> None:
    matplotlib.rcParams["font.family"] = "Arial"

    #File paths (relative to this script's location)
    _repo_root = Path(__file__).resolve().parent.parent.parent
    ibis_file  = str(_repo_root / "data" / "BMPR2_IBIS_Outputs" / "BMPR2_CE_cohort_final_filtered_chr2_noFamInfo_IBIS.seg")
    pairs_file = str(_repo_root / "data" / "BMPR2_IBD_Plotting_Aux_Files" / "BMPR2_Sib_Pair.txt")
    gmap_file  = str(_repo_root / "data" / "BMPR2_IBD_Plotting_Aux_Files" / "chr2.b38.gmap.ibis")
    outdir     = str(_repo_root / "results" / "BMPR2_IBIS_Plotting_Output")

    os.makedirs(outdir, exist_ok=True)

    print("Loading data...")
    ibis_df        = load_ibis(ibis_file)
    pairs          = load_pairs(pairs_file)
    chr_start, chr_end = load_chr2_bounds(gmap_file)

    print(f"  chr2 span      : {chr_start:,} – {chr_end:,} bp")
    print(f"  BMPR2 interval  : {BMPR2_START:,} – {BMPR2_END:,} bp")
    print(f"  IBIS rows      : {len(ibis_df):,}")
    print(f"  Pairs to plot  : {len(pairs)}")
    print()

    combined_pdf_path = os.path.join(outdir, "all_pairs_IBD.pdf")
    pdf = None

    try:
        for s1, s2 in pairs:
            print(f"  Plotting {s1} vs {s2} ...", end=" ", flush=True)

            ibis_pair   = filter_ibis_pair(ibis_df, s1, s2)

            if ibis_pair.empty:
                print("WARNING: no data found — skipping.")
                continue

            ibis_intervals   = ibis_to_ibd_intervals(ibis_pair, chr_start, chr_end)

            fig = plot_pair(
                s1, s2,
                ibis_intervals,
                chr_start, chr_end,
            )

            #Individual PDF per pair
            ind_path = os.path.join(outdir, f"{s1}_vs_{s2}_IBD.pdf")
            fig.savefig(ind_path, dpi=DPI, bbox_inches="tight")

            #Append to combined PDF
            if pdf is None:
                pdf = PdfPages(combined_pdf_path)
            pdf.savefig(fig, dpi=DPI, bbox_inches="tight")

            plt.close(fig)
            print("done.")
    finally:
        if pdf is not None:
            pdf.close()

    print(f"\nAll done.")
    if pdf is not None:
        print(f"  Combined PDF : {combined_pdf_path}")
    else:
        print("  Combined PDF : not created (no plots).")
    print(f"  Individual   : {outdir}/")


if __name__ == "__main__":
    main()
