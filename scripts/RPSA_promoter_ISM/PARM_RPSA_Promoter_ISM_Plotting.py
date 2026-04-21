import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib import colors
import seaborn as sns
import sys
import logomaker
from pathlib import Path

def get_one_hot(
    Seqs: list, L_max: int, padding: str = "middle", padding_value: int = 0
):
    """
    Transform list of sequences to one hot.

    Parameters
    ----------
    Seqs : list
        List of string sequences. This should be a list even if there's only one sequence.
    L_max : int
        Max length of sequences. Sequences smaller than this will be padded.
    padding : str
        Padding type. Options are 'middle', 'right', 'left'.
    padding_value : int
        Value to pad the sequences.

    Returns
    -------
    X_OneHot : np.array
        One-hot enconded array with shape (samples, L_max, 4).

    Examples
    --------
    >>> get_one_hot(["ATCG"], 600)
    """
    
    
    
    # Define nucleotide to vector
    letter2vector = {
        "A": np.array([1.0, 0.0, 0.0, 0.0]),
        "C": np.array([0.0, 1.0, 0.0, 0.0]),
        "G": np.array([0.0, 0.0, 1.0, 0.0]),
        "T": np.array([0.0, 0.0, 0.0, 1.0]),
        "N": np.array([0.0, 0.0, 0.0, 0.0]),
    }

    # get On Hot Encoding
    X_OneHot = []
    for seq in Seqs:

        x = np.array([letter2vector[s] for s in seq])
        diff = L_max - x.shape[0]
        pw = (L_max - x.shape[0]) / 2
        PW = [int(np.ceil(pw)), int(np.floor(pw))]

        if padding == "middle":

            X_OneHot.append(np.pad(x, [PW, [0, 0]], constant_values=padding_value))

        elif padding == "right":
            X_OneHot.append(
                np.pad(x, [[0, diff], [0, 0]], constant_values=padding_value)
            )

        elif padding == "left":
            X_OneHot.append(
                np.pad(x, [[diff, 0], [0, 0]], constant_values=padding_value)
            )

        else:
            sys.exit(f"Error: Padding option not recognised: {padding}")

    X_OneHot = np.array(X_OneHot)

    return X_OneHot

def plot_logo(
    matrix,
    ax_name,
    ylabel : str,
    colors_base : int = False,
    highlight_position : int = False,
    fontsize : int = 7,
    fontname : str = "Arial",
    attribution_range : list = None
):
    """
    Make plot given axis of DNA sequence importance. This plots the logo of the sequence.

    Parameters
    ----------
    matrix : np.array
        Importance matrix of sequence.
    ax_name : matplotlib.axis
        Axis that the logo should be plot.
    ylabel : str
        Label of the y-axis.
    colors_base : int
        If True use Vini's colors.
    highlight_position : int
        Position to highlight in the logo.
    fontsize : str
        Fontsize of the plot.
    max_lim : int
        Maximum limit of the plot.
    min_lim : int
        Minimum limit of the plot.

    Examples
    --------
    >>> plot_logo(matrix, ax_name, "ylabel", False, False, "medium", False, False)
    """
    
    
    tf_mut_score_plot = pd.DataFrame(np.transpose(matrix), columns=["A", "C", "G", "T"])

    if colors_base:
        color_scheme = {
            "A": colors.to_rgb("#00811C"),  # green
            "C": colors.to_rgb("#2000C7"),  # blue
            "G": colors.to_rgb("#FFB32C"),  # yeellow
            "T": colors.to_rgb("#D00001"), # red
        }  

        crp_logo = logomaker.Logo(
            tf_mut_score_plot, ax=ax_name, color_scheme=color_scheme, baseline_width=1
        )

    else:
        crp_logo = logomaker.Logo(tf_mut_score_plot, ax=ax_name, baseline_width=1)

    if highlight_position is not False:
        crp_logo.highlight_position(p=highlight_position, color="gold", alpha=0.5)

    crp_logo.style_spines(visible=False)
    crp_logo.style_spines(spines=["left"], visible=True)
    crp_logo.ax.set_ylabel(ylabel, labelpad=-1, fontsize=fontsize, fontname=fontname)
    crp_logo.ax.tick_params(labelsize=fontsize)
    for label in crp_logo.ax.get_yticklabels():
        label.set_fontname(fontname)
    for label in crp_logo.ax.get_xticklabels():
        label.set_fontname(fontname)

    if attribution_range is not None:
        crp_logo.ax.set_ylim(attribution_range[0], attribution_range[1])

    crp_logo.ax.set_xticks([])

    return crp_logo

def plot_mutagenesis(
    mutagenesis_df,
    seq,
    TSS_position=0,
    #PFM_hocomoco_dict=False,
    #ICT_hocomoco_dict=False,
    output_file=False,
    promoter_name="",
    return_fig=False,
    cutoff=0.7,
    title="",
    hits=None,
    model=None,
    attribution_range=None,
    min_relative_attribution=0.15,
):
    """
    Args:
        mutagenesis_df (pd.DataFrame) It should be a dataframe with columns called "pos" (= position in the genome), 'A', 'C', 'G', 'T' --> These columns indicate the effect of the mutation in terms of REF-ALT

        seq: (str) String containg the sequence of the fragment, should be same length as dataframe.

        promoter_name: (str) Name of the promoter or region studied --> Used in the title
        chr: (str) Chromosome used e.g. chr2 --> Just used to add information in x-axis
        strand: (str) Either '-' or '+'
        title: (str) If necessary, add extra information to add in the title.

        PFM_hocomoco_dict: (dict) PFM dictionary to do motif scanning
        ICT_hocomoco_dict: (dict) ICT dictionary to do motif scanning

        output_file: (str) If not False, name of the figure file to be saved. Extension determines the type of figure.

        TSS_position: (int) Position of the TSS, in this way the x-axis will be relative position, and the TSS will be highlited.
        return_fig: (bool) If not False, it will return the fig object of matplotlib instead of plotting or saving plot.

        cutoff: (float) PCC cutoff to do motif scanning similarity (default 0.3).

    """
   
    pos = pd.Series(list(range(len(seq))))
    strand = "+"
    if strand == "-":
        relative = pos - TSS_position
    elif strand == "+":
        relative = -(pos - TSS_position)
   
    mutagenesis_df["rel"] = relative

    plot_promoter = mutagenesis_df[["A", "C", "G", "T"]]

    if TSS_position != 0:
        highlight_position = int(np.where(relative == 0)[0][0])
    else:
        highlight_position = False

    # The x-labels will be the relative position and the absolute
    if TSS_position != 0:
        plot_promoter.index = (
            relative.astype(str) + "\n" + mutagenesis_df.pos.astype(str)
        )
    else:
        plot_promoter.index = relative.astype(str)

    onehot_seq = get_one_hot(["".join(seq)], L_max=len(seq))[0]

    annotation_font = "Arial"
    annotation_size = 24

    fig, ax = plt.subplots(
        figsize=(40, 7),
        nrows=3,
        ncols=1,
        gridspec_kw={"height_ratios": [1, 3, 4]},
    )
    plt.subplots_adjust(wspace=0.001)

    ############ First row plot is the DNA sequence

    ##Add arrow where TSS is
    if TSS_position != 0:
        ax[0, 0].annotate(
            "",
            xy=(highlight_position + 4, 2),
            xytext=(highlight_position, 1),
            arrowprops=dict(
                arrowstyle="->",
                linewidth=1,
                connectionstyle="angle,angleA=90,angleB=180,rad=0",
            ),
            annotation_clip=False,
        )
        # ax[0,0].annotate("", xy=(highlight_position, 1), xytext=(highlight_position, 2), arrowprops=dict(arrowstyle="-", linewidth=1), annotation_clip=False)

    plot_logo(
        np.transpose(onehot_seq),
        ax_name=ax[0],
        ylabel="",
        colors_base=True,
        highlight_position=highlight_position,
        fontsize=annotation_size,
        fontname=annotation_font,
    )
    
    ax[0].set_title(
        f"{promoter_name}  {title}", fontsize=annotation_size, fontname=annotation_font
    )
    #remove y-axis info from this row
    ax[0].yaxis.set_tick_params(labelleft=False)
    ax[0].set_yticks([])

    ########### Third row plot is the heatmap

    # In case there are NaNs
    mask = plot_promoter.T.isnull()
    if attribution_range is not None:  # If limits are defined set them in heatmap
        _ = sns.heatmap(
            plot_promoter.T,
            ax=ax[2],
            cmap="RdBu",
            center=0,
            xticklabels=10,
            cbar=False,
            vmin=attribution_range[0],
            vmax=attribution_range[1],
            mask=mask,
        )

    else:  # Otherwise take the minimal and maximal values
        _ = sns.heatmap(
            plot_promoter.T,
            ax=ax[2],
            cmap="RdBu",
            center=0,
            xticklabels=10,
            cbar=False,
            vmin=plot_promoter.min(axis=None),
            vmax=plot_promoter.max(axis=None),
            mask=mask,
        )

    ax[2].set_ylabel(f"")
    ax[2].set_xlabel(
        f"Position (bp)", fontsize=annotation_size, fontname=annotation_font
    )
    ax[2].tick_params(labelsize=annotation_size)
    for label in ax[2].get_xticklabels() + ax[2].get_yticklabels():
        label.set_fontname(annotation_font)

    # now compute the average importance for each nucleotide in the reference sequnece
    vector_importance = plot_promoter.mean(axis=1, skipna=True)
    # If any nt is NaN, it's because all the measurements where NaN, in that case we fill it with 0
    # if vector_importance.isna().any(): vector_importance = vector_importance.fillna(0)

    attribution_real = np.transpose(onehot_seq * np.expand_dims(vector_importance, 1))

   
    ###########  2nd row is the variant effect
    plot_logo(
        attribution_real,
        ax_name=ax[1],
        ylabel="Variant effect\n(REF-mean(ALT))",
        colors_base=True,
        highlight_position=highlight_position,
        attribution_range=attribution_range,
        fontsize=annotation_size,
        fontname=annotation_font,
    )
    variant_ylabel_y = 0.85
    variant_ylabel_x = -0.01
    ax[1].yaxis.set_label_coords(variant_ylabel_x, variant_ylabel_y)

    colorbar_pad = 0.005
    cb = fig.colorbar(
        ax[2].get_children()[0],
        ax=ax[2],
        orientation="vertical",
        fraction=0.02,
        pad=colorbar_pad,
    )
    cb.set_label(
        "Variant effect\n(REF-ALT)", fontsize=annotation_size, fontname=annotation_font
    )
    cb.ax.tick_params(labelsize=annotation_size)
    for label in cb.ax.get_yticklabels():
        label.set_fontname(annotation_font)

    # If you want return the axis and fig
    if return_fig == True:
        return (fig, ax)

    if output_file is False:
        plt.show()
    else:
        plt.savefig(output_file, bbox_inches="tight")

#RPSA promoter sequence
seq = "CTCCGGCTCCGCCCTTCTTCCGCTCGACTTTCTTTGCCATTGGCTGACAACGGAGTACATAAGGACGTCATTTCCTGCCGCCTGTCTTTTC"

_repo_root = Path(__file__).resolve().parent.parent.parent
parm_dir   = _repo_root / 'results' / 'PARM_ISM_Output'
plots_dir  = parm_dir / 'plots'
plots_dir.mkdir(parents=True, exist_ok=True)

CELL_LINES = ['K562', 'AGS', 'HAP1', 'HCT116', 'HEK293', 'HepG2', 'LNCaP', 'MCF7', 'U2OS']

for cell_line in CELL_LINES:
    cell_dir = parm_dir / f'RPSA_promoter_ISM_{cell_line}'
    matches = list(cell_dir.glob('**/mutagenesis_*.txt.gz'))
    if not matches:
        print(f"Warning: no output file found for {cell_line}, skipping.")
        continue
    df = pd.read_csv(matches[0], sep='\t', compression='gzip')
    plot_mutagenesis(
        df,
        seq,
        promoter_name='RPSA',
        title=f'{cell_line} mutagenesis',
        output_file=str(plots_dir / f'RPSA_Promoter_ISM_{cell_line}.pdf'),
    )
