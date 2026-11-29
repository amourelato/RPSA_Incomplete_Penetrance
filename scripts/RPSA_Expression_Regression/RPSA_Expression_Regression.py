"""
RPSA expression by haplotype group in GTEx v8, with a test of the predicted
ordering  G0 < G1 < G2 < G3.

Donors with an undetermined (Und) or missing (NA) haplotype group are left out.

Requirements:
- numpy==1.26.0
- pandas==2.1.1
- scipy==1.11.3
- matplotlib==3.8.4

"""
import glob
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from matplotlib.patches import Patch


RPSA_GENE_ID = "ENSG00000168028"
MIN_DONORS = 50          #tissues with fewer usable donors are skipped

#Input and output locations, relative to this script
REPO_ROOT = Path(__file__).resolve().parent.parent.parent
GTEX_DIR = REPO_ROOT / "data" / "GTEx_RPSA_eQTL"
DONORS_PATH = GTEX_DIR / "GTEx.donors.tsv"
EXPRESSION_DIR = GTEX_DIR / "GTEx_Analysis_v8_eQTL_expression_matrices"
COVARIATES_DIR = GTEX_DIR / "GTEx_Analysis_v8_eQTL_covariates"
OUTPUT_DIR = REPO_ROOT / "results" / "RPSA_Expression_Regression"
OUTPUT_PREFIX = OUTPUT_DIR / "RPSA_Expression_Regression_Results"

#The three haplotype groups that get their own coefficient (G3 is the reference).
GROUP_COLUMNS = ["n_G0", "n_G1", "n_G2"]

#Box plot groups (left to right within each tissue) and their fill colours.
PAIRED_DIPLOTYPES = [
    ("G0|G3", "#1b1464"),
    ("G1|G3", "#0e49b5"),
    ("G2|G3", "#a2dae0"),
    ("G3|G3", "#ed0101"),
]

#Diplotypes in the per-tissue figure, ordered from lowest to highest predicted expression,
#so an intact G0 < G1 < G2 < G3 ordering reads as a rise from left to right.
DIPLOTYPE_ORDER = ["G0|G0", "G0|G1", "G0|G2", "G1|G1", "G0|G3",
                   "G1|G2", "G1|G3", "G2|G2", "G2|G3", "G3|G3"]


#A tissue not listed here goes last, named after its file.
TISSUE_FULL_NAMES = {
    "adipose_subcutaneous": "Adipose, subcutaneous",
    "adipose_visceral_omentum": "Adipose, visceral",
    "artery_tibial": "Artery, tibial",
    "cells_cultured_fibroblasts": "Cultured fibroblasts",
    "esophagus_mucosa": "Esophagus, mucosa",
    "esophagus_muscularis": "Esophagus, muscularis",
    "lung": "Lung",
    "muscle_skeletal": "Muscle, skeletal",
    "nerve_tibial": "Nerve, tibial",
    "skin_not_sun_exposed_suprapubic": "Skin, not sun-exposed",
    "skin_sun_exposed_lower_leg": "Skin, sun-exposed",
    "thyroid": "Thyroid",
    "whole_blood": "Whole blood",
}

#Tissue labels (abbreviations) and order. The order matches the colocalization figure.
#A tissue not listed here goes last, labelled with its file name.
TISSUE_ABBREVIATIONS = {
    "adipose_subcutaneous": "ADPSBQ",
    "adipose_visceral_omentum": "ADPVSC",
    "artery_tibial": "ARTTBL",
    "esophagus_mucosa": "ESPMCS",
    "esophagus_muscularis": "ESPMSL",
    "cells_cultured_fibroblasts": "FIBRBLS",
    "lung": "LUNG",
    "muscle_skeletal": "MSCLSK",
    "nerve_tibial": "NERVET",
    "skin_sun_exposed_lower_leg": "SKINS",
    "skin_not_sun_exposed_suprapubic": "SKINNS",
    "thyroid": "THYROID",
    "whole_blood": "WHLBLD",
}



def read_donor_groups(donors_path):
    """
    Read the donor table and return a DataFrame with one row per usable donor:
        donor, hap1_group, hap2_group, diplotype, n_G0, n_G1, n_G2

    Donors are dropped if either haplotype is NA or Und.
    The diplotype is written with the groups sorted, e.g. "G2|G3".
    """
    donors = pd.read_csv(donors_path, sep="\t", dtype=str)
    donors = donors[["donor", "hap1_group", "hap2_group"]]

    allowed = ["G0", "G1", "G2", "G3"]
    is_usable = donors["hap1_group"].isin(allowed) & donors["hap2_group"].isin(allowed)
    n_dropped = (~is_usable).sum()
    donors = donors[is_usable].copy()
    print(f"Donor file: {len(donors)} donors kept, {n_dropped} dropped (NA or Und haplotype)")

    #Diplotype label, e.g. hap1 = G3, hap2 = G2  ->  "G2|G3"
    donors["diplotype"] = [
        "|".join(sorted([h1, h2])) for h1, h2 in zip(donors["hap1_group"], donors["hap2_group"])
    ]

    #Number of the donor's two haplotypes that fall in each group (0, 1 or 2)
    for group in ["G0", "G1", "G2"]:
        donors[f"n_{group}"] = (
            (donors["hap1_group"] == group).astype(int) + (donors["hap2_group"] == group).astype(int)
        )

    return donors.set_index("donor")


def read_expression(expression_path, gene_id):
    """
    Read a GTEx normalized expression file (.bed.gz) and return a Series of the
    gene's expression, indexed by donor ID. Returns None if the gene is absent.

    File layout: columns #chr, start, end, gene_id, then one column per donor.
    Gene IDs carry a version suffix (ENSG00000168028.13), so we compare without it.
    """
    expression = pd.read_csv(expression_path, sep="\t")
    gene_ids_without_version = expression["gene_id"].str.split(".").str[0]
    gene_row = expression[gene_ids_without_version == gene_id]
    if gene_row.empty:
        return None

    donor_columns = expression.columns[4:]
    values = gene_row.iloc[0][donor_columns].astype(float)
    values.name = "expression"
    return values


def read_covariates(covariates_path):
    """
    Read a GTEx covariate file and return a DataFrame with one row per donor and
    one column per covariate (genotype PCs, PEER factors, sex, PCR, platform).

    The file itself is the other way round (covariates as rows, donors as
    columns), so it is transposed here.
    """
    covariates = pd.read_csv(covariates_path, sep="\t", index_col=0)
    covariates = covariates.T.astype(float)
    covariates.index.name = "donor"
    return covariates


def build_tissue_table(donors, expression, covariates):
    """
    Combine the three inputs for one tissue, keeping only donors present in all
    three. Covariates that do not vary among these donors (e.g. sex in a
    sex-specific tissue) are removed, since they cannot be estimated.
    Returns the table and the list of covariate names used.
    """
    table = donors.join(expression, how="inner").join(covariates, how="inner")
    table = table.dropna(subset=["expression"])

    covariate_names = [c for c in covariates.columns if table[c].std() > 0]
    return table, covariate_names



def fit_expression_model(table, covariate_names):
    """
    Fit, by ordinary least squares,

        expression = intercept + covariates
                     + b0*n_G0 + b1*n_G1 + b2*n_G2 + error

    where n_Gx is the number of the donor's two haplotypes in group Gx.
    G3 is the reference group: b0, b1 and b2 are each the change in expression
    per haplotype of that group compared with a G3 haplotype.

    Returns a dict with:
        coefficients  pd.Series of estimates, indexed by term name
        covariance    pd.DataFrame, the estimated covariance matrix of the estimates
        dof           residual degrees of freedom (n - number of parameters)
        n             number of donors
    """
    #Design matrix X: a column of 1s, the covariates, then the three group counts.
    X = table[covariate_names + GROUP_COLUMNS].copy()
    X.insert(0, "intercept", 1.0)
    y = table["expression"].to_numpy()
    term_names = list(X.columns)
    X = X.to_numpy(dtype=float)

    #Step 1: least-squares estimates  
    XtX_inverse = np.linalg.pinv(X.T @ X)
    coefficients = XtX_inverse @ X.T @ y

    #Step 2: residuals and residual variance   
    residuals = y - X @ coefficients
    n_donors = len(y)
    n_parameters = np.linalg.matrix_rank(X)
    dof = n_donors - n_parameters
    residual_variance = np.sum(residuals ** 2) / dof

    #Step 3: covariance matrix of the estimates  
    covariance = residual_variance * XtX_inverse

    return {
        "coefficients": pd.Series(coefficients, index=term_names),
        "covariance": pd.DataFrame(covariance, index=term_names, columns=term_names),
        "dof": dof,
        "n": n_donors,
    }



def one_sided_contrast_test(fit, plus_term, minus_term=None):
    """
    Test whether (plus_term - minus_term) < 0, using a one-sided t-test.
    If minus_term is None, test whether plus_term < 0.

    Returns (estimate, standard error, t statistic, one-sided p-value).
    """
    b = fit["coefficients"]
    V = fit["covariance"]

    if minus_term is None:
        #Difference = b_plus - 0;  Var = Var(b_plus)
        estimate = b[plus_term]
        variance = V.loc[plus_term, plus_term]
    else:
        #Difference = b_plus - b_minus;
        #Var = Var(b_plus) + Var(b_minus) - 2 Cov(b_plus, b_minus)
        estimate = b[plus_term] - b[minus_term]
        variance = (V.loc[plus_term, plus_term] + V.loc[minus_term, minus_term]
                    - 2 * V.loc[plus_term, minus_term])

    standard_error = math.sqrt(variance)
    t_statistic = estimate / standard_error

    #One-sided p-value for H1: difference < 0  ->  P(T <= t) under H0
    p_value = stats.t.cdf(t_statistic, df=fit["dof"])
    return estimate, standard_error, t_statistic, p_value


def test_ordering(fit):
    """
    Test the predicted ordering G0 < G1 < G2 < G3.

    Because G3 is the reference (its effect is 0), the ordering is the same as
        b0 < b1 < b2 < 0
    which is three adjacent comparisons, all of which must hold:
        step 1:  G2 < G3   <=>  b2 < 0
        step 2:  G1 < G2   <=>  b1 - b2 < 0
        step 3:  G0 < G1   <=>  b0 - b1 < 0

    Each comparison gets a one-sided t-test (the direction is predicted).
    The ordering as a whole is supported only if every step is, so the overall
    p-value is the LARGEST of the three one-sided p-values (an
    intersection-union test). No multiple-testing correction is needed for
    this: it is already the strictest of the three.
    """
    steps = {
        "G2<G3": one_sided_contrast_test(fit, "n_G2"),
        "G1<G2": one_sided_contrast_test(fit, "n_G1", "n_G2"),
        "G0<G1": one_sided_contrast_test(fit, "n_G0", "n_G1"),
    }

    result = {}
    for name, (estimate, standard_error, t_statistic, p_value) in steps.items():
        result[f"{name}_diff"] = estimate
        result[f"{name}_se"] = standard_error
        result[f"{name}_t"] = t_statistic
        result[f"{name}_p_one_sided"] = p_value

    step_p_values = [steps[name][3] for name in steps]
    result["ordering_p"] = max(step_p_values)
    result["weakest_step"] = list(steps)[int(np.argmax(step_p_values))]
    return result


def holm_adjust(p_values):
    """
    Holm adjustment of a set of p-values (here: one ordering p-value per tissue).

    Returns the adjusted p-values in the same order as the input.
    """
    p_values = np.asarray(p_values, dtype=float)
    m = len(p_values)
    order = np.argsort(p_values)                 
    adjusted = np.empty(m)
    running_max = 0.0
    for k, position in enumerate(order, start=1):
        value = min(1.0, (m - k + 1) * p_values[position])
        running_max = max(running_max, value)    
        adjusted[position] = running_max
    return adjusted




def covariate_correct(table, fit, covariate_names):
    """
    Remove the covariate effects from each donor's expression, keeping the
    haplotype-group effects and the residual noise.


    """
    gamma = fit["coefficients"][covariate_names]
    centred_covariates = table[covariate_names] - table[covariate_names].mean()
    covariate_effect = centred_covariates @ gamma
    return table["expression"] - covariate_effect



def format_p(p):
    """Plain-text p-value for the screen summary and the per-tissue figure."""
    return f"{p:.2g}" if p >= 0.001 else f"{p:.1e}"


def format_p_table(p):
    """Table p-value"""
    if p >= 0.01:
        return f"{p:.2g}"
    mantissa, exponent = f"{p:.1e}".split("e")
    superscript = str(int(exponent)).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
    return f"{mantissa}×10{superscript}"


def format_coefficient(estimate, standard_error):
    """Table coefficient"""
    return f"{estimate:.2f} ({standard_error:.2f})".replace("-", "−")


def tissue_sort_key(tissue, order):
    """Position of a tissue in a name dictionary (unlisted tissues last, then alphabetical)."""
    keys = list(order)
    return (keys.index(tissue.lower()) if tissue.lower() in keys else len(keys), tissue)


def write_table(regression, out_prefix):
    """
    Table: one row per tissue with the number of donors, each coefficient with its standard
    error, the three one-sided step p-values, the ordering p-value p_IU and its Holm-adjusted value.
    """
    regression = regression.copy()
    regression["sort_key"] = [tissue_sort_key(t, TISSUE_FULL_NAMES) for t in regression["tissue"]]
    regression = regression.sort_values("sort_key")

    table = pd.DataFrame({
        "Tissue": [TISSUE_FULL_NAMES.get(t.lower(), t) for t in regression["tissue"]],
        "Donors": regression["n_donors"].to_numpy(),
        "β̂₀ (SE)": [format_coefficient(b, se) for b, se in zip(regression["b_G0_vs_G3"], regression["se_G0_vs_G3"])],
        "β̂₁ (SE)": [format_coefficient(b, se) for b, se in zip(regression["b_G1_vs_G3"], regression["se_G1_vs_G3"])],
        "β̂₂ (SE)": [format_coefficient(b, se) for b, se in zip(regression["b_G2_vs_G3"], regression["se_G2_vs_G3"])],
        "p_a (G2 < G3)": [format_p_table(p) for p in regression["G2<G3_p_one_sided"]],
        "p_b (G1 < G2)": [format_p_table(p) for p in regression["G1<G2_p_one_sided"]],
        "p_c (G0 < G1)": [format_p_table(p) for p in regression["G0<G1_p_one_sided"]],
        "p_IU": [format_p_table(p) for p in regression["ordering_p"]],
        "p_IU (Holm-adjusted)": [format_p_table(p) for p in regression["ordering_p_holm"]],
    })
    path = f"{out_prefix}.table.tsv"
    table.to_csv(path, sep="\t", index=False, encoding="utf-8-sig")
    print(f"Wrote {path}")


def plot_tissues(adjusted, regression, out_prefix, tissues_per_row=3,
                 figure_width=7.25, figure_height=9.0):
    """
    Supplementary figure (fig. S9): one panel per tissue, with a box plot of covariate-adjusted
    RPSA expression for every diplotype and every donor drawn as a dot. Each panel shows the
    Holm-adjusted G0 < G1 < G2 < G3 ordering p-value and, below it, the three (unadjusted)
    one-sided step p-values.
    """
    

    ink, muted, dot_grey, box_fill = "#0b0b0b", "#52514e", "#9d9c97", "#dfe9f6"

    line_colour = "black"
    line_width = 0.5
    tick_length = 0.05 * 72   
    rng = np.random.default_rng(7)  

  
    regression = regression.copy()
    regression["sort_key"] = [tissue_sort_key(t, TISSUE_FULL_NAMES) for t in regression["tissue"]]
    regression = regression.sort_values("sort_key").reset_index(drop=True)

    n_panels = len(regression)
    n_cols = min(tissues_per_row, n_panels)
    n_rows = math.ceil(n_panels / n_cols)
    fig, axes = plt.subplots(n_rows, n_cols, figsize=(figure_width, figure_height),
                             sharey=True, squeeze=False)
    axes = axes.ravel()

    for ax, (_, result) in zip(axes, regression.iterrows()):
        tissue_data = adjusted[adjusted["tissue"] == result["tissue"]]

        tick_labels = []
        for position, diplotype in enumerate(DIPLOTYPE_ORDER):
            values = tissue_data.loc[tissue_data["diplotype"] == diplotype,
                                     "covariate_adjusted_expression"].to_numpy()
           
            tick_labels.append(f"{diplotype.replace('G', '').replace('|', '/')}\n{len(values)}")
            if len(values) == 0:
                continue

            #Box: median, quartiles, whiskers to 1.5 x IQR. 
            ax.boxplot(values, positions=[position], widths=0.6, showfliers=False,
                       patch_artist=True,
                       boxprops=dict(facecolor=box_fill, edgecolor=muted, linewidth=0.5),
                       medianprops=dict(color=ink, linewidth=1.0),
                       whiskerprops=dict(color=muted, linewidth=0.5),
                       capprops=dict(color=muted, linewidth=0.5))

            #Dots: one per donor, jittered sideways so they do not overlap.
            jitter = rng.uniform(-0.18, 0.18, len(values))
            ax.scatter(position + jitter, values, s=1.2, color=dot_grey, alpha=0.5,
                       linewidths=0, zorder=3)

        ax.set_xticks(range(len(DIPLOTYPE_ORDER)))
        ax.set_xticklabels(tick_labels, fontsize=5)
        ax.set_xlim(-0.6, len(DIPLOTYPE_ORDER) - 0.4)

        ax.tick_params(axis="x", length=0, colors=muted, pad=1.5)

        ax.patch.set_visible(False)

        for side in ("top", "left", "right"):
            ax.spines[side].set_visible(False)
        ax.spines["bottom"].set_color(line_colour)
        ax.spines["bottom"].set_linewidth(line_width)

        tissue_name = TISSUE_FULL_NAMES.get(result["tissue"].lower(), result["tissue"].replace("_", " "))
        ax.set_title(f"{tissue_name}  (n = {result['n_donors']} donors)", fontsize=6.5, loc="left",
                     color=ink, pad=3)

        #Ordering p-value: Holm-adjusted across tissues. Step p-values: unadjusted one-sided.
        ax.text(0.015, 0.985,
                f"G0<G1<G2<G3:  Holm-adjusted p = {format_p(result['ordering_p_holm'])}\n"
                f"steps:  G2<G3 {format_p(result['G2<G3_p_one_sided'])},  "
                f"G1<G2 {format_p(result['G1<G2_p_one_sided'])},  "
                f"G0<G1 {format_p(result['G0<G1_p_one_sided'])}",
                transform=ax.transAxes, fontsize=4.5, color=muted, va="top", linespacing=1.3)

 
    bottom, top = axes[0].get_ylim()
    axes[0].set_ylim(bottom, top + 0.22 * (top - bottom))

    for ax in axes[n_panels:]:
        ax.axis("off")
    for index, ax in enumerate(axes[:n_panels]):
        column = index % n_cols
       
        if column == 0:
            ax.tick_params(axis="y", labelsize=5, colors=muted, length=tick_length, width=line_width,
                           color=line_colour, direction="out", pad=1.5)
        else:
            ax.tick_params(axis="y", labelleft=False, length=0)
  
        is_full_row_end = column == n_cols - 1
        if not is_full_row_end:
            ax.spines["right"].set_visible(True)
            ax.spines["right"].set_color(line_colour)
            ax.spines["right"].set_linewidth(line_width)


    fig.supylabel("RPSA expression, covariate-adjusted (GTEx normalized units)", fontsize=7, color=muted)
    fig.suptitle("RPSA expression by haplotype-group diplotype, GTEx v8", x=0.01, ha="left",
                 fontsize=9, color=ink)
    fig.text(0.01, 0.004,
             "x axis: diplotype by group number (e.g. 0/3 = G0/G3), with the number of donors beneath; "
             "diplotypes are ordered by predicted expression (an intact ordering rises left to right).\n"
             "Boxes: median and quartiles; whiskers: 1.5 x IQR; dots: individual donors.\n"
             "Holm-adjusted p: largest of the three one-sided step p-values (intersection-union test), "
             "Holm-adjusted across tissues. Step p-values are one-sided and unadjusted.",
             fontsize=5, color=muted, va="bottom", linespacing=1.3)
    fig.tight_layout(rect=(0.01, 0.035, 1, 0.975), h_pad=1.2, w_pad=0.3, pad=0.3)

    fig.subplots_adjust(wspace=0)
    fig.savefig(f"{out_prefix}.boxplots.pdf", facecolor="white")
    plt.close(fig)
    print(f"Wrote {out_prefix}.boxplots.pdf")


def format_p_superscript(p):
    """Two significant figures; scientific notation with a superscript exponent below 0.01."""
    if p >= 0.01:
        return f"{p:.2g}"
    mantissa, exponent = f"{p:.1e}".split("e")
    return f"{mantissa}×10$^{{{int(exponent)}}}$"


def plot_paired_boxplots(adjusted, regression, out_prefix, tissues_per_row=3,
                         figure_width=3.6, figure_height=5.45):
    """
    Box plots of covariate-adjusted RPSA expression for donors carrying one haplotype of each
    group together with a G3 haplotype (G0/G3, G1/G3, G2/G3) and for G3/G3 donors, in every tissue.
    These are the comparisons the regression tests: one haplotype of each group against the same
    G3 background. Every donor is drawn as a dot; the Holm-adjusted ordering p-value is written
    above each tissue.
    """
   

    ink, muted, dot_grey = "#0b0b0b", "#52514e", "#8a8a8a"
    line_colour = "black"  
    line_width = 0.5        
    tick_length = 0.05 * 72 
    outline = "#333333"   
    plt.rcParams.update({"font.family": "sans-serif", "axes.edgecolor": line_colour, "axes.labelcolor": muted,
                         "xtick.color": muted, "ytick.color": muted, "text.color": ink})
    rng = np.random.default_rng(7)   # fixed seed so the jitter is the same every run

    def median_colour(fill):
        """White median line on dark fills, black on light fills."""
        r, g, b = to_rgb(fill)
        return "white" if 0.2126 * r + 0.7152 * g + 0.0722 * b < 0.45 else ink

    #Tissues in the order of TISSUE_ABBREVIATIONS (unlisted tissues last).
    tissue_order = list(TISSUE_ABBREVIATIONS)
    tissues = sorted(regression["tissue"],
                     key=lambda t: (tissue_order.index(t.lower()) if t.lower() in tissue_order else len(tissue_order), t))
    p_values = dict(zip(regression["tissue"], regression["ordering_p_holm"]))   # Holm-adjusted
    rows_of_tissues = [tissues[start:start + tissues_per_row] for start in range(0, len(tissues), tissues_per_row)]

    spacing = 5.0     
    box_width = 0.8    
    n_rows = len(rows_of_tissues)
    fig, axes = plt.subplots(n_rows, 1, figsize=(figure_width, figure_height), sharey=True, squeeze=False)
    axes = axes.ravel()

    for ax, row_tissues in zip(axes, rows_of_tissues):
        for i, tissue in enumerate(row_tissues):
            centre = i * spacing
            tissue_data = adjusted[adjusted["tissue"] == tissue]
            for j, (diplotype, fill) in enumerate(PAIRED_DIPLOTYPES):
                values = tissue_data.loc[tissue_data["diplotype"] == diplotype,
                                         "covariate_adjusted_expression"].to_numpy()
                if len(values) == 0:
                    continue
                x = centre + (j - 1.5)
               
                ax.boxplot(values, positions=[x], widths=box_width, showfliers=False, patch_artist=True,
                           boxprops=dict(facecolor=fill, edgecolor=outline, linewidth=0.5),
                           medianprops=dict(color=median_colour(fill), linewidth=1.0),
                           whiskerprops=dict(color=outline, linewidth=0.5),
                           capprops=dict(color=outline, linewidth=0.5))
           
                jitter = rng.uniform(-box_width * 0.32, box_width * 0.32, len(values))
                ax.scatter(x + jitter, values, s=0.6, color=dot_grey, alpha=0.6, linewidths=0, zorder=3)

          
            p = p_values[tissue]
            ax.text(centre, 1.01, f"P = {format_p_superscript(p)}", transform=ax.get_xaxis_transform(),
                    ha="center", va="bottom", fontsize=5, color=ink if p < 0.05 else muted)
            if i:
                ax.axvline(centre - spacing / 2, color=line_colour, lw=line_width, zorder=0)

      
        if len(row_tissues) < tissues_per_row:
            right_edge = (len(row_tissues) - 1) * spacing + spacing / 2
            ax.axvline(right_edge, color=line_colour, lw=line_width, zorder=0)
            ax.spines["bottom"].set_bounds(-spacing / 2, right_edge)

        ax.set_xticks([i * spacing for i in range(len(row_tissues))])
        ax.set_xticklabels([TISSUE_ABBREVIATIONS.get(t.lower(), t) for t in row_tissues], fontsize=5.5)
       
        ax.set_xlim(-spacing / 2, (tissues_per_row - 1) * spacing + spacing / 2)
    
        ax.tick_params(axis="x", length=0, pad=1.5)
        ax.tick_params(axis="y", labelsize=5, length=tick_length, width=line_width, color=line_colour,
                       direction="out", pad=1.5)
        
        for side in ("top", "right", "left"):
            ax.spines[side].set_visible(False)
        ax.spines["bottom"].set_linewidth(line_width)
        ax.spines["bottom"].set_color(line_colour)

   
    fig.supylabel("RPSA expression, covariate-adjusted (GTEx normalized units)", fontsize=6, color=muted)

    handles = [Patch(facecolor=fill, edgecolor=outline, linewidth=0.5, label=diplotype.replace("|", "/"))
               for diplotype, fill in PAIRED_DIPLOTYPES]
    fig.legend(handles=handles, loc="upper center", ncol=4, frameon=False, fontsize=5.5, labelcolor=muted,
               bbox_to_anchor=(0.5, 1.0), handlelength=1.2, handleheight=0.8, columnspacing=1.0,
               handletextpad=0.4)
    fig.tight_layout(rect=(0, 0, 1, 1 - 0.22 / figure_height), h_pad=0.9, pad=0.3)
    fig.savefig(f"{out_prefix}.paired_boxplots.pdf", facecolor="white")
    plt.close(fig)
    print(f"Wrote {out_prefix}.paired_boxplots.pdf")




def find_tissue_files(expr_dir, cov_dir):
    """Pair each covariate file with its expression file (matched case-insensitively)."""
    expression_files = {
        Path(path).name.replace(".v8.normalized_expression.bed.gz", "").lower(): path
        for path in glob.glob(str(Path(expr_dir) / "*.v8.normalized_expression.bed.gz"))
    }
    pairs = []
    for covariate_path in sorted(glob.glob(str(Path(cov_dir) / "*.v8.covariates.txt"))):
        tissue = Path(covariate_path).name.replace(".v8.covariates.txt", "")
        expression_path = expression_files.get(tissue.lower())
        if expression_path is None:
            print(f"[skip] {tissue}: no matching expression file")
            continue
        pairs.append((tissue, expression_path, covariate_path))
    return pairs


def main():
    """
    Main function

    This function:
    - Reads the donors' haplotype groups
    - For each GTEx tissue, fits the expression model and tests the ordering G0 < G1 < G2 < G3
    - Holm-adjusts the ordering p-values across tissues
    - Writes Table and the two box-plot figures to results/RPSA_Expression_Regression/

    Returns:
        None
    """

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    donors = read_donor_groups(DONORS_PATH)

    regression_rows = []
    adjusted_rows = []

    for tissue, expression_path, covariate_path in find_tissue_files(EXPRESSION_DIR, COVARIATES_DIR):
        #read
        expression = read_expression(expression_path, RPSA_GENE_ID)
        if expression is None:
            print(f"[skip] {tissue}: {RPSA_GENE_ID} not in expression file")
            continue
        covariates = read_covariates(covariate_path)
        table, covariate_names = build_tissue_table(donors, expression, covariates)

        if len(table) < MIN_DONORS:
            print(f"[skip] {tissue}: only {len(table)} usable donors")
            continue
        missing_groups = [c for c in GROUP_COLUMNS if table[c].sum() == 0]
        if missing_groups:
            print(f"[skip] {tissue}: no haplotypes in {missing_groups}, ordering cannot be tested")
            continue

        #model, ordering test, covariate correction
        fit = fit_expression_model(table, covariate_names)
        test = test_ordering(fit)
        adjusted = covariate_correct(table, fit, covariate_names)

        #collect results 
        row = {"tissue": tissue, "n_donors": fit["n"], "dof": fit["dof"]}
        for group, column in zip(["G0", "G1", "G2"], GROUP_COLUMNS):
            row[f"b_{group}_vs_G3"] = fit["coefficients"][column]
            row[f"se_{group}_vs_G3"] = math.sqrt(fit["covariance"].loc[column, column])
            row[f"n_{group}_haplotypes"] = int(table[column].sum())
        row.update(test)
        regression_rows.append(row)

        for donor in table.index:
            adjusted_rows.append({
                "tissue": tissue,
                "donor": donor,
                "diplotype": table.loc[donor, "diplotype"],
                "expression": table.loc[donor, "expression"],
                "covariate_adjusted_expression": adjusted[donor],
            })

        print(f"{tissue:40s} n={fit['n']:4d}  b0={row['b_G0_vs_G3']:+.3f}  "
              f"b1={row['b_G1_vs_G3']:+.3f}  b2={row['b_G2_vs_G3']:+.3f}  "
              f"ordering p={format_p(test['ordering_p'])} (weakest step: {test['weakest_step']})")

    if not regression_rows:
        raise SystemExit("No tissues analysed.")

    regression = pd.DataFrame(regression_rows)
    adjusted = pd.DataFrame(adjusted_rows)

    #Holm adjustment of the ordering p-values across tissues
    regression["ordering_p_holm"] = holm_adjust(regression["ordering_p"])
    n_supported = int((regression["ordering_p_holm"] < 0.05).sum())
    print(f"\nHolm-adjusted ordering p-values (tissues supported at 0.05: {n_supported}/{len(regression)})")
    for _, row in regression.iterrows():
        print(f"  {row['tissue']:40s} p_IU={format_p(row['ordering_p']):>8}  Holm={format_p(row['ordering_p_holm']):>8}")

    #outputs: Table and two figures 
    write_table(regression, OUTPUT_PREFIX)
    plot_paired_boxplots(adjusted, regression, OUTPUT_PREFIX)
    plot_tissues(adjusted, regression, OUTPUT_PREFIX)


if __name__ == "__main__":
    main()