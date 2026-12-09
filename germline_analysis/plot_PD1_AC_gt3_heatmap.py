#!/usr/bin/env python3
"""Python/Matplotlib port of plot_PD1_AC_gt3_heatmap_ver2.R.

Run from the project root: python scripts/plot_PD1_AC_gt3_heatmap_ver2.py
The input TSVs already contain the selected variants; this script only plots them.
"""

from pathlib import Path
from copy import copy

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.cm import ScalarMappable
from matplotlib.ticker import FixedLocator, FixedFormatter
from matplotlib.patches import Rectangle


# ============================================================
# Plot settings
# ============================================================
CLASS_LABELS = {
    "missense": "Missense",
    "frameshift": "Frameshift",
    "if-insertion": "In-frame insertion",
    "if-deletion": "In-frame deletion",
}
CLASS_RANK = {cls: i for i, cls in enumerate(CLASS_LABELS)}

AF_MIN, AF_MAX = 0.001, 60
COLORBAR_TICKS = [0.001, 0.01, 0.1, 1, 10, 50]
ZERO_COLOR = "#E0E0E0"  # R grey88: AF = 0 (or missing AF)
PANEL_COLOR = "#F0F0F0"  # R grey94: no input record for a cell
CMAP = copy(plt.get_cmap("inferno_r"))
CMAP.set_bad(ZERO_COLOR)
NORM = LogNorm(vmin=AF_MIN, vmax=AF_MAX, clip=True)


# ============================================================
# Reusable heatmap renderer
# ============================================================
def make_heatmap(infile, outfile, height, equal_tile_widths=False):
    """Plot consequence-class x dataset facets and save PNG and PDF.

    equal_tile_widths=False reproduces the final R facet_grid call
    (space='free_y'): dataset panels have equal overall widths.
    Set True for widths proportional to the number of populations.
    """
    df = pd.read_csv(infile, sep="\t")
    required = {"variant", "dataset", "population", "AF_pct", "order_af"}
    missing = required.difference(df.columns)
    if missing:
        raise ValueError(f"{infile}: missing columns {sorted(missing)}")
    if df.empty:
        raise ValueError(f"{infile}: no data to plot")

    df["AF_pct"] = pd.to_numeric(df["AF_pct"], errors="raise")
    df["order_af"] = pd.to_numeric(df["order_af"], errors="raise")

    # Extract consequence class from 'AAchange  (class)  AC=n'.
    df["cls"] = df["variant"].str.extract(r"^.*\((.*)\).*$", expand=False)
    df["rank"] = df["cls"].map(CLASS_RANK)
    if df["rank"].isna().any():
        raise ValueError("Unrecognized consequence class in variant label(s): "
                         + str(df.loc[df["rank"].isna(), "variant"].unique()))

    # R sorts factor levels bottom-to-top; reverse for Matplotlib's top-to-bottom.
    order = df[["variant", "order_af", "cls", "rank"]].drop_duplicates()
    if order["variant"].duplicated().any():
        raise ValueError("A variant has inconsistent order_af values.")
    order = order.sort_values(["rank", "order_af"], ascending=[False, True],
                              kind="stable").iloc[::-1]
    classes = [cls for cls in CLASS_LABELS if cls in set(order["cls"])]
    rows = {cls: order.loc[order["cls"] == cls, "variant"].tolist()
            for cls in classes}

    # Global population ordering: decreasing mean allele frequency.
    population_order = (df.groupby("population", sort=True)["AF_pct"].mean()
                          .sort_values(ascending=False, kind="stable").index.tolist())
    datasets = sorted(df["dataset"].unique())
    populations = {
        dataset: [p for p in population_order
                  if p in set(df.loc[df["dataset"] == dataset, "population"])]
        for dataset in datasets
    }

    # Facet heights proportional to the number of variants in each class.
    widths = [len(populations[d]) if equal_tile_widths else 1 for d in datasets]
    fig = plt.figure(figsize=(14.5, height), facecolor="white")
    gs = fig.add_gridspec(
        nrows=len(classes), ncols=len(datasets),
        height_ratios=[len(rows[cls]) for cls in classes], width_ratios=widths,
        left=0.20, right=0.87, top=0.94, bottom=0.14,
        hspace=0.06, wspace=0.025,
    )

    for i, cls in enumerate(classes):
        variants = rows[cls]
        # The class is already displayed in the facet label, so remove it here.
        row_labels = pd.Series(variants).str.replace(r"\s*\(.*?\)", "", regex=True)

        for j, dataset in enumerate(datasets):
            ax = fig.add_subplot(gs[i, j])
            cols = populations[dataset]
            sub = df.loc[(df["cls"] == cls) & (df["dataset"] == dataset)]

            # Do not average duplicate entries silently.
            matrix = sub.pivot(index="variant", columns="population", values="AF_pct")
            matrix = matrix.reindex(index=variants, columns=cols)
            values = matrix.to_numpy(dtype=float)
            present = (sub.assign(present=True)
                          .pivot(index="variant", columns="population", values="present")
                          .reindex(index=variants, columns=cols)
                          .notna().to_numpy())

            # Nonpositive or missing AF -> grey; positive AF -> log color scale.
            masked = np.ma.masked_where(~np.isfinite(values) | (values <= 0), values)
            ax.set_facecolor(PANEL_COLOR)
            ax.pcolormesh(np.arange(len(cols) + 1), np.arange(len(variants) + 1),
                          masked, cmap=CMAP, norm=NORM, shading="flat",
                          edgecolors="white", linewidth=0.25)

            # An absent TSV record is panel background rather than a zero-AF tile.
            for r, c in np.argwhere(~present):
                ax.add_patch(Rectangle((c, r), 1, 1, facecolor=PANEL_COLOR,
                                       edgecolor="white", linewidth=0.25))

            # Show numerical values only for AF >= 0.05%; white text for AF >= 5%.
            for r, c in np.argwhere(np.isfinite(values) & (values >= 0.05)):
                val = values[r, c]
                ax.text(c + 0.5, r + 0.5, f"{val:.2f}",
                        ha="center", va="center", fontsize=4.25,
                        color="white" if val >= 5 else "#262626")

            ax.set_xlim(0, len(cols))
            ax.set_ylim(len(variants), 0)  # first variant at top
            ax.set_xticks(np.arange(len(cols)) + 0.5)
            ax.set_yticks(np.arange(len(variants)) + 0.5)
            ax.tick_params(axis="both", which="both", length=0, pad=2)

            if i == len(classes) - 1:
                ax.set_xticklabels(cols, rotation=45, ha="right", fontsize=6)
            else:
                ax.set_xticklabels([])

            if j == 0:
                ax.set_yticklabels(row_labels, fontsize=5.5)
                ax.set_ylabel(CLASS_LABELS[cls], fontsize=7, rotation=0,
                              ha="right", va="center", color="#333333")
                # Keep class labels to the left of the variant/AC tick labels.
                ax.yaxis.set_label_coords(-0.25, 0.5)
            else:
                ax.set_yticklabels([])

            # Grey dataset header strips on the top row only.
            if i == 0:
                ax.add_patch(Rectangle((0, 1.008), 1, 0.18 / ax.get_position().height / height,
                                       transform=ax.transAxes, facecolor="#EDEDED",
                                       edgecolor="none", clip_on=False))
                ax.text(0.5, 1.008 + 0.09 / ax.get_position().height / height,
                        str(dataset), transform=ax.transAxes, ha="center", va="center",
                        fontsize=8, fontweight="bold", clip_on=False)

            for spine in ax.spines.values():
                spine.set_color("#BFBFBF")
                spine.set_linewidth(0.3)

    # One common colorbar: fixed scale across fig6 and fig7.
    cbar_height = min(0.65, 2.6 / height)
    cax = fig.add_axes([0.89, 0.54 - cbar_height / 2, 0.012, cbar_height])
    cbar = fig.colorbar(ScalarMappable(norm=NORM, cmap=CMAP), cax=cax)
    cbar.locator = FixedLocator(COLORBAR_TICKS)
    cbar.formatter = FixedFormatter([f"{v:g}" for v in COLORBAR_TICKS])
    cbar.update_ticks()
    cbar.ax.minorticks_off()
    cbar.ax.tick_params(labelsize=6.5, length=2)
    cbar.outline.set_visible(False)
    cbar.ax.set_title("Allele frequency (%)\nlog scale; grey = not observed",
                      fontsize=7, loc="left", pad=8)

    # Save the two formats, retaining the original figure dimensions.
    outfile = Path(outfile)
    outfile.parent.mkdir(parents=True, exist_ok=True)
    pdf_out = outfile.with_suffix(".pdf")
    fig.savefig(outfile, dpi=300, facecolor="white")
    fig.savefig(pdf_out, facecolor="white")
    plt.close(fig)
    print(f"wrote {outfile} and {pdf_out}")


if __name__ == "__main__":
    # fig6: all 49 variants with AC > 3.
    make_heatmap(
        "results/fig_data_PD1_AC_gt3_heatmap.tsv",
        "figures/fig6_PD1_AC_gt3_heatmap_Python.png",
        height=10,
    )

    # fig7: 18 variants not called benign by both SIFT and PolyPhen.
    make_heatmap(
        "results/fig_data_PD1_AC_gt3_nonbenign.tsv",
        "figures/fig7_PD1_AC_gt3_nonbenign_heatmap_Python.png",
        height=5.2,
    )
