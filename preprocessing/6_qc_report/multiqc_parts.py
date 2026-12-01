"""Builds the parts of the QC report as MultiQC custom content: sections, table rows, heatmaps
of samples x samples, and PNG images of dendrograms and UMAPs."""

import base64
import io

import colorcet
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from matplotlib.patches import Patch, Rectangle
from scipy.cluster.hierarchy import dendrogram, leaves_list, linkage
from scipy.spatial.distance import squareform

# a UMAP panel is about 800 x 800 pixels plus its legend; a higher dpi enlarges dots and text together
UMAP_PANEL_INCHES = 6
UMAP_DPI = 160
# height of a UMAP panel in the report, in pixels; the slider above the panels changes it
UMAP_SHOWN_HEIGHT = 450
DENDROGRAM_DPI = 130
DENDROGRAM_WIDTH_INCHES = 9
DENDROGRAM_INCHES_PER_SAMPLE = 0.3
VIRIDIS_STOPS = [[0, "#440154"], [0.25, "#3b528b"], [0.5, "#21918c"], [0.75, "#5ec962"], [1, "#fde725"]]

# compact legends with square colour patches, in the dendrograms and the UMAP panels
plt.rcParams.update({
    "legend.handlelength": 1.0,
    "legend.handleheight": 1.0,
    "legend.handletextpad": 0.5,
    "legend.borderpad": 0.0,
    "legend.columnspacing": 1.0,
})


def report_section(section_id, name, description, plot_type, data, **settings):
    """Returns one section of MultiQC custom content; settings are its other keys, e.g. headers or pconfig."""
    return {
        "id": section_id,
        "section_name": name,
        "description": description,
        "plot_type": plot_type,
        "data": data,
        **settings,
    }


def table_rows(table):
    """Returns a table as {row: {column: value}} without missing values, the data of a MultiQC table."""
    rows = {}
    for row_name, row in table.iterrows():
        rows[str(row_name)] = {column: value for column, value in row.items() if pd.notna(value)}
    return rows


def image_html(png, attributes=""):
    """Returns an HTML image of a PNG, e.g. with attributes 'style="height: 450px"'."""
    encoded = base64.b64encode(png).decode()
    return f'<img src="data:image/png;base64,{encoded}" {attributes}>'


def sample_heatmap(matrix, plot_id, value_label):
    """Returns the MultiQC heatmap keys (data, xcats, ycats, pconfig) of a samples x samples matrix:
    samples sorted by name, a switch to MultiQC's clustering, and a colour scale of the values off the diagonal."""
    samples = sorted(matrix.index)
    sorted_matrix = matrix.loc[samples, samples]
    off_diagonal = sorted_matrix.to_numpy()[~np.eye(len(samples), dtype=bool)]
    return {
        "data": sorted_matrix.round(3).to_numpy().tolist(),
        "xcats": samples,
        "ycats": samples,
        "pconfig": {
            "id": plot_id,
            "xlab": "sample",
            "ylab": "sample",
            "zlab": value_label,
            # the diagonal would stretch the colour scale; it gets the colour of the most similar samples
            "min": off_diagonal.min(),
            "max": off_diagonal.max(),
            "colstops": VIRIDIS_STOPS,
            # average linkage, like the dendrogram
            "cluster_method": "average",
            "cluster_switch_clustered_active": True,
        },
    }


def dendrogram_png(distances, sample_groups, distance_label):
    """Returns a PNG of the average-linkage dendrogram of a samples x samples distance matrix, with a colour bar
    for each column of sample_groups beside the sample names and a legend of the colours below."""
    tree = linkage(squareform(distances.to_numpy(), checks=False), "average")
    # the dendrogram draws its first leaf at the bottom, at y = 5, and each next leaf 10 higher
    bottom_to_top = list(distances.index[leaves_list(tree)])
    n_bars = len(sample_groups.columns)
    fig, (tree_ax, bars_ax) = plt.subplots(
        1,
        2,
        figsize=(DENDROGRAM_WIDTH_INCHES, 1 + DENDROGRAM_INCHES_PER_SAMPLE * len(bottom_to_top)),
        gridspec_kw={"width_ratios": [8, 0.4 * max(n_bars, 1)], "wspace": 0.02},
    )
    dendrogram(
        tree, orientation="left", no_labels=True, color_threshold=0, above_threshold_color="black", ax=tree_ax
    )
    tree_ax.set_xlabel(distance_label)
    tree_ax.grid(axis="x", color="lightgrey")
    tree_ax.set_yticks([])
    for side in ["top", "right", "left"]:
        tree_ax.spines[side].set_visible(False)

    legend_patches = []
    first_colour = 0
    for bar_index, column in enumerate(sample_groups.columns):
        levels = sorted(set(sample_groups[column]))
        # each column gets colours of its own
        colours = dict(zip(levels, colorcet.glasbey[first_colour:]))
        first_colour += len(levels)
        for leaf_index, sample in enumerate(bottom_to_top):
            colour = colours[sample_groups.loc[sample, column]]
            # faint white borders separate the samples
            cell = Rectangle(
                (bar_index, 10 * leaf_index), 1, 10, facecolor=colour, edgecolor=(1, 1, 1, 0.6), linewidth=0.5
            )
            bars_ax.add_patch(cell)
        for level, colour in colours.items():
            legend_patches.append(Patch(color=colour, label=f"{column}: {level}"))
    bars_ax.set_xlim(0, max(n_bars, 1))
    bars_ax.set_ylim(tree_ax.get_ylim())
    bars_ax.set_xticks(np.arange(n_bars) + 0.5, sample_groups.columns, rotation=90)
    bars_ax.set_yticks(5 + 10 * np.arange(len(bottom_to_top)), bottom_to_top)
    bars_ax.yaxis.tick_right()
    bars_ax.tick_params(length=0)
    for spine in bars_ax.spines.values():
        spine.set_visible(False)
    fig.legend(handles=legend_patches, loc="upper left", bbox_to_anchor=(0.1, 0), frameon=False)
    png = io.BytesIO()
    fig.savefig(png, format="png", dpi=DENDROGRAM_DPI, bbox_inches="tight")
    plt.close(fig)
    return png.getvalue()


def umap_png(adata, column):
    """Returns a PNG of the UMAP coloured by one obs column, with its legend or colour bar."""
    fig, ax = plt.subplots(figsize=(UMAP_PANEL_INCHES, UMAP_PANEL_INCHES))
    if pd.api.types.is_numeric_dtype(adata.obs[column]):
        # the top 1% of the values would otherwise stretch the colour scale
        sc.pl.umap(adata, color=column, cmap="viridis", vmax="p99", frameon=False, ax=ax, show=False)
    else:
        sc.pl.umap(
            adata,
            color=column,
            palette=colorcet.glasbey,
            legend_loc="right margin",
            frameon=False,
            ax=ax,
            show=False,
        )
    png = io.BytesIO()
    fig.savefig(png, format="png", dpi=UMAP_DPI, bbox_inches="tight")
    plt.close(fig)
    return png.getvalue()


def umap_panels_html(adata, columns):
    """Returns HTML with a UMAP panel for each obs column, categorical columns first,
    checkboxes that show or hide the panels and a slider that sets their height."""
    # a stable sort keeps the order of the columns within each kind
    ordered_columns = sorted(columns, key=lambda column: pd.api.types.is_numeric_dtype(adata.obs[column]))
    checkboxes = []
    images = []
    for index, column in enumerate(ordered_columns):
        panel_id = f"qc-umap-{index}"
        toggle = f"document.getElementById('{panel_id}').hidden = !this.checked"
        checkboxes.append(
            f'<label style="margin-right: 16px"><input type="checkbox" checked onchange="{toggle}"> {column}</label>'
        )
        attributes = f'id="{panel_id}" class="qc-umap" style="height: {UMAP_SHOWN_HEIGHT}px"'
        images.append(image_html(umap_png(adata, column), attributes))
    slider = (
        f'<p>Panel height: <input type="range" min="200" max="800" value="{UMAP_SHOWN_HEIGHT}" '
        "oninput=\"document.querySelectorAll('.qc-umap').forEach(image => image.style.height = this.value + 'px')\">"
        "</p>"
    )
    # the browser puts as many panels in a row as fit the window
    panels = '<div style="display: flex; flex-wrap: wrap; gap: 16px">' + "".join(images) + "</div>"
    return "<p>" + "".join(checkboxes) + "</p>" + slider + panels
