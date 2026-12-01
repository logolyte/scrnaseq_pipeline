"""Compares the samples with each other and with their metadata: the sex shown by sex genes, the ambient RNA
of the empty droplets and the pseudobulk of each cell type. Each part measures the samples and builds its sections."""

import anndata
import numpy as np
import pandas as pd
import scanpy as sc
from multiqc_parts import dendrogram_png, image_html, report_section, sample_heatmap, table_rows
from sample_qc import CELLBENDER_DIR, STAR_DIR
from scipy.spatial.distance import pdist, squareform
from sklearn.decomposition import PCA


def sum_per_sample(adata, layer):
    """Returns the counts of a layer summed over the cells of each sample, samples x genes."""
    summed = sc.get.aggregate(adata, by="sample", func="sum", layer=layer)
    return pd.DataFrame(summed.layers["sum"], index=summed.obs_names, columns=summed.var_names)


def call_sex(sample_counts, female_genes, male_genes, min_share):
    """Returns per sample the counts of the female and the male genes per 10k UMI, the female share of both,
    and the sex it shows: female or male if its genes have at least min_share of the counts, else unclear."""
    counts_per_10k = sample_counts.div(sample_counts.sum(axis=1), axis=0) * 10_000
    sex = pd.DataFrame({
        "female_genes_per_10k": counts_per_10k[female_genes].sum(axis=1),
        "male_genes_per_10k": counts_per_10k[male_genes].sum(axis=1),
    })
    sex["female_share"] = sex["female_genes_per_10k"] / (
        sex["female_genes_per_10k"] + sex["male_genes_per_10k"]
    )
    sex["called_sex"] = "unclear"
    sex.loc[sex["female_share"] >= min_share, "called_sex"] = "female"
    sex.loc[sex["female_share"] <= 1 - min_share, "called_sex"] = "male"
    return sex


def sex_section(sex, min_share):
    """Returns the table section with the sex called for each sample."""
    headers = {column: {"scale": False} for column in sex.columns}
    for column in ["female_genes_per_10k", "male_genes_per_10k", "female_share"]:
        headers[column] = {"format": "{:,.2f}", "scale": "Purples"}
    return report_section(
        "qc_sex",
        "Sex",
        "The sex of each sample from the counts of female- and male-specific genes per 10k UMI. "
        f"A sample is female or male when that sex has at least {min_share} of the counts, otherwise unclear.",
        "table",
        table_rows(sex),
        headers=headers,
        pconfig={"id": "qc_sex_table", "col1_header": "sample"},
    )


def empty_droplets(outdir, samples, top_genes):
    """Returns the Pearson correlation between samples of the RNA in their empty droplets
    (log1p CPM of the top_genes most abundant genes).
    Empty droplets are the barcodes of the raw matrix that CellBender did not call cells."""
    profiles = {}
    for sample in samples:
        raw_path = outdir / STAR_DIR / "mtx_conversions" / sample / f"{sample}_raw_matrix.h5ad"
        barcodes_path = outdir / CELLBENDER_DIR / f"{sample}_cellbender_cell_barcodes.csv"
        raw = anndata.read_h5ad(raw_path)
        cell_barcodes = pd.read_csv(barcodes_path, header=None)[0]
        # barcodes written differently from the raw matrix would make every cell an empty droplet
        if not cell_barcodes.isin(raw.obs_names).all():
            raise ValueError(f"not all barcodes of {barcodes_path} are in {raw_path}")
        is_empty = ~raw.obs_names.isin(cell_barcodes)
        profiles[sample] = pd.Series(np.asarray(raw[is_empty].X.sum(axis=0)).ravel(), index=raw.var_names)
    profiles = pd.DataFrame(profiles)
    cpm = profiles / profiles.sum() * 1e6
    abundant_genes = cpm.mean(axis=1).nlargest(top_genes).index
    return np.log1p(cpm.loc[abundant_genes]).corr()


def empty_droplet_sections(correlation, sample_groups, top_genes):
    """Returns the heatmap and the dendrogram of the correlation between samples of their empty droplets."""
    heatmap = report_section(
        "qc_empty_droplets",
        "Empty droplets",
        "How similar the ambient RNA of the samples is: Pearson correlation of the RNA in the empty droplets "
        f"of samples (log1p CPM of the {top_genes} most abundant genes). "
        "Samples clustered together may represent a technical or biological batch.",
        "heatmap",
        **sample_heatmap(correlation, "qc_empty_droplets_heatmap", "Pearson r"),
    )
    tree = report_section(
        "qc_empty_droplets_dendrogram",
        "Empty droplets: dendrogram",
        "Samples clustered by their ambient RNA (distance 1 − r, average linkage). "
        "The further left two branches join, the more different they are.",
        "html",
        image_html(dendrogram_png(1 - correlation, sample_groups, "1 - Pearson r")),
    )
    return [heatmap, tree]


def pseudobulk_pca(adata, samples, top_genes, min_variance_share):
    """Returns the scores of the samples on the fewest PCs that explain min_variance_share of the variance,
    from their summed decontX counts of the cells in adata, and the share of the variance of each PC."""
    counts = sum_per_sample(adata, "ambient_corrected_decontx").loc[samples]
    log_cpm = np.log1p(counts.div(counts.sum(axis=1), axis=0) * 1e6)
    variable_genes = log_cpm.var().nlargest(top_genes).index
    pca = PCA(n_components=min_variance_share, svd_solver="full")
    scores = pca.fit_transform(log_cpm[variable_genes])
    pc_names = [f"PC{number}" for number in range(1, pca.n_components_ + 1)]
    return pd.DataFrame(scores, index=samples, columns=pc_names), pca.explained_variance_ratio_


def explained_by_metadata(scores, sample_groups):
    """Returns for every PC and metadata column the share of the PC's variance between the groups of the column (R²)."""
    total = ((scores - scores.mean()) ** 2).sum()
    r_squared = {}
    for column in sample_groups.columns:
        group_means = scores.groupby(sample_groups.loc[scores.index, column]).transform("mean")
        r_squared[column] = ((group_means - scores.mean()) ** 2).sum() / total
    return pd.DataFrame(r_squared, index=scores.columns)


def pseudobulk_by_cell_type(adata, sample_groups, settings):
    """Makes a pseudobulk PCA of every cell type that has enough samples with enough cells.
    Returns two dicts by cell type: the R² of its PCs by the metadata columns, with the % of variance of each PC,
    and the distances between its samples in these PCs."""
    cells_per_type = pd.crosstab(adata.obs["cell_type"], adata.obs["sample"].astype(str))
    r_squared_by_type = {}
    distances_by_type = {}
    for cell_type in cells_per_type.index:
        has_enough_cells = cells_per_type.loc[cell_type] >= settings["pseudobulk_min_cells"]
        samples = list(cells_per_type.columns[has_enough_cells])
        if len(samples) < settings["pseudobulk_min_samples"]:
            continue
        cells_of_type = adata[adata.obs["cell_type"] == cell_type]
        min_variance_share = settings["pseudobulk_pct_variance"] / 100
        scores, variance_share = pseudobulk_pca(
            cells_of_type, samples, settings["top_genes"], min_variance_share
        )
        r_squared = explained_by_metadata(scores, sample_groups)
        r_squared.insert(0, "pct_variance", 100 * variance_share)
        r_squared_by_type[cell_type] = r_squared
        distances = pdist(scores.to_numpy())
        # dividing by the median distance makes every cell type count equally in the average
        distances_by_type[cell_type] = pd.DataFrame(
            squareform(distances / np.median(distances)), samples, samples
        )
    return r_squared_by_type, distances_by_type


def pseudobulk_sections(r_squared_by_type, distances_by_type, sample_groups, pct_variance):
    """Returns the heatmap and the dendrogram of the pseudobulk distances between samples averaged over
    the cell types, and the table of R² of the PCs by the metadata columns; nothing if no cell type has a PCA."""
    # in a run of few samples no cell type has enough of them
    if not distances_by_type:
        return []
    # a pair of samples is averaged over the cell types that have both
    mean_distances = pd.concat(distances_by_type.values()).groupby(level=0).mean()
    mean_distances = mean_distances.loc[mean_distances.index, mean_distances.index]
    heatmap_settings = sample_heatmap(mean_distances, "qc_pseudobulk_distances_heatmap", "distance")
    # reversed, so that similar samples are yellow as in the empty-droplet heatmap
    heatmap_settings["pconfig"]["reverse_colors"] = True
    heatmap = report_section(
        "qc_pseudobulk_distances",
        "Pseudobulk distances",
        "How different the samples are within the same cell type. For each cell type, the cells of a sample "
        "are summed (pseudobulk), and the distances between samples are measured in the PCs that explain "
        f"{pct_variance}% of the variance. The distances are averaged over the cell types, "
        "1 being a typical distance. A sample with few cells is noisier and lies far from all others.",
        "heatmap",
        **heatmap_settings,
    )
    tree = report_section(
        "qc_pseudobulk_distances_dendrogram",
        "Pseudobulk distances: dendrogram",
        "Samples clustered by their pseudobulk distances (average linkage). The further left two branches join, "
        "the more different they are. A cluster that no metadata bar explains may be a hidden batch.",
        "html",
        image_html(dendrogram_png(mean_distances, sample_groups, "distance")),
    )

    r_squared = pd.concat(r_squared_by_type)
    median_r_squared = r_squared.groupby(level=1, sort=False).median()
    median_r_squared.index = "median " + median_r_squared.index
    r_squared.index = [f"{cell_type} {pc}" for cell_type, pc in r_squared.index]
    headers = {"pct_variance": {"title": "% of variance", "format": "{:,.1f}", "scale": False}}
    for column in sample_groups.columns:
        headers[column] = {"min": 0, "max": 1, "format": "{:,.2f}", "scale": "Reds"}
    table = report_section(
        "qc_pca_metadata",
        "Pseudobulk PCA: what separates the samples",
        "Which metadata columns separate the samples in the pseudobulk PCA of each cell type. "
        f"Each cell type keeps the PCs that together explain {pct_variance}% of its variance, "
        "so the number of PCs differs between cell types. "
        "R² is the share of a PC's variance explained by the column, from 0 to 1. "
        "The first rows are medians over the cell types that have this PC. "
        "A large PC that no column explains may be a hidden batch.",
        "table",
        table_rows(pd.concat([median_r_squared, r_squared])),
        headers=headers,
        pconfig={"id": "qc_pca_metadata_table", "col1_header": "PC", "sort_rows": False},
    )
    return [heatmap, tree, table]
