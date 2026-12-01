"""Builds the Sample QC table of the QC report: what each step of the pipeline did to every sample,
from the sequencing to the final cells, with the values beyond the limits in config.yaml in red,
and the heatmap of how far each value lies from the other samples."""

import re
from pathlib import Path

import pandas as pd
from multiqc_parts import report_section, table_rows
from scipy.stats import median_abs_deviation

STAR_DIR = Path("results/starsolo/star")
CELLBENDER_DIR = Path("results/scdownstream/02_quality_control/empty_droplet_removal")
PRIORS_TSV = Path("scdownstream/cellbender_priors.tsv")
SIZES_TSV = Path("results/scdownstream/02_quality_control/sizes/sizes.tsv")
SCREEN_DIR = Path("results/fastq_screen")
# obs columns whose median over the final cells of a sample goes to the table;
# finalize adds stress_score only with stress_genes
CELL_MEDIANS = ["total_counts", "stress_score"]
# the metric columns in the order of the pipeline steps, with the description shown when the mouse is over the name
METRIC_HEADERS = {
    "q30_rna_read": {
        "description": "Share of bases of the RNA read with quality of at least 30 (error ≤ 0.1%); "
        "differs between sequencing runs (STARsolo)",
        "format": "{:,.3f}",
    },
    "multimapped_reads_pct": {
        "description": "% of reads mapped to several places of the genome: rRNA, repeats, paralogs (STAR)",
        "format": "{:,.1f}",
    },
    "unmapped_reads_pct": {
        "description": "% of reads that did not map: adapters, low quality, another species (STAR)",
        "format": "{:,.1f}",
    },
    "other_species_reads_pct": {
        "description": "% of the screened RNA reads that map only to the genome of the other species, "
        "e.g. human in a mouse sample (FastQ Screen; contaminant_genome in config.yaml)",
        "format": "{:,.2f}",
    },
    "cellbender_priors_warnings": {
        "description": "Warnings of cellbender_priors.py; the top of that script explains the codes",
        "scale": False,
    },
    "empty_peak_umi": {
        "description": "UMI of a typical empty droplet: how much free RNA the suspension had (cellbender_priors.py)",
        "format": "{:,.0f}",
    },
    "cellbender_extra_cells_pct": {
        "description": "How many % more droplets CellBender called cells than EmptyDrops; negative if fewer",
        "format": "{:,.0f}",
    },
    "cellbender_warnings": {
        "description": "Number of warnings in the CellBender report of the sample; the description lists them",
        "format": "{:,.0f}",
        "scale": "Reds",
    },
    "decontx_removed_pct": {
        "description": "% of the raw UMI of the final cells that decontX removed as ambient RNA",
        "format": "{:,.1f}",
    },
    "qc_removed_pct": {
        "description": "% of the CellBender cells removed by the QC thresholds, mostly debris of broken cells",
        "format": "{:,.1f}",
    },
    "doublets_removed_pct": {
        "description": "% of the cells left after the QC thresholds that scDblFinder removed as doublets",
        "format": "{:,.1f}",
    },
    "final_cells": {"description": "Cells in the final h5ad", "format": "{:,.0f}"},
    "median_total_counts": {"description": "Median UMI of a final cell, after decontX", "format": "{:,.0f}"},
    "median_stress_score": {
        "description": "Median AUCell score of the dissociation stress genes in a final cell",
        "format": "{:,.2f}",
    },
}


def star_percentages(path):
    """Returns the percentages of a STAR Log.final.out by name, e.g. {'Uniquely mapped reads %': 72.36}."""
    percentages = {}
    for line in path.read_text().splitlines():
        # lines like '      Mismatch rate per base, % |	0.34%'
        if line.rstrip().endswith("%"):
            name, value = line.split("|")
            percentages[name.strip()] = float(value.strip().rstrip("%"))
    return percentages


def cellbender_warnings(report_path):
    """Returns the warnings listed at the end of a CellBender report, e.g. ['Back-tracking in training ELBO.']."""
    report = report_path.read_text()
    warnings_start = report.index('id="Summary-of-warnings:"')
    warnings = re.findall(r"<p>(.*?)</p>", report[warnings_start:])
    # a report without warnings lists 'None.'
    return [warning for warning in warnings if warning != "None."]


def genome_only_pct(screen_paths, genome):
    """Returns the % of the reads FastQ Screen mapped that map only to one genome, e.g. 'Human',
    over the _screen.txt files of one sample."""
    screened_reads = 0
    genome_only_reads = 0
    for path in screen_paths:
        # the first line holds the FastQ Screen version, the last one %Hit_no_genomes
        screen = pd.read_csv(path, sep="\t", skiprows=1, index_col="Genome")
        screened_reads += screen.loc[genome, "#Reads_processed"]
        genome_only_reads += screen.loc[genome, ["#One_hit_one_genome", "#Multiple_hits_one_genome"]].sum()
    return 100 * genome_only_reads / screened_reads


def step_metrics(outdir, samples, star_feature):
    """Returns per sample the metrics of the steps before the final h5ad: sequencing and mapping,
    the priors of CellBender, and the cells CellBender called and the filters after it removed."""
    priors = pd.read_csv(outdir / PRIORS_TSV, sep="\t", index_col="sample")
    # a row per step (filtered by CellBender, thresholded, dedoubleted), a column per sample
    sizes = pd.read_csv(outdir / SIZES_TSV, sep="\t", index_col="state")
    rows = {}
    for sample in samples:
        sample_dir = outdir / STAR_DIR / sample
        summary_path = sample_dir / f"{sample}.Solo.out" / star_feature / "Summary.csv"
        summary = pd.read_csv(summary_path, header=None, index_col=0).iloc[:, 0]
        log = star_percentages(sample_dir / f"{sample}.Log.final.out")
        cellbender_cells = sizes.loc["filtered", sample]
        qc_cells = sizes.loc["thresholded", sample]
        final_cells = sizes.loc["dedoubleted", sample]
        rows[sample] = {
            "q30_rna_read": float(summary["Q30 Bases in RNA read"]),
            "multimapped_reads_pct": log["% of reads mapped to multiple loci"]
            + log["% of reads mapped to too many loci"],
            "unmapped_reads_pct": log["% of reads unmapped: too many mismatches"]
            + log["% of reads unmapped: too short"]
            + log["% of reads unmapped: other"],
            "cellbender_priors_warnings": priors.loc[sample, "warnings"],
            "empty_peak_umi": priors.loc[sample, "empty_peak_umi"],
            "cellbender_extra_cells_pct": 100 * (cellbender_cells / priors.loc[sample, "emptydrops_cells"] - 1),
            "qc_removed_pct": 100 * (1 - qc_cells / cellbender_cells),
            "doublets_removed_pct": 100 * (1 - final_cells / qc_cells),
            "final_cells": final_cells,
        }
    metrics = pd.DataFrame.from_dict(rows, orient="index")
    priors_warnings = metrics["cellbender_priors_warnings"]
    metrics["cellbender_priors_warnings"] = priors_warnings.where(priors_warnings != "none")
    return metrics


def red_beyond(limits):
    """Returns the MultiQC rule that shows the values beyond the limits of a column in red,
    e.g. {'max': 70} gives {'fail': [{'gt': 70}]}."""
    rules = []
    if "max" in limits:
        rules.append({"gt": limits["max"]})
    if "min" in limits:
        rules.append({"lt": limits["min"]})
    return {"fail": rules}


def robust_z(table):
    """Returns how far each value is from the median of its column, in standard deviations
    estimated as 1.4826 × MAD."""
    deviations = median_abs_deviation(table, scale="normal", nan_policy="omit")
    return (table - table.median()) / deviations


def sample_qc_sections(outdir, adata, labels, metadata, settings, star_feature, contaminant_genome):
    """Returns the Sample QC table, with the metadata columns first, and the heatmap of its z-scores.
    labels gives the name of each sample in the report, e.g. {'GSM5287269': 'GSM5287269: CTCF KO mouse 1'};
    contaminant_genome is the FastQ Screen genome of the other species, e.g. 'Human', or None if it was not screened."""
    warnings_by_sample = {}
    for sample in labels.index:
        report_path = outdir / CELLBENDER_DIR / f"{sample}_cellbender_report.html"
        warnings_by_sample[sample] = cellbender_warnings(report_path)
    # e.g. {'Back-tracking in training ELBO.': 3}, most frequent first
    samples_per_warning = pd.Series(warnings_by_sample).explode().value_counts()
    warning_summary = []
    for warning, n_samples in samples_per_warning.items():
        warning_summary.append(f"{warning.rstrip('.')} ({n_samples} samples)")
    warning_text = "; ".join(warning_summary) or "none"

    # the files of each sample are named by its ID, not by its label
    metrics = step_metrics(outdir, labels.index, star_feature)
    metrics["cellbender_warnings"] = pd.Series(warnings_by_sample).map(len)
    if contaminant_genome:
        other_species = {}
        for sample in labels.index:
            screen_paths = list((outdir / SCREEN_DIR / sample).glob("*_screen.txt"))
            other_species[sample] = genome_only_pct(screen_paths, contaminant_genome)
        metrics["other_species_reads_pct"] = pd.Series(other_species)
    metrics = metrics.rename(index=labels)
    # total_counts are the UMI after decontX, total_counts_raw before it
    cell_totals = adata.obs.groupby("sample", observed=True)[["total_counts_raw", "total_counts"]].sum()
    metrics["decontx_removed_pct"] = 100 * (1 - cell_totals["total_counts"] / cell_totals["total_counts_raw"])
    median_columns = [column for column in CELL_MEDIANS if column in adata.obs]
    cell_medians = adata.obs.groupby("sample", observed=True)[median_columns].median()
    metrics = metrics.join(cell_medians.add_prefix("median_"))
    metrics = metrics[[column for column in METRIC_HEADERS if column in metrics]]

    headers = {column: {"scale": False} for column in metadata.columns}
    for column in metrics.columns:
        headers[column] = dict(METRIC_HEADERS[column])
    for column, limits in settings["flag_limits"].items():
        headers[column]["cond_formatting_rules"] = red_beyond(limits)
    table_section = report_section(
        "qc_sample_qc",
        "Sample QC",
        "The reports of the steps hold the details: results/starsolo/multiqc/multiqc_report.html "
        "for sequencing and mapping, results/fastq_screen/&lt;sample&gt;/*_screen.html for the genomes "
        "the reads map to, "
        "results/scdownstream/02_quality_control/empty_droplet_removal/&lt;sample&gt;_cellbender_report.html "
        "for CellBender, results/scdownstream/10_reports/qc-report.html for the QC thresholds and doublets.\n\n"
        f"CellBender warnings in this run: {warning_text}.",
        "table",
        table_rows(metadata.join(metrics)),
        headers=headers,
        pconfig={"id": "qc_sample_qc_table", "col1_header": "sample"},
    )

    z_scores = robust_z(metrics.select_dtypes("number"))
    z_limit = settings["z_colour_limit"]
    # a missing value, e.g. of a sample without an empty-droplet peak, stays blank
    z_values = z_scores.round(2).astype(object).where(z_scores.notna(), None)
    z_section = report_section(
        "qc_sample_qc_z",
        "Sample QC z-scores",
        "How far each value of the Sample QC table lies from the median of all samples, in robust standard "
        "deviations (1.4826 × MAD). Samples that deviate together in several columns may be a technical batch.",
        "heatmap",
        z_values.to_numpy().tolist(),
        xcats=list(z_scores.columns),
        ycats=list(z_scores.index),
        pconfig={
            "id": "qc_sample_qc_z_heatmap",
            "xlab": "metric",
            "ylab": "sample",
            "min": -z_limit,
            "max": z_limit,
            "colstops": [[0, "#2166ac"], [0.5, "#f7f7f7"], [1, "#b2182b"]],
            "xcats_samples": False,
            "square": False,
            "cluster_cols": False,
            "cluster_switch_clustered_active": True,
        },
    )
    return [table_section, z_section]
