#!/usr/bin/env python3
"""Checks a finished run for metadata errors and hidden technical batches
and writes the MultiQC report <outdir>/results/qc_report/qc_report.html.
The settings are under qc_report and by_species in config.yaml.
sample_qc.py builds the table of what each step did to every sample, sample_similarity.py compares the samples,
multiqc_parts.py draws the parts of the report; each section of the report explains itself.
"""

import argparse
import json
import shutil
import subprocess
import sys
from pathlib import Path

import anndata
import colorcet
import numpy as np
import pandas as pd
import yaml
from multiqc_parts import report_section, table_rows, umap_panels_html
from sample_qc import sample_qc_sections
from sample_similarity import (
    call_sex,
    empty_droplet_sections,
    empty_droplets,
    pseudobulk_by_cell_type,
    pseudobulk_sections,
    sex_section,
    sum_per_sample,
)

FINAL_H5AD = Path("results/final/merged.h5ad")
REPORT_DIR = Path("results/qc_report")
SEX_COLUMN = "sample_sex"
TITLE_COLUMN = "sample_title"


def umap_section(adata, columns):
    """Returns the section with a UMAP panel for each of the columns that obs has, each column once."""
    shown_columns = [column for column in dict.fromkeys(columns) if column in adata.obs]
    return report_section(
        "qc_umap",
        "UMAP",
        "Colour scales of numeric values end at the 99th percentile.",
        "html",
        umap_panels_html(adata, shown_columns),
    )


def cell_type_section(adata):
    """Returns the bar plot of the cells of each type in every sample, in % by default."""
    cells_per_type = pd.crosstab(adata.obs["sample"], adata.obs["cell_type"])
    categories = {}
    for cell_type, colour in zip(cells_per_type.columns, colorcet.glasbey):
        categories[cell_type] = {"name": cell_type, "color": colour}
    return report_section(
        "qc_cell_types",
        "Cell types",
        "Share of the cells of each type (obs cell_type, from the cell_types main of config.yaml) in every sample. "
        "A type found in only a few samples "
        "may be another tissue that got into them; a sample whose composition matches the other group "
        "may be swapped.",
        "bargraph",
        table_rows(cells_per_type),
        categories=categories,
        pconfig={"id": "qc_cell_types_bargraph", "ylab": "cells", "cpswitch_c_active": False},
    )


def write_report(sections, outdir):
    """Writes each section to results/qc_report/sections/<id>_mqc.json and builds qc_report.html from them."""
    report_dir = outdir / REPORT_DIR
    # MultiQC reads only this folder: it would merge the multiqc.parquet of the previous report into the new one
    sections_dir = report_dir / "sections"
    # a section of an earlier run, e.g. of a cell type that is gone now, would stay in the report
    if sections_dir.exists():
        shutil.rmtree(sections_dir)
    sections_dir.mkdir(parents=True)
    for section in sections:
        (sections_dir / f"{section['id']}_mqc.json").write_text(json.dumps(section, default=float))
    section_order = [section["id"] for section in sections]
    # MultiQC's colours of values like 'pass', 'male' or 'female', with female pink instead of red:
    # red is for the values beyond flag_limits
    colours = [
        {"blue": "#337ab7"},
        {"lbue": "#5bc0de"},
        {"pass": "#5cb85c"},
        {"warn": "#f0ad4e"},
        {"fail": "#d9534f"},
        {"male": "#5bc0de"},
        {"female": "#e377c2"},
    ]
    # compute nodes may have no internet for MultiQC's version check
    multiqc_config = {
        "custom_content": {"order": section_order},
        "table_cond_formatting_colours": colours,
        "no_version_check": True,
    }
    subprocess.run(
        [
            sys.executable,
            "-m",
            "multiqc",
            str(sections_dir),
            "--outdir",
            str(report_dir),
            "--filename",
            "qc_report.html",
            "--title",
            f"QC report: {outdir.name}",
            "--force",
            "--cl-config",
            yaml.safe_dump(multiqc_config, default_flow_style=True),
        ],
        check=True,
    )


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("outdir", type=Path, help="Output folder of the run")
    args = parser.parse_args()

    config = yaml.safe_load((args.outdir / "config.yaml").read_text())
    settings = config["qc_report"]
    species_settings = config["by_species"][config["species"]]
    adata = anndata.read_h5ad(args.outdir / FINAL_H5AD)
    adata.obs["log1p_total_counts_raw"] = np.log1p(adata.obs["total_counts_raw"])

    metadata_columns = [column for column in config["metadata_columns"] if column in adata.obs]
    adata.obs["sample"] = adata.obs["sample"].astype(str)
    sample_metadata = adata.obs.groupby("sample")[metadata_columns].first()
    # samples are shown as '<sample>: <sample_title>', e.g. 'GSM5287269: CTCF KO mouse 1, sample A'
    labels = pd.Series(sample_metadata.index, index=sample_metadata.index)
    if TITLE_COLUMN in sample_metadata:
        labels = labels + ": " + sample_metadata[TITLE_COLUMN].astype(str)
    adata.obs["sample"] = adata.obs["sample"].map(labels).astype("category")
    sample_metadata = sample_metadata.rename(index=labels)
    n_values = sample_metadata.nunique()
    # the columns that differ between samples; the title is already in the label
    shown_columns = [column for column in metadata_columns if column != TITLE_COLUMN and n_values[column] > 1]
    # a column with a different value in every sample would explain every PC fully
    group_columns = [column for column in shown_columns if n_values[column] < len(sample_metadata)]
    # a missing value is a group of its own
    sample_groups = sample_metadata[group_columns].astype(str)

    sex_genes = species_settings["sex_genes"]
    raw_counts = sum_per_sample(adata, "raw_counts")
    sex = call_sex(raw_counts, sex_genes["female"], sex_genes["male"], settings["min_sex_share"])
    if SEX_COLUMN in sample_metadata:
        sex.insert(0, SEX_COLUMN, sample_metadata[SEX_COLUMN])

    # the files of each sample are named by its ID, not by its label
    empty_correlation = empty_droplets(args.outdir, labels.index, settings["top_genes"])
    empty_correlation = empty_correlation.rename(index=labels, columns=labels)
    r_squared_by_type, distances_by_type = pseudobulk_by_cell_type(adata, sample_groups, settings)

    star_feature = config["modes"][config["mode"]]["star_feature"]
    metadata = sample_metadata[shown_columns]
    contaminant_genome = species_settings["contaminant_genome"]
    # FastQ Screen is optional, and its genomes may leave out the other species
    if not config["run_fastq_screen"] or contaminant_genome not in config["fastq_screen_genomes"]:
        contaminant_genome = None
    sections = sample_qc_sections(args.outdir, adata, labels, metadata, settings, star_feature, contaminant_genome)
    sections.append(sex_section(sex, settings["min_sex_share"]))
    sections += empty_droplet_sections(empty_correlation, sample_groups, settings["top_genes"])
    sections += pseudobulk_sections(
        r_squared_by_type, distances_by_type, sample_groups, settings["pseudobulk_pct_variance"]
    )
    sections.append(umap_section(adata, settings["umap_colors"] + shown_columns))
    sections.append(cell_type_section(adata))
    write_report(sections, args.outdir)


if __name__ == "__main__":
    main()
