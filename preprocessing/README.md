# Preprocessing

Turns one samplesheet of FASTQs into a preprocessed AnnData with cell types.
The steps run as a chain of Slurm jobs.
It works on in-house data and on the samplesheets written by `public_data/`.

```mermaid
flowchart LR
    sheet["Samplesheet of one dataset<br/>(samplesheet.csv)"]
    run["Chosen samples and settings of the run<br/>(outdir/samplesheet.csv, outdir/config.yaml)"]

    subgraph jobs ["Slurm jobs submitted by run_pipeline.py"]
        counts["Count matrix of each sample<br/>(results/starsolo/)"]
        screen["Genomes the reads map to<br/>(results/fastq_screen/)"]
        cells["One AnnData of all samples<br/>(results/scdownstream/)"]
        cellassign["Cell type of every cell<br/>(results/cellassign/)"]
        velocity["Spliced and unspliced counts<br/>(results/velocyto_decontx/)"]
        h5ad["Final AnnData<br/>(results/final/merged.h5ad)"]
        report["QC report<br/>(results/qc_report/qc_report.html)"]
    end

    sheet -->|"Choose the samples and the mode<br/>(1_curate)"| run
    run -->|"Align and count the reads<br/>with STARsolo in nf-core/scrnaseq<br/>(2_scrnaseq)"| counts
    run -->|"Screen the reads for other species<br/>with FastQ Screen<br/>(2_fastq_screen, optional)"| screen
    counts -->|"Run nf-core/scdownstream (3_scdownstream):<br/>1. call cells with CellBender<br/>2. remove ambient RNA with decontX<br/>3. filter cells by QC<br/>4. remove doublets with scDblFinder<br/>5. label cell types with CellTypist and SingleR<br/>6. merge the samples, PCA, UMAP, clusters"| cells
    cells -->|"Assign cell types with CellAssign<br/>(4_cellassign, optional)"| cellassign
    cells -->|"Count spliced and unspliced reads,<br/>remove ambient RNA with decontX<br/>(4_velocity_decontx, optional)"| velocity
    cells -->|"Collect everything in one file<br/>(5_finalize)"| h5ad
    cellassign -->|"Add"| h5ad
    velocity -->|"Add"| h5ad
    h5ad -->|"Check the samples for metadata errors<br/>and hidden batches (6_qc_report)"| report
    screen -->|"Add"| report
```

Each job starts when the jobs it needs have finished, so you can start the next dataset right away with another outdir.

## 1. Set up

Do this once, from the repository root:

1. Fill in the TODOs of `preprocessing/config.yaml` and set its Slurm partitions and GPU to those of your cluster.
2. Create the conda environment `scrnaseq`, download the genomes of FastQ Screen into `<cache_dir>/FastQ_Screen_Genomes/`
   and build our container image into `<cache_dir>/containers/`:
   ```bash
   bash setup.sh <cache_dir of config.yaml>
   ```

The only image we build ourselves is CellBender 0.4.0 (`containers/cellbender/`).
The image that comes with nf-core/scdownstream has CellBender 0.3.2, which does not run on H100 GPUs.

## 2. Write the samplesheet (if using in-house data)

Write one row per sequencing run.
Runs of the same sample have the same `sample` name and must have the same protocol and metadata.
`protocol` is the `--protocol` of nf-core/scrnaseq, e.g. `10XV3`.
FASTQ paths can be absolute or relative to the folder of the samplesheet.

```
sample,fastq_1,fastq_2,protocol,sample_genotype
WT_1,/data/WT_1_L001_R1.fastq.gz,/data/WT_1_L001_R2.fastq.gz,10XV3,WT
WT_1,/data/WT_1_L002_R1.fastq.gz,/data/WT_1_L002_R2.fastq.gz,10XV3,WT
KO_1,/data/KO_1_L001_R1.fastq.gz,/data/KO_1_L001_R2.fastq.gz,10XV3,KO
```

For GEO studies, `public_data/organize_fetchngs.py` writes this file for you.

Any other column is sample metadata, like `sample_genotype` in this example.
The columns you list in `metadata_columns` of `config.yaml` are copied to obs of the final h5ad.

## 3. Start a run

1. Activate the environment: `conda activate scrnaseq`.
2. From the repository root, run:
   ```bash
   python preprocessing/run_pipeline.py <samplesheet.csv> <outdir>
   ```
3. The script shows the samples with their metadata and asks which samples to analyse and in which mode:

   | question | answer | meaning |
   |---|---|---|
   | Samples | `1,3,5`, `1-5` | take these samples |
   | | Enter | take all samples |
   | Take GSM1, GSM2? | Enter | yes |
   | | anything else | choose again |
   | Mode (sc, sn) | `sc` / `sn` | cells or nuclei; each mode has its own settings under `modes` in `config.yaml` |

To skip the questions, add `--mode sc` or `--mode sn`. The run then takes all samples of the samplesheet.

The script then submits the jobs and prints their IDs. The log of each step is in `<outdir>/slurm_logs/`.

Each run has its own copy of `config.yaml`, so later edits of `preprocessing/config.yaml` do not change a run that has already started.
The code is different: every job reads it when it starts, so do not change the repository while jobs are waiting in the queue.

## 4. Results

```
<outdir>/
├── README.txt                       what was run, by whom and on which samples
├── config.yaml, samplesheet.csv     the settings and samples of this run
├── slurm_logs/                      one log per step
├── scrnaseq/, scdownstream/         Nextflow launch folders with work/ (delete them when the run is done)
└── results/
    ├── starsolo/                    STARsolo output and the count matrices of each sample
    ├── fastq_screen/                FastQ Screen of each sample and fastq_screen.conf with the genomes
    ├── scdownstream/                QC report, plots and tables of nf-core/scdownstream
    ├── cellassign/                  cell_types.tsv: the cell type and its probability for every cell
    ├── final/merged.h5ad            the final AnnData
    └── qc_report/qc_report.html     the QC report; open this first
```

The final h5ad contains:

| Where | What |
|---|---|
| `X` | normalised counts (log1p) |
| `layers['raw_counts']` | the counts from STARsolo |
| `layers['ambient_corrected_decontx']` | the counts after decontX removed ambient RNA; all analysis steps use these |
| `layers['spliced']`, `['unspliced']`, `['ambiguous']` | only with `run_velocyto: true`: velocyto counts after decontX, the same three with `_raw` before it, and `obs['velocity_contamination']` |
| `obs` | QC metrics, `doublet_score`, `ambient_fraction_removed`, `stress_score` (only with `stress_genes`), the clusters `leiden_0.25`, `leiden_0.5` and `leiden_1.0`, `protocol` (the 10x chemistry), your metadata columns and the cell types: `cell_type` (a copy of the column in `cell_types: main`), `cellassign` and `cellassign_probability`, `celltypist_<model>_per_cell` and its `_confidence`, `singler_<id>_per_cell` and its `_pruned` labels, and the majority label of each cluster, e.g. `celltypist_<model>_aggregated_…` |
| `obsm` | `X_pca`, `X_umap` and `cellassign_probabilities` (the probability of every cell type) |
| `obsp` | the neighbour graph behind the UMAP and the clusters |
| `uns['pipeline']` | the settings and software versions of the run |

## 5. Copy to storage

When a run has finished, copy its logs, reports, tables and the final h5ad from the server to your storage.
The large intermediate files (BAM, count matrices, h5/h5ad/pkl) stay in the outdir on the server until you delete it.
Of `work/`, only the logs of each task (`.command.*`, `.exitcode`) are copied.

```bash
rsync -avPh --prune-empty-dirs \
    --exclude='/*/.nextflow/' \
    --include='/*/work/??/*/.command.*' \
    --include='/*/work/??/*/.exitcode' \
    --include='/results/final/*.h5ad' \
    --include='*/' \
    --exclude='/*/work/**' \
    --exclude='*.bam' --exclude='*.tab' --exclude='*.gz' \
    --exclude='*.h5' --exclude='*.h5ad' --exclude='*.pkl' \
    username@server:/path/to/outdir/ /path/to/new/folder 
```

Add `-n --stats` to only list the files and their total size.

## What each step does

| Step | What it does | Settings in `config.yaml` |
|---|---|---|
| 2_scrnaseq | STARsolo aligns the reads and counts them per gene and cell, intronic reads included | `star_feature` of the mode, `scrnaseq_params` |
| 2_fastq_screen | FastQ Screen maps 100 000 reads of each FASTQ to other genomes to find contamination | `run_fastq_screen`, `fastq_screen_genomes` |
| 3_scdownstream | nf-core/scdownstream calls cells, removes ambient RNA and doublets, filters, labels and clusters the cells | `qc`, `scdownstream_params`, `cell_types` |
| 4_cellassign | CellAssign assigns a cell type from the marker file to every cell | `cell_types: cellassign` |
| 4_velocity_decontx | a second STARsolo run counts spliced and unspliced reads, decontX corrects them | `run_velocyto` |
| 5_finalize | collects everything in `merged.h5ad` and scores the stress genes | `cell_types: main`, `stress_genes` |
| 6_qc_report | MultiQC report: what each step did to every sample, sex check, hidden batches, UMAPs, cell type shares | `qc_report`, `sex_genes`, `contaminant_genome` |

## Files

```
preprocessing/
├── config.yaml               all settings of a run, grouped by step
├── run_pipeline.py           starts one run
├── 1_curate/                 curate_samples.py
├── 2_scrnaseq/               scrnaseq.config
├── 2_fastq_screen/           screen_reads.py
├── 3_scdownstream/           prepare_scdownstream.py, cellbender_priors.py, scdownstream.config
├── 4_cellassign/             cellassign.py, marker_gene_sets/
├── 4_velocity_decontx/       velocity_decontx.py, velocity_decontx.R
├── 5_finalize/               finalize_adata.py
└── 6_qc_report/              qc_report.py, which imports sample_qc.py, sample_similarity.py, multiqc_parts.py
```

The number of a step folder is its order. Steps of the same number run at the same time.
The `.config` files of steps 2 and 3 hold the Slurm and container settings of the Nextflow tasks;
their nf-core parameters are `scrnaseq_params` and `scdownstream_params` in `config.yaml`.

## Good to know

**There are two kinds of counts.**
`raw_counts` are the counts from STARsolo. `ambient_corrected_decontx` are the same counts after decontX.
CellBender is only used to decide which barcodes are cells; its corrected counts are not kept.
The QC columns from scdownstream (`total_counts`, `pct_counts_mt`, …) are calculated on the decontX counts.
`total_counts_raw` and `n_genes_by_counts_raw` are calculated on the raw counts.

**Check the CellBender settings before you trust the number of cells.**
For every sample the pipeline chooses how many cells and droplets CellBender should expect:
75% of the cells STARsolo called, and all barcodes down to the peak of empty droplets.
Look at the `warnings` column of `<outdir>/scdownstream/cellbender_priors.tsv`.
The codes are explained at the top of `cellbender_priors.py`.
These rules were tuned on mouse kidney nuclei with a lot of ambient RNA, so look more carefully at other tissues.

**QC is mild on purpose.**
It removes cells with fewer than 200 genes or 200 counts, and cells with more than 5% (nuclei) or 15% (cells) mitochondrial counts.
Stricter filtering is left to your analysis.
You can change the thresholds under `qc` and `modes` in `config.yaml`.

**CellAssign has no "unknown" type.**
Every cell gets one of the cell types of the marker file, even if its real type is not listed.
So list every cell type you expect, and look at `cellassign_probability` before you trust a label.
If none of the other four fits agrees with the best one, `slurm_logs/cellassign_*.log` has a warning.

**Velocyto is off by default.**
It needs a second alignment of all samples.
With `run_velocyto: true` the final h5ad also has the layers `spliced`, `unspliced` and `ambiguous` (after decontX) and the same three with `_raw` (before decontX).
