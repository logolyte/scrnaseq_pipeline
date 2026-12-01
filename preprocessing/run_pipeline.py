#!/usr/bin/env python3
"""Preprocesses one dataset: asks which samples to take, submits the steps to Slurm as a chain of jobs and returns.
With --mode it takes all samples and asks nothing.
Run it on the login node in the scrnaseq environment; rerun it with the same outdir after a failure."""

import argparse
import os
import subprocess
import sys
from pathlib import Path

import pandas as pd
import yaml

PIPELINE_DIR = Path(__file__).resolve().parent
SCRNASEQ = "nf-core/scrnaseq -r 4.2.0"
# scdownstream has no releases yet
SCDOWNSTREAM = "nf-core/scdownstream -r d9264b35ed88b648baf157d76bd9b261344fb585"
# the Nextflow jobs run only the driver; the tasks are separate jobs
SLURM_OPTIONS = {
    "scrnaseq": "--cpus-per-task=2 --mem=8G --time=72:00:00",
    "fastq_screen": "--cpus-per-task=8 --mem=16G --time=24:00:00",
    "velocyto": "--cpus-per-task=2 --mem=8G --time=72:00:00",
    "prepare_scdownstream": "--cpus-per-task=1 --mem=8G --time=01:00:00",
    "scdownstream": "--cpus-per-task=2 --mem=8G --time=72:00:00",
    "cellassign": "--cpus-per-task=8 --mem=16G --time=24:00:00",
    "velocity_decontx": "--cpus-per-task=4 --mem=64G --time=24:00:00",
    "finalize": "--cpus-per-task=2 --mem=64G --time=04:00:00",
    "qc_report": "--cpus-per-task=4 --mem=64G --time=04:00:00",
}


def write_params(launch_dir, step_params, run_params):
    """Writes launch_dir/params.yaml: the params of the step in config.yaml plus the values of this run."""
    params = step_params | run_params
    launch_dir.mkdir(parents=True, exist_ok=True)
    (launch_dir / "params.yaml").write_text(yaml.safe_dump(params, sort_keys=False))


def nextflow_command(pipeline, config):
    """Builds the command that runs a Nextflow pipeline from its launch folder."""
    return f"nextflow run {pipeline} -profile singularity,gpu -c {config} -params-file params.yaml -resume"


def python_command(script, outdir):
    """Builds the command that runs one of our Python steps on the output folder."""
    return f"{sys.executable} {PIPELINE_DIR / script} {outdir}"


def submit(step, command, launch_dir, after, outdir):
    """Submits a step that starts once the jobs in `after` have succeeded and returns its job ID."""
    options = [
        "--parsable",
        "--partition=smp",
        f"--job-name={step}",
        f"--chdir={launch_dir}",
        f"--output={outdir / 'slurm_logs' / step}_%j.log",
    ]
    options += SLURM_OPTIONS[step].split()
    if after:
        options += ["--dependency=afterok:" + ":".join(after), "--kill-on-invalid-dep=yes"]
    result = subprocess.run(["sbatch", *options, "--wrap", command], stdout=subprocess.PIPE, text=True, check=True)
    job_id = result.stdout.strip()
    print(f"{step}: {job_id}")
    return job_id


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("samplesheet", type=Path, help="One row per run: sample, fastq_1, fastq_2, protocol, metadata")
    parser.add_argument("outdir", type=Path, help="Output folder of this run")
    parser.add_argument("--mode", help="A mode of config.yaml, e.g. sn; takes all samples without asking")
    args = parser.parse_args()
    outdir = args.outdir.resolve()

    # curate_samples.py writes config.yaml last, so an existing one means the samples are chosen
    if not (outdir / "config.yaml").exists():
        curate_command = [sys.executable, PIPELINE_DIR / "1_curate" / "curate_samples.py", args.samplesheet, outdir]
        if args.mode:
            curate_command += ["--mode", args.mode]
        subprocess.run(curate_command, check=True)
    config = yaml.safe_load((outdir / "config.yaml").read_text())
    # a rerun keeps the mode of the first run, so a different --mode would be ignored silently
    if args.mode and args.mode != config["mode"]:
        raise ValueError(f"--mode {args.mode}, but the run in {outdir} was started with mode {config['mode']}")

    # the jobs inherit this environment; Nextflow and the .config files read these variables
    cache_dir = Path(config["cache_dir"])
    os.environ.update({
        "NXF_HOME": str(cache_dir / "nextflow"),
        "NXF_SINGULARITY_CACHEDIR": str(cache_dir / "singularity_cache"),
        "APPTAINER_CACHEDIR": str(cache_dir / "apptainer_cache"),
        "CONTAINER_DIR": str(cache_dir / "containers"),
        "NXF_OPTS": "-Xms1g -Xmx4g",
        "SBATCH_ACCOUNT": config["slurm_account"],
        "CELLBENDER_PRIORS": str(outdir / "scdownstream" / "cellbender_priors.tsv"),
    })
    for variable in ["NXF_HOME", "NXF_SINGULARITY_CACHEDIR", "APPTAINER_CACHEDIR"]:
        Path(os.environ[variable]).mkdir(parents=True, exist_ok=True)
    (outdir / "slurm_logs").mkdir(exist_ok=True)

    reference = config["reference"]
    scrnaseq_params = {
        "input": str(outdir / "samplesheet.csv"),
        "outdir": str(outdir / "results" / "starsolo"),
        "protocol": config["protocol"],
        "star_feature": config["modes"][config["mode"]]["star_feature"],
        "fasta": reference["fasta"],
        "gtf": reference["gtf"],
        "star_index": reference["star_index"],
    }
    scrnaseq_dir = PIPELINE_DIR / "2_scrnaseq"
    write_params(outdir / "scrnaseq", config["scrnaseq_params"], scrnaseq_params)
    command = nextflow_command(SCRNASEQ, scrnaseq_dir / "scrnaseq.config")
    scrnaseq_job = submit("scrnaseq", command, outdir / "scrnaseq", [], outdir)

    qc_report_after = []
    if config["run_fastq_screen"]:
        command = python_command("2_fastq_screen/screen_reads.py", outdir)
        qc_report_after.append(submit("fastq_screen", command, outdir, [], outdir))

    command = python_command("3_scdownstream/prepare_scdownstream.py", outdir)
    prepare_job = submit("prepare_scdownstream", command, outdir, [scrnaseq_job], outdir)

    scdownstream_dir = PIPELINE_DIR / "3_scdownstream"
    scdownstream_params = {
        "input": str(outdir / "scdownstream" / "samplesheet.csv"),
        "outdir": str(outdir / "results" / "scdownstream"),
        "species": config["species"],
    }
    cell_types = config["cell_types"]
    if cell_types["celltypist"]:
        scdownstream_params["celltypist_model"] = ",".join(cell_types["celltypist"])
    celldex_references = outdir / "scdownstream" / "celldex_references.csv"
    if cell_types["singler"]:
        scdownstream_params["celldex_reference"] = str(celldex_references)
    write_params(outdir / "scdownstream", config["scdownstream_params"], scdownstream_params)
    if cell_types["singler"]:
        # e.g. id,label,reference,version / hpca,label.main,hpca,2024-02-26
        pd.DataFrame(cell_types["singler"]).to_csv(celldex_references, index=False)
    command = nextflow_command(SCDOWNSTREAM, scdownstream_dir / "scdownstream.config")
    scdownstream_job = submit("scdownstream", command, outdir / "scdownstream", [prepare_job], outdir)

    finalize_after = [scdownstream_job]
    if cell_types["cellassign"]:
        command = python_command("4_cellassign/cellassign.py", outdir)
        finalize_after.append(submit("cellassign", command, outdir, [scdownstream_job], outdir))
    if config["run_velocyto"]:
        # the same scrnaseq run, counting spliced and unspliced reads
        velocyto_params = scrnaseq_params | {
            "outdir": str(outdir / "results" / "velocyto"),
            "star_feature": "Gene Velocyto",
            # the scrnaseq step already ran FastQC and MultiQC on the same FASTQs
            "skip_fastqc": True,
            "skip_multiqc": True,
        }
        write_params(outdir / "velocyto", config["scrnaseq_params"], velocyto_params)
        command = nextflow_command(SCRNASEQ, scrnaseq_dir / "scrnaseq.config")
        velocyto_job = submit("velocyto", command, outdir / "velocyto", [], outdir)
        # decontX of the velocyto counts needs the cells CellBender called in scdownstream
        command = python_command("4_velocity_decontx/velocity_decontx.py", outdir)
        finalize_after.append(submit("velocity_decontx", command, outdir, [velocyto_job, scdownstream_job], outdir))

    command = python_command("5_finalize/finalize_adata.py", outdir)
    qc_report_after.append(submit("finalize", command, outdir, finalize_after, outdir))

    command = python_command("6_qc_report/qc_report.py", outdir)
    submit("qc_report", command, outdir, qc_report_after, outdir)


if __name__ == "__main__":
    main()
