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


def largest_node(partition, field):
    """Returns the largest value of a sinfo field over the nodes of a Slurm partition,
    e.g. of '%c', the CPUs, or of '%m', the memory in MB."""
    result = subprocess.run(
        ["sinfo", "--noheader", "--Node", f"--partition={partition}", f"--format={field}"],
        stdout=subprocess.PIPE,
        text=True,
        check=True,
    )
    # one line per node, e.g. '56'
    return max(int(value) for value in result.stdout.split())


def job_variables(config, outdir):
    """Returns the environment variables that the jobs inherit and that submit, Nextflow and the .config files read.
    An empty Slurm setting of config.yaml takes all there is: the CPUs and memory of the largest node,
    one GPU of any type, in the partition of the jobs."""
    cache_dir = Path(config["cache_dir"])
    partition = config["partition"]
    variables = {
        "NXF_HOME": str(cache_dir / "nextflow"),
        "NXF_SINGULARITY_CACHEDIR": str(cache_dir / "singularity_cache"),
        "APPTAINER_CACHEDIR": str(cache_dir / "apptainer_cache"),
        "NXF_OPTS": "-Xms1g -Xmx4g",
        "CONTAINER_DIR": str(cache_dir / "containers"),
        "CELLBENDER_PRIORS": str(outdir / "scdownstream" / "cellbender_priors.tsv"),
        # not SBATCH_PARTITION: it would override the GPU partition that Nextflow gives CellBender
        "PARTITION": partition,
        "MAX_CPUS": str(config["max_cpus"] or largest_node(partition, "%c")),
        "MAX_MEMORY_GB": str(config["max_memory_gb"] or largest_node(partition, "%m") // 1024),
        "GPU_PARTITION": config["gpu_partition"] or partition,
        # CellBender uses only one GPU
        "GPUS": config["gpus"] or "1",
    }
    # sbatch charges every job to SBATCH_ACCOUNT, the jobs Nextflow submits too
    if config["slurm_account"]:
        variables["SBATCH_ACCOUNT"] = config["slurm_account"]
    return variables


def submit(step, command, launch_dir, outdir, after):
    """Submits a step that starts once the jobs in `after` have succeeded and returns its job ID."""
    options = [
        "--parsable",
        f"--partition={os.environ['PARTITION']}",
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


def submit_python(step, script, outdir, after):
    """Submits one of our Python steps, e.g. '5_finalize/finalize_adata.py', on the outdir and returns its job ID."""
    command = f"{sys.executable} {PIPELINE_DIR / script} {outdir}"
    return submit(step, command, outdir, outdir, after)


def submit_nextflow(step, pipeline, config_file, params, outdir, after, on_gpu=False):
    """Writes the params to outdir/<step>/params.yaml and submits the Nextflow pipeline from that folder,
    with our config_file, e.g. '2_scrnaseq/scrnaseq.config'; returns its job ID.
    The gpu profile makes CellBender use a GPU."""
    launch_dir = outdir / step
    launch_dir.mkdir(parents=True, exist_ok=True)
    (launch_dir / "params.yaml").write_text(yaml.safe_dump(params, sort_keys=False))
    profile = "singularity,gpu" if on_gpu else "singularity"
    command = (
        f"nextflow run {pipeline} -profile {profile} -c {PIPELINE_DIR / config_file} "
        "-params-file params.yaml -resume"
    )
    return submit(step, command, launch_dir, outdir, after)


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

    os.environ.update(job_variables(config, outdir))
    for variable in ["NXF_HOME", "NXF_SINGULARITY_CACHEDIR", "APPTAINER_CACHEDIR"]:
        Path(os.environ[variable]).mkdir(parents=True, exist_ok=True)
    (outdir / "slurm_logs").mkdir(exist_ok=True)
    # scrnaseq and velocyto start together and would download the same pipeline at once
    for pipeline in [SCRNASEQ, SCDOWNSTREAM]:
        subprocess.run(["nextflow", "pull", *pipeline.split()], check=True)

    # config['reference'] holds the params fasta, gtf and star_index
    scrnaseq_params = config["scrnaseq_params"] | config["reference"] | {
        "input": str(outdir / "samplesheet.csv"),
        "outdir": str(outdir / "results" / "starsolo"),
        "protocol": config["protocol"],
        "star_feature": config["modes"][config["mode"]]["star_feature"],
    }
    scrnaseq_job = submit_nextflow("scrnaseq", SCRNASEQ, "2_scrnaseq/scrnaseq.config", scrnaseq_params, outdir, [])

    qc_report_after = []
    if config["run_fastq_screen"]:
        qc_report_after.append(submit_python("fastq_screen", "2_fastq_screen/screen_reads.py", outdir, []))

    prepare_job = submit_python(
        "prepare_scdownstream", "3_scdownstream/prepare_scdownstream.py", outdir, [scrnaseq_job]
    )

    cell_types = config["cell_types"]
    scdownstream_params = config["scdownstream_params"] | {
        "input": str(outdir / "scdownstream" / "samplesheet.csv"),
        "outdir": str(outdir / "results" / "scdownstream"),
        "species": config["species"],
    }
    if cell_types["celltypist"]:
        scdownstream_params["celltypist_model"] = ",".join(cell_types["celltypist"])
    if cell_types["singler"]:
        celldex_references = outdir / "scdownstream" / "celldex_references.csv"
        celldex_references.parent.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(cell_types["singler"]).to_csv(celldex_references, index=False)
        scdownstream_params["celldex_reference"] = str(celldex_references)
    scdownstream_job = submit_nextflow(
        "scdownstream",
        SCDOWNSTREAM,
        "3_scdownstream/scdownstream.config",
        scdownstream_params,
        outdir,
        [prepare_job],
        on_gpu=config["cellbender_on_gpu"],
    )

    finalize_after = [scdownstream_job]
    if cell_types["cellassign"]:
        finalize_after.append(submit_python("cellassign", "4_cellassign/cellassign.py", outdir, [scdownstream_job]))
    if config["run_velocyto"]:
        # the same scrnaseq run, counting spliced and unspliced reads
        velocyto_params = scrnaseq_params | {
            "outdir": str(outdir / "results" / "velocyto"),
            "star_feature": "Gene Velocyto",
            # the scrnaseq step already ran FastQC and MultiQC on the same FASTQs
            "skip_fastqc": True,
            "skip_multiqc": True,
        }
        velocyto_job = submit_nextflow("velocyto", SCRNASEQ, "2_scrnaseq/scrnaseq.config", velocyto_params, outdir, [])
        # decontX of the velocyto counts needs the cells CellBender called in scdownstream
        decontx_job = submit_python(
            "velocity_decontx", "4_velocity_decontx/velocity_decontx.py", outdir, [velocyto_job, scdownstream_job]
        )
        finalize_after.append(decontx_job)

    qc_report_after.append(submit_python("finalize", "5_finalize/finalize_adata.py", outdir, finalize_after))
    submit_python("qc_report", "6_qc_report/qc_report.py", outdir, qc_report_after)


if __name__ == "__main__":
    main()
