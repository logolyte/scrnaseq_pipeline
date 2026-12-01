#!/usr/bin/env python3
"""Maps a subset of the RNA reads of every sample to the genomes in fastq_screen_genomes of config.yaml
(human, mouse, bacteria, PhiX, vectors, adapters, …) and writes results/fastq_screen/<sample>/<fastq>_screen.txt,
.html and .png, and the fastq_screen.conf with these genomes.
FastQ Screen takes every n-th read of each fastq_2 file, 100 000 per file (its default); fastq_1 holds only
the cell barcode and the UMI. A rerun skips the files that already have results.
"""

import argparse
import os
import subprocess
from pathlib import Path

import pandas as pd
import yaml

SCREEN_DIR = Path("results/fastq_screen")
# setup.sh downloads the genomes into the cache_dir of config.yaml with fastq_screen --get_genomes
GENOMES_CONF = Path("FastQ_Screen_Genomes/fastq_screen.conf")


def write_conf(genomes_conf, genomes, conf_path):
    """Writes a copy of genomes_conf that keeps of its DATABASE lines only those of the genomes,
    e.g. 'DATABASE	Human	/cache/FastQ_Screen_Genomes/Human/Homo_sapiens.GRCh38' for 'Human'."""
    kept_lines = []
    kept_genomes = []
    for line in genomes_conf.read_text().splitlines():
        fields = line.split()
        if fields and fields[0] == "DATABASE":
            if fields[1] not in genomes:
                continue
            kept_genomes.append(fields[1])
        kept_lines.append(line)
    # a misspelt genome would be left out without a word
    missing = set(genomes) - set(kept_genomes)
    if missing:
        raise ValueError(f"{genomes_conf} has no DATABASE {sorted(missing)}")
    conf_path.write_text("\n".join(kept_lines) + "\n")


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("outdir", type=Path, help="Output folder of the run")
    args = parser.parse_args()

    config = yaml.safe_load((args.outdir / "config.yaml").read_text())
    screen_dir = args.outdir / SCREEN_DIR
    screen_dir.mkdir(parents=True, exist_ok=True)
    conf_path = screen_dir / "fastq_screen.conf"
    write_conf(Path(config["cache_dir"]) / GENOMES_CONF, config["fastq_screen_genomes"], conf_path)

    runs = pd.read_csv(args.outdir / "samplesheet.csv", dtype=str)
    # the CPUs Slurm gave this job
    threads = len(os.sched_getaffinity(0))
    for sample, fastqs in runs.groupby("sample")["fastq_2"]:
        file_names = [Path(fastq).name for fastq in fastqs]
        # FastQ Screen names the results after the file and skips a file whose results exist
        if len(set(file_names)) < len(file_names):
            raise ValueError(f"{sample} has several fastq_2 files of the same name")
        sample_dir = screen_dir / sample
        sample_dir.mkdir(exist_ok=True)
        command = [
            "fastq_screen",
            "--conf",
            str(conf_path),
            "--outdir",
            str(sample_dir),
            "--threads",
            str(threads),
            *fastqs,
        ]
        subprocess.run(command, check=True)


if __name__ == "__main__":
    main()
