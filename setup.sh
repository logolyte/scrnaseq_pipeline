#!/bin/bash
# One-time setup after cloning: bash setup.sh <cache_dir of preprocessing/config.yaml>
# Creates the conda environment "scrnaseq" from envs/scrnaseq.yml, downloads the genomes of FastQ Screen
# into <cache_dir>/FastQ_Screen_Genomes/ and builds every containers/<name>/<image>.def
# into <cache_dir>/containers/<image>.sif.
# Safe to rerun: it skips what already exists. To rebuild an image, delete its .sif first.
set -euo pipefail

# absolute paths, because the builds below run inside each recipe folder
CACHE_DIR="$(realpath "$1")"
CONTAINER_DIR="$CACHE_DIR/containers"
cd "$(dirname "$0")"

if conda env list | awk '{print $1}' | grep -qx scrnaseq; then
    echo "conda environment scrnaseq exists; skipping"
else
    conda env create -n scrnaseq -f envs/scrnaseq.yml
fi

mkdir -p "$CONTAINER_DIR"

# Bowtie2 indices of the genomes that 2_fastq_screen maps the reads to, and their fastq_screen.conf.
# Not fastq_screen --get_genomes: the server redirects its http address to a broken one
if [[ -e "$CACHE_DIR/FastQ_Screen_Genomes/fastq_screen.conf" ]]; then
    echo "$CACHE_DIR/FastQ_Screen_Genomes exists; skipping"
else
    wget -r --no-parent -R 'index.html*' --reject-regex '\?C=' -nH --cut-dirs=3 -P "$CACHE_DIR" \
        https://www.bioinformatics.babraham.ac.uk/projects/fastq_screen/Genome_Data/FastQ_Screen_Genomes/
    sed -i "s#\[FastQ_Screen_Genomes_Path\]#$CACHE_DIR/FastQ_Screen_Genomes#" "$CACHE_DIR/FastQ_Screen_Genomes/fastq_screen.conf"
fi

for def in containers/*/*.def; do
    recipe=$(dirname "$def")
    image="$CONTAINER_DIR/$(basename "$def" .def).sif"
    if [[ -e "$image" ]]; then
        echo "$image exists; skipping"
        continue
    fi
    # the .def copies lock.txt; an empty one means "no lock yet"
    touch "$recipe/lock.txt"
    echo "building $image from $def"
    # host directories bound by default (e.g. SINGULARITY_BIND) do not exist inside the build;
    # %post only runs pip, which needs no fakeroot command, and the host's one may need a newer glibc than the image
    (cd "$recipe" && env -u SINGULARITY_BIND -u APPTAINER_BIND \
        apptainer build --fakeroot --ignore-fakeroot-command "$image.tmp" "$(basename "$def")")
    mv "$image.tmp" "$image"
    if [[ ! -s "$recipe/lock.txt" ]]; then
        apptainer run --app lock "$image" > "$recipe/lock.txt"
        echo "wrote $recipe/lock.txt; commit it so later builds use the same versions"
    fi
done

echo "setup done"
