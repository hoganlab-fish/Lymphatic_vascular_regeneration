#!/bin/bash
#SBATCH --job-name=cr_rna
#SBATCH --array=1-2%2
#SBATCH --nodes=1
#SBATCH --cpus-per-task=32
#SBATCH --time=24:00:00
#SBATCH --mem=128G
#SBATCH --partition work
#SBATCH --output=logs.rna/cr_rna_%a.out

# Align each sample with cellranger count, one array task per sample (2 samples: WT, MUT).

# Allows cellranger to use tmp dir.
export TMPDIR="/tmp"

# Locate src/ via stages.tsv rather than $0, since SLURM runs a spool copy of this script. Submit from the repo root or from src/.
SRC_DIR="${SLURM_SUBMIT_DIR:-$PWD}"
if   [ -f "$SRC_DIR/stages.tsv" ]; then :
elif [ -f "$SRC_DIR/src/stages.tsv" ]; then SRC_DIR="$SRC_DIR/src"
else
    echo "ERROR: cannot locate src/ (no stages.tsv in $SRC_DIR or $SRC_DIR/src)." >&2
    echo "       Submit from the repo root or from src/." >&2
    exit 1
fi
cd "$SRC_DIR" || exit 1
echo "Working directory: $PWD"
source ./slurm_common.sh

samples=(
    WT
    MUT
)
id=${samples[$SLURM_ARRAY_TASK_ID-1]}

# Reference and binary live outside the repo. Inputs and outputs are relative to src/.
# Prebuilt Cell Ranger ARC reference: GRCz11, Ensembl 111, with eGFP and mCherry contigs. GRCz11-111/ is the built reference inside it.
ref="${GENOME_DIR:-/path/to/genomes}/DR_GRCz11.111_multiome_eGFP_mCherry/GRCz11-111"
infile_dir="../data/Sample_${id}-GEX"
output_dir="../results/${id}"
cellranger="${CELLRANGER:-cellranger}"

command -v "$cellranger" >/dev/null || { echo "ERROR: cellranger not found: $cellranger" >&2; exit 1; }
[ -d "$ref" ] || { echo "ERROR: reference not found: $ref" >&2; exit 1; }
# cellranger count reads the STAR index, genes and FASTA of the reference.
require_files "Point ref at the built reference directory (the one holding reference.json)." \
    "${ref}/reference.json" "${ref}/star/SA" "${ref}/fasta/genome.fa" || exit 1
require_files "Place FASTQs under data/Sample_${id}-GEX/ (see README)." \
    "${infile_dir}/${id}-GEX_"*_R1_001.fastq.gz \
    "${infile_dir}/${id}-GEX_"*_R2_001.fastq.gz || exit 1
mkdir -p ../results

"$cellranger" --version

"$cellranger" count \
    --id=${id} \
    --description="Project: regeneration, Cellranger version: 10.1, Genome version: DR_GRCz11.111 + eGFP, mCherry (Cell Ranger ARC reference)" \
    --transcriptome=${ref} \
    --fastqs=${infile_dir} \
    --sample=${id}-GEX \
    --output-dir=${output_dir} \
    --create-bam=true \
    --include-introns=true \
    --localcores=32 \
    --localmem=128 \
    --disable-ui \
    || { echo "ERROR: cellranger count failed for ${id}." >&2; exit 1; }

# Copy the web summary into results/reports/ and refresh index.html. Standard library only, so no environment is needed. Safe to rerun.
python3 report_index.py --ids "${samples[@]}" --results ../results || echo "WARNING: report index not updated." >&2
