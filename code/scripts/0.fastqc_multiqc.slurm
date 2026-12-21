#!/bin/bash
#SBATCH --job-name=fastqc
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --time=12:00:00
#SBATCH --mem=16G
#SBATCH --partition=work
#SBATCH --output=logs/fastqc_%j.out

# Read QC on the raw FASTQs with FastQC, combined into one MultiQC report. Independent of Cell Ranger and every later stage.

# Optional: activate an environment that provides fastqc and multiqc. Set these before
# submitting, or leave them unset to use the tools already on PATH. See README.
#   export MAMBA_SH=/path/to/mamba/etc/profile.d/mamba.sh
#   export MAMBA_ENV=/path/to/envs/seq
if [ -n "${MAMBA_SH:-}" ]; then source "$MAMBA_SH"; fi
if [ -n "${MAMBA_ENV:-}" ]; then micromamba activate "$MAMBA_ENV"; fi

# Locate src/ via stages.tsv rather than $0, since SLURM runs a spool copy of this script. Done after env activation so this directory change wins over any activate.d hook.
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

for tool in fastqc multiqc; do
    command -v "$tool" >/dev/null || { echo "ERROR: $tool not found in the active environment. See README." >&2; exit 1; }
done

# Every FASTQ for every sample, including index reads if present.
fastqs=()
for id in "${samples[@]}"; do
    fastqs+=( ../data/Sample_${id}-GEX/${id}-GEX_*.fastq.gz )
done
require_files "Place FASTQs under data/Sample_<sample>-GEX/ (see README)." "${fastqs[@]}" || exit 1

fastqc_dir="../results/fastqc"
multiqc_dir="../results/multiqc"
mkdir -p "$fastqc_dir" "$multiqc_dir"

fastqc --version
multiqc --version

# FastQC uses one thread per file, so threads beyond the number of files are idle.
threads=${SLURM_CPUS_PER_TASK:-8}
fastqc --threads "$threads" --outdir "$fastqc_dir" "${fastqs[@]}" \
    || { echo "ERROR: FastQC failed." >&2; exit 1; }

multiqc --force --title "DR_GRCz11.111_regeneration raw reads" \
    --filename multiqc_report --outdir "$multiqc_dir" "$fastqc_dir" \
    || { echo "ERROR: MultiQC failed." >&2; exit 1; }

# Copy the MultiQC report into results/reports/ and refresh index.html. Standard library only. Safe to rerun.
python3 report_index.py --ids "${samples[@]}" --results ../results || echo "WARNING: report index not updated." >&2
