#!/bin/bash
#SBATCH --job-name=mkref_reporter
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --time=12:00:00
#SBATCH --mem=64G
#SBATCH --partition=work
#SBATCH --output=logs/mkref_reporter_%j.out

# Build a Cell Ranger reference of DR_GRCz11.102 plus the EGFP reporter contig, for counting reporter reads per cell.
# Not used by the pipeline, which uses the prebuilt Multiome reference. See the README appendix.
# The genome FASTA and GTF are taken from the existing reference, so the new one differs only by the reporter.
# The existing reference is not modified. Set DRY_RUN=1 to build the combined inputs without running mkref:
#   DRY_RUN=1 sbatch mkref_reporter.slurm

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

# Existing reference, the new reference's name and location, and the reporter files from src/snapgene_extract.py.
base_ref="${GENOME_DIR:-/path/to/genomes}/DR_GRCz11.102_scRNAseq"
genome_name="DR_GRCz11.102_scRNAseq_reporter"
out_parent="${GENOME_DIR:-/path/to/genomes}"
reporter_fa="../data/reporters/constructs/ZED_E1b_-70prox1a.fa"
reporter_gtf="../data/reporters/constructs/ZED_E1b_-70prox1a.gtf"
cellranger="${CELLRANGER:-cellranger}"

threads=${SLURM_CPUS_PER_TASK:-16}
# Leave headroom below the SLURM allocation for everything other than STAR.
mem_gb=$(( ${SLURM_MEM_PER_NODE:-65536} / 1024 - 8 ))

command -v "$cellranger" >/dev/null || { echo "ERROR: cellranger not found: $cellranger" >&2; exit 1; }
[ -d "$base_ref" ] || { echo "ERROR: base reference not found: $base_ref" >&2; exit 1; }

# A Cell Ranger reference keeps the FASTA and filtered GTF it was built from.
base_fa="${base_ref}/fasta/genome.fa"
if   [ -f "${base_ref}/genes/genes.gtf.gz" ]; then base_gtf="${base_ref}/genes/genes.gtf.gz"
else base_gtf="${base_ref}/genes/genes.gtf"
fi
require_files "Run src/snapgene_extract.py first (see README, Reporter reference)." \
    "$base_fa" "$base_gtf" "$reporter_fa" "$reporter_gtf" || exit 1

out_dir="${out_parent}/${genome_name}"
if [ -e "$out_dir" ]; then
    echo "ERROR: $out_dir already exists. Move it aside or change genome_name to rebuild." >&2
    exit 1
fi

# The reporter contig and gene ids must not already exist in the genome.
contigs=$(grep '^>' "$reporter_fa" | sed 's/^>//; s/[[:space:]].*//')
for c in $contigs; do
    if grep -q "^>${c}\([[:space:]]\|$\)" "$base_fa"; then
        echo "ERROR: contig $c is already in $base_fa." >&2; exit 1
    fi
done
gene_ids=$(grep -o 'gene_id "[^"]*"' "$reporter_gtf" | sort -u | cut -d'"' -f2)
for g in $gene_ids; do
    if gzip -cdf "$base_gtf" | grep -q "gene_id \"${g}\""; then
        echo "ERROR: gene_id $g is already in $base_gtf." >&2; exit 1
    fi
done
# Every GTF contig must be in the reporter FASTA, or mkref fails late.
for c in $(cut -f1 "$reporter_gtf" | grep -v '^#' | sort -u); do
    echo "$contigs" | grep -qx "$c" || { echo "ERROR: GTF contig $c is not in $reporter_fa." >&2; exit 1; }
done

# Combined inputs are kept next to the reference as a record of what it was built from.
inputs_dir="${out_parent}/${genome_name}_inputs"
mkdir -p "$inputs_dir"
combined_fa="${inputs_dir}/genome_reporter.fa"
combined_gtf="${inputs_dir}/genes_reporter.gtf"
echo "Writing combined FASTA and GTF to $inputs_dir"
{
    cat "$base_fa"
    # Start the reporter on a new line if the genome FASTA lacks a final newline.
    [ -n "$(tail -c1 "$base_fa")" ] && echo
    cat "$reporter_fa"
} > "$combined_fa"
{
    gzip -cdf "$base_gtf"
    cat "$reporter_gtf"
} > "$combined_gtf"
cp "$reporter_fa" "$reporter_gtf" "$inputs_dir/"

echo "Reporter contigs: $(echo $contigs)"
echo "Reporter genes:   $(echo $gene_ids)"
echo "Combined FASTA:   $(grep -c '^>' "$combined_fa") contigs"
echo "Combined GTF:     $(grep -cv '^#' "$combined_gtf") lines"

if [ "${DRY_RUN:-0}" = "1" ]; then
    echo "DRY_RUN=1: combined inputs written, mkref not run."
    exit 0
fi

"$cellranger" --version

cd "$out_parent" || exit 1
"$cellranger" mkref \
    --genome="$genome_name" \
    --fasta="$combined_fa" \
    --genes="$combined_gtf" \
    --nthreads="$threads" \
    --memgb="$mem_gb" \
    || { echo "ERROR: cellranger mkref failed." >&2; exit 1; }

# Confirm the reporter made it into the built reference.
for c in $contigs; do
    grep -q "^${c}[[:space:]]" "${out_dir}/fasta/genome.fa.fai" \
        || { echo "ERROR: contig $c missing from ${out_dir}/fasta/genome.fa.fai." >&2; exit 1; }
done
for g in $gene_ids; do
    gzip -cdf "${out_dir}/genes/genes.gtf"* | grep -q "gene_id \"${g}\"" \
        || { echo "ERROR: gene_id $g missing from ${out_dir}/genes/." >&2; exit 1; }
done
echo "Reference built: $out_dir"
