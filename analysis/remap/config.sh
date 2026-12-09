# Shared configuration for re-mapping the three small tank libraries (common, grass and black carp).
# Source this file from every step script:  source "$(dirname "$0")/config.sh"
# Only the two data roots below are absolute; everything else is derived.

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJ_DIR="$(cd "$SCRIPT_DIR/../.." && pwd)"           # repository root
RESULTS_DIR="$PROJ_DIR/results"

# Large data (override from the environment if the disk is mounted elsewhere)
RAW_ROOT="${RAW_ROOT:?set RAW_ROOT to the folder with the raw fastq}"   # read-only raw fastq
DATA_ROOT="${DATA_ROOT:-$HOME/work/edna_remap}"   # genomes, indexes, clean fastq, BAM

THREADS="${THREADS:-24}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1

# conda env with trimmomatic 0.39 / bowtie2 / samtools / bedtools
CONDA_SH="${CONDA_SH:-$HOME/miniconda3/etc/profile.d/conda.sh}"
CONDA_ENV="${CONDA_ENV:-edna_remap}"
activate_env() { source "$CONDA_SH"; conda activate "$CONDA_ENV"; }

# raw reads: $RAW_ROOT/<sample>.raw_{1,2}.fastq.gz (SRA runs SRR41315950, SRR41315949, SRR41315948)
SAMPLES=(CC MP CI)
raw_fq() { echo "$RAW_ROOT/$1.raw_$2.fastq.gz"; }

# adapter sets: "mgi" = MGI DNBSEQ adapters (requested re-trim),
#               "truseq3" = original Illumina TruSeq3 file (reproduction control)
ADAPTER_SETS=(mgi truseq3)
adapter_fa() { case $1 in mgi) echo "$PROJ_DIR/adapters/MGI-PE.fa";; *) echo "$PROJ_DIR/adapters/TruSeq3-PE.fa";; esac; }
