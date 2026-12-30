#!/bin/bash
# Build the simulated FASTQ files used by run_tests.sh.
# Files that already exist are kept as they are; only missing ones are made.
#
# Usage: make_test_data.sh DATA_DIR
#   DATA_DIR/FASTQ/SIM_RUN/Project_SIM/Sample_*/   main pair and variants
#   DATA_DIR/no_fastq_dir/                         pair outside a FASTQ directory

set -euo pipefail

GENOME=/data1/core001/work/ci/resources/genomes/GRCh38/fasta/GRCh38.d1.vd1.fa
PAIRS=1000000
# The reads depend on the number of processes. The expected counts in
# run_tests.sh hold for 16.
PROCS=16

if [[ $# -ne 1 ]]; then
    echo "Usage: $(basename "$0") DATA_DIR" >&2
    exit 2
fi

SDIR=$(dirname "$(readlink -f "$0")")
DATA=$1
PROJECT=$DATA/FASTQ/SIM_RUN/Project_SIM
WGS=$PROJECT/Sample_wgs
R1=$WGS/wgs_S1_L001_R1_001.fastq.gz
R2=$WGS/wgs_S1_L001_R2_001.fastq.gz

if [[ -e $R1 && -e $R2 ]]; then
    echo "exists, skipped: $R1"
elif [[ -e $R1 || -e $R2 ]]; then
    echo "ERROR: only one mate of the main pair exists in $WGS" >&2
    echo "Move it away, then rerun." >&2
    exit 1
else
    mkdir -p "$WGS"
    python3 "$SDIR/sim.py" "$GENOME" "$R1" "$R2" "$PAIRS" "$PROCS"
    echo "made: $R1 ($PAIRS pairs)"
fi

python3 "$SDIR/mkvariants.py" "$R1" "$R2" "$PROJECT" "$DATA/no_fastq_dir"
