#!/bin/bash
#
# checkSlurmRuns.sh
#
# Report whether every rmAdapt.sh run in the current directory worked.
# Only reads files. See usage() below and README.md.
#
# It uses the DONE files, summaries and logs that rmAdapt.sh writes, not
# sacct, so it still works after SLURM has dropped its job records.
#

set -euo pipefail

usage() {
    cat <<'EOF'
Usage: checkSlurmRuns.sh [LIST]

Run it in the directory the rmAdapt.sh jobs were submitted from. It prints
one line for each R1 file that is not done, then ALL DONE or NOT DONE.
An R1 is done if rmAdapt.sh wrote its STEM.rmAdapt.DONE file.

  LIST  Optional file that contains the R1 paths, such as a sample sheet.
        Every *_R1_*.fastq.gz or .fq.gz path in it must be done.
        Without it, only runs that left output or a log in SLM/ are checked.
        Queued jobs and failed runs whose log was deleted are then not seen.

  FAILED      the run reported an error; see the log named on the line
  UNFINISHED  the run is still going, or was killed
  MISSING     the R1 is in LIST, but there is no output and no log

Exit status: 0 if all are done, 1 if any is not, 2 for a usage error.
EOF
}

die() {
    printf 'ERROR: %s\n' "$1" >&2
    exit 2
}

if [[ ${1:-} == -h || ${1:-} == --help ]]; then
    usage
    exit 0
fi
if [[ $# -gt 1 || ${1:-} == -* ]]; then
    usage >&2
    exit 2
fi
LIST=${1:-}
[[ -z $LIST || ( -f $LIST && -r $LIST ) ]] || die "cannot read $LIST. Check the path."

declare -A expected=()  # R1 path -> 1
declare -A finished=()  # R1 path -> 1 if the run worked
declare -A run_log=()   # R1 path -> last log of a run that did not work

# Each finished run has a summary, and a DONE file beside it. A summary alone is
# not enough, because it is written before the FASTQ files are renamed. Runs of
# v1.0.0 have no DONE file; their log ends with the output directory instead.
while IFS= read -r -d '' file; do
    base=${file%.summary.tsv}
    r1=$(awk -F '\t' 'NR == 2 { print $2 }' "$file")
    r1=${r1:-$file}
    [[ -n $LIST ]] || expected[$r1]=1
    if [[ -s $base.DONE ]]; then
        finished[$r1]=1
    elif [[ -f $base.log && $(tail -n 1 "$base.log") == "Output directory: "* ]]; then
        finished[$r1]=1
    else
        run_log[$r1]=$base.log
    fi
done < <(find "$PWD" -name '*.rmAdapt.summary.tsv' -print0)

# Logs of runs that did not report success. Sorted, so the last job is kept.
while IFS= read -r file; do
    if grep -qE '^(SUCCESS|Output directory): ' "$file"; then
        continue
    fi
    r1=$(grep -m 1 '^Arguments:' "$file" |
        grep -oE '[^[:space:]]+\.(fastq|fq)\.gz' | head -n 1) || true
    # Without an R1 the log itself is reported.
    r1=${r1:-$file}
    [[ $r1 == /* ]] || r1=$PWD/$r1
    [[ -n $LIST ]] || expected[$r1]=1
    run_log[$r1]=$file
done < <(find . -maxdepth 2 \( -path './SLM/rmAdapt_*.out' -o -path './rmAdapt_*.out' \) | sort -V)

if [[ -n $LIST ]]; then
    while IFS= read -r r1; do
        [[ ${r1##*/} == *_R1_* ]] || continue
        [[ $r1 == /* ]] || r1=$PWD/$r1
        expected[$r1]=1
    done < <(grep -oE '[^[:space:],;"]+\.(fastq|fq)\.gz' "$LIST" || true)
    [[ ${#expected[@]} -gt 0 ]] || die "no *_R1_*.fastq.gz path found in $LIST."
fi
[[ ${#expected[@]} -gt 0 ]] ||
    die "no rmAdapt.sh runs found in $PWD. Run this in the directory the jobs were submitted from."

n_done=0
while IFS= read -r r1; do
    if [[ -n ${finished[$r1]:-} ]]; then
        n_done=$((n_done + 1))
        continue
    fi
    file=${run_log[$r1]:-}
    if [[ -z $file ]]; then
        status=MISSING
    elif grep -qs 'ERROR:' "$file"; then
        status=FAILED
    else
        status=UNFINISHED
    fi
    printf '%-10s  %s%s\n' "$status" "$r1" "${file:+  (log: $file)}"
done < <(printf '%s\n' "${!expected[@]}" | sort)

n_all=${#expected[@]}
if [[ $n_done -eq $n_all ]]; then
    printf 'ALL DONE: %d of %d\n' "$n_done" "$n_all"
else
    printf 'NOT DONE: %d of %d worked, %d did not\n' "$n_done" "$n_all" $((n_all - n_done))
    exit 1
fi
